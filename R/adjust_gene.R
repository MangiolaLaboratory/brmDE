#' Adjust one gene by removing unwanted effects
#'
#' Posterior residuals are added to fitted values from a newdata grid where
#' selected covariates are set to `NA` and the offset is set to
#' `offset_reference`. Random effects are included or dropped via
#' `re_formula`, and smooth terms via `remove_smooths`. This is the gene-wise
#' form of the immuneBodyMap `remove_unwanted_effect()` step.
#'
#' Smooth terms (`s()`, `t2()`, ...) can't be removed through `nullify` or
#' `re_formula`: brms keeps every smooth in its predictions, and a smooth's
#' variables can't be `NA`. `remove_smooths` takes them out of the fitted
#' values instead, by dividing those by `exp()` of the smooths' posterior
#' contribution. That is exact for the count families brmDE fits (Poisson,
#' negative binomial and their zero-inflated forms, log link), whose mean is
#' proportional to `exp(eta)`; other families are refused.
#'
#' Arguments are taken as given rather than checked. `offset_column` must name
#' a column of `fit$data`, or the offset arithmetic yields `NA`; a `newdata`
#' you supply must have the same number of rows as `fit$data`, or the residual
#' and fitted draws will be recycled against each other; and `sample_id`, when
#' given, must have one entry per row of the result.
#'
#' @param fit A `brmsfit` from [estimate_gene()].
#' @param nullify Character vector of covariate names to set to `NA` in
#'   `newdata` (nuisance terms). Ignored if `newdata` is supplied.
#' @param newdata Optional data frame passed to `brms::fitted()`. If `NULL`,
#'   `fit$data` is used after applying `nullify` and `offset_reference`. Supply
#'   the offset column yourself when you pass this: the offset term is part of
#'   the model, so it is read from `newdata` rather than dropped.
#' @param re_formula Random-effect formula for the fitted component.
#'   Use `NA` to drop all random effects; `~(1 | tissue_groups)` keeps
#'   tissue intercepts.
#' @param offset_column Name of the offset column in `fit$data`, the same one
#'   passed to [estimate_gene()].
#' @param offset_reference Log library size the adjusted counts are reported
#'   at, written into the offset column of `newdata`. Defaults to
#'   `median(offset)`, the log of the median effective library size, so the
#'   numbers come back in the range of the observed counts. `0` reports
#'   `counts / exp(offset)` instead, which for the documented TMM offset
#'   `log(effective_library_size)` is a rate per unit of
#'   `lib.size * norm.factors` rather than a count. Every sample is moved by
#'   the same constant either way, so this sets the reported scale and nothing
#'   else: fitted values and residuals stay on one scale, and no contrast
#'   changes.
#' @param robust If `TRUE`, summarise the posterior with medians.
#' @param correct_by_offset If `TRUE`, move the residuals from each sample's
#'   own library size to `offset_reference`, as the fitted values already are.
#' @param sample_id Optional character vector of sample ids to bind onto the
#'   result, one per row.
#' @param remove_smooths Character vector of smooth terms to remove from the
#'   fitted values, written as in the abundance formula (spaces are ignored),
#'   e.g. `"s(age, tissue, bs = \"fs\", k = 8)"`. Their variables stay in
#'   `newdata` at their observed values: the smooth is predicted there and
#'   then divided out.
#'
#' @return A tibble with `adjusted___`, `residuals___`, and `fitted___`
#'   posterior summaries, one row per observation.
#'
#' @examples
#' \dontrun{
#' data("airway", package = "airway")
#' se <- airway["ENSG00000120129", ]
#' se$offset <- log(colSums(SummarizedExperiment::assay(airway, "counts")))
#' se$dex <- relevel(factor(se$dex), ref = "untrt")
#' fit <- estimate_gene(se, ~ dex + (1 | cell), offset_column = "offset")
#'
#' adjust_gene(
#'   fit,
#'   nullify = "dex",
#'   re_formula = ~(1 | cell)
#' )
#' }
#'
#' @export
adjust_gene <- function(fit,
                        nullify = NULL,
                        newdata = NULL,
                        re_formula = ~0,
                        offset_column = "offset",
                        offset_reference = stats::median(fit$data[[offset_column]]),
                        robust = TRUE,
                        correct_by_offset = TRUE,
                        sample_id = NULL,
                        remove_smooths = NULL) {
  if (is.null(newdata)) {
    newdata <- nullify_newdata(
      fit$data,
      nullify = nullify,
      offset_column = offset_column,
      offset_value = offset_reference
    )
  }

  fitted_residuals <- stats::residuals(fit, robust = robust, summary = FALSE)

  if (isTRUE(correct_by_offset)) {
    # The offset is a log effective library size, not a multiplier, so each
    # sample's counts are moved from its own library size to the reference and
    # residuals and fitted values are on one scale before they are added.
    fitted_residuals <- sweep(
      fitted_residuals, 2,
      exp(fit$data[[offset_column]] - offset_reference),
      FUN = "/"
    )
  }

  # The offset term is left in the model rather than excluded, so the reference
  # written into `newdata` is what the fitted values are predicted at.
  fitted_values <- stats::fitted(
    fit,
    newdata = newdata,
    re_formula = re_formula,
    summary = FALSE
  )
  if (length(remove_smooths) > 0L) {
    fitted_values <- fitted_values / exp(gene_smooth_contribution(
      fit,
      smooths = remove_smooths,
      newdata = newdata,
      offset_column = offset_column
    ))
  }

  adjusted_counts <- fitted_values + fitted_residuals

  summarise_draws <- function(x, prefix) {
    tbl <- tibble::as_tibble(brms::posterior_summary(x, robust = robust))
    names(tbl) <- paste0(prefix, names(tbl))
    tbl
  }

  out <- dplyr::bind_cols(
    summarise_draws(adjusted_counts, "adjusted___"),
    summarise_draws(fitted_residuals, "residuals___"),
    summarise_draws(fitted_values, "fitted___")
  )

  if (!is.null(sample_id)) {
    out$sample_id <- sample_id
  }

  out
}

#' Smooth terms of the abundance model
#'
#' The `s()`, `t2()`, ... terms of the `mu` formula, with their labels in the
#' form [brms::posterior_smooths()] takes (no spaces) and the variables each
#' uses, its `by` variable included.
#'
#' @param fit A `brmsfit` from [estimate_gene()].
#'
#' @return A tibble with `label` and `variables` (a list of character vectors),
#'   zero rows when the model has no smooth.
#'
#' @noRd
gene_smooth_terms <- function(fit) {
  sm <- brms::brmsterms(fit$formula)$dpars$mu$sm
  labels <- if (is.null(sm)) character() else attr(stats::terms(sm), "term.labels")
  tibble::tibble(
    label = gsub("\\s+", "", labels),
    variables = lapply(labels, function(l) all.vars(str2lang(l)))
  )
}

#' Match smooth terms written by the user to the model's own
#'
#' @param fit A `brmsfit` from [estimate_gene()].
#' @param smooths Character vector of smooth terms, spaces ignored.
#'
#' @return The matching labels, in the form [brms::posterior_smooths()] takes.
#'
#' @noRd
resolve_smooth_labels <- function(fit, smooths) {
  available <- gene_smooth_terms(fit)$label
  wanted <- gsub("\\s+", "", smooths)
  missing <- setdiff(wanted, available)
  if (length(missing) > 0L) {
    stop(
      "Smooth term(s) '", paste(missing, collapse = "', '"),
      "' not in the abundance model. Available: ",
      if (length(available)) paste(available, collapse = ", ") else "none",
      call. = FALSE
    )
  }
  wanted
}

#' Posterior contribution of smooth terms, on the link scale
#'
#' Sum of [brms::posterior_smooths()] over `smooths`, at `newdata` with the
#' offset set to zero ([brms::posterior_smooths()] adds the offset of the data
#' it predicts at). Refuses families whose mean is not proportional to
#' `exp(eta)`, where dividing the fitted values by `exp()` of this would not
#' remove the smooth.
#'
#' @param fit A `brmsfit` from [estimate_gene()].
#' @param smooths Character vector of smooth terms, spaces ignored.
#' @param newdata Data frame to predict at.
#' @param offset_column Name of the offset column, or `NULL`.
#'
#' @return A draws x rows matrix.
#'
#' @noRd
gene_smooth_contribution <- function(fit, smooths, newdata, offset_column = "offset") {
  proportional <- c(
    "poisson", "negbinomial", "negbinomial2", "geometric",
    "zero_inflated_poisson", "zero_inflated_negbinomial"
  )
  if (!identical(fit$family$link, "log") || !fit$family$family %in% proportional) {
    stop(
      "Removing smooth terms needs a count family with a log link whose mean ",
      "is proportional to exp(eta) (", paste(proportional, collapse = ", "),
      "); this fit has ", fit$family$family, " with a ", fit$family$link, " link.",
      call. = FALSE
    )
  }
  labels <- resolve_smooth_labels(fit, smooths)
  if (!is.null(offset_column) && offset_column %in% names(newdata)) {
    newdata[[offset_column]] <- 0
  }
  Reduce(`+`, lapply(labels, function(l) {
    brms::posterior_smooths(fit, smooth = l, newdata = newdata)
  }))
}
