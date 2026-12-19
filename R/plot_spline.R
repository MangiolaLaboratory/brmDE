#' Plot one gene along a continuous covariate, with its fitted curve
#'
#' For an [estimate_gene()] fit with a smooth (or a slope) in a continuous
#' covariate `x`: the posterior mean of the expected count along `x`, with its
#' 95% interval, over the counts of every sample adjusted to keep only the
#' plotted effects. The construction follows the spline plots of `sccomp`.
#'
#' Kept effects are those of `x`, `colour`, `facet` and `keep`:
#'
#' * fixed effects of any other covariate are set to `NA`, as in
#'   [plot_boxplot()];
#' * group-level effects are dropped;
#' * a smooth stays only when every variable it uses (its `by` variable
#'   included) is kept, and is removed otherwise (see `remove_smooths` in
#'   [adjust_gene()]). A factor smooth such as `s(age, tissue, bs = "fs")`
#'   needs `facet = "tissue"` (or `keep = "tissue"`) to stay.
#'
#' The counts are [adjust_gene()] values at one reference library size,
#' `median(offset)`, with the same effects removed, so curve and points sit on
#' one scale. The curve is computed at the reference library size too, on a
#' grid along `x` over the range observed in each `colour` x `facet` group.
#' Every other column of the grid is taken from the group's first sample: a
#' kept variable that is not `x`, `colour` or `facet` (e.g. an ordered copy of
#' `colour` used as a smooth's `by` variable) should be constant within a group.
#'
#' @param fit A `brmsfit` from [estimate_gene()].
#' @param x Character string naming the continuous covariate for the x axis.
#' @param colour Optional character string naming a factor to colour by, with
#'   one curve per level.
#' @param facet Optional character string naming a factor to facet by, with one
#'   panel (and curve) per level.
#' @param keep Optional character vector of further covariates whose effects
#'   stay in the curve and the points.
#' @param remove_unwanted_effects If `TRUE` (default), the points keep only the
#'   plotted effects, as the curve does. If `FALSE`, only the library size
#'   comes out of the points.
#' @param offset_column Name of the offset column in `fit$data`.
#' @param n_grid Number of grid points per curve.
#' @param x_transform Optional function applied to `x` for display only, e.g. to
#'   put a centred and scaled covariate back into its original units.
#' @param feature Optional gene id used as the plot subtitle.
#'
#' @return A `ggplot` object.
#'
#' @seealso [estimate_gene()], [adjust_gene()], [plot_boxplot()]
#'
#' @examples
#' print("cmdstanr is needed to run this example.")
#'
#' \donttest{
#' if (instantiate::stan_cmdstan_exists()) {
#'   set.seed(1)
#'   n <- 120
#'   cd <- data.frame(
#'     age = runif(n, 20, 80),
#'     sex = factor(sample(c("female", "male"), n, TRUE)),
#'     batch = factor(sample(c("a", "b"), n, TRUE)),
#'     offset = log(runif(n, 5e5, 2e6))
#'   )
#'   cd$age_scaled <- as.numeric(scale(cd$age))
#'   counts <- rnbinom(n, mu = exp(-10 + cd$offset + sin(cd$age_scaled)), size = 10)
#'   se <- SummarizedExperiment::SummarizedExperiment(
#'     list(counts = matrix(counts, 1, dimnames = list("G1", paste0("S", seq_len(n))))),
#'     colData = cd
#'   )
#'   fit <- estimate_gene(se, ~ sex + batch + s(age_scaled, k = 5),
#'                        offset_column = "offset")
#'   plot_spline(fit, x = "age_scaled", colour = "sex",
#'               x_transform = function(a) a * sd(cd$age) + mean(cd$age))
#' }
#' }
#'
#' @export
plot_spline <- function(fit,
                        x,
                        colour = NULL,
                        facet = NULL,
                        keep = NULL,
                        remove_unwanted_effects = TRUE,
                        offset_column = "offset",
                        n_grid = 100,
                        x_transform = NULL,
                        feature = NULL) {
  data <- fit$data
  groups <- c(colour, facet)
  for (v in c(x, groups, keep)) {
    if (!v %in% names(data)) {
      stop("'", v, "' is not a column of the model data.", call. = FALSE)
    }
  }
  if (!is.numeric(data[[x]])) {
    stop("`x` must name a numeric covariate; '", x, "' is ", class(data[[x]])[1], ".", call. = FALSE)
  }
  if (is.null(x_transform)) {
    x_transform <- identity
  }

  kept <- c(x, groups, keep)
  removal <- gene_spline_removal(fit, kept, offset_column)
  offset_reference <- stats::median(data[[offset_column]])

  # points: counts at the reference library size, unwanted effects removed
  adjusted <- if (isTRUE(remove_unwanted_effects)) {
    adjust_gene(
      fit,
      nullify = removal$nullify,
      re_formula = ~0,
      remove_smooths = removal$smooths,
      offset_column = offset_column,
      offset_reference = offset_reference
    )
  } else {
    adjust_gene(
      fit,
      re_formula = NULL,
      offset_column = offset_column,
      offset_reference = offset_reference
    )
  }
  points <- tibble::as_tibble(data[, unique(c(x, groups)), drop = FALSE])
  points$.x <- x_transform(data[[x]])
  points$normalised <- adjusted[["adjusted___Estimate"]]
  points$is_zero <- data[[gene_response_name(fit)]] == 0

  # curve: kept effects only, on a grid along x within each group
  grid <- gene_spline_grid(data, x, groups, n_grid)
  newdata <- nullify_newdata(
    grid,
    nullify = removal$nullify,
    offset_column = offset_column,
    offset_value = offset_reference
  )
  draws <- stats::fitted(fit, newdata = newdata, re_formula = NA, summary = FALSE)
  if (length(removal$smooths) > 0L) {
    draws <- draws / exp(gene_smooth_contribution(fit, removal$smooths, newdata, offset_column))
  }
  curve <- tibble::as_tibble(grid[, unique(c(x, groups)), drop = FALSE])
  curve$.x <- x_transform(grid[[x]])
  curve$mean <- colMeans(draws)
  curve$lower <- apply(draws, 2, stats::quantile, 0.025)
  curve$upper <- apply(draws, 2, stats::quantile, 0.975)
  if (!is.null(colour)) {
    curve[[colour]] <- as.character(curve[[colour]])
    points[[colour]] <- as.character(points[[colour]])
  }

  base_aes <- if (is.null(colour)) {
    ggplot2::aes(x = .data$.x)
  } else {
    ggplot2::aes(x = .data$.x, colour = .data[[colour]], fill = .data[[colour]])
  }
  p <- ggplot2::ggplot(curve, base_aes) +
    ggplot2::geom_point(
      ggplot2::aes(y = .data$normalised, shape = .data$is_zero),
      data = points,
      alpha = 0.5,
      size = 1.2
    ) +
    ggplot2::geom_ribbon(
      ggplot2::aes(ymin = .data$lower, ymax = .data$upper),
      alpha = 0.15,
      linewidth = 0,
      colour = NA
    ) +
    ggplot2::geom_line(ggplot2::aes(y = .data$mean), linewidth = 0.7) +
    ggplot2::scale_shape_manual(values = c(`FALSE` = 16, `TRUE` = 21)) +
    ggplot2::scale_y_continuous(transform = S_sqrt_trans(), labels = drop_leading_zero) +
    ggplot2::xlab(x) +
    ggplot2::ylab(if (isTRUE(remove_unwanted_effects)) "Adjusted counts" else "Normalised counts") +
    ggplot2::labs(shape = "Zero count") +
    ggplot2::theme_bw()
  if (!is.null(facet)) {
    p <- p + ggplot2::facet_wrap(ggplot2::vars(.data[[facet]]))
  }
  if (!is.null(feature) && length(feature) == 1L && !is.na(feature) &&
    nzchar(as.character(feature))) {
    p <- p + ggplot2::labs(subtitle = as.character(feature))
  }
  p
}

#' What a spline plot removes
#'
#' The fixed-effect covariates to set to `NA` and the smooth terms to remove,
#' given the variables whose effects stay.
#'
#' @param fit A `brmsfit` from [estimate_gene()].
#' @param kept Character vector of variables whose effects stay.
#' @param offset_column Name of the offset column.
#'
#' @return A list with `nullify` and `smooths`, character vectors.
#'
#' @noRd
gene_spline_removal <- function(fit, kept, offset_column) {
  smooths <- gene_smooth_terms(fit)
  in_smooths <- unique(unlist(smooths$variables))
  fixed <- gene_fixed_effect_variables(fit)
  list(
    # a smooth's variables must stay in the data, so they are never set to NA
    nullify = setdiff(fixed, c(kept, gene_response_name(fit), offset_column, in_smooths)),
    smooths = smooths$label[!vapply(smooths$variables, function(v) all(v %in% kept), logical(1))]
  )
}

#' Grid for a spline curve
#'
#' `n_grid` points along `x`, over its observed range within each combination
#' of `groups`. Every other column comes from the group's first row.
#'
#' @param data The model data.
#' @param x Name of the continuous covariate.
#' @param groups Names of the grouping factors, possibly empty.
#' @param n_grid Number of grid points per group.
#'
#' @return A data frame with the columns of `data`.
#'
#' @noRd
gene_spline_grid <- function(data, x, groups, n_grid) {
  key <- if (length(groups)) interaction(data[groups], drop = TRUE) else factor(rep("all", nrow(data)))
  do.call(rbind, lapply(split(seq_len(nrow(data)), key), function(rows) {
    g <- data[rep(rows[1], n_grid), , drop = FALSE]
    g[[x]] <- seq(min(data[[x]][rows]), max(data[[x]][rows]), length.out = n_grid)
    rownames(g) <- NULL
    g
  }))
}
