# A stand-in for a fit, with only what the smooth helpers read: the formula
# brms built and the family.
fake_fit <- function(formula, family = brms::zero_inflated_negbinomial()) {
  list(formula = brms::bf(formula), family = family)
}

spline_formula <- counts ~ sex + batch + s(age, k = 5) + s(age, by = sex_o, k = 5) +
  s(age, tissue, bs = "fs", k = 5) + (1 | dataset) + offset(offset)

test_that("smooth terms come with brms labels and their variables", {
  sm <- brmDE:::gene_smooth_terms(fake_fit(spline_formula))
  expect_equal(
    sm$label,
    c("s(age,k=5)", "s(age,by=sex_o,k=5)", "s(age,tissue,bs=\"fs\",k=5)")
  )
  expect_equal(sm$variables, list("age", c("age", "sex_o"), c("age", "tissue")))
  expect_equal(nrow(brmDE:::gene_smooth_terms(fake_fit(counts ~ sex + offset(offset)))), 0L)
})

test_that("smooth terms are matched ignoring spaces, and unknown ones are refused", {
  fit <- fake_fit(spline_formula)
  expect_equal(
    brmDE:::resolve_smooth_labels(fit, "s(age, tissue, bs = \"fs\", k = 5)"),
    "s(age,tissue,bs=\"fs\",k=5)"
  )
  expect_error(brmDE:::resolve_smooth_labels(fit, "s(age, k = 8)"), "not in the abundance model")
})

test_that("removing smooths is refused for families whose mean is not proportional to exp(eta)", {
  fit <- fake_fit(spline_formula, family = brms::brmsfamily("gaussian"))
  expect_error(
    brmDE:::gene_smooth_contribution(fit, "s(age, k = 5)", data.frame(age = 1)),
    "proportional to exp"
  )
})

test_that("a spline plot keeps the effects of its variables and removes the rest", {
  fit <- fake_fit(spline_formula)
  r <- brmDE:::gene_spline_removal(fit, kept = c("age", "sex", "sex_o"), offset_column = "offset")
  expect_equal(r$nullify, "batch")
  expect_equal(r$smooths, "s(age,tissue,bs=\"fs\",k=5)")

  r <- brmDE:::gene_spline_removal(fit, kept = c("age", "sex", "sex_o", "tissue"), offset_column = "offset")
  expect_length(r$smooths, 0L)

  r <- brmDE:::gene_spline_removal(fit, kept = "age", offset_column = "offset")
  expect_setequal(r$nullify, c("sex", "batch"))
  expect_setequal(r$smooths, c("s(age,by=sex_o,k=5)", "s(age,tissue,bs=\"fs\",k=5)"))
})

test_that("the curve grid spans the observed range of x within each group", {
  data <- data.frame(
    age = c(1, 5, 2, 9, 3),
    sex = c("f", "f", "m", "m", "m"),
    batch = c("a", "b", "c", "d", "e")
  )
  grid <- brmDE:::gene_spline_grid(data, "age", "sex", n_grid = 4)
  expect_equal(nrow(grid), 8L)
  expect_equal(range(grid$age[grid$sex == "f"]), c(1, 5))
  expect_equal(range(grid$age[grid$sex == "m"]), c(2, 9))
  expect_equal(unique(grid$batch[grid$sex == "m"]), "c")   # the group's first row

  grid <- brmDE:::gene_spline_grid(data, "age", character(), n_grid = 3)
  expect_equal(grid$age, c(1, 5, 9))
})

test_that("adjust_gene removes a smooth, and plot_spline draws a fit with smooths", {
  skip_on_cran()
  skip_if_no_cmdstan()

  n <- 120
  cd <- withr::with_seed(1, data.frame(
    age = stats::runif(n, -2, 2),
    sex = factor(sample(c("female", "male"), n, TRUE)),
    batch = factor(sample(c("a", "b"), n, TRUE)),
    tissue = factor(sample(c("t1", "t2", "t3"), n, TRUE)),
    offset = log(stats::runif(n, 5e5, 2e6))
  ))
  cd$sex_o <- factor(cd$sex, levels(cd$sex), ordered = TRUE)
  counts <- withr::with_seed(2, stats::rnbinom(
    n,
    mu = exp(-10 + cd$offset + sin(cd$age) + 0.5 * (cd$batch == "b")),
    size = 10
  ))
  se <- SummarizedExperiment::SummarizedExperiment(
    list(counts = matrix(counts, 1, dimnames = list("G1", paste0("S", seq_len(n))))),
    colData = cd
  )
  fit <- estimate_gene(
    se,
    formula_abundance = ~ sex + batch + s(age, k = 5) + s(age, by = sex_o, k = 5) +
      s(age, tissue, bs = "fs", k = 4),
    family = brms::negbinomial(),
    offset_column = "offset",
    chains = 1,
    draws_warmup = 200,
    draws_sampling = 200,
    cores = 1,
    backend = "cmdstanr",
    refresh = 0,
    silent = 2
  )

  # every smooth and every covariate removed: one fitted value for every sample
  flat <- adjust_gene(
    fit,
    nullify = c("sex", "batch"),
    remove_smooths = c("s(age, k = 5)", "s(age, by = sex_o, k = 5)", "s(age, tissue, bs = \"fs\", k = 4)")
  )
  expect_equal(nrow(flat), n)
  expect_lt(diff(range(flat$fitted___Estimate)) / mean(flat$fitted___Estimate), 1e-8)

  # removing a smooth changes the fitted values but not the residuals (which
  # come from posterior predictive draws, hence the seed)
  full <- withr::with_seed(3, adjust_gene(fit))
  no_tissue <- withr::with_seed(3, adjust_gene(fit, remove_smooths = "s(age, tissue, bs = \"fs\", k = 4)"))
  expect_equal(no_tissue$residuals___Estimate, full$residuals___Estimate)
  expect_false(isTRUE(all.equal(no_tissue$fitted___Estimate, full$fitted___Estimate)))

  p <- plot_spline(fit, x = "age", colour = "sex", keep = "sex_o")
  expect_s3_class(p, "ggplot")
  built <- ggplot2::ggplot_build(p)
  expect_length(built$data, 3L)                     # points, ribbon, line
  expect_equal(nrow(built$data[[1]]), n)

  p <- plot_spline(fit, x = "age", colour = "sex", facet = "tissue", keep = "sex_o",
                   x_transform = function(a) a * 10 + 50, n_grid = 20)
  built <- ggplot2::ggplot_build(p)
  expect_equal(nrow(built$data[[3]]), 20L * nlevels(interaction(cd$sex, cd$tissue, drop = TRUE)))
  expect_gte(min(built$data[[3]]$x), 30)
})

test_that("the fixed-effect variables are read from brmsterms", {
  fit <- fake_fit(counts ~ sex + batch + s(age, k = 5) + (1 | dataset) + offset(offset))
  expect_setequal(brmDE:::gene_fixed_effect_variables(fit), c("sex", "batch"))
  expect_equal(brmDE:::gene_nuisance_fixed_effects(fit, "sex", "counts", "offset"), "batch")
})
