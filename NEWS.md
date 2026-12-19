# brmDE NEWS

## brmDE (development version)

* New `plot_spline()`: one gene along a continuous covariate, as the spline
  plots of sccomp. The posterior mean of the expected count with its 95%
  interval, per `colour` level and `facet` panel, over the counts adjusted to
  keep only the plotted effects (`x`, `colour`, `facet`, `keep`). Other fixed
  effects are set to `NA`, group-level effects dropped, and smooths that use
  any other variable removed.
* New `remove_smooths` argument on `adjust_gene()` (and so `adjust()`). brms
  keeps every smooth term in its predictions, and a smooth's variables can't
  be `NA`, so neither `nullify` nor `re_formula` could take one out of the
  adjusted counts. `remove_smooths` names smooth terms as in the formula
  (spaces ignored) and divides the fitted values by `exp()` of their posterior
  contribution, which is exact for the log-link count families brmDE fits.
* Fix: `plot_boxplot(remove_unwanted_effects = TRUE)` left every covariate
  other than `factor` in the counts and the posterior predictive. The
  fixed-effect variables were read from `brmsterms()$dpars$mu$fe$formula`,
  which current brms no longer returns (`$fe` is the formula itself), so the
  list of covariates to drop was always empty.

## brmDE 0.1.4

* New `handle_NA = c("drop", "zero")` argument on `estimate_gene()`,
  `estimate()`, and the HPC pipeline. It says what to do with missing counts
  in the abundance column. Each gene is fitted on its own, so the choice
  applies to that gene only. `"drop"` (default) removes the samples whose
  count is `NA` from that gene's fit. `"zero"` replaces those counts with 0.
  A gene whose counts are all `NA` still errors under `"drop"`. Missing
  covariate values are not touched, so a fit that brms would silently shorten
  is still rejected.
* Behaviour change: `NA` counts used to be an error. With the default
  `handle_NA = "drop"` they are now dropped for that gene, with a message
  reporting how many samples were removed. To keep the old stop-on-NA
  behaviour, check for missing counts before fitting.

## brmDE 0.1.3

* The offset to pass to `offset_column` is now TMM's
  `log(effective_library_size)` from `tidybulk::scale_abundance()` (>= 2.3.4),
  which 2.3.4 adds to `colData` alongside `TMM` and `multiplier`. That is
  `log(lib.size * norm.factors)`, the vector `edgeR::getOffset()` returns, so
  the offset matches edgeR's. Previously documented as `log(1 / multiplier)`,
  which is the same vector shifted by the reference sample's log effective
  library size. Only the intercept absorbs that shift, and the intercept prior
  and inits are derived from the offset, so they follow it.
* Breaking: `adjust_gene(offset_value = )` is now `offset_reference`, and
  defaults to `median(offset)`, so adjusted counts are reported at the median
  effective library size rather than at a zeroed offset. Under the library-size
  offset above, zeroing gave a rate near `1e-5` instead of a count.
  `plot_boxplot()` puts its posterior predictive draws on the same reference.
  Pass `offset_reference = 0` for the old scale.
* Fixed: the old `adjust_gene(offset_value = )` was ignored. It was written into
  `newdata`, but `brms::fitted(offset = 0)` reads `offset` as a logical and so
  dropped the offset term altogether.

## brmDE 0.1.2

* Intercept prior is now `log(mean(counts / exp(offset)))`. All-zero genes error.
* `estimate_dispersion_prior()` uses `edgeR::scaleOffset()`.
* Breaking: `offset` is now `offset_column`, and is required. Pass the TMM
  column (`log(1 / multiplier)`) to both `estimate_dispersion_prior()` and
  `estimate()`.
* `estimate_dispersion_prior()` wants a fixed-effect formula (`~ dex + cell`,
  not `~ dex + (1 | cell)`).
* HPC pipeline needs `tidytargets (>= 0.0.13)`, which keeps the graph in
  `$targets` and generates `{store}.R` when the pipeline runs rather than as
  each step is added. `hypothesis()`, `adjust()`, and `plot_volcano()` look
  for their upstream target there, so they no longer report a missing
  `brms_fit` on a pipeline that has one.
* `estimate(bundle = 1)` is one gene per branch.
