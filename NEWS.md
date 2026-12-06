# ewgroup 0.3.0

## Breaking changes

* The default `gamma` is now `"sure"`, so results differ from 0.2.0. Use
  `gamma = "rule"` to reproduce them.
* `fit$diagnostics` no longer contains `sure_A` and `sure_D`; use
  `fit$sure_A` and `fit$sure_D`.

## New features

* `gamma = "sure"`, the new default, chooses `gamma` from a grid
  (`gamma_grid`) using Stein's unbiased risk estimate and a
  one-standard-error rule, with `alpha` re-chosen at each value.
  `gamma = "sure_min"` uses the minimizer instead. `gamma_grid` may be
  combined only with `gamma = "sure"` or `"sure_min"`. The previous default is
  available as `gamma = "rule"`; `gamma = NULL` still means the rule. The
  paper's theory covers a fixed `gamma` only. The simulations behind this
  choice are in `simulations/sure_gamma` in the source repository. With
  40 or fewer cells the choice is noisy, and the printed results suggest
  comparing with `gamma = "rule"`.
* New `ewgroup_lm()` fits least squares with HC0 covariances in each cell and
  pools the coefficients, as in the paper's procedure for raw data.
* `ewgroup()` accepts standard errors through `se =`, and `sigma2` now
  defaults to 1.
* New `summary()` and `as.data.frame()` methods.
* Results include `risk_ratio`, the estimated risk relative to the
  cell-by-cell estimates.

## Speed

* `ewgroup()` is faster, especially when the covariance matrices are diagonal
  (as with one coefficient per cell), and can use several threads
  (`threads =`). Results are identical for any number of threads.

## Other changes

* Cells that are extremely far apart no longer cause an error; they are
  simply not pooled with each other.
* `ewgroup()` warns when there is only one cell, since there is nothing to
  pool.
* `ewgroup_gamma()` gives an error when `factor` is not less than `d`.
* `gamma` is matched without regard to case, so `gamma = "SURE"` works.
* Error messages about missing or infinite values say which cells hold them.
* The pure-R fallback was removed; the package always uses the compiled code.

# ewgroup 0.2.0

* The choice of `alpha` no longer depends on the units of the estimates, and
  the pooled estimates are computed more accurately.
* Memory use grows with the square of the number of cells only when the
  weight matrix is requested.
* Covariance inputs are checked more carefully, with tolerances that do not
  depend on their units. Calculations that overflow stop with an error, as do
  requests for more memory than can be allocated.
* Long calculations can be interrupted, and the package has more tests.
