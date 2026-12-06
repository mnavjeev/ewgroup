# Simulations for the default choice of gamma

`run.R` compares the final estimates of `ewgroup()` under `gamma = "sure"`
(the default), `"sure_min"` and `"rule"` with the cell-by-cell estimates. It
uses the scalar designs of the paper's simulations (strong groups, weak
groups, smooth and idiosyncratic heterogeneity; `designs.R` copies them from
the paper's simulation code) plus a homogeneous design and a sparse one in
which a tenth of the cells differ. Each cell mean is estimated from `m = 20`
or `80` normal observations, with `J = 12, 20, 40, 80` and `160` cells and 400
replications per setting.

```
Rscript run.R 400
```

`summary.csv` holds the results of the run made for version 0.3.0 (seed
20261206, ewgroup 0.3.0, 6 December 2026). The columns `sure`, `sure_min`
and `rule` are mean squared errors relative to the cell-by-cell estimates
(`sure_se` is the Monte Carlo standard error of `sure`); `reported_sure` and
`reported_rule` are the average risk ratios that `ewgroup()` reported.

What the results show:

* Averaged over all 60 settings, the relative MSE was 0.564 for
  `gamma = "sure"`, 0.583 for the rule of thumb and 0.577 for `"sure_min"`.
  The default beat the rule by more than 0.02 in 9 settings, by up to 0.46,
  and lost to it by more than 0.02 in 12, by at most 0.10.
* With 80 or more cells, `gamma = "sure"` was never worse on average than the
  cell-by-cell estimates. Its relative MSE was never more than 0.03 above
  that of the rule of thumb, and it was much better where the rule did
  poorly (for example, with 160 cells and `m = 20`, 0.46 against 0.92 with
  strong groups and 0.03 against 0.31 in the sparse design).
* With 40 or fewer cells the choice of gamma is noisy. In the designs
  without groups it was up to 5 percent worse than the cell-by-cell
  estimates (the rule was up to about 3 percent worse). With `m = 80` it was
  worse than the rule in every design, by up to 0.1 of the cell-by-cell risk.
  With `m = 20` and well-separated groups it was much better than the rule
  with 40 cells (0.72 against 0.94 with strong groups, 0.11 against 0.27 in
  the sparse design), somewhat better with 20 cells, and mixed with 12 (0.98
  against 1.02 with strong groups, 0.40 against 0.38 in the sparse design).
* `gamma = "sure_min"` was worse than `"sure"` in 41 of the 60 settings,
  which is why the default uses the one-standard-error rule.
* The reported risk ratio was below the realized one in 53 of the 60
  settings, by more with few cells.

## Other rules

`variants.R` uses the same designs and draws (the `sure` column of
`variants.csv` equals that of `summary.csv`). It adds rules that use the
rule-of-thumb value of gamma whenever its SURE is within K = 0.5, 1 or 2
standard errors of the minimum, and otherwise the smallest gamma whose SURE
is within K standard errors of the minimum (for K = 1 this is the default).
None was clearly better:

* Averaged over the 36 settings with 40 or fewer cells, the relative MSE was
  0.616 for the default, 0.613 for the rule of thumb and 0.611 for the
  one-standard-error version, which was slightly better on average but up
  to 7 percent worse than the
  cell-by-cell estimates (the default up to 5 percent).
* The two-standard-error version, which falls back to a smaller gamma than
  the default, lost about a third of the default's gain over the rule of
  thumb with 80 cells, strong groups and `m = 20` (0.69 against 0.55; the
  rule of thumb gave 0.93).
* With 40 or fewer cells the rule of thumb beat the default in 30 of 36
  settings, but by more than 0.02 in only 11, by at most 0.10. The default
  beat it by up to 0.22 (strong groups, 40 cells, `m = 20`).

So with few cells neither the default nor the rule of thumb is clearly
better, and the default was kept.
