# ewgroup

`ewgroup` improves noisy estimates computed separately for many cells (teachers,
schools, regions, values of a discrete covariate) by pooling each cell with the
cells whose estimates look similar. It implements the estimator in
Chetverikov, Navjeevan and Voronin (2026), "An Adaptive Grouped-Heterogeneity
Estimator for Cross-Sectional Data."

Stein's unbiased risk estimate decides how far to move toward the pooled
values, so the estimates move only as far as that is expected to lower the
mean squared error. When pooling is not expected to help, the estimates are
left nearly unchanged.

## Installation

```r
# install.packages("remotes")
remotes::install_github("mnavjeev/ewgroup", build_vignettes = TRUE)
```

`build_vignettes = TRUE` also installs the introduction that
`vignette("ewgroup")` opens. Building it needs the knitr and rmarkdown
packages.

## Usage

If you have one estimate and one standard error per cell:

```r
library(ewgroup)

fit <- ewgroup(estimate, se = se)
fit            # tuning choices and estimated gain
coef(fit)      # final estimates
```

The method treats the cell estimates as independent across cells; it does
not account for correlation between estimates that share data, such as fixed
effects from one regression.

If you have the underlying data, `ewgroup_lm()` fits a regression in each cell
and pools the coefficients:

```r
fit <- ewgroup_lm(score ~ treated, data = students, group = school)
summary(fit)
coef(fit)      # one row per school
```

For several coefficients per cell, pass a matrix of estimates (one row per cell)
and a list of covariance matrices:

```r
fit <- ewgroup(B, V)
```

## Choosing the tuning parameter

`gamma` controls how local the pooling is. By default it is chosen from a
grid using Stein's unbiased risk estimate, with a one-standard-error rule that
favors wider pooling. `gamma = "rule"` uses the fixed rule of thumb from the
paper instead.

The paper's theory treats `gamma` as fixed and does not yet cover choosing it
from the data. Use `gamma = "rule"` if you need the setting the theory covers.
In the authors' simulations based on the paper's designs (not reported in the
paper), with 80 or more cells the data-driven choice was never worse on
average than the cell-by-cell estimates, close to the rule of thumb where that
rule works well, and much better where it does not. With 40 or fewer cells it is noisy, and `gamma = "rule"` was often
better.

## Learn more

`vignette("ewgroup")` walks through a complete example. `?ewgroup` gives the
formulas and all options; `?ewgroup_lm` covers raw data.

A Stata version is available at <https://github.com/mnavjeev/ewgroup_stata>.

## Citation

```
Chetverikov, D., Navjeevan, M. and Voronin, A. (2026). An Adaptive
Grouped-Heterogeneity Estimator for Cross-Sectional Data. Working paper.
```
