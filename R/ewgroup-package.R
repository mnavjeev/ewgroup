#' ewgroup: Pooling Noisy Cell-Level Estimates by Similarity
#'
#' Many applied problems produce one noisy estimate for each of many cells:
#' teachers, schools, regions, firms, or values of a discrete covariate. When
#' some cells share the same underlying value but you do not know which, the
#' estimator in this package pools each cell with the cells whose estimates
#' look similar, and uses Stein's unbiased risk estimate to decide how far to
#' move away from the cell-by-cell estimates.
#'
#' The main functions are
#' * [ewgroup()] for cell-level estimates with standard errors or covariance
#'   matrices;
#' * [ewgroup_lm()] for raw data, fitting a regression in each cell first;
#' * [coef()][coef.ewgroup_fit()], [summary()][summary.ewgroup_fit()] and
#'   [as.data.frame()][as.data.frame.ewgroup_fit()] for results.
#'
#' See `vignette("ewgroup")` for a worked introduction.
#'
#' @references Chetverikov, D., Navjeevan, M. and Voronin, A. (2026). An
#'   Adaptive Grouped-Heterogeneity Estimator for Cross-Sectional Data.
#'   Working paper.
#'
#' @keywords internal
#' @docType package
#' @name ewgroup-package
#' @aliases ewgroup-package
#' @useDynLib ewgroup, .registration = TRUE
#' @importFrom Rcpp evalCpp
#' @importFrom stats coef fitted
NULL
