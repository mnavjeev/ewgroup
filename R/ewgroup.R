#' Adaptive grouped-heterogeneity estimator
#'
#' Pools noisy cell-level estimates toward the estimates of similar cells, and
#' lets the data decide how much pooling to do. Use `ewgroup()` when you
#' already have one estimate per cell together with its standard error or
#' covariance matrix. If you have the underlying observations instead, use
#' [ewgroup_lm()], which runs the cell-by-cell regressions for you.
#'
#' @param beta_hat Cell-level estimates: a numeric vector with one entry per
#'   cell, or a matrix with one row per cell and one column per coefficient.
#' @param Sigma_hat Covariance of the estimates, up to the scale `sigma2` (see
#'   Details). For a vector `beta_hat`, a numeric vector of variances divided
#'   by `sigma2` (with the default `sigma2 = 1`, simply the squared standard
#'   errors; to pass standard errors, use `se =`). For a
#'   matrix `beta_hat` with `d` columns, a list of `d x d` matrices or a
#'   `d x d x J` array, one matrix per cell. Leave it out if you supply `se`.
#' @param sigma2 Scale of the covariance: the covariance of cell `j`'s estimate
#'   is `sigma2 * Sigma_hat[[j]]`. Keep the default of 1 when `Sigma_hat`
#'   holds ordinary variances or covariance matrices. Changing `sigma2` while
#'   keeping `Sigma_hat` changes the covariance and so the results; how a
#'   given covariance is split between the two matters only if `gamma` is a
#'   number or `gamma_grid` is supplied.
#' @param gamma Tuning parameter controlling how local the pooling is. One of
#'   * `"sure"` (the default): choose it from `gamma_grid` using Stein's
#'     unbiased risk estimate (SURE) and the one-standard-error rule (see
#'     Details);
#'   * `"sure_min"`: the value in `gamma_grid` with the smallest SURE;
#'   * `"rule"`: the rule of thumb `0.2 / (d * max_j lambda_max(Sigma_hat[[j]]))`
#'     from the paper;
#'   * a positive number, used as is. It must satisfy
#'     `gamma * max_j lambda_max(Sigma_hat[[j]]) < 1`.
#' @param return_weights If `TRUE`, return the `J x J` matrix of pooling
#'   weights. It needs about `8 * J^2` bytes.
#' @param return_derivative If `TRUE`, return the derivative of each cell's
#'   pooled estimate with respect to its own original estimate.
#' @param se Standard errors of a vector `beta_hat`, as an alternative to
#'   `Sigma_hat`. They are the full standard errors whatever `sigma2` is
#'   (`Sigma_hat = se^2 / sigma2`), as with the `se()` and `variance()`
#'   options of the Stata version.
#' @param gamma_grid Candidate values of `gamma` for `"sure"` and
#'   `"sure_min"`. Each must be below `1 / L`, where
#'   `L = max_j lambda_max(Sigma_hat[[j]])`; the values are sorted and
#'   duplicates dropped. The default is 20 values, evenly spaced on the log
#'   scale, from `0.005 / L` to `0.9 / L`. It cannot be combined with
#'   `gamma = "rule"` or a number.
#' @param threads Number of threads. The default uses
#'   `getOption("ewgroup.threads")` if set, otherwise half the available cores
#'   for problems with at least 1000 cells and one thread for smaller ones.
#'   Results do not depend on the number of threads.
#'
#' @details
#' Write \eqn{\hat\beta_j}{b_j} for the estimate of cell \eqn{j}, with
#' covariance \eqn{\sigma^2\hat\Sigma_j}{sigma2 * Sigma_j}. The pooled
#' estimate for cell \eqn{j} is a weighted average of all cells,
#' \deqn{\tilde\beta_j = (I - \Gamma_j)^{-1}\Big(\sum_k \omega_{jk}\hat\beta_k
#'   - \Gamma_j\hat\beta_j\Big),}{tilde_j = (I - Gamma_j)^(-1) (sum_k w_jk b_k - Gamma_j b_j),}
#' with weights
#' \deqn{\omega_{jk} \propto \exp\big(-(\hat\beta_j - \hat\beta_k)'\Omega_k
#'   (\hat\beta_j - \hat\beta_k) / (2\sigma^2)\big),}{w_jk proportional to exp(-(b_j - b_k)' Omega_k (b_j - b_k) / (2 sigma2)),}
#' scaled to sum to one over \eqn{k}, where \eqn{\Omega_k = \gamma(I -
#' \gamma\hat\Sigma_k)^{-1}}{Omega_k = gamma (I - gamma Sigma_k)^(-1)} and
#' \eqn{\Gamma_j = \gamma\sum_k \omega_{jk}\hat\Sigma_k}{Gamma_j = gamma
#' sum_k w_jk Sigma_k}. Cells whose estimates are close get large weights.
#' Because the weight on cell \eqn{k} depends on its own noise, a cell whose
#' noise happens to bring its estimate close to \eqn{\hat\beta_j}{b_j} gets
#' extra weight, so the weighted average is biased toward
#' \eqn{\hat\beta_j}{b_j}. The \eqn{\Gamma_j}{Gamma_j} terms remove this
#' bias. The final estimate is
#' \deqn{\hat\theta_j = \alpha\tilde\beta_j + (1 - \alpha)\hat\beta_j,}{theta_j = alpha tilde_j + (1 - alpha) b_j,}
#' where \eqn{\alpha \in [0, 1]}{0 <= alpha <= 1} minimizes Stein's unbiased
#' risk estimate (SURE). If pooling is not expected to help,
#' \eqn{\alpha}{alpha} is small and the estimates stay close to the originals.
#' A large \eqn{\alpha}{alpha} is not by itself evidence of groups: when the
#' true values are close together relative to the noise, pooling toward the
#' overall mean helps even without groups, and \eqn{\alpha}{alpha} can be
#' near 1.
#'
#' The method treats the cell estimates as independent across cells and
#' approximately normal, with the covariance you supply. Estimates that share
#' data are correlated across cells; examples are fixed effects from one
#' regression (measured against a common base category or with common
#' controls) and estimates whose clustered standard errors span cells.
#' Neither the pooling nor SURE accounts for such correlation.
#'
#' Smaller values of `gamma` pool more widely; as `gamma` goes to zero every
#' cell is pulled toward the overall mean. With `gamma = "sure"`, SURE is
#' computed at each value in `gamma_grid`, each time with its own best
#' `alpha`. Among the values whose estimated risk is within one standard
#' error of the minimum, the smallest (the widest pooling) is used. The
#' standard error treats the cells' contributions to SURE as independent. Use
#' `gamma = "sure_min"` for the minimizer itself.
#'
#' In simulations based on the paper's designs (run by the authors and not
#' reported in the paper; the code is in the `simulations/sure_gamma` folder
#' of the source repository), with 80 or more cells this choice was never
#' worse on average than the cell-by-cell estimates, close to the rule of
#' thumb where that rule works well, and much better where it does not, for
#' example with well-separated groups and few observations per cell. With 40
#' or fewer cells the choice is noisy: in designs without groups the final
#' estimates were up to 5 percent worse than the cell-by-cell estimates, and
#' `gamma = "rule"` was often better. The printed results add a note when
#' there are 40 or fewer cells.
#'
#' The paper's theory covers a `gamma` fixed in advance; it does not yet
#' cover a `gamma` chosen from the data. Use `gamma = "rule"` or a fixed
#' number for the setting the theory covers.
#'
#' The reported risk ratio is itself an estimate. It is evaluated at the
#' `alpha` that minimizes it and, when `gamma` is chosen by SURE, at a `gamma`
#' chosen from the same estimates, so it tends to be optimistic. The gap is small with `gamma = "rule"` or a fixed number unless
#' there are few cells. It is larger when `gamma` is chosen by SURE, often by
#' a lot when there are few cells. Because SURE is noisy, the ratio can even be
#' negative.
#'
#' The package does not compute standard errors for the final estimates.
#' The standard errors of the original estimates do not apply to them.
#'
#' Only the product `sigma2 * Sigma_hat` matters unless `gamma` is a number
#' or `gamma_grid` is supplied, so for estimates with standard errors
#' `ewgroup(beta_hat, se = se)` is all you need.
#'
#' With several coefficients per cell, the distance between two cells adds up
#' the differences in all coefficients, so the results depend on the units of
#' the coefficients: rescaling one of them (for example, by measuring a
#' regressor in different units) changes every final estimate, `alpha` and
#' the risk ratio. Put the coefficients on comparable scales, for example
#' by dividing each regressor by its standard deviation, before pooling.
#'
#' The calculation compares every pair of cells, so time grows with `J^2`
#' (and with the number of grid points when `gamma = "sure"`). Memory grows
#' only linearly in `J` unless `return_weights = TRUE`.
#'
#' @return An object of class `"ewgroup_fit"`, a list with components
#' \describe{
#'   \item{theta}{Final estimates, shaped like `beta_hat`.}
#'   \item{tilde}{Pooled estimates \eqn{\tilde\beta_j}{tilde_j} before blending.}
#'   \item{beta_hat}{The input estimates.}
#'   \item{alpha}{Weight on the pooled estimates. It is 0 when the pooled
#'     estimates equal the originals.}
#'   \item{alpha_unconstrained}{The SURE minimizer before restricting it to
#'     \eqn{[0, 1]}.}
#'   \item{gamma, gamma_method}{The tuning parameter used and how it was set
#'     (`"sure"`, `"sure_min"`, `"rule"` or `"fixed"`).}
#'   \item{sigma2}{The scale parameter.}
#'   \item{risk_ratio}{SURE estimate of the risk of `theta` divided by the risk
#'     of `beta_hat`. Values below 1 mean the pooling is expected to help.}
#'   \item{sure_A, sure_D}{Coefficients of the SURE criterion
#'     \eqn{\alpha^2 A + 2\alpha D}{alpha^2 A + 2 alpha D}, up to a constant.}
#'   \item{sure_path}{When `gamma` is chosen by SURE, a data frame with one
#'     row per grid value: `gamma`, `alpha`, `risk_ratio`, and `se_diff`, the
#'     standard error of the difference between that risk ratio and the
#'     smallest one (used by the one-standard-error rule; `NA` when
#'     `gamma = "sure_min"`). Otherwise `NULL`.}
#'   \item{weights}{The `J x J` weight matrix (row `j` holds the weights used
#'     for cell `j`), if requested.}
#'   \item{derivative}{If requested, the derivatives
#'     \eqn{\partial\tilde\beta_j/\partial\hat\beta_j}{d tilde_j / d b_j}: a vector for scalar
#'     estimates, otherwise a list of `d x d` matrices. Either is named by
#'     cell if `beta_hat` has cell names.}
#'   \item{diagnostics}{A list with `max_lambda`, the largest eigenvalue of
#'     the `Sigma_hat` matrices (`gamma` must be below `1 / max_lambda`);
#'     `lambda_max`, the largest eigenvalue for each cell; `naive_risk`, the
#'     estimated risk of `beta_hat`, `sigma2 * sum_j tr(Sigma_hat[[j]])`;
#'     `derivative_trace`, the trace of `Sigma_hat[[j]] %*% derivative[[j]]`
#'     for each cell, which SURE uses; and `jacobian`, the derivative
#'     matrices, if `return_derivative = TRUE`.}
#'   \item{call}{The matched call.}
#' }
#'
#' @references Chetverikov, D., Navjeevan, M. and Voronin, A. (2026). An
#'   Adaptive Grouped-Heterogeneity Estimator for Cross-Sectional Data.
#'   Working paper.
#'
#' @seealso [ewgroup_lm()] for raw data; [coef.ewgroup_fit()] and
#'   [summary.ewgroup_fit()] for results.
#'
#' @examples
#' # Sixty noisy estimates that fall into three groups
#' set.seed(3)
#' truth <- rep(c(-1, 0, 1), each = 20)
#' se <- runif(60, 0.2, 0.4)
#' estimate <- truth + rnorm(60, sd = se)
#'
#' fit <- ewgroup(estimate, se = se)
#' fit
#' head(cbind(estimate, final = coef(fit), truth))
#'
#' # Mean squared error of the original and final estimates
#' c(original = mean((estimate - truth)^2),
#'   final = mean((coef(fit) - truth)^2))
#'
#' # The same with a fixed tuning parameter
#' ewgroup(estimate, se = se, gamma = "rule")
#'
#' # Two coefficients per cell, each with a 2 x 2 covariance matrix
#' B <- cbind(b1 = truth, b2 = -truth) + matrix(rnorm(120, sd = 0.3), 60)
#' V <- replicate(60, diag(0.09, 2), simplify = FALSE)
#' head(coef(ewgroup(B, V)))
#' @export
ewgroup <- function(beta_hat, Sigma_hat, sigma2 = 1, gamma = "sure",
                    return_weights = FALSE, return_derivative = FALSE,
                    se = NULL, gamma_grid = NULL, threads = NULL) {
  call <- match.call()
  beta <- as_beta_matrix(beta_hat)
  B <- beta$matrix
  J <- nrow(B)
  d <- ncol(B)

  check_flag(return_weights, "return_weights")
  check_flag(return_derivative, "return_derivative")
  check_positive_scalar(sigma2, "sigma2")
  threads <- resolve_threads(threads, J)

  if (!is.null(se)) {
    if (!missing(Sigma_hat)) {
      stop("Supply either Sigma_hat or se, not both.", call. = FALSE)
    }
    if (d != 1L) {
      stop("se is for a vector beta_hat; use Sigma_hat for several coefficients.",
           call. = FALSE)
    }
    se <- drop_1d_array(se)
    if (!is.numeric(se) || (!is.null(dim(se)) && NCOL(se) != 1L)) {
      stop("se must be a numeric vector.", call. = FALSE)
    }
    if (length(se) != J) {
      stop("se must have one entry per estimate (", J, "), not ", length(se), ".",
           call. = FALSE)
    }
    check_names_match(rownames(B), names(se), "se")
    labels <- rownames(B) %||% names(se)
    se <- as.numeric(se)
    bad <- !is.finite(se) | se < 0
    if (any(bad)) {
      stop("se must contain finite, nonnegative values; see ",
           which_cells(bad, labels), ".", call. = FALSE)
    }
    Sigma_hat <- se^2 / sigma2
    if (any(!is.finite(Sigma_hat)) || any(Sigma_hat == 0 & se > 0)) {
      stop("se^2 / sigma2 is not representable; rescale beta_hat and se.",
           call. = FALSE)
    }
  } else if (missing(Sigma_hat)) {
    stop("Supply the covariance of beta_hat through Sigma_hat or se.", call. = FALSE)
  }

  covariances <- normalize_covariances(Sigma_hat, J = J, d = d, labels = rownames(B))
  if (is.null(se)) check_names_match(rownames(B), covariance_names(Sigma_hat), "Sigma_hat")
  max_lambda <- max(covariances$lambda_max)
  tuning <- resolve_gamma(gamma, gamma_grid, d, max_lambda)
  if (J == 1L) {
    warning("Only one cell, so there is nothing to pool; the estimate is ",
            "returned unchanged.", call. = FALSE)
  }
  Sigma <- covariance_list_to_array(covariances$matrices)

  path <- NULL
  if (tuning$method %in% c("sure", "sure_min")) {
    path <- ewgroup_path_cpp(B, Sigma, sigma2, tuning$grid, threads,
                             one_se = tuning$method == "sure")
    gamma <- tuning$grid[path$best]
    core <- if (return_weights || return_derivative) {
      ewgroup_core_cpp(B, Sigma, sigma2, gamma, return_derivative,
                       return_weights, threads)
    } else {
      path$fit
    }
  } else {
    gamma <- tuning$gamma
    core <- ewgroup_core_cpp(B, Sigma, sigma2, gamma, return_derivative,
                             return_weights, threads)
  }

  theta <- B + core$alpha * core$adjustment
  if (any(!is.finite(theta))) {
    stop("Nonfinite numerical result; rescale beta_hat and its covariance.",
         call. = FALSE)
  }

  derivative <- NULL
  if (return_derivative) {
    derivative <- if (d == 1L) {
      vapply(core$jacobian, function(x) x[1L, 1L], numeric(1L))
    } else {
      core$jacobian
    }
    names(derivative) <- rownames(B)
  }

  sure_path <- NULL
  if (!is.null(path)) {
    sure_path <- data.frame(
      gamma = path$gamma,
      alpha = path$alpha,
      risk_ratio = path$risk_ratio,
      se_diff = path$se
    )
  }

  out <- list(
    theta = restore_beta_shape(theta, beta),
    tilde = restore_beta_shape(core$tilde, beta),
    beta_hat = restore_beta_shape(B, beta),
    alpha = core$alpha,
    alpha_unconstrained = core$alpha_unconstrained,
    gamma = gamma,
    gamma_method = tuning$method,
    sigma2 = sigma2,
    risk_ratio = core$risk_ratio,
    sure_A = core$sure_A,
    sure_D = core$sure_D,
    sure_path = sure_path,
    derivative = derivative,
    diagnostics = list(
      max_lambda = max_lambda,
      lambda_max = covariances$lambda_max,
      naive_risk = core$naive_risk,
      derivative_trace = core$derivative_trace,
      jacobian = if (return_derivative) core$jacobian else NULL
    ),
    call = call
  )
  if (return_weights) {
    out$weights <- core$weights
    labels <- rownames(B)
    if (!is.null(labels)) dimnames(out$weights) <- list(labels, labels)
  }
  class(out) <- "ewgroup_fit"
  out
}

#' Rule-of-thumb tuning parameter
#'
#' Computes `factor / (d * max_j lambda_max(Sigma_hat[[j]]))`, the value used
#' by `ewgroup(..., gamma = "rule")`. Here `d` is the number of coefficients
#' per cell. Larger values of `factor` make the pooling more local; the result
#' must stay below `1 / max_j lambda_max(Sigma_hat[[j]])`, so `factor` must be
#' less than `d`.
#'
#' @param Sigma_hat Covariances in any form accepted by [ewgroup()].
#' @param factor Positive multiplier, 0.2 by default.
#'
#' @return A positive number.
#' @export
#'
#' @examples
#' ewgroup_gamma(c(0.9, 1.1, 1.0))
#' ewgroup_gamma(list(diag(2), diag(c(1, 3))))
ewgroup_gamma <- function(Sigma_hat, factor = 0.2) {
  check_positive_scalar(factor, "factor")
  covariances <- normalize_covariances(Sigma_hat)
  d <- nrow(covariances$matrices[[1L]])
  if (factor >= d) {
    stop("factor must be less than d, the number of coefficients per cell ",
         "(here ", d, ").", call. = FALSE)
  }
  default_gamma(d, max(covariances$lambda_max), factor)
}

# ---------------------------------------------------------------------------
# Internal helpers

# Default SURE grid, expressed as c = gamma * max_j lambda_max(Sigma_hat_j).
default_c_grid <- function() {
  exp(seq(log(0.005), log(0.9), length.out = 20L))
}

default_gamma <- function(d, max_lambda, factor) {
  if (!is.finite(max_lambda) || max_lambda <= 0) {
    stop("All covariances are zero, so gamma cannot be chosen from them; ",
         "supply a numeric gamma.", call. = FALSE)
  }
  gamma <- (factor / d) / max_lambda
  if (!is.finite(gamma) || gamma <= 0) {
    stop("The default gamma is not representable; rescale Sigma_hat.", call. = FALSE)
  }
  gamma
}

resolve_gamma <- function(gamma, gamma_grid, d, max_lambda) {
  if (is.null(gamma)) gamma <- "rule"  # NULL meant the rule of thumb before 0.3.0
  grid_only_for_sure <- function() {
    if (!is.null(gamma_grid)) {
      stop('gamma_grid may be combined only with gamma = "sure" or "sure_min".',
           call. = FALSE)
    }
  }
  if (is.character(gamma)) {
    bad_gamma <- 'gamma must be "sure", "sure_min", "rule", or a positive number.'
    if (length(gamma) != 1L || is.na(gamma)) stop(bad_gamma, call. = FALSE)
    gamma <- tolower(gamma)
    if (!gamma %in% c("sure", "sure_min", "rule")) stop(bad_gamma, call. = FALSE)
    if (gamma == "rule") {
      grid_only_for_sure()
      return(list(method = "rule", gamma = default_gamma(d, max_lambda, 0.2)))
    }
    if (!is.finite(max_lambda) || max_lambda <= 0) {
      if (is.null(gamma_grid)) {
        stop("All covariances are zero, so gamma cannot be chosen from them; ",
             "supply a numeric gamma or gamma_grid.", call. = FALSE)
      }
    }
    if (is.null(gamma_grid)) {
      grid <- default_c_grid() / max_lambda
      if (any(!is.finite(grid))) {
        stop("The default gamma_grid is not representable; rescale beta_hat ",
             "and its covariance.", call. = FALSE)
      }
    } else {
      grid <- gamma_grid
    }
    if (!is.numeric(grid) || length(grid) < 1L || any(!is.finite(grid)) ||
        any(grid <= 0)) {
      stop("gamma_grid must contain positive, finite numbers.", call. = FALSE)
    }
    grid <- sort(unique(as.numeric(grid)))
    if (any(grid * max_lambda >= 1)) {
      stop("Every value in gamma_grid must satisfy ",
           "gamma * max_j lambda_max(Sigma_hat[[j]]) < 1 ",
           "(here every value must be below ", bound_text(1 / max_lambda), ").",
           call. = FALSE)
    }
    return(list(method = gamma, grid = grid))
  }
  check_positive_scalar(gamma, "gamma")
  grid_only_for_sure()
  if (gamma * max_lambda >= 1) {
    stop("gamma must satisfy gamma * max_j lambda_max(Sigma_hat[[j]]) < 1 ",
         "(here gamma must be below ", bound_text(1 / max_lambda), ").",
         call. = FALSE)
  }
  list(method = "fixed", gamma = as.numeric(gamma))
}

resolve_threads <- function(threads, J) {
  if (is.null(threads)) {
    threads <- getOption("ewgroup.threads")
    if (is.null(threads)) {
      if (J < 1000L) return(1L)
      cores <- parallel::detectCores(logical = TRUE)
      threads <- if (is.na(cores)) 1L else max(1L, cores %/% 2L)
    }
  }
  if (!is.numeric(threads) || length(threads) != 1L || is.na(threads) ||
      threads < 1 || threads != round(threads)) {
    stop("threads must be a positive whole number.", call. = FALSE)
  }
  as.integer(min(threads, 1024L))
}

check_flag <- function(x, name) {
  if (!is.logical(x) || length(x) != 1L || is.na(x)) {
    stop(name, " must be TRUE or FALSE.", call. = FALSE)
  }
}

check_positive_scalar <- function(x, name) {
  if (!is.numeric(x) || length(x) != 1L || !is.finite(x) || x <= 0) {
    stop(name, " must be a positive number.", call. = FALSE)
  }
}

# The bound b = 1 / max_lambda for error messages, rounded down to 4
# significant digits so that every value below the printed number is allowed.
bound_text <- function(b) {
  s <- signif(b, 4)
  if (s > b) s <- signif(s - 10^(floor(log10(b)) - 3), 4)
  format(s, digits = 4)
}

as_beta_matrix <- function(beta_hat) {
  if (is.data.frame(beta_hat)) {
    stop("beta_hat must be a numeric vector or matrix, not a data frame; ",
         "use as.matrix() or pass a column.", call. = FALSE)
  }
  beta_hat <- drop_1d_array(beta_hat)
  if (is.numeric(beta_hat) && is.null(dim(beta_hat))) {
    if (length(beta_hat) < 1L) {
      stop("beta_hat must contain at least one estimate.", call. = FALSE)
    }
    bad <- !is.finite(beta_hat)
    if (any(bad)) {
      stop("beta_hat must contain only finite values (no NA, NaN or Inf); see ",
           which_cells(bad, names(beta_hat)), ".", call. = FALSE)
    }
    B <- matrix(as.numeric(beta_hat), ncol = 1L)
    rownames(B) <- names(beta_hat)
    return(list(matrix = B, vector_input = TRUE, names = names(beta_hat),
                dimnames = NULL))
  }
  if (is.matrix(beta_hat) && is.numeric(beta_hat)) {
    if (nrow(beta_hat) < 1L || ncol(beta_hat) < 1L) {
      stop("beta_hat must have at least one row and one column.", call. = FALSE)
    }
    bad <- rowSums(!is.finite(beta_hat)) > 0
    if (any(bad)) {
      stop("beta_hat must contain only finite values (no NA, NaN or Inf); see ",
           which_cells(bad, rownames(beta_hat)), ".", call. = FALSE)
    }
    storage.mode(beta_hat) <- "double"
    return(list(matrix = beta_hat, vector_input = FALSE, names = NULL,
                dimnames = dimnames(beta_hat)))
  }
  stop("beta_hat must be a numeric vector or numeric matrix.", call. = FALSE)
}

restore_beta_shape <- function(x, beta) {
  if (beta$vector_input) {
    out <- as.numeric(x[, 1L])
    names(out) <- beta$names
    return(out)
  }
  dimnames(x) <- beta$dimnames
  x
}

# Treat a one-dimensional array (for example the result of tapply()) as a
# named vector.
drop_1d_array <- function(x) {
  if (is.numeric(x) && length(dim(x)) == 1L) {
    x <- stats::setNames(as.vector(x), dimnames(x)[[1L]])
  }
  x
}

# Names attached to covariance input, one per cell, or NULL.
covariance_names <- function(Sigma_hat) {
  if (is.data.frame(Sigma_hat)) {
    # Only character row names count as cell names. Integer row names are
    # either automatic or left over from sorting or subsetting the rows.
    rn <- .row_names_info(Sigma_hat, 0L)
    return(if (is.character(rn)) rn else NULL)
  }
  if (is.list(Sigma_hat) || is.null(dim(Sigma_hat))) return(names(Sigma_hat))
  if (length(dim(Sigma_hat)) == 3L) return(dimnames(Sigma_hat)[[3L]])
  if (length(dim(Sigma_hat)) == 1L) return(dimnames(Sigma_hat)[[1L]])
  rownames(Sigma_hat)
}

# Stop if the estimates and their covariances are both named but the names
# differ: the cells are matched by position, so this is almost surely a mistake.
check_names_match <- function(cells, cov_names, what) {
  if (is.null(cells) || is.null(cov_names)) return(invisible())
  if (!identical(as.character(cells), as.character(cov_names))) {
    stop("The names of ", what, " do not match the names of beta_hat. Cells ",
         "are matched by position, so put both in the same order.", call. = FALSE)
  }
  invisible()
}

# "cell b" or "cells b, f, g" for the cells flagged in `bad`, by name if there
# are names and by position otherwise. At most five cells are listed.
which_cells <- function(bad, labels = NULL) {
  index <- which(bad)
  shown <- if (is.null(labels)) index else labels[index]
  text <- paste(shown[seq_len(min(5L, length(shown)))], collapse = ", ")
  if (length(shown) > 5L) text <- paste0(text, ", ...")
  paste(if (length(index) == 1L) "cell" else "cells", text)
}

# Convert covariance input to a list of checked d x d matrices, and record
# each matrix's largest eigenvalue. `labels` names the cells in error
# messages when the covariance input itself has no names.
normalize_covariances <- function(Sigma_hat, J = NULL, d = NULL, labels = NULL,
                                  tol = sqrt(.Machine$double.eps)) {
  labels <- covariance_names(Sigma_hat) %||% labels
  if (is.data.frame(Sigma_hat)) Sigma_hat <- as.matrix(Sigma_hat)
  Sigma_hat <- drop_1d_array(Sigma_hat)
  if (is.matrix(Sigma_hat) && is.numeric(Sigma_hat) && ncol(Sigma_hat) == 1L &&
      (is.null(d) || d == 1L)) {
    Sigma_hat <- as.numeric(Sigma_hat)
  }
  if (is.numeric(Sigma_hat) && is.null(dim(Sigma_hat))) {
    if (length(Sigma_hat) < 1L) {
      stop("Sigma_hat must contain at least one covariance estimate.", call. = FALSE)
    }
    if (!is.null(d) && d != 1L) {
      stop("With several coefficients per cell, Sigma_hat must be a list of ",
           "matrices or a d x d x J array.", call. = FALSE)
    }
    if (!is.null(J) && length(Sigma_hat) != J) {
      stop("Sigma_hat must have one variance per estimate (", J, "), not ",
           length(Sigma_hat), ".", call. = FALSE)
    }
    bad <- !is.finite(Sigma_hat)
    if (any(bad)) {
      stop("Sigma_hat must contain only finite values (no NA, NaN or Inf); see ",
           which_cells(bad, labels), ".", call. = FALSE)
    }
    bad <- Sigma_hat < 0
    if (any(bad)) {
      stop("Variances in Sigma_hat must be nonnegative; see ",
           which_cells(bad, labels), ".", call. = FALSE)
    }
    values <- as.numeric(Sigma_hat)
    return(list(
      matrices = lapply(values, function(x) matrix(x, 1L, 1L)),
      lambda_max = values
    ))
  }

  if (is.list(Sigma_hat)) {
    if (length(Sigma_hat) < 1L) {
      stop("Sigma_hat must contain at least one covariance matrix.", call. = FALSE)
    }
    if (!is.null(J) && length(Sigma_hat) != J) {
      stop("Sigma_hat must have one covariance matrix per row of beta_hat (",
           J, "), not ", length(Sigma_hat), ".", call. = FALSE)
    }
    matrices <- vector("list", length(Sigma_hat))
    lambda_max <- numeric(length(Sigma_hat))
    for (j in seq_along(Sigma_hat)) {
      checked <- check_covariance_matrix(Sigma_hat[[j]], d = d, tol = tol,
                                         cell = if (is.null(labels)) j else labels[j])
      if (is.null(d)) d <- nrow(checked$matrix)
      matrices[[j]] <- checked$matrix
      lambda_max[j] <- checked$lambda_max
    }
    return(list(matrices = matrices, lambda_max = lambda_max))
  }

  dims <- dim(Sigma_hat)
  if (is.numeric(Sigma_hat) && length(dims) == 3L) {
    if (any(dims < 1L)) {
      stop("Sigma_hat arrays must have nonempty covariance dimensions and cells.",
           call. = FALSE)
    }
    if (dims[1L] != dims[2L]) {
      stop("Sigma_hat arrays must have dimensions d x d x J.", call. = FALSE)
    }
    if (!is.null(d) && dims[1L] != d) {
      stop("Sigma_hat matrices are ", dims[1L], " x ", dims[2L],
           " but beta_hat has ", d, " columns.", call. = FALSE)
    }
    if (!is.null(J) && dims[3L] != J) {
      stop("Sigma_hat must have one covariance matrix per row of beta_hat (",
           J, "), not ", dims[3L], ".", call. = FALSE)
    }
    matrices <- vector("list", dims[3L])
    lambda_max <- numeric(dims[3L])
    for (j in seq_len(dims[3L])) {
      checked <- check_covariance_matrix(
        matrix(Sigma_hat[, , j], nrow = dims[1L], ncol = dims[2L]),
        d = d, tol = tol, cell = if (is.null(labels)) j else labels[j]
      )
      if (is.null(d)) d <- nrow(checked$matrix)
      matrices[[j]] <- checked$matrix
      lambda_max[j] <- checked$lambda_max
    }
    return(list(matrices = matrices, lambda_max = lambda_max))
  }

  if (is.matrix(Sigma_hat) && is.numeric(Sigma_hat) && !is.null(d) && d > 1L &&
      ncol(Sigma_hat) == d && (is.null(J) || nrow(Sigma_hat) == J)) {
    stop("With several coefficients per cell, Sigma_hat must be a list of ",
         "d x d matrices or a d x d x J array. For a J x d matrix V of ",
         "variances (uncorrelated coefficients), use ",
         "lapply(seq_len(nrow(V)), function(j) diag(V[j, ])).", call. = FALSE)
  }
  stop("Sigma_hat must be a numeric vector, a list of matrices, or a ",
       "d x d x J array.", call. = FALSE)
}

check_covariance_matrix <- function(x, d = NULL, tol = sqrt(.Machine$double.eps),
                                    cell = NULL) {
  where <- if (is.null(cell)) "" else paste0(" (cell ", cell, ")")
  if (is.numeric(x) && is.null(dim(x)) && length(x) == 1L) x <- matrix(x, 1L, 1L)
  if (!is.matrix(x) || !is.numeric(x)) {
    stop("Each covariance estimate must be a numeric matrix", where, ".", call. = FALSE)
  }
  if (nrow(x) < 1L || nrow(x) != ncol(x)) {
    stop("Each covariance estimate must be a nonempty square matrix", where, ".",
         call. = FALSE)
  }
  if (!is.null(d) && nrow(x) != d) {
    stop("Covariance matrices must all be ", d, " x ", d,
         " to match beta_hat", where, ".", call. = FALSE)
  }
  if (any(!is.finite(x))) {
    stop("Sigma_hat must contain only finite values", where, ".", call. = FALSE)
  }
  storage.mode(x) <- "double"
  scale <- max(abs(x))
  if (scale == 0) return(list(matrix = x, lambda_max = 0))
  # Symmetry and positive semidefiniteness are judged relative to the
  # matrix's own scale, so the checks do not depend on units.
  normalized <- x / scale
  if (max(abs(normalized - t(normalized))) > tol) {
    stop("Each covariance matrix must be symmetric", where, ".", call. = FALSE)
  }
  normalized <- 0.5 * (normalized + t(normalized))
  off_diagonal <- row(x) != col(x)
  if (all(normalized[off_diagonal] == 0)) {
    if (any(diag(normalized) < 0)) {
      stop("Each covariance matrix must be positive semidefinite", where, ".",
           call. = FALSE)
    }
    return(list(matrix = normalized * scale, lambda_max = max(diag(normalized)) * scale))
  }
  eig <- eigen(normalized, symmetric = TRUE, only.values = TRUE)
  if (min(eig$values) < -tol) {
    stop("Each covariance matrix must be positive semidefinite", where, ".",
         call. = FALSE)
  }
  # Eigenvalues that are negative only by rounding error are set to zero.
  if (any(eig$values < 0)) {
    eig <- eigen(normalized, symmetric = TRUE)
    normalized <- tcrossprod(sweep(eig$vectors, 2L, sqrt(pmax(eig$values, 0)), "*"))
  }
  lambda_max <- max(eig$values) * scale
  if (!is.finite(lambda_max)) {
    stop("Covariance eigenvalue is not representable; rescale Sigma_hat", where, ".",
         call. = FALSE)
  }
  list(matrix = normalized * scale, lambda_max = lambda_max)
}

covariance_list_to_array <- function(Sigma) {
  d <- nrow(Sigma[[1L]])
  array(unlist(Sigma, use.names = FALSE), dim = c(d, d, length(Sigma)))
}
