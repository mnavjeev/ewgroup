#' Grouped-heterogeneity estimator from raw data
#'
#' Fits a separate least-squares regression in each cell (each value of
#' `group`) and then pools the cell-level coefficients with [ewgroup()]. This
#' is the procedure described in the paper: the covariance of each cell's
#' coefficients is the heteroskedasticity-robust (HC0) sandwich, and
#' `sigma2` is the number of cells divided by the number of observations.
#'
#' @param formula A model formula such as `y ~ x1 + x2`, or `y ~ 1` for cell
#'   means. An intercept is included unless the formula removes it.
#' @param data A data frame containing the variables in `formula` and `group`.
#' @param group The variable that defines the cells, evaluated in `data` like
#'   the `subset` argument of [lm()]. Any vector that can be turned into a
#'   factor works. You can also give a column name in quotes, such as
#'   `group = "school"`.
#' @param subset,na.action As in [lm()]. By default, observations with a
#'   missing value in any variable (including `group`) are dropped.
#' @param sigma2 Scale parameter. The default is `J / n`, as in the paper.
#'   `ewgroup_lm()` passes `Sigma_hat[[j]] = V_j / sigma2` to [ewgroup()],
#'   where `V_j` is the HC0 covariance of cell `j`'s coefficients, so a
#'   numeric `gamma` must be below `1 / max_j lambda_max(V_j / sigma2)`.
#'   `sigma2` matters only if `gamma` is a number or `gamma_grid` is supplied.
#' @param ... Further arguments passed to [ewgroup()]: `gamma`, `gamma_grid`,
#'   `threads`, `return_weights` or `return_derivative`.
#'
#' @details Every cell needs more observations than coefficients, and the
#'   regressors must not be collinear within any cell. Cells are ordered by the
#'   levels of `factor(group)`. An `offset()` term in the formula is
#'   subtracted from the response, as in [lm()].
#'
#'   Cells are fitted separately, so their estimates are independent when the
#'   observations are independent across cells.
#'
#'   With several coefficients per cell, the distance between two cells adds
#'   up the differences in all coefficients, so the results depend on the
#'   units of the regressors: rescaling one regressor changes every final
#'   estimate, `alpha` and the risk ratio. Put the regressors on comparable
#'   scales, for example by dividing each by its standard deviation, before
#'   pooling.
#'
#' @return An object of class `"ewgroup_fit"` (see [ewgroup()]) with one row
#'   per cell and one column per coefficient, plus
#' \describe{
#'   \item{n_cell}{Number of observations in each cell.}
#'   \item{nobs}{Total number of observations used.}
#'   \item{terms, formula}{The model terms and formula.}
#' }
#'
#' @seealso [ewgroup()] if you already have cell-level estimates.
#'
#' @examples
#' # Simulated data: 60 schools in three groups, each with its own slope
#' set.seed(2)
#' school <- rep(1:60, each = 25)
#' slope <- c(0.5, 1, 1.5)[(school - 1) %/% 20 + 1]
#' x <- rnorm(1500)
#' y <- 1 + slope * x + rnorm(1500)
#' d <- data.frame(y, x, school)
#'
#' fit <- ewgroup_lm(y ~ x, data = d, group = school)
#' fit
#' head(coef(fit))
#'
#' # Cell means
#' ewgroup_lm(y ~ 1, data = d, group = school)
#' @export
ewgroup_lm <- function(formula, data, group, subset, na.action, sigma2 = NULL, ...) {
  call <- match.call()
  if (missing(group)) {
    stop("Supply the variable that defines the cells with group =.", call. = FALSE)
  }
  mf <- match.call(expand.dots = FALSE)
  check_lm_dots(mf$...)
  # Allow group = "name" as well as group = name.
  if (is.character(mf$group) && length(mf$group) == 1L) {
    if (missing(data) || !mf$group %in% names(data)) {
      stop('group = "', mf$group, '" is not a column of data.', call. = FALSE)
    }
    mf$group <- as.name(mf$group)
  }
  group_expr <- mf$group
  keep <- match(c("formula", "data", "group", "subset", "na.action"), names(mf), 0L)
  mf <- mf[c(1L, keep)]
  mf$drop.unused.levels <- TRUE
  mf[[1L]] <- quote(stats::model.frame)
  mf <- eval(mf, parent.frame())

  terms <- attr(mf, "terms")
  y <- stats::model.response(mf, "numeric")
  if (is.null(y) || is.matrix(y)) {
    stop("formula must have a single numeric response.", call. = FALSE)
  }
  if (is.name(group_expr) &&
      as.character(group_expr) %in% attr(terms, "term.labels")) {
    g <- as.character(group_expr)
    response <- names(mf)[1L]
    stop("The group variable '", g, "' is also a regressor. If you used ",
         response, " ~ ., write ", response, " ~ . - ", g, " instead.",
         call. = FALSE)
  }
  offset <- stats::model.offset(mf)
  if (!is.null(offset)) y <- y - offset
  X <- stats::model.matrix(terms, mf)
  if (ncol(X) == 0L) {
    stop("The model has no coefficients to estimate.", call. = FALSE)
  }
  cells <- factor(mf[["(group)"]])
  first <- cell_ols(y, X, cells)

  J <- nrow(first$beta_hat)
  if (is.null(sigma2)) sigma2 <- J / length(y)
  check_positive_scalar(sigma2, "sigma2")

  fit <- ewgroup(first$beta_hat, lapply(first$vcov, function(v) v / sigma2),
                 sigma2 = sigma2, ...)
  fit$call <- call
  fit$n_cell <- first$n_cell
  fit$nobs <- length(y)
  fit$terms <- terms
  fit$formula <- formula
  fit
}

# Stop with a clear message if `...` holds anything other than the ewgroup()
# options that ewgroup_lm() passes on (for example lm()'s weights =).
check_lm_dots <- function(dots) {
  if (length(dots) == 0L) return(invisible())
  allowed <- c("gamma", "gamma_grid", "threads", "return_weights",
               "return_derivative")
  given <- names(dots) %||% character(length(dots))
  bad <- given[!given %in% allowed]
  if (length(bad)) {
    bad[bad == ""] <- "unnamed arguments"
    stop("ewgroup_lm() does not accept ", paste(unique(bad), collapse = ", "),
         ". The options it passes on to ewgroup() are ",
         paste(allowed, collapse = ", "), ".", call. = FALSE)
  }
  invisible()
}

# Least squares within each cell, with HC0 covariance matrices. Returns the
# J x p matrix of coefficients and a list of p x p covariance matrices.
cell_ols <- function(y, X, cells) {
  p <- ncol(X)
  index <- split(seq_along(y), cells, drop = TRUE)
  J <- length(index)
  beta <- matrix(NA_real_, J, p, dimnames = list(names(index), colnames(X)))
  vcov <- vector("list", J)
  n_cell <- lengths(index)
  names(n_cell) <- names(index)
  for (j in seq_len(J)) {
    rows <- index[[j]]
    if (length(rows) <= p) {
      stop("Cell '", names(index)[j], "' has ", length(rows),
           " observation(s) for ", p, " coefficient(s); each cell needs more ",
           "observations than coefficients.", call. = FALSE)
    }
    Xj <- X[rows, , drop = FALSE]
    # Scale columns so the rank check does not depend on units.
    scale <- sqrt(colSums(Xj^2))
    if (any(scale == 0)) {
      zero <- colnames(X)[scale == 0]
      stop(if (length(zero) == 1L) "The regressor " else "The regressors ",
           paste(zero, collapse = ", "),
           if (length(zero) == 1L) " is" else " are",
           " identically zero in cell '", names(index)[j],
           "' (for example, a factor level that does not occur there). ",
           "Drop the cell with subset = or remove the regressor.", call. = FALSE)
    }
    decomposition <- qr(sweep(Xj, 2L, scale, "/"))
    if (decomposition$rank < p) {
      dependent <- colnames(X)[decomposition$pivot[-seq_len(decomposition$rank)]]
      stop("The regressors are collinear in cell '", names(index)[j], "': ",
           paste(dependent, collapse = ", "),
           if (length(dependent) == 1L) " is a linear combination" else
             " are linear combinations",
           " of the other regressors there. Drop the cell with subset = or ",
           "remove the regressor.", call. = FALSE)
    }
    yj <- y[rows]
    coefficients <- qr.coef(decomposition, yj) / scale
    residuals <- qr.resid(decomposition, yj)
    # (X'X)^{-1} X' diag(e^2) X (X'X)^{-1} = R^{-1} Q' diag(e^2) Q R^{-T}
    Q <- qr.Q(decomposition)
    Rinv <- backsolve(qr.R(decomposition), diag(p))
    meat <- crossprod(Q * residuals)
    V <- Rinv %*% meat %*% t(Rinv)
    order <- decomposition$pivot
    V[order, order] <- V
    V <- V / tcrossprod(scale)
    beta[j, ] <- coefficients
    vcov[[j]] <- 0.5 * (V + t(V))
  }
  list(beta_hat = beta, vcov = vcov, n_cell = n_cell)
}
