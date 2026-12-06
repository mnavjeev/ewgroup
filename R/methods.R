#' Results from an ewgroup fit
#'
#' Extract and summarize the estimates from [ewgroup()] or [ewgroup_lm()].
#'
#' @param object,x An `"ewgroup_fit"` object.
#' @param component Which estimates to return: `"theta"`, the final estimates
#'   (default); `"tilde"`, the pooled estimates before blending; or `"naive"`,
#'   the original cell-by-cell estimates.
#' @param digits Number of significant digits to print.
#' @param row.names,optional Ignored; present for compatibility with the
#'   generic.
#' @param ... Not used.
#'
#' @return `coef()` and `fitted()` return the estimates in the shape of the
#'   input: a vector, or a matrix with one row per cell. `as.data.frame()`
#'   returns one row per cell with columns `cell`, `n` (observations per cell,
#'   for [ewgroup_lm()] fits only), and the original and final estimates as
#'   `estimate` and `final`, or as `<coef>_estimate` and `<coef>_final` with
#'   several coefficients. `summary()` returns an object whose print method
#'   shows the tuning choices and how much the estimates moved.
#'
#' @examples
#' set.seed(1)
#' estimate <- rep(c(-1, 1), each = 5) + rnorm(10, sd = 0.3)
#' fit <- ewgroup(estimate, se = rep(0.3, 10))
#' coef(fit)
#' coef(fit, "naive")
#' summary(fit)
#' as.data.frame(fit)
#' @name ewgroup-results
NULL

#' @rdname ewgroup-results
#' @export
coef.ewgroup_fit <- function(object, component = c("theta", "tilde", "naive"), ...) {
  component <- match.arg(component)
  switch(component,
         theta = object$theta,
         tilde = object$tilde,
         naive = object$beta_hat)
}

#' @rdname ewgroup-results
#' @export
fitted.ewgroup_fit <- function(object, ...) {
  object$theta
}

#' @rdname ewgroup-results
#' @export
as.data.frame.ewgroup_fit <- function(x, row.names = NULL, optional = FALSE, ...) {
  naive <- as.matrix(x$beta_hat)
  final <- as.matrix(x$theta)
  J <- nrow(naive)
  cell <- rownames(naive)
  if (is.null(cell)) cell <- if (is.null(names(x$theta))) seq_len(J) else names(x$theta)
  coefs <- coefficient_names(x)
  out <- data.frame(cell = cell, stringsAsFactors = FALSE)
  if (!is.null(x$n_cell)) out$n <- as.integer(x$n_cell)
  if (length(coefs) == 1L) {
    out$estimate <- naive[, 1L]
    out$final <- final[, 1L]
  } else {
    for (r in seq_along(coefs)) {
      out[[paste0(coefs[r], "_estimate")]] <- naive[, r]
      out[[paste0(coefs[r], "_final")]] <- final[, r]
    }
  }
  rownames(out) <- NULL
  out
}

#' @rdname ewgroup-results
#' @export
print.ewgroup_fit <- function(x, digits = max(3L, getOption("digits") - 3L), ...) {
  cat("Adaptive grouped-heterogeneity estimator\n\n")
  print_header(x, digits)
  cat("\nUse coef() for the estimates and summary() for more detail.\n")
  invisible(x)
}

#' @rdname ewgroup-results
#' @export
summary.ewgroup_fit <- function(object, ...) {
  naive <- as.matrix(object$beta_hat)
  final <- as.matrix(object$theta)
  coefs <- coefficient_names(object)
  change <- final - naive
  table <- data.frame(
    mean_final = colMeans(final),
    sd_estimate = apply(naive, 2L, stats::sd),
    sd_final = apply(final, 2L, stats::sd),
    mean_abs_change = colMeans(abs(change)),
    row.names = coefs
  )
  structure(list(fit = object, table = table), class = "summary.ewgroup_fit")
}

#' @rdname ewgroup-results
#' @export
print.summary.ewgroup_fit <- function(x, digits = max(3L, getOption("digits") - 3L), ...) {
  fit <- x$fit
  cat("Adaptive grouped-heterogeneity estimator\n\n")
  if (!is.null(fit$call)) {
    cat("Call: ", paste(deparse(fit$call), collapse = "\n"), "\n\n", sep = "")
  }
  print_header(fit, digits)
  cat("\nEstimates across cells (\"estimate\" = cell by cell,",
      "\"final\" = after pooling):\n")
  print(x$table, digits = digits)
  if (!is.null(fit$sure_path)) {
    path <- fit$sure_path
    best <- which(path$gamma == fit$gamma)[1L]
    edge <- if (best == 1L) "It is the smallest value on the grid.\n" else
      if (best == nrow(path)) "It is the largest value on the grid.\n"
    cat("\ngamma was chosen from ", nrow(path), " values between ",
        format(signif(min(path$gamma), digits)), " and ",
        format(signif(max(path$gamma), digits)), ".\n", edge, sep = "")
  }
  invisible(x)
}

print_header <- function(x, digits) {
  theta <- as.matrix(x$theta)
  method <- switch(x$gamma_method %||% "fixed",
                   sure = "chosen by SURE, one-SE rule",
                   sure_min = "chosen by SURE",
                   rule = "rule of thumb",
                   fixed = "user supplied")
  lines <- c(
    if (!is.null(x$nobs)) c("Observations" = format(x$nobs)),
    "Cells" = format(nrow(theta)),
    "Coefficients per cell" = format(ncol(theta)),
    "gamma" = paste0(format(signif(x$gamma, digits)), " (", method, ")"),
    "alpha" = paste0(format(signif(x$alpha, digits)),
                     " (weight on the pooled estimates)"),
    "Estimated risk ratio" = if (is.finite(x$risk_ratio %||% NA_real_)) {
      paste0(format(signif(x$risk_ratio, digits)),
             " (relative to the cell-by-cell estimates)")
    }
  )
  width <- max(nchar(names(lines)))
  cat(paste0("  ", formatC(names(lines), width = -width), "  ", lines),
      sep = "\n")
  notes <- risk_ratio_notes(x)
  if (length(notes)) cat("\n", paste0(notes, "\n"), sep = "")
}

# Caveats printed under the estimated risk ratio.
risk_ratio_notes <- function(x) {
  ratio <- x$risk_ratio %||% NA_real_
  if (!is.finite(ratio)) return(character())
  chosen <- (x$gamma_method %||% "fixed") %in% c("sure", "sure_min")
  J <- NROW(x$theta)
  # With one cell there is nothing to pool, so the ratio is exactly 1.
  c(if (chosen && J > 1L && J <= 40L)
      "40 or fewer cells: the choice of gamma is noisy; compare with gamma = \"rule\".",
    if (chosen && J > 1L)
      "The risk ratio does not account for choosing gamma, so it is optimistic.",
    if (ratio < 0)
      "A negative risk ratio is possible because SURE is a noisy estimate.")
}

coefficient_names <- function(x) {
  theta <- x$theta
  if (is.matrix(theta)) {
    out <- colnames(theta)
    if (is.null(out)) out <- character(ncol(theta))
    blank <- is.na(out) | out == ""
    out[blank] <- paste0("b", seq_len(ncol(theta)))[blank]
    return(out)
  }
  "(all cells)"
}

`%||%` <- function(a, b) if (is.null(a)) b else a
