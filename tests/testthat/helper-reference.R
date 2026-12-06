# A direct, dense implementation of the formulas in the paper, used only to
# check the package. Derivatives are taken by central finite differences, so
# they do not share any code with the package's closed-form Jacobian.

as_cov_list <- function(S, d) {
  if (is.list(S)) return(S)
  if (is.null(dim(S))) return(lapply(S, function(x) matrix(x, 1, 1)))
  lapply(seq_len(dim(S)[3]), function(j) matrix(S[, , j], d, d))
}

paper_tilde <- function(B, S, sigma2, gamma) {
  B <- as.matrix(B)
  J <- nrow(B)
  d <- ncol(B)
  S <- as_cov_list(S, d)
  weights <- matrix(0, J, J)
  tilde <- B
  for (j in seq_len(J)) {
    for (k in seq_len(J)) {
      z <- B[j, ] - B[k, ]
      weights[j, k] <- exp(-gamma * sum(z * solve(diag(d) - gamma * S[[k]], z)) /
                             (2 * sigma2))
    }
    weights[j, ] <- weights[j, ] / sum(weights[j, ])
    G <- Reduce(`+`, Map(function(w, x) w * gamma * x, weights[j, ], S))
    tilde[j, ] <- solve(diag(d) - G, colSums(weights[j, ] * B) - G %*% B[j, ])
  }
  list(tilde = tilde, weights = weights)
}

paper_jacobians <- function(B, S, sigma2, gamma, h = 1e-5) {
  B <- as.matrix(B)
  lapply(seq_len(nrow(B)), function(j) {
    P <- matrix(0, ncol(B), ncol(B))
    for (r in seq_len(ncol(B))) {
      plus <- minus <- B
      plus[j, r] <- plus[j, r] + h
      minus[j, r] <- minus[j, r] - h
      P[, r] <- (paper_tilde(plus, S, sigma2, gamma)$tilde[j, ] -
                   paper_tilde(minus, S, sigma2, gamma)$tilde[j, ]) / (2 * h)
    }
    P
  })
}

paper_fit <- function(B, S, sigma2, gamma) {
  B <- as.matrix(B)
  d <- ncol(B)
  S <- as_cov_list(S, d)
  fit <- paper_tilde(B, S, sigma2, gamma)
  P <- paper_jacobians(B, S, sigma2, gamma)
  A <- sum((fit$tilde - B)^2)
  D <- sigma2 * sum(vapply(seq_along(S), function(j) {
    sum(diag(S[[j]] %*% (P[[j]] - diag(d))))
  }, numeric(1)))
  alpha_u <- if (A == 0) 0 else -D / A
  alpha <- max(0, min(1, alpha_u))
  R0 <- sigma2 * sum(vapply(S, function(x) sum(diag(x)), numeric(1)))
  # Per-cell contributions to risk_ratio - 1, used by the one-SE rule.
  cell_terms <- vapply(seq_along(S), function(j) {
    alpha^2 * sum((fit$tilde[j, ] - B[j, ])^2) +
      2 * alpha * sigma2 * sum(diag(S[[j]] %*% (P[[j]] - diag(d))))
  }, numeric(1)) / R0
  list(
    tilde = fit$tilde, weights = fit$weights, jacobian = P, cell_terms = cell_terms,
    sure_A = A, sure_D = D, alpha = alpha, alpha_unconstrained = alpha_u,
    theta = B + alpha * (fit$tilde - B),
    risk_ratio = 1 + (alpha^2 * A + 2 * alpha * D) / R0
  )
}

# Small inputs of each covariance type.
example_inputs <- function(kind) {
  if (kind == "scalar") {
    return(list(B = matrix(c(-1.1, -0.95, 0.2, 0.27, 1.3)),
                S = lapply(c(0.8, 1.1, 0.9, 1.2, 1), function(x) matrix(x))))
  }
  B <- rbind(c(-1, 0.25), c(-0.75, 0), c(0.5, -0.25), c(0.75, -0.5))
  S <- lapply(seq_len(nrow(B)), function(k) {
    x <- diag(c(0.7 + k / 10, 1.4 - k / 20))
    if (kind == "full") x[1, 2] <- x[2, 1] <- 0.1 + k / 100
    x
  })
  list(B = B, S = S)
}

to_array <- function(S) array(unlist(S), c(nrow(S[[1]]), ncol(S[[1]]), length(S)))

core <- function(B, S, sigma2, gamma, jacobian = TRUE, weights = TRUE, threads = 1L) {
  ewgroup:::ewgroup_core_cpp(as.matrix(B), to_array(S), sigma2, gamma,
                             jacobian, weights, threads)
}

# The one-standard-error rule, written out directly.
paper_one_se <- function(B, S, sigma2, grid) {
  fits <- lapply(grid, function(g) paper_fit(B, S, sigma2, g))
  ratio <- vapply(fits, `[[`, 0, "risk_ratio")
  best <- which.min(ratio)
  J <- nrow(as.matrix(B))
  se <- vapply(fits, function(f) sqrt(J) * sd(f$cell_terms - fits[[best]]$cell_terms), 0)
  list(ratio = ratio, se = se, min = best, chosen = min(which(ratio <= ratio[best] + se)))
}
