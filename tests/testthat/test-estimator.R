test_that("compiled core matches the paper's formulas and numerical derivatives", {
  for (kind in c("scalar", "diagonal", "full")) {
    x <- example_inputs(kind)
    ref <- paper_fit(x$B, x$S, sigma2 = 0.1, gamma = 0.1)
    for (threads in c(1L, 2L)) {
      fit <- core(x$B, x$S, 0.1, 0.1, threads = threads)
      expect_equal(fit$tilde, ref$tilde, tolerance = 1e-12)
      expect_equal(fit$weights, ref$weights, tolerance = 1e-12)
      expect_equal(fit$jacobian, ref$jacobian, tolerance = 2e-8)
      expect_equal(fit$sure_A, ref$sure_A, tolerance = 1e-12)
      expect_equal(fit$sure_D, ref$sure_D, tolerance = 2e-8)
      expect_equal(fit$alpha, ref$alpha, tolerance = 2e-8)
      expect_equal(fit$risk_ratio, ref$risk_ratio, tolerance = 2e-8)
    }
  }
})

test_that("the core rejects gamma above the admissible range for any covariance", {
  set.seed(5)
  B <- matrix(rnorm(12), 6, 2)
  # Eigenvalues 1.3 and 0.7, as full and as diagonal matrices.
  full <- rep(list(matrix(c(1, 0.3, 0.3, 1), 2)), 6)
  diagonal <- rep(list(diag(c(1.3, 0.7))), 6)
  for (S in list(full, diagonal)) {
    for (c0 in c(1.01, 1.2, 2.5)) {
      expect_error(core(B, S, 1, c0 / 1.3, jacobian = FALSE, weights = FALSE),
                   "gamma must satisfy gamma \\* max_j lambda_max")
      expect_error(core(B, S, 1, c0 / 1.3), "gamma must satisfy")
    }
    # Admissible values still work and match the paper's formulas.
    for (c0 in c(0.5, 0.9)) {
      fit <- core(B, S, 1, c0 / 1.3)
      ref <- paper_fit(B, S, 1, c0 / 1.3)
      expect_equal(fit$tilde, ref$tilde, tolerance = 1e-12)
      expect_equal(fit$weights, ref$weights, tolerance = 1e-12)
      expect_equal(fit$alpha, ref$alpha, tolerance = 2e-8)
    }
  }
})

test_that("ewgroup() returns the documented blend and SURE quantities", {
  x <- example_inputs("full")
  ref <- paper_fit(x$B, x$S, sigma2 = 0.1, gamma = 0.1)
  fit <- ewgroup(x$B, x$S, sigma2 = 0.1, gamma = 0.1,
                 return_weights = TRUE, return_derivative = TRUE)
  expect_s3_class(fit, "ewgroup_fit")
  expect_equal(fit$theta, ref$theta, tolerance = 2e-8)
  expect_equal(fit$theta, fit$beta_hat + fit$alpha * (fit$tilde - fit$beta_hat),
               tolerance = 1e-14)
  expect_equal(unname(fit$derivative), ref$jacobian, tolerance = 2e-8)
  expect_equal(unname(rowSums(fit$weights)), rep(1, 4), tolerance = 1e-14)
  expect_identical(fit$gamma_method, "fixed")
  expect_null(fit$sure_path)
})

test_that("scalar derivatives are returned as a named vector", {
  y <- c(a = -1.1, b = -0.95, c = 0.2, d = 0.27, e = 1.3)
  fit <- ewgroup(y, c(0.8, 1.1, 0.9, 1.2, 1), sigma2 = 0.05, gamma = 0.2,
                 return_derivative = TRUE, return_weights = TRUE)
  ref <- paper_fit(matrix(y), c(0.8, 1.1, 0.9, 1.2, 1), 0.05, 0.2)
  expect_equal(unname(fit$derivative), vapply(ref$jacobian, c, 0), tolerance = 2e-8)
  expect_named(fit$derivative, names(y))
  expect_named(coef(fit), names(y))
  expect_equal(dimnames(fit$weights), list(names(y), names(y)))
  B <- rbind(a = c(-1, 0.2), b = c(-0.9, 0.1), c = c(0.7, -0.4))
  multi <- ewgroup(B, rep(list(diag(0.5, 2)), 3), gamma = 0.2, return_derivative = TRUE)
  expect_named(multi$derivative, c("a", "b", "c"))
  expect_null(names(ewgroup(unname(B), rep(list(diag(0.5, 2)), 3), gamma = 0.2,
                            return_derivative = TRUE)$derivative))
})

test_that("the closed-form Jacobian matches finite differences of the package", {
  B <- rbind(c(-1.0, 0.2, 0.4), c(-0.8, 0.1, 0.5), c(0.6, -0.3, -0.2), c(0.7, -0.4, -0.1))
  S <- list(
    matrix(c(1.0, 0.1, 0.0, 0.1, 1.3, 0.2, 0.0, 0.2, 1.1), 3),
    matrix(c(1.1, 0.0, 0.1, 0.0, 0.9, 0.0, 0.1, 0.0, 1.2), 3),
    matrix(c(0.8, 0.2, 0.0, 0.2, 1.4, 0.1, 0.0, 0.1, 1.0), 3),
    matrix(c(1.2, 0.1, 0.1, 0.1, 1.0, 0.0, 0.1, 0.0, 1.3), 3)
  )
  fit <- ewgroup(B, S, sigma2 = 0.1, gamma = 0.05, return_derivative = TRUE)
  for (j in seq_len(nrow(B))) for (r in seq_len(ncol(B))) {
    up <- down <- B
    up[j, r] <- up[j, r] + 1e-6
    down[j, r] <- down[j, r] - 1e-6
    numeric_column <- (ewgroup(up, S, 0.1, gamma = 0.05)$tilde[j, ] -
                         ewgroup(down, S, 0.1, gamma = 0.05)$tilde[j, ]) / 2e-6
    expect_equal(numeric_column, fit$derivative[[j]][, r], tolerance = 1e-6)
  }
})

test_that("SURE is unbiased for the risk of the pooled estimate at fixed gamma", {
  skip_on_cran()
  set.seed(11)
  J <- 40
  beta <- rep(c(-0.6, 0, 0.6), length.out = J)
  v <- runif(J, 0.5, 1.5)
  sigma2 <- 0.05
  sims <- replicate(3000, {
    b <- beta + rnorm(J, sd = sqrt(sigma2 * v))
    f <- ewgroup(b, v, sigma2 = sigma2, gamma = 0.3)
    c(sure = f$sure_A + 2 * f$sure_D + f$diagnostics$naive_risk,
      loss = sum((f$tilde - beta)^2))
  })
  difference <- sims["sure", ] - sims["loss", ]
  expect_lt(abs(mean(difference)), 4 * sd(difference) / sqrt(ncol(sims)))
})

test_that("results do not depend on the number of threads", {
  set.seed(3)
  for (d in c(1L, 3L)) {
    J <- 150
    B <- matrix(rnorm(J * d), J, d)
    S <- lapply(seq_len(J), function(j) {
      A <- matrix(rnorm(d * d), d)
      crossprod(A) / d + diag(0.2, d)
    })
    g <- 0.2 / d / max(vapply(S, function(s) max(eigen(s)$values), 0))
    one <- core(B, S, 0.1, g, threads = 1L)
    two <- core(B, S, 0.1, g, threads = 2L)
    expect_identical(one, two)
    expect_identical(ewgroup(B, S, threads = 1L)$theta, ewgroup(B, S, threads = 2L)$theta)
  }
})

test_that("the default number of threads can be set with options(ewgroup.threads)", {
  set.seed(3)
  B <- matrix(rnorm(300), 150, 2)
  S <- rep(list(matrix(c(0.5, 0.1, 0.1, 0.4), 2)), 150)
  one <- ewgroup(B, S, threads = 1L)$theta
  expect_identical(ewgroup:::resolve_threads(NULL, 150L), 1L)
  old <- options(ewgroup.threads = 2L)
  on.exit(options(old))
  expect_identical(ewgroup:::resolve_threads(NULL, 150L), 2L)
  expect_identical(ewgroup(B, S)$theta, one)
  options(ewgroup.threads = 0)
  expect_error(ewgroup(B, S), "threads must be a positive whole number")
})

test_that("gamma = 'sure_min' minimizes the estimated risk over the grid", {
  x <- example_inputs("diagonal")
  grid <- c(0.02, 0.05, 0.1, 0.2, 0.4)
  fit <- ewgroup(x$B, x$S, sigma2 = 0.1, gamma = "sure_min", gamma_grid = grid)
  ref <- vapply(grid, function(g) paper_fit(x$B, x$S, 0.1, g)$risk_ratio, 0)
  expect_equal(fit$sure_path$gamma, grid)
  expect_equal(fit$sure_path$risk_ratio, ref, tolerance = 1e-7)
  expect_equal(fit$gamma, grid[which.min(ref)])
  expect_identical(fit$gamma_method, "sure_min")
  same <- ewgroup(x$B, x$S, sigma2 = 0.1, gamma = fit$gamma)
  expect_equal(fit$theta, same$theta, tolerance = 1e-14)
  expect_equal(fit$risk_ratio, min(fit$sure_path$risk_ratio))
  # Asking for weights or derivatives refits at the chosen gamma.
  full <- ewgroup(x$B, x$S, sigma2 = 0.1, gamma = "sure_min", gamma_grid = grid,
                  return_weights = TRUE)
  expect_equal(full$theta, fit$theta, tolerance = 1e-14)
  expect_equal(dim(full$weights), c(4L, 4L))
})

test_that("gamma = 'sure' applies the one-standard-error rule", {
  # With this seed the rule picks a smaller gamma than the minimizer for
  # both d = 1 and d = 2, so the refit at the chosen value is exercised.
  set.seed(33)
  for (d in c(1L, 2L)) {
    J <- 12
    B <- matrix(rep(c(-1, 0, 1), length.out = J * d), J, d) + matrix(rnorm(J * d, sd = 0.5), J, d)
    S <- lapply(seq_len(J), function(j) {
      A <- matrix(rnorm(d * d), d)
      crossprod(A) / (4 * d) + diag(0.2, d)
    })
    lam <- max(vapply(S, function(s) max(eigen(s)$values), 0))
    grid <- c(0.01, 0.05, 0.2, 0.5, 0.8) / lam
    ref <- paper_one_se(B, S, 1, grid)
    fit <- ewgroup(B, S, gamma_grid = grid)
    expect_identical(fit$gamma_method, "sure")
    expect_equal(fit$sure_path$risk_ratio, ref$ratio, tolerance = 1e-7)
    expect_equal(fit$sure_path$se_diff, ref$se, tolerance = 1e-6)
    expect_lt(ref$chosen, ref$min)
    expect_equal(fit$gamma, grid[ref$chosen])
    expect_lt(fit$gamma, grid[ref$min])
    same <- ewgroup(B, S, gamma = grid[ref$chosen])
    expect_equal(fit$theta, same$theta, tolerance = 1e-14)
    expect_equal(fit$risk_ratio, same$risk_ratio, tolerance = 1e-14)
    # Asking for derivatives refits at the chosen gamma.
    der <- ewgroup(B, S, gamma_grid = grid, return_derivative = TRUE)
    fixed <- ewgroup(B, S, gamma = grid[ref$chosen], return_derivative = TRUE)
    expect_equal(der$theta, fit$theta, tolerance = 1e-14)
    expect_equal(der$theta, fixed$theta, tolerance = 1e-14)
    expect_false(is.null(der$diagnostics$jacobian))
    expect_equal(der$diagnostics$jacobian, fixed$diagnostics$jacobian, tolerance = 1e-14)
  }
  # With a single cell there is no standard error, so the minimum is used.
  expect_warning(one <- ewgroup(1, 1, gamma_grid = c(0.1, 0.5)), "Only one cell")
  expect_true(all(is.na(one$sure_path$se_diff)))
})

test_that("the default grid spans the admissible range", {
  set.seed(4)
  v <- runif(30, 0.5, 2)
  fit <- ewgroup(rnorm(30, sd = sqrt(v)), v)
  expect_identical(fit$gamma_method, "sure")
  expect_equal(range(fit$sure_path$gamma) * max(v), c(0.005, 0.9), tolerance = 1e-12)
  expect_true(fit$gamma %in% fit$sure_path$gamma)
})

test_that("changing units leaves the estimator and the SURE decision unchanged", {
  for (kind in c("scalar", "diagonal", "full")) {
    x <- example_inputs(kind)
    base <- core(x$B, x$S, 0.1, 0.1)
    for (scale in c(1e-110, 1e-8, 1e8, 1e110)) {
      scaled <- core(x$B * scale, lapply(x$S, `*`, scale^2), 0.1, 0.1 / scale^2)
      expect_equal(scaled$alpha, base$alpha, tolerance = 2e-12)
      expect_equal(scaled$tilde / scale, base$tilde, tolerance = 2e-12)
      expect_equal(scaled$weights, base$weights, tolerance = 2e-12)
      expect_equal(scaled$jacobian, base$jacobian, tolerance = 2e-12)
      expect_equal(scaled$sure_A / scale^2, base$sure_A, tolerance = 2e-12)
      expect_equal(scaled$sure_D / scale^2, base$sure_D, tolerance = 2e-12)
      expect_equal(scaled$risk_ratio, base$risk_ratio, tolerance = 2e-12)
    }
    a <- ewgroup(x$B, x$S)
    b <- ewgroup(x$B * 1e-8, lapply(x$S, `*`, 1e-16))
    expect_equal(b$theta / 1e-8, a$theta, tolerance = 1e-10)
    expect_equal(b$gamma * 1e-16, a$gamma, tolerance = 1e-12)
  }
})

test_that("only sigma2 * Sigma_hat matters unless gamma or gamma_grid is given", {
  x <- example_inputs("full")
  a <- ewgroup(x$B, x$S, sigma2 = 1)
  b <- ewgroup(x$B, lapply(x$S, `*`, 4), sigma2 = 0.25)
  expect_equal(a$theta, b$theta, tolerance = 1e-12)
  expect_equal(ewgroup(x$B, x$S, gamma = "rule")$theta,
               ewgroup(x$B, lapply(x$S, `*`, 4), sigma2 = 0.25, gamma = "rule")$theta,
               tolerance = 1e-12)
})

test_that("common shifts and reordering of cells are handled exactly", {
  x <- example_inputs("full")
  fit <- core(x$B, x$S, 0.1, 0.1)
  shifted <- core(x$B + 2^40, x$S, 0.1, 0.1)
  expect_equal(shifted$adjustment, fit$adjustment, tolerance = 1e-12)
  expect_equal(shifted$alpha, fit$alpha, tolerance = 1e-12)
  order <- c(3, 1, 4, 2)
  reordered <- core(x$B[order, ], x$S[order], 0.1, 0.1)
  expect_equal(reordered$tilde, fit$tilde[order, ], tolerance = 1e-12)
  expect_equal(reordered$weights, fit$weights[order, order], tolerance = 1e-12)
  expect_equal(reordered$alpha, fit$alpha, tolerance = 1e-12)
})

test_that("identical estimates give alpha = 0 and leave the estimates unchanged", {
  for (J in c(1L, 4L)) {
    fit <- core(matrix(rep(1, J)), rep(list(matrix(1)), J), 0.1, 0.2)
    expect_equal(fit$alpha, 0)
    expect_equal(fit$sure_A, 0)
    expect_equal(fit$tilde, matrix(rep(1, J)))
  }
  expect_equal(ewgroup(c(2, 2, 2), se = c(1, 1, 1))$theta, c(2, 2, 2))
})

test_that("SURE reaches the interior and both endpoints of [0, 1]", {
  cases <- list(
    list(b = c(-1.2, .4, -.3, -.5, 1, -.2), v = c(1.6, 1.9, .6, 1.8, .9, 1.2), alpha = "interior"),
    list(b = c(2.1, -1.5, .3, 1.5, -.4, .6), v = c(1.25, 1.57, 1.69, 1.84, .26, 1.65), alpha = 0),
    list(b = c(0, .01), v = c(1, 1), alpha = 1)
  )
  for (x in cases) {
    fit <- ewgroup(x$b, x$v, sigma2 = 0.1, gamma = 0.1)
    if (identical(x$alpha, "interior")) {
      expect_gt(fit$alpha, 0)
      expect_lt(fit$alpha, 1)
    } else {
      expect_equal(fit$alpha, x$alpha)
    }
    small <- ewgroup(x$b * 1e-8, x$v * 1e-16, sigma2 = 0.1, gamma = 1e15)
    expect_equal(small$alpha, fit$alpha, tolerance = 2e-12)
  }
})

test_that("cells that are astronomically far apart are not pooled", {
  fit <- ewgroup(c(0, 1e200), c(1, 1), gamma = 0.5)
  expect_equal(fit$theta, c(0, 1e200))
  expect_equal(fit$alpha, 0)
  expect_error(ewgroup(c(-1e308, 1e308), c(1, 1), gamma = 0.5), "Nonfinite")
})

test_that("tiny nonzero covariances are kept", {
  S <- rep(list(matrix(c(1, 0.25, 0.25, 1), 2) * 1e-16), 3)
  B <- rbind(c(0, 1), c(0.2, 0.9), c(1, 0)) * 1e-8
  ref <- paper_fit(B, S, 0.1, 1e15)
  fit <- core(B, S, 0.1, 1e15)
  expect_equal(fit$tilde, ref$tilde, tolerance = 1e-10)
})
