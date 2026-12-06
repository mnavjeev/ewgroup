test_that("vector, matrix, list, array and se inputs agree", {
  y <- c(-1.1, -0.95, 0.2, 0.27, 1.3)
  v <- c(0.8, 1.1, 0.9, 1.2, 1.0)
  a <- ewgroup(y, v, gamma = 0.2)
  b <- ewgroup(matrix(y), array(v, c(1, 1, 5)), gamma = 0.2)
  c <- ewgroup(y, se = sqrt(v), gamma = 0.2)
  d <- ewgroup(y, as.list(v), gamma = 0.2)
  expect_equal(b$theta[, 1], a$theta, tolerance = 1e-14)
  expect_equal(c$theta, a$theta, tolerance = 1e-14)
  expect_equal(d$theta, a$theta, tolerance = 1e-14)
  B <- rbind(cell1 = c(-1, 0.2), cell2 = c(-0.9, 0.1), cell3 = c(0.7, -0.4))
  colnames(B) <- c("x1", "x2")
  S <- list(matrix(c(1, .1, .1, 1.5), 2), diag(c(1.2, 1.1)), matrix(c(.9, .2, .2, 1.4), 2))
  fl <- ewgroup(B, S, gamma = 0.05)
  fa <- ewgroup(B, to_array(S), gamma = 0.05)
  expect_identical(fl$theta, fa$theta)
  expect_identical(dimnames(fl$theta), dimnames(B))
  expect_identical(dimnames(coef(fl, "naive")), dimnames(B))
})

test_that("one-dimensional arrays such as tapply() output work like vectors", {
  g <- rep(c("b", "a", "c"), each = 4)
  y <- c(1, 1.2, 0.9, 1.1, -1, -0.8, -1.1, -0.9, 0.1, 0, 0.2, -0.1)
  means <- tapply(y, g, mean)
  se <- tapply(y, g, function(v) sd(v) / sqrt(length(v)))
  fit <- ewgroup(means, se = se, gamma = "rule")
  expect_equal(fit$theta, ewgroup(c(means), se = c(se), gamma = "rule")$theta)
  expect_named(fit$theta, c("a", "b", "c"))
  expect_equal(ewgroup(means, se^2, gamma = "rule")$theta, fit$theta)
})

test_that("mismatched names between estimates and covariances are caught", {
  y <- c(a = 1, b = 2, c = 3)
  expect_error(ewgroup(y, se = c(b = 1, a = 1, c = 1)), "names of se")
  expect_error(ewgroup(y, c(b = 1, a = 1, c = 1)), "names of Sigma_hat")
  expect_error(ewgroup(y, list(b = 1, a = 1, c = 1)), "names of Sigma_hat")
  expect_silent(ewgroup(y, c(a = 1, b = 1, c = 1)))
  expect_silent(ewgroup(y, c(1, 1, 1)))
  # Lengths are checked before names.
  expect_error(ewgroup(c(y, d = 4), se = c(a = 1, b = 1, c = 1)),
               "one entry per estimate \\(4\\), not 3")
  expect_error(ewgroup(c(y, d = 4), c(a = 1, b = 1, c = 1)),
               "one variance per estimate \\(4\\), not 3")
})

test_that("a data frame of variances is matched by its row names only if set", {
  y <- c(a = -1.1, b = -0.95, c = 0.2, d = 0.27, e = 1.3)
  v <- c(0.8, 1.1, 0.9, 1.2, 1.0)
  expected <- ewgroup(y, v, gamma = 0.3)$theta
  expect_equal(ewgroup(y, data.frame(v = v), gamma = 0.3)$theta, expected)
  expect_equal(ewgroup(y, data.frame(v = v, row.names = names(y)), gamma = 0.3)$theta,
               expected)
  expect_equal(ewgroup(unname(y), data.frame(v = v), gamma = 0.3)$theta,
               unname(expected))
  expect_error(ewgroup(y, data.frame(v = v, row.names = rev(names(y))), gamma = 0.3),
               "names of Sigma_hat")
  # Sorting or subsetting leaves integer row names such as 3, 1, 5; they are
  # not cell names, so a named beta_hat still works.
  df <- data.frame(cell = names(y), v = v)[c(3, 1, 5, 2, 4), ]
  expect_true(.row_names_info(df) > 0L)
  expect_equal(ewgroup(setNames(y[df$cell], df$cell), df["v"], gamma = 0.3)$theta,
               ewgroup(y[df$cell], df$v, gamma = 0.3)$theta)
  sub <- subset(data.frame(cell = names(y), v = v), v > 0.85)
  expect_equal(ewgroup(y[sub$cell], sub["v"], gamma = 0.3)$theta,
               ewgroup(y[sub$cell], sub$v, gamma = 0.3)$theta)
})

test_that("se and sigma2 combine as Var = se^2", {
  y <- c(-1, -0.8, 0.5, 0.7, 1.4)
  se <- c(0.3, 0.25, 0.4, 0.3, 0.35)
  expect_equal(ewgroup(y, se = se, sigma2 = 0.5, gamma = 1)$theta,
               ewgroup(y, se^2 / 0.5, sigma2 = 0.5, gamma = 1)$theta)
})

test_that("gamma can be chosen by SURE, by rule, or fixed", {
  y <- c(-1.1, -0.95, 0.2, 0.27, 1.3)
  v <- c(0.8, 1.1, 0.9, 1.2, 1.0)
  expect_identical(ewgroup(y, v)$gamma_method, "sure")
  rule <- ewgroup(y, v, gamma = "rule")
  expect_identical(rule$gamma_method, "rule")
  expect_equal(rule$gamma, 0.2 / 1.2)
  expect_equal(rule$gamma, ewgroup_gamma(v))
  expect_identical(ewgroup(y, v, gamma = NULL)$gamma, rule$gamma)
  expect_identical(ewgroup(y, v, gamma = 0.3)$gamma_method, "fixed")
  expect_identical(ewgroup(y, v, gamma = "sure_min")$gamma_method, "sure_min")
})

test_that("ewgroup_gamma uses the dimension and the largest eigenvalue", {
  S <- list(diag(c(1, 2)), matrix(c(2, 0.1, 0.1, 3), 2))
  expected <- 0.2 / (2 * max(vapply(S, function(x) max(eigen(x)$values), 0)))
  expect_equal(ewgroup_gamma(S), expected)
  expect_equal(ewgroup(rbind(c(0, 0), c(1, -1)), S, gamma = "rule")$gamma, expected)
  expect_equal(ewgroup_gamma(S, factor = 0.5), expected * 2.5)
  expect_error(ewgroup_gamma(S, factor = -1), "factor")
  expect_error(ewgroup_gamma(S, factor = 2), "factor must be less than d.*here 2")
  expect_error(ewgroup_gamma(c(1, 2), factor = 1), "less than d")
})

test_that("gamma is matched without regard to case", {
  y <- c(-1.1, -0.95, 0.2, 0.27, 1.3)
  v <- c(0.8, 1.1, 0.9, 1.2, 1.0)
  upper <- ewgroup(y, v, gamma = "SURE")
  lower <- ewgroup(y, v, gamma = "sure")
  expect_identical(upper[names(upper) != "call"], lower[names(lower) != "call"])
  expect_identical(ewgroup(y, v, gamma = "Rule")$gamma_method, "rule")
  expect_identical(ewgroup(y, v, gamma = "Sure_Min")$gamma_method, "sure_min")
  expect_error(ewgroup(y, v, gamma = NA_character_), "must be \"sure\"")
  expect_error(ewgroup(y, v, gamma = c("sure", "rule")), "must be \"sure\"")
})

test_that("a single cell is returned unchanged with a warning", {
  expect_warning(fit <- ewgroup(1.5, se = 1), "Only one cell")
  expect_equal(fit$theta, 1.5)
  expect_equal(fit$alpha, 0)
  expect_warning(fit <- ewgroup(rbind(c(1, 2)), list(diag(2)), gamma = "rule"),
                 "nothing to pool")
  expect_equal(fit$theta, rbind(c(1, 2)))
})

test_that("bad inputs give clear errors", {
  expect_error(ewgroup(c(1, 2), c(1)), "one variance per estimate")
  expect_error(ewgroup(matrix(1:4, 2), c(1, 1)), "list of matrices")
  expect_error(ewgroup(c(1, 2), c(1, -0.1)), "nonnegative")
  expect_error(ewgroup(c(1, NA), c(1, 1)), "finite")
  expect_error(ewgroup(c(1, 2), c(1, NA)), "finite")
  expect_error(ewgroup(data.frame(a = 1:2), c(1, 1)), "data frame")
  expect_error(ewgroup(c("a", "b"), c(1, 1)), "numeric")
  expect_error(ewgroup(c(1, 2)), "Sigma_hat or se")
  expect_error(ewgroup(c(1, 2), c(1, 1), se = c(1, 1)), "not both")
  expect_error(ewgroup(c(1, 2), se = c(1, -1)), "nonnegative")
  expect_error(ewgroup(c(1, 2), se = c(1, 1, 1)), "one entry")
  expect_error(ewgroup(c(1, 2), c(1, 1), sigma2 = -0.1), "sigma2")
  expect_error(ewgroup(c(1, 2), c(1, 1), sigma2 = c(1, 2)), "sigma2")
  expect_error(ewgroup(c(1, 2), c(1, 1), gamma = 1), "below 1")
  expect_error(ewgroup(c(1, 2), c(1, 1), gamma = "fast"), "sure")
  expect_error(ewgroup(c(1, 2), c(1, 1), gamma_grid = c(0.1, 2)), "gamma_grid")
  expect_error(ewgroup(c(1, 2), c(1, 1), gamma_grid = -1), "positive")
  only_sure <- 'gamma_grid may be combined only with gamma = "sure" or "sure_min"'
  expect_error(ewgroup(c(1, 2), c(1, 1), gamma = 0.1, gamma_grid = 0.2), only_sure,
               fixed = TRUE)
  expect_error(ewgroup(c(1, 2), c(1, 1), gamma = "rule", gamma_grid = 0.2), only_sure,
               fixed = TRUE)
  expect_error(ewgroup(c(1, 2), c(1, 1), gamma = NULL, gamma_grid = 0.2), only_sure,
               fixed = TRUE)
  expect_error(ewgroup(c(1, 2), c(1, 1), return_weights = "yes"), "TRUE or FALSE")
  expect_error(ewgroup(c(1, 2), c(1, 1), threads = 0), "threads")
  expect_error(ewgroup(c(1, 2), c(1, 1), threads = 1.5), "threads")
  expect_error(ewgroup(c(1, 2), c(0, 0)), "supply a numeric gamma")
  expect_equal(ewgroup(c(1, 2), c(0, 0), gamma = 0.1)$alpha, 0)
  expect_error(ewgroup(matrix(1:10, 5), matrix(0.1, 5, 2)),
               "lapply(seq_len(nrow(V)), function(j) diag(V[j, ]))", fixed = TRUE)
})

test_that("the upper bound for gamma in error messages is rounded down", {
  # 1 / 1.385671 = 0.721672..., which rounds up to 0.7217 at 4 digits.
  v <- c(0.8, 1.1, 1.385671, 0.9)
  expect_error(ewgroup(c(-1, 0, 1, 2), v, gamma = 0.721686),
               "gamma must be below 0.7216)", fixed = TRUE)
  expect_error(ewgroup(c(-1, 0, 1, 2), v, gamma_grid = c(0.1, 0.721686)),
               "every value must be below 0.7216)", fixed = TRUE)
  # The bound is printed with 4 digits whatever options(digits) says.
  old <- options(digits = 3)
  on.exit(options(old), add = TRUE)
  expect_error(ewgroup(c(-1, 0, 1, 2), v, gamma = 0.721686),
               "gamma must be below 0.7216)", fixed = TRUE)
  options(old)
  expect_error(ewgroup(c(1, 2), c(1, 1), gamma = 1), "below 1)", fixed = TRUE)
  bound_text <- ewgroup:::bound_text
  expect_identical(bound_text(0.3), "0.3")
  expect_identical(bound_text(0.5), "0.5")
  expect_identical(bound_text(0.99996), "0.9999")
  expect_identical(bound_text(9.99996), "9.999")
  set.seed(6)
  b <- 10^runif(1000, -6, 6)
  shown <- as.numeric(vapply(b, bound_text, ""))
  expect_true(all(shown <= b))
  expect_true(all(shown > b * (1 - 1e-3)))
})

test_that("errors about non-finite values say which cells hold them", {
  g <- factor(rep(c("a", "b", "c", "f", "g"), c(3, 3, 3, 1, 0)),
              levels = c("a", "b", "c", "f", "g"))
  y <- c(1, 1.2, 0.9, -1, -0.8, -1.1, 0.1, 0, 0.2, 2)
  m <- tapply(y, g, mean)
  s <- tapply(y, g, function(v) sd(v) / sqrt(length(v)))
  expect_error(ewgroup(m, se = s), "beta_hat must contain only finite.*see cell g\\.")
  ok <- !is.na(m)
  expect_error(ewgroup(m[ok], se = s[ok]), "se must contain finite.*see cell f\\.")
  expect_error(ewgroup(m[ok], s[ok]^2), "Sigma_hat must contain only finite.*see cell f\\.")
  expect_error(ewgroup(c(1, NA, 3, NA), c(1, 1, 1, 1)), "see cells 2, 4\\.")
  expect_error(ewgroup(1:7, c(-1:-6, 1)), "nonnegative; see cells 1, 2, 3, 4, 5, \\.\\.\\.")
  expect_error(ewgroup(rbind(a = 1:2, b = c(NA, 1)), list(diag(2), diag(2))),
               "see cell b\\.")
  expect_error(ewgroup(rbind(a = 1:2, b = 2:1), list(a = diag(2), b = diag(c(1, NA)))),
               "finite values \\(cell b\\)")
})

test_that("covariances that are not representable give clear errors", {
  y <- c(-1.1, -0.95, 0.2, 0.27, 1.3)
  se <- c(0.9, 1.05, 0.95, 1.1, 1)
  base <- coef(ewgroup(y, se = se))
  expect_equal(coef(ewgroup(y * 1e150, se = se * 1e150)) / 1e150, base)
  expect_equal(coef(ewgroup(y * 1e-150, se = se * 1e-150)) / 1e-150, base)
  expect_error(ewgroup(y * 1e160, se = se * 1e160), "se\\^2 / sigma2 is not representable")
  expect_error(ewgroup(y * 1e-170, se = se * 1e-170), "se\\^2 / sigma2 is not representable")
  expect_error(ewgroup(y * 1e-160, se = se * 1e-160),
               "default gamma_grid is not representable")
  expect_error(ewgroup(y * 1e-160, (se * 1e-160)^2),
               "default gamma_grid is not representable")
})

test_that("covariance checks are relative to each matrix's scale", {
  expect_error(ewgroup_gamma(numeric()), "at least one")
  expect_error(ewgroup_gamma(list()), "at least one")
  expect_error(ewgroup_gamma(array(numeric(), c(2, 2, 0))), "nonempty")
  expect_error(ewgroup_gamma(list(diag(2), diag(3))), "2 x 2")
  for (scale in c(1e-16, 1, 1e16)) {
    expect_error(ewgroup_gamma(list(matrix(c(1, 0, 0.1, 1), 2) * scale)), "symmetric")
    expect_error(ewgroup_gamma(list(matrix(c(1, 2, 2, 1), 2) * scale)), "positive semidefinite")
    expect_error(ewgroup_gamma(list(diag(c(1, -1e-12)) * scale)), "positive semidefinite")
    nearly <- matrix(c(1, 1 + 1e-10, 1 + 1e-10, 1), 2) * scale
    fixed <- ewgroup:::normalize_covariances(list(nearly))$matrices[[1]]
    expect_gte(min(eigen(fixed / scale, symmetric = TRUE)$values), -1e-14)
  }
  expect_error(ewgroup(rbind(1:2, 3:4), list(diag(2), matrix(1, 3, 3))), "2 x 2")
  expect_error(ewgroup(rbind(1:2, 3:4), list(diag(2))), "one covariance matrix per row")
})
