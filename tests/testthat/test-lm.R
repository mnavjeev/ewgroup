make_cells <- function(seed = 5) {
  set.seed(seed)
  g <- rep(letters[1:12], each = 15)
  slope <- rep(c(0.5, 1.5), each = 90)
  x <- rnorm(180)
  data.frame(y = 1 + slope * x + rnorm(180), x = x, z = runif(180), g = g)
}

hc0 <- function(y, X) {
  XtXi <- solve(crossprod(X))
  b <- XtXi %*% crossprod(X, y)
  e <- as.numeric(y - X %*% b)
  list(b = as.numeric(b), V = XtXi %*% crossprod(X * e) %*% XtXi)
}

test_that("ewgroup_lm fits OLS with HC0 covariances in each cell", {
  d <- make_cells()
  fit <- ewgroup_lm(y ~ x + z, data = d, group = g, gamma = "rule")
  cells <- split(d, d$g)
  J <- length(cells)
  n <- nrow(d)
  B <- t(vapply(cells, function(s) hc0(s$y, cbind(1, s$x, s$z))$b, numeric(3)))
  V <- lapply(cells, function(s) hc0(s$y, cbind(1, s$x, s$z))$V)
  expect_equal(unname(coef(fit, "naive")), unname(B), tolerance = 1e-10)
  direct <- ewgroup(B, lapply(V, function(v) v / (J / n)), sigma2 = J / n, gamma = "rule")
  expect_equal(unname(coef(fit)), unname(coef(direct)), tolerance = 1e-10)
  expect_equal(fit$sigma2, J / n)
  expect_equal(rownames(coef(fit)), names(cells))
  expect_equal(colnames(coef(fit)), c("(Intercept)", "x", "z"))
  expect_equal(unname(fit$n_cell), rep(15L, 12))
  expect_equal(fit$nobs, 180L)
})

test_that("ewgroup_lm handles cell means, strings, subsets and missing values", {
  d <- make_cells()
  means <- ewgroup_lm(y ~ 1, data = d, group = g)
  expect_equal(unname(coef(means, "naive")[, 1]), as.numeric(tapply(d$y, d$g, mean)))
  expect_identical(coef(ewgroup_lm(y ~ x, data = d, group = "g")),
                   coef(ewgroup_lm(y ~ x, data = d, group = g)))
  sub <- ewgroup_lm(y ~ x, data = d, group = g, subset = g != "a")
  expect_equal(nrow(coef(sub)), 11L)
  d$x[3] <- NA
  d$g[20] <- NA
  miss <- ewgroup_lm(y ~ x, data = d, group = g)
  expect_equal(miss$nobs, 178L)
  noint <- ewgroup_lm(y ~ x - 1, data = d, group = g)
  expect_equal(colnames(coef(noint)), "x")
})

test_that("ewgroup_lm subtracts offsets as lm() does", {
  d <- make_cells()
  fit <- ewgroup_lm(y ~ x + offset(3 * z), data = d, group = g, gamma = "rule")
  plain <- ewgroup_lm(I(y - 3 * z) ~ x, data = d, group = g, gamma = "rule")
  for (cell in unique(d$g)) {
    expect_equal(coef(fit, "naive")[cell, ],
                 coef(lm(y ~ x + offset(3 * z), data = d, subset = g == cell)),
                 tolerance = 1e-10)
  }
  expect_equal(coef(fit), coef(plain), tolerance = 1e-12)
})

test_that("ewgroup_lm explains cells it cannot fit", {
  d <- make_cells()
  expect_error(ewgroup_lm(y ~ x, data = d), "group")
  small <- d[-(2:14), ]
  expect_error(ewgroup_lm(y ~ x, data = small, group = g), "Cell 'a' has 2")
  d$w <- ifelse(d$g == "b", 1, rnorm(nrow(d)))
  expect_error(ewgroup_lm(y ~ w, data = d, group = g),
               "collinear in cell 'b': w is a linear combination.*subset =")
  d$tr <- factor(ifelse(d$g == "c", "A", sample(c("A", "B"), nrow(d), TRUE)))
  expect_error(ewgroup_lm(y ~ x + tr, data = d, group = g),
               "The regressor trB is identically zero in cell 'c'.*subset =")
})

test_that("ewgroup_lm gives clear errors for common mistakes", {
  d <- make_cells()
  d$g <- NULL
  d$school <- rep(1:12, each = 15)
  expect_error(ewgroup_lm(y ~ ., data = d, group = school),
               "The group variable 'school' is also a regressor.*y ~ \\. - school")
  expect_error(ewgroup_lm(y ~ ., data = d, group = "school"), "'school' is also a regressor")
  expect_equal(coef(ewgroup_lm(y ~ . - school, data = d, group = school)),
               coef(ewgroup_lm(y ~ x + z, data = d, group = school)))
  expect_error(ewgroup_lm(y ~ x, data = d, group = "class"),
               'group = "class" is not a column of data.', fixed = TRUE)
  allowed <- "gamma, gamma_grid, threads, return_weights, return_derivative"
  expect_error(ewgroup_lm(y ~ x, data = d, group = school, weights = rep(1, 180)),
               paste0("does not accept weights. .*", allowed))
  expect_error(ewgroup_lm(y ~ x, data = d, group = school, gama = 0.5), "does not accept gama")
  expect_error(ewgroup_lm(y ~ x, data = d, group = school, se = 1), "does not accept se")
  expect_silent(ewgroup_lm(y ~ x, data = d, group = school, gamma = "rule", threads = 1,
                           return_weights = TRUE, return_derivative = TRUE))
})
