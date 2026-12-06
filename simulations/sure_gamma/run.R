# Simulations behind the default gamma = "sure".
#
# Compares the final estimates of ewgroup() with gamma = "sure" (the default),
# "sure_min" and "rule" against the cell-by-cell estimates, on the scalar
# designs of the paper's simulations plus two extra designs (homogeneous and
# sparse), for several numbers of cells.
#
# Usage, from this folder:
#   Rscript run.R [reps]
# Writes results.csv (one row per replication) and summary.csv.

args <- commandArgs(TRUE)
source("designs.R")  # copied from the paper's simulations/R/dgp.R
reps <- if (length(args) >= 1) as.integer(args[1]) else 400L
library(ewgroup)

designs <- function(J) {
  base <- make_sim_designs(J = J, G = 4, seed = 20260513,
                           weak_group_half_width = 0.3)
  out <- lapply(base, function(x) x$beta)
  out$homogeneous <- rep(0, J)
  out$sparse <- c(rep(0, J - max(1, J %/% 10)), rep(2, max(1, J %/% 10)))
  out
}

one_rep <- function(beta, m) {
  sim <- simulate_cell_means(beta, m)
  y <- sim$y
  S <- sim$Sigma_hat
  naive <- sum((y - beta)^2)
  sure <- ewgroup(y, S, sigma2 = sim$sigma2, threads = 1)
  path <- sure$sure_path
  sure_min <- ewgroup(y, S, sigma2 = sim$sigma2, threads = 1,
                      gamma = path$gamma[which.min(path$risk_ratio)])
  rule <- ewgroup(y, S, sigma2 = sim$sigma2, threads = 1, gamma = "rule")
  data.frame(
    naive = naive,
    sure = sum((sure$theta - beta)^2),
    sure_min = sum((sure_min$theta - beta)^2),
    rule = sum((rule$theta - beta)^2),
    reported_sure = sure$risk_ratio,
    reported_rule = rule$risk_ratio,
    grid_index = match(sure$gamma, path$gamma)
  )
}

set.seed(20261206)
rows <- list()
for (J in c(12, 20, 40, 80, 160)) {
  for (m in c(20, 80)) {
    for (design in names(designs(J))) {
      beta <- designs(J)[[design]]
      res <- do.call(rbind, replicate(reps, one_rep(beta, m), simplify = FALSE))
      rows[[length(rows) + 1L]] <- cbind(J = J, m = m, design = design,
                                         rep = seq_len(reps), res)
    }
    message("done J = ", J, ", m = ", m)
  }
}
results <- do.call(rbind, rows)
write.csv(results, "results.csv", row.names = FALSE)

# Relative MSE: mean loss divided by the mean loss of the cell-by-cell
# estimates, with a delta-method standard error.
rel <- function(x, n) {
  r <- mean(x) / mean(n)
  se <- sd(x / mean(n) - r * n / mean(n)) / sqrt(length(x))
  c(r, se)
}
summary_rows <- lapply(split(results, list(results$J, results$m, results$design), drop = TRUE),
  function(d) {
    s <- rel(d$sure, d$naive); sm <- rel(d$sure_min, d$naive); r <- rel(d$rule, d$naive)
    data.frame(J = d$J[1], m = d$m[1], design = d$design[1],
               sure = s[1], sure_se = s[2], sure_min = sm[1], rule = r[1],
               reported_sure = mean(d$reported_sure), reported_rule = mean(d$reported_rule))
  })
summary_table <- do.call(rbind, summary_rows)
summary_table <- summary_table[order(summary_table$J, summary_table$m, summary_table$design), ]
write.csv(summary_table, "summary.csv", row.names = FALSE)
print(format(summary_table, digits = 3), row.names = FALSE)
