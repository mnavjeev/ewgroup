# Other rules for choosing gamma, compared on the same designs and draws as
# run.R (same seed). For each replication SURE and the loss are computed at
# the 20 grid values and at the rule-of-thumb value. The rules are:
#   sure        the default: smallest gamma within one SE of the minimum
#   sure_min    the minimizer
#   rule        the rule of thumb
#   prefer_rule_Kse  the rule-of-thumb value if its SURE is within K standard
#               errors of the minimum, otherwise the smallest such gamma
# None of the prefer_rule variants was clearly better than the default.
#
# Usage, from this folder:
#   Rscript variants.R [reps]
# Writes variants.csv: mean squared error relative to the cell-by-cell
# estimates, by setting. Uses unexported functions of ewgroup 0.3.0.

library(ewgroup)
source("designs.R")  # copied from the paper's simulations/R/dgp.R
args <- commandArgs(TRUE); reps <- if (length(args)) as.integer(args[1]) else 400L

designs <- function(J) {
  base <- make_sim_designs(J = J, G = 4, seed = 20260513, weak_group_half_width = 0.3)
  out <- lapply(base, function(x) x$beta)
  out$homogeneous <- rep(0, J)
  out$sparse <- c(rep(0, J - max(1, J %/% 10)), rep(2, max(1, J %/% 10)))
  out
}
one_rep <- function(beta, m) {
  sim <- simulate_cell_means(beta, m)
  y <- sim$y; S <- sim$Sigma_hat; s2 <- sim$sigma2; J <- length(y)
  L <- max(S); grid <- ewgroup:::resolve_gamma("sure", NULL, 1L, L)$grid
  g_rule <- 0.2 / L
  cand <- c(grid, g_rule)
  A <- array(S, c(1, 1, J)); N <- s2 * sum(S)
  res <- lapply(cand, function(g) {
    co <- ewgroup:::ewgroup_core_cpp(matrix(y), A, s2, g, TRUE, FALSE, 1L)
    adj <- co$adjustment[, 1]; dj <- vapply(co$jacobian, function(x) x[1, 1], 0)
    a <- co$alpha
    list(t = a * (a * adj^2 + 2 * s2 * S * (dj - 1)) / N,
         loss = sum((y + a * adj - beta)^2))
  })
  Tm <- sapply(res, `[[`, "t"); loss <- sapply(res, `[[`, "loss")
  ratio <- 1 + colSums(Tm)
  pick <- function(idx, k, anchor) {
    b <- idx[which.min(ratio[idx])]
    se <- sapply(idx, function(g) sqrt(J) * sd(Tm[, g] - Tm[, b]))
    ok <- idx[ratio[idx] <= ratio[b] + k * se]
    if (anchor && (21 %in% ok)) return(21)
    ok[which.min(cand[ok])]
  }
  g20 <- 1:20; g21 <- 1:21
  sel <- c(sure = pick(g20, 1, FALSE), sure_min = g20[which.min(ratio[g20])], rule = 21,
           prefer_rule_0.5se = pick(g21, 0.5, TRUE), prefer_rule_1se = pick(g21, 1, TRUE),
           prefer_rule_2se = pick(g21, 2, TRUE))
  c(naive = sum((y - beta)^2), setNames(loss[sel], names(sel)))
}
set.seed(20261206)
rows <- list()
for (J in c(12, 20, 40, 80, 160)) for (m in c(20, 80)) for (design in names(designs(J))) {
  beta <- designs(J)[[design]]
  r <- t(replicate(reps, one_rep(beta, m)))
  rows[[length(rows) + 1]] <- data.frame(J = J, m = m, design = design, r)
  message("J=", J, " m=", m, " ", design)
}
res <- do.call(rbind, rows)

rules <- setdiff(names(res), c("J", "m", "design", "naive"))
out <- aggregate(res[, c("naive", rules)], res[c("J", "m", "design")], mean)
for (k in rules) out[[k]] <- out[[k]] / out$naive
out$naive <- NULL
out <- out[order(out$J, out$m, out$design), ]
write.csv(out, "variants.csv", row.names = FALSE)
print(format(out, digits = 3), row.names = FALSE)
