# The scalar designs of the paper's simulations, copied unchanged from the
# paper's replication code (simulations/R/dgp.R), so that run.R can be run
# from this folder.

# Split J cells into G groups as evenly as possible.
# rep() repeats values; here it repeats each group label the number of times
# needed to assign every cell to one group.
make_group_labels <- function(J, G) {
  if (J < G) {
    stop("J must be at least G.", call. = FALSE)
  }
  counts <- rep(floor(J / G), G)
  remainder <- J %% G
  if (remainder > 0) {
    counts[seq_len(remainder)] <- counts[seq_len(remainder)] + 1
  }
  rep(seq_len(G), counts)
}

# Build the four one-dimensional designs used in the paper.
# A "design" is just a list containing the true cell means beta_j, optional group
# labels, and text labels used in output files and figures.
make_sim_designs <- function(J = 160, G = 4, seed = 20260513,
                             weak_group_half_width = 0.3) {
  if (!is.finite(weak_group_half_width) || weak_group_half_width < 0) {
    stop("weak_group_half_width must be a nonnegative scalar.", call. = FALSE)
  }

  group <- make_group_labels(J, G)

  # seq() creates equally spaced numbers. These are the true group means in the
  # strong and weak grouped designs.
  strong_means <- seq(-1.5, 1.5, length.out = G)
  weak_means <- seq(
    -weak_group_half_width,
    weak_group_half_width,
    length.out = G
  )

  # The idiosyncratic design uses random true means. The next block saves the
  # user's current random-number state before calling set.seed(), then restores
  # it when this function exits. That makes this helper reproducible without
  # unexpectedly changing randomness elsewhere in the script.
  had_seed <- exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)
  old_seed <- if (had_seed) {
    get(".Random.seed", envir = .GlobalEnv, inherits = FALSE)
  } else {
    NULL
  }
  on.exit({
    if (had_seed) {
      assign(".Random.seed", old_seed, envir = .GlobalEnv)
    } else if (exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)) {
      rm(".Random.seed", envir = .GlobalEnv)
    }
  }, add = TRUE)

  # set.seed() makes the random draw repeatable. stats::runif() draws uniformly
  # distributed numbers, here one true mean for each cell.
  set.seed(seed + J)
  idiosyncratic_beta <- stats::runif(J, min = -1.5, max = 1.5)

  list(
    strong_groups = list(
      name = "strong_groups",
      label = "Strong groups",
      beta = strong_means[group],
      group = group,
      exact_groups = TRUE
    ),
    weak_groups = list(
      name = "weak_groups",
      label = "Weak groups",
      beta = weak_means[group],
      group = group,
      exact_groups = TRUE
    ),
    smooth = list(
      name = "smooth",
      label = "Smooth heterogeneity",
      beta = seq(-1.5, 1.5, length.out = J),
      group = rep(NA_integer_, J),
      exact_groups = FALSE
    ),
    idiosyncratic = list(
      name = "idiosyncratic",
      label = "Idiosyncratic heterogeneity",
      beta = idiosyncratic_beta,
      group = rep(NA_integer_, J),
      exact_groups = FALSE
    )
  )
}

# Draw noisy one-dimensional cell means for a given true vector beta.
# Each row of the errors matrix is one cell and each column is one observation
# within that cell.
simulate_cell_means <- function(beta, m) {
  if (!is.numeric(beta) || any(!is.finite(beta))) {
    stop("beta must be a finite numeric vector.", call. = FALSE)
  }
  if (m < 4) {
    stop("m must be at least 4 to form training and validation means.", call. = FALSE)
  }

  J <- length(beta)

  # stats::rnorm() draws standard normal noise. matrix() reshapes the long list
  # of draws into J rows and m columns so each cell has m observations.
  errors <- matrix(stats::rnorm(J * m), nrow = J, ncol = m)

  # rowMeans() averages each row. Adding beta turns average noise into the
  # observed noisy estimate for each cell.
  y <- beta + rowMeans(errors)

  # Split each cell's observations into a training half and a validation half.
  # The k-means benchmark uses these two halves to choose the number of clusters.
  m_train <- floor(m / 2)
  m_validation <- m - m_train
  y_train <- beta + rowMeans(errors[, seq_len(m_train), drop = FALSE])
  y_validation <- beta + rowMeans(
    errors[, m_train + seq_len(m_validation), drop = FALSE]
  )

  # sweep() subtracts the row mean from every entry in that row. The squared
  # residuals estimate how noisy each cell mean is.
  residuals <- sweep(errors, 1, rowMeans(errors), "-")
  sigma2 <- 1 / m
  Sigma_hat <- rowSums(residuals^2) / m

  list(
    y = y,
    y_train = y_train,
    y_validation = y_validation,
    Sigma_hat = pmax(Sigma_hat, .Machine$double.eps),
    sigma2 = sigma2,
    m = m,
    m_train = m_train,
    m_validation = m_validation
  )
}
