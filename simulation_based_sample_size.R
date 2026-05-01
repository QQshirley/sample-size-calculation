#!/usr/bin/env Rscript

# Simulation-based NI sample size for paired/crossover-like NB endpoint
# Uses a Gaussian copula to induce within-subject correlation between periods,
# with NB margins defined by (mu, size=theta).

suppressWarnings({
  if (!requireNamespace("MASS", quietly = TRUE)) {
    stop("Package 'MASS' is required.")
  }
})

simulate_power <- function(n,
                           control_abr = 25.1,
                           rr_true = 0.8,
                           ni_margin = 1.25,
                           theta = 1.5,
                           followup_weeks = 24,
                           rho = 0.3,
                           alpha_one_sided = 0.05,
                           nsim = 2000,
                           seed = 1) {
  set.seed(seed + n)

  t_years <- followup_weeks / 52
  mu_c <- control_abr * t_years
  mu_t <- control_abr * rr_true * t_years

  z_alpha <- qnorm(1 - alpha_one_sided)
  log_margin <- log(ni_margin)

  Sigma <- matrix(c(1, rho, rho, 1), 2, 2)

  reject <- logical(nsim)

  for (i in seq_len(nsim)) {
    z <- MASS::mvrnorm(n = n, mu = c(0, 0), Sigma = Sigma)
    u1 <- pnorm(z[, 1])
    u2 <- pnorm(z[, 2])

    y_c <- qnbinom(u1, size = theta, mu = mu_c)
    y_t <- qnbinom(u2, size = theta, mu = mu_t)

    # continuity correction for log
    d <- log(y_t + 0.5) - log(y_c + 0.5)
    dbar <- mean(d)
    se <- sd(d) / sqrt(n)

    # NI if upper one-sided CI bound is below log(margin)
    reject[i] <- (dbar + z_alpha * se) < log_margin
  }

  mean(reject)
}

find_n_sim <- function(power_target = 0.80,
                       dropout = 0.10,
                       n_min = 10,
                       n_max = 400,
                       step = 2,
                       ...) {
  grid <- seq(n_min, n_max, by = step)
  pw <- sapply(grid, function(n) simulate_power(n = n, ...))

  idx <- which(pw >= power_target)[1]
  if (is.na(idx)) stop("Did not reach target power; increase n_max.")

  n_eval <- grid[idx]
  n_enroll <- ceiling(n_eval / (1 - dropout))

  list(
    n_evaluable = n_eval,
    n_enroll = n_enroll,
    power_at_n = pw[idx],
    grid = data.frame(n = grid, power = pw)
  )
}

# Example matching requested scenario
res <- find_n_sim(
  power_target = 0.80,
  dropout = 0.10,
  control_abr = 25.1,
  rr_true = 0.8,
  ni_margin = 1.25,
  theta = 1.5,
  followup_weeks = 24,
  rho = 0.3,
  alpha_one_sided = 0.05,
  nsim = 2000,
  seed = 2026
)

print(res$n_evaluable)
print(res$n_enroll)
print(res$power_at_n)
print(head(res$grid, 10))
