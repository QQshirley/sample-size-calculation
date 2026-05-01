#!/usr/bin/env Rscript

# Inputs
abr_control <- 25.1
ratio_trt_vs_control <- 0.8
ni_margin <- 1.25
dispersion_theta <- 1.5
followup_years <- 24/52
dropout <- 0.10
alpha_one_sided <- 0.05
power <- 0.80
rho <- 0.30

# Derived means over follow-up
mu0 <- abr_control * followup_years
mu1 <- abr_control * ratio_trt_vs_control * followup_years

# Approximate NB log-rate variances
v0 <- 1 / mu0 + 1 / dispersion_theta
v1 <- 1 / mu1 + 1 / dispersion_theta

# Paired log-ratio variance
var_d <- v0 + v1 - 2 * rho * sqrt(v0 * v1)

# Non-inferiority distance on log scale
Delta <- log(ni_margin) - log(ratio_trt_vs_control)

# One-sided alpha for NI
z_alpha <- qnorm(1 - alpha_one_sided)
z_beta <- qnorm(power)

n_evaluable <- ((z_alpha + z_beta)^2 * var_d) / (Delta^2)
n_evaluable_ceil <- ceiling(n_evaluable)
n_enroll <- ceiling(n_evaluable_ceil / (1 - dropout))

cat(sprintf("mu0 = %.4f\n", mu0))
cat(sprintf("mu1 = %.4f\n", mu1))
cat(sprintf("V0  = %.4f\n", v0))
cat(sprintf("V1  = %.4f\n", v1))
cat(sprintf("Var(D) = %.4f\n", var_d))
cat(sprintf("Delta  = %.4f\n", Delta))
cat(sprintf("n_evaluable (raw) = %.4f\n", n_evaluable))
cat(sprintf("n_evaluable (ceil)= %d\n", n_evaluable_ceil))
cat(sprintf("n_enroll (dropout-adjusted) = %d\n", n_enroll))
