#!/usr/bin/env Rscript

# Template based on the alternative code with NI-correct alpha handling
control_abr <- 25.1
rr_assumed <- 0.8
ni_margin <- 1.10
dispersion <- 1.5
followup_weeks <- 24
alpha_one_sided <- 0.05
power <- 0.80
dropout_rate <- 0.10
rho_values <- c(0, 0.3, 0.5, 0.7)

followup_years <- followup_weeks / 52
treatment_abr <- control_abr * rr_assumed
mu_control <- control_abr * followup_years
mu_treatment <- treatment_abr * followup_years

z_alpha <- qnorm(1 - alpha_one_sided)
z_power <- qnorm(power)
delta <- log(ni_margin) - log(rr_assumed)

var_log_control <- 1/mu_control + 1/dispersion
var_log_treatment <- 1/mu_treatment + 1/dispersion

calc_n <- function(rho) {
  paired_variance <- var_log_treatment + var_log_control -
    2 * rho * sqrt(var_log_treatment * var_log_control)

  n_evaluable <- ((z_alpha + z_power)^2 * paired_variance) / delta^2
  n_evaluable_ceiling <- ceiling(n_evaluable)
  n_with_dropout <- ceiling(n_evaluable_ceiling / (1 - dropout_rate))

  data.frame(
    rho = rho,
    ni_margin = ni_margin,
    rr_assumed = rr_assumed,
    mu_control_24wk = mu_control,
    mu_treatment_24wk = mu_treatment,
    paired_variance = paired_variance,
    delta = delta,
    n_evaluable_raw = n_evaluable,
    n_evaluable = n_evaluable_ceiling,
    n_with_dropout = n_with_dropout
  )
}

sample_size_table <- do.call(rbind, lapply(rho_values, calc_n))
print(sample_size_table)
