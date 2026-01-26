# Simulate power for a two-arm negative binomial comparison.
#
# Assumes counts follow NB2 with variance = mu + alpha * mu^2.
# Fits a negative binomial GLM with a log link and tests the treatment indicator.

suppressPackageStartupMessages({
  if (!requireNamespace("MASS", quietly = TRUE)) {
    stop("Package 'MASS' is required.")
  }
})

arm_alpha <- function(mean, sd) {
  var <- sd^2
  if (var <= mean) {
    stop("Variance must exceed mean for NB2 parameterization.")
  }
  (var - mean) / (mean^2)
}

sim_power <- function(control_mean, control_sd,
                      treatment_mean, treatment_sd,
                      n_control, n_treatment,
                      sims = 5000,
                      alpha = NULL,
                      seed = 123) {
  control_alpha <- arm_alpha(control_mean, control_sd)
  treatment_alpha <- arm_alpha(treatment_mean, treatment_sd)
  common_alpha <- if (is.null(alpha)) (control_alpha + treatment_alpha) / 2 else alpha

  set.seed(seed)
  rejections <- 0

  for (i in seq_len(sims)) {
    y_control <- MASS::rnegbin(n_control, mu = control_mean, theta = 1 / common_alpha)
    y_treat <- MASS::rnegbin(n_treatment, mu = treatment_mean, theta = 1 / common_alpha)

    y <- c(y_control, y_treat)
    x <- c(rep(0, n_control), rep(1, n_treatment))

    fit <- glm.nb(y ~ x, link = log)
    p_value <- summary(fit)$coefficients["x", "Pr(>|z|)"]

    if (!is.na(p_value) && p_value < 0.05) {
      rejections <- rejections + 1
    }
  }

  list(
    power = rejections / sims,
    control_alpha = control_alpha,
    treatment_alpha = treatment_alpha,
    common_alpha = common_alpha,
    log_rr = log(treatment_mean / control_mean)
  )
}

parse_args <- function() {
  args <- commandArgs(trailingOnly = TRUE)
  defaults <- list(
    control_mean = 18,
    control_sd = 14,
    treatment_mean = 4,
    treatment_sd = 6,
    n_control = 14,
    n_treatment = 28,
    sims = 5000,
    seed = 123,
    alpha = NA_real_
  )

  for (arg in args) {
    if (!grepl("=", arg)) next
    parts <- strsplit(sub("^--", "", arg), "=", fixed = TRUE)[[1]]
    key <- parts[1]
    value <- parts[2]
    if (key %in% names(defaults)) {
      defaults[[key]] <- as.numeric(value)
    }
  }

  defaults
}

main <- function() {
  args <- parse_args()
  alpha <- if (is.na(args$alpha)) NULL else args$alpha

  result <- sim_power(
    control_mean = args$control_mean,
    control_sd = args$control_sd,
    treatment_mean = args$treatment_mean,
    treatment_sd = args$treatment_sd,
    n_control = args$n_control,
    n_treatment = args$n_treatment,
    sims = args$sims,
    alpha = alpha,
    seed = args$seed
  )

  cat("Inputs:\n")
  cat(sprintf("  Control mean/SD: %g / %g\n", args$control_mean, args$control_sd))
  cat(sprintf("  Treatment mean/SD: %g / %g\n", args$treatment_mean, args$treatment_sd))
  cat(sprintf("  Sample sizes: n_control=%d, n_treatment=%d\n", args$n_control, args$n_treatment))
  cat(sprintf("  Control alpha: %.4f\n", result$control_alpha))
  cat(sprintf("  Treatment alpha: %.4f\n", result$treatment_alpha))
  cat(sprintf("  Common alpha: %.4f\n", result$common_alpha))
  cat(sprintf("  Log rate ratio (treat/control): %.4f\n", result$log_rr))
  cat(sprintf("Estimated power (alpha=0.05): %.3f based on %d sims\n", result$power, args$sims))
}

main()
