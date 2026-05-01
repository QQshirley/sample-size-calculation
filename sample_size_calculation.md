# Sample size calculation (R-based) for single-arm switch (crossover-like) NI design

## Inputs
- Control (baseline) annualized bleeding rate (ABR): 25.1
- Expected treatment/baseline ABR ratio: 0.8
- Non-inferiority margin on ABR ratio: 1.25
- Negative binomial dispersion parameter (size, \(\theta\)): 1.5
- Follow-up duration: 24 weeks per period
- Dropout rate: 10%
- One-sided alpha (NI): 0.05
- Power: 80%
- Correlation (baseline vs post-baseline): 0.3

## R code
```r
abr_control <- 25.1
ratio_trt_vs_control <- 0.8
ni_margin <- 1.25
dispersion_theta <- 1.5
followup_years <- 24 / 52
dropout <- 0.10
alpha_one_sided <- 0.05
power <- 0.80
rho <- 0.30

mu0 <- abr_control * followup_years
mu1 <- abr_control * ratio_trt_vs_control * followup_years

v0 <- 1 / mu0 + 1 / dispersion_theta
v1 <- 1 / mu1 + 1 / dispersion_theta
var_d <- v0 + v1 - 2 * rho * sqrt(v0 * v1)

Delta <- log(ni_margin) - log(ratio_trt_vs_control)
z_alpha <- qnorm(1 - alpha_one_sided)
z_beta <- qnorm(power)

n_evaluable <- ((z_alpha + z_beta)^2 * var_d) / (Delta^2)
n_evaluable_ceil <- ceiling(n_evaluable)
n_enroll <- ceiling(n_evaluable_ceil / (1 - dropout))

list(mu0 = mu0, mu1 = mu1, v0 = v0, v1 = v1, var_d = var_d,
     Delta = Delta, n_evaluable = n_evaluable,
     n_evaluable_ceil = n_evaluable_ceil, n_enroll = n_enroll)
```

## Numerical results
Using the above equations:
- \(\mu_0 = 25.1\times24/52 = 11.5846\)
- \(\mu_1 = 11.5846\times0.8 = 9.2677\)
- \(V_0 = 1/\mu_0 + 1/\theta = 0.7530\)
- \(V_1 = 1/\mu_1 + 1/\theta = 0.7746\)
- \(\mathrm{Var}(D) = V_0 + V_1 - 2\rho\sqrt{V_0V_1} = 1.0693\)
- \(\Delta = \log(1.25)-\log(0.8)=0.4463\)
- \(n_{\text{evaluable}} = 33.19 \Rightarrow 34\)
- Dropout-adjusted enrollment: \(\lceil 34 / 0.9 \rceil = 38\)

## Final answer
- **Required evaluable sample size: 34**
- **Target enrollment with 10% dropout: 38**

## Note
This is an approximate paired log-rate-ratio method under a negative-binomial assumption. A simulation or mixed-effects NB model can be used for a more exact design-stage estimate.
