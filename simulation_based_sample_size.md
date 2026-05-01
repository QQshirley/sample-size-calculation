# Simulation-based sample size (not approximation)

This version estimates sample size by Monte Carlo simulation from a **negative binomial distribution** with a **Gaussian copula** to induce within-subject correlation in a crossover-like setting.

## Design inputs (example)
- Control ABR: 25.1
- True treatment/control ratio: 0.8
- NI margin: 1.25
- Dispersion (`theta`): 1.5
- Follow-up: 24 weeks
- Within-subject correlation: 0.3
- One-sided alpha: 0.05
- Target power: 0.80
- Dropout: 10%

## Method
For each candidate `n`:
1. Simulate paired latent normals with correlation `rho`.
2. Transform to uniforms via `pnorm`.
3. Map uniforms to NB counts in control/treatment periods via `qnbinom(..., size=theta, mu=...)`.
4. Compute paired log difference per subject using continuity correction:
   `d_i = log(Y_ti + 0.5) - log(Y_ci + 0.5)`.
5. Declare NI if upper one-sided bound is below `log(margin)`:
   `mean(d) + z_(1-alpha)*SE < log(margin)`.
6. Power is the proportion of NI rejections over `nsim` simulated trials.
7. Choose smallest `n` with power >= 0.80; inflate for dropout.

## File
- Script: `simulation_based_sample_size.R`

## Run
```bash
Rscript simulation_based_sample_size.R
```

This is the recommended implementation when you want **simulation-based** sizing instead of closed-form approximation.
