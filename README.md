# Negative binomial power calculation

This repo provides a small simulation script to estimate power for a two-arm
negative binomial model using the assumptions from the prompt.

## Model setup

We assume the NB2 variance function:

```
Var(Y) = mu + alpha * mu^2
```

Given a mean `mu` and standard deviation `sd`, the NB2 dispersion is:

```
alpha = (sd^2 - mu) / mu^2
```

The treatment effect is assessed with a negative binomial GLM with a log link
and a single treatment indicator, using a Wald test at the 0.05 level.

## Usage

The script uses the `MASS` package for `glm.nb` and `rnegbin`.

```bash
Rscript nb_power_sim.R --sims=10000
```

You can override inputs via flags (means, SDs, sample sizes, and alpha).
If `--alpha` is omitted, a pooled alpha is used (average of arm-specific
alphas computed from the mean/SD inputs).
