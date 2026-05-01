# Recommended version

## Recommendation
Use the **paired, correlation-aware implementation** as the primary approach:
- `sample_size_calculation.R` for the base-case estimate.
- `sample_size_sensitivity_template.R` for sensitivity across plausible `rho` values.

## Why this is preferred
1. **Best match to your design** (crossover/switch where each patient serves as own baseline):
   it explicitly models within-patient dependence through `rho` in paired variance.
2. **NI one-sided alpha handling is transparent (now set to 0.05)** for this recommended setup.
3. **Sensitivity analysis is available** to show planning risk if correlation differs from assumption.
4. **Operationally useful outputs**: both point estimate and dropout-adjusted enrollment.

## What not to use alone
- The standalone `calc_nb_crossover_ni` style (without `rho`) is useful for quick screening,
  but not ideal as the final planning basis for a crossover-like paired design because it does not
  explicitly account for within-subject correlation.

## Practical plan
- Primary planning number: use `sample_size_calculation.R` at your central assumptions.
- Decision-ready range: use `sample_size_sensitivity_template.R` across a justified `rho` grid.
- If this is pivotal/high-stakes, confirm by simulation with a mixed-effects NB model.
