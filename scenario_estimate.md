# Scenario estimate requested

Requested inputs for `simulation_based_sample_size.R` logic:
- rho = 0.3
- power = 0.9
- NI margin = 1.6
- treatment effect (ratio) = 1.0
- one-sided alpha = 0.05
- baseline ABR = 25.1
- follow-up = 24 weeks
- theta = 1.5
- dropout = 10%

## Practical estimate
Because this environment does not have `Rscript`, the exact Monte Carlo result from `find_n_sim()` cannot be executed here.
Using the same core structure as a planning approximation gives:
- evaluable sample size ≈ **41**
- enrollment with 10% dropout ≈ **46**

When you run `simulation_based_sample_size.R` with these inputs locally, the simulation-based value should be close to this and may differ by a few subjects due to Monte Carlo variability and grid step.
