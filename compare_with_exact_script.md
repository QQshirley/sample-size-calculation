# Comparison with the provided "exact" crossover NB script

## Bottom line
Your provided script is a **full simulation framework** with richer modeling options (grid search over `n`, multiple `theta`, optional `glmmTMB` mixed-model analysis), while our `simulation_based_sample_size.R` is a **lean, single-scenario NI sample-size finder**.

## Key differences

1. **Objective and hypothesis type**
- Our script is explicitly **non-inferiority**: rejects when upper one-sided bound of log ratio is below `log(margin)`.  
- Your script’s primary branch uses **two-sided superiority-style p-values** (`p < 0.05`) from paired t-test or model Wald test.
- Implication: your script is not NI-aligned unless the analysis rule is changed to NI decision logic.

2. **Design parameterization**
- Our script uses ABR inputs + follow-up (`followup_weeks`) and converts to period means.
- Your script directly inputs period means (`mu_T`, `mu_C`) and explores two dispersion values (`theta = 0.5, 0.38`).
- Both are valid; ours is tuned to the user’s ABR-based protocol inputs.

3. **Analysis model per simulated trial**
- Our script: paired log-difference with continuity correction and one-sided NI rule.
- Your script: paired t-test on log counts in the main path; optional `glmmTMB` NB mixed model in an additional section.
- The mixed-model path is statistically closer to a model-based NB analysis plan than paired t-test.

4. **Complexity and dependencies**
- Our script requires only `MASS`.
- Your script requires several packages (`geepack`, `MASS`, `dplyr`, `parallel`, optionally `ggplot2`, `glmmTMB`, `tidyr`) and is heavier operationally.

5. **Search strategy**
- Our script automatically finds the smallest `n` meeting target power via a simple grid search (`find_n_sim`).
- Your script stores power curves, interpolates required `n`, and can stop early when power exceeds target.

6. **Correlation modeling**
- Both use Gaussian copula + `qnbinom` to induce dependence between period counts.
- Both therefore simulate **count correlation**, not directly correlation of log-count differences.

## Which is better for your NI use case?
- For your current NI question (ABR ratio margin-based), our script is better aligned because NI decision logic is built in.
- For publication-grade operating-characteristic work, your broader script is stronger once NI decision logic is implemented in the analysis step (especially if using `glmmTMB` model-based testing).

## Recommended merge of strengths
1. Keep our NI decision framework and ABR parameterization.
2. Add your multi-theta grid/power-curve outputs.
3. Add optional `glmmTMB` NI analysis (estimate treatment log-rate ratio and test vs `log(margin)`).
4. Report Monte Carlo uncertainty (`SE`) around estimated power.
