# Comparison with `calc_nb_crossover_ni` function

## High-level
Both approaches target sample size for NI on a rate ratio under NB assumptions, but they differ in **variance model**, **pairing/correlation handling**, and **parameter interpretation**.

## Key differences

### 1) Correlation / crossover pairing
- Our earlier scripts explicitly model paired baseline/post measurements using
  \(\mathrm{Var}(D)=V_T+V_C-2\rho\sqrt{V_TV_C}\), with user-controlled \(\rho\).  
- `calc_nb_crossover_ni` does **not** include \(\rho\); it assumes independence-like aggregation via `poisson_part * (1 + 1/k)`.
- Consequence: it cannot do sensitivity to within-patient correlation, and may over/under-estimate n relative to a paired model depending on true correlation.

### 2) Variance formula structure
- Our earlier code uses log-count approximation directly:
  - \(V_C \approx 1/\lambda_C + 1/k\)
  - \(V_T \approx 1/\lambda_T + 1/k\)
  then combines them with correlation.
- `calc_nb_crossover_ni` uses:
  - `poisson_part = 1/lambda_C + 1/lambda_T`
  - `var_log_ratio = poisson_part * (1 + 1/k)`
- These are not algebraically equivalent when \(\lambda_C \neq \lambda_T\), and especially differ because the function scales the Poisson term by `(1 + 1/k)` rather than adding separate NB overdispersion terms per period.

### 3) Alpha parameterization
- Our earlier implementation used NI-equivalent two-sided 0.05 -> one-sided 0.025 via `qnorm(1 - alpha_two_sided/2)`.
- `calc_nb_crossover_ni` takes `alpha` directly as one-sided and defaults to `0.025`, then uses `qnorm(1 - alpha)`.
- These are equivalent **if** you pass `alpha=0.025` and intended NI one-sided 2.5%.

### 4) Time-period default
- Our corrected scripts used 24 weeks as `24/52` years.
- `calc_nb_crossover_ni` defaults `t_period = 0.5` years.
- This small exposure mismatch changes \(\lambda\), variance, and final n slightly.

### 5) Guardrail behavior
- `calc_nb_crossover_ni` includes a useful guard: if expected ratio is not better than the NI margin (`delta <= 0`), it returns infinite sample size with a warning.
- Earlier scripts did not include this explicit check.

### 6) Output style
- Our scripts output either a scalar scenario or a rho sensitivity table.
- `calc_nb_crossover_ni` is wrapped as a reusable function returning a compact list and is easier for repeated scenario calls.

## Practical takeaway
- If you want a **paired/crossover-aware approximation**, keep the \(\rho\)-based variance approach.
- If you want a **quick reusable screening function**, `calc_nb_crossover_ni` is convenient, but add a \(\rho\) term (or document independence assumption) for crossover designs.
