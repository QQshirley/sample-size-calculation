# Differences between current code and the alternative code

## 1) Non-inferiority margin differs (major impact)
- Current code (`sample_size_calculation.R`) uses `ni_margin <- 1.25`.
- Alternative code uses `ni_margin <- 1.10`.
- A tighter margin (1.10) makes `delta = log(ni_margin) - log(rr_assumed)` smaller and therefore increases required sample size.

## 2) Alpha handling for NI differs
- Current code uses `z_alpha <- qnorm(1 - alpha_two_sided / 2)`.
- Alternative code uses `z_alpha <- qnorm(1 - alpha_two_sided)`.
- For NI with one-sided alpha 0.025 corresponding to two-sided 0.05, equivalent coding is typically:
  - either set `alpha_one_sided <- 0.025` and use `qnorm(1 - alpha_one_sided)`, or
  - set `alpha_two_sided <- 0.05` and use `qnorm(1 - alpha_two_sided/2)`.
- So the current code is aligned with one-sided 0.025 NI. The alternative code as written with `alpha_two_sided <- 0.05` effectively uses one-sided 0.05 (less conservative), which lowers n.

## 3) Correlation handling scope differs
- Current code computes for one fixed value (`rho <- 0.30`).
- Alternative code evaluates sensitivity over `rho_values <- c(0, 0.3, 0.5, 0.7)` and returns a table.
- This is a useful extension because paired-design sample size can change materially with assumed within-patient correlation.

## 4) Output style differs
- Current code prints scalar intermediate values and final n for a single scenario.
- Alternative code returns a structured `data.frame` with all intermediate fields for each rho.

## 5) Mathematical core is otherwise the same
Both use the same approximation:
- `Var(log Y) ≈ 1/mu + 1/k` for negative binomial counts.
- `Var(log Y_T - log Y_C) = Var_T + Var_C - 2*rho*sqrt(Var_T*Var_C)`.
- `n = ((z_alpha + z_power)^2 * paired_variance) / delta^2`.

## 6) Practical interpretation
- Your alternative code combines one stricter NI margin (`1.10`) with a less conservative alpha handling (`qnorm(1-0.05)` instead of NI one-sided 0.025), so directionally:
  - tighter NI margin pushes n up,
  - less conservative alpha pushes n down,
  - net effect depends on which dominates (usually tighter NI margin dominates and increases n).

