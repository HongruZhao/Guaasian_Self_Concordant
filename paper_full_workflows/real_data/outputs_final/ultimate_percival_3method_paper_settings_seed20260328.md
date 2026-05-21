# Ultimate Percival 3-Method Real-Data Study

This note is the canonical computation summary for the final 3-method real-data analysis package. It is intended as context for GPT-5.4 when drafting the real-data analysis section in the paper.

## Study Design

- Dataset: `Data_Cortex_Nuclear.xls` copied into `ultimate_percival/data/`.
- Responses: the 77 protein measurements.
- Predictors: `Genotype`, `Treatment`, and `Behavior`, expanded by `model.matrix(~ Genotype + Treatment + Behavior - 1)`.
- Methods kept in the final package: `MRCE`, `Legacy_PG`, `Aggressive_PG`.
- Seeds: 100 deterministic derived seeds from master seed `20260328`.
- Split rule: per mouse, exactly `5/5/5` rows for train/validation/test.
- Tuning rule: validation MSE only.
- Test metrics reported: test MSE and test CMSE.

## Preprocessing

- Training predictors are centered and scaled using training-only statistics.
- Let `xbar_train` be the training predictor mean and `D_x = diag(sd_train)` the training predictor scaling matrix.
- Working-scale training predictors are
  `X_train_work = (X_train_raw - 1 xbar_train) D_x^{-1}`.
- Training responses are centered only:
  `Y_train_work = Y_train_raw - 1 ybar_train`.
- Validation and test evaluation use raw `X` and raw `Y`.

## Tuning Grid

- Grid size: `7 x 7`.
- Ratio: `lambda_min = lambda_max * 1e-5` on both axes.
- For every seed and method, 49 models are fit and scored on the validation split.

## Axis Mapping Verified From Code

- In `fit_mrce_single_original()`, the MRCE package call uses `lam1 = lambda_omega` and `lam2 = lambda_primary`, so for MRCE the primary penalty is the `beta` penalty.
- In `fit_scr_single_sparse()`, the SCR solver is called with `lambda_primary` and `lambda_omega`, and the SCR natural-parameter block is `gamma`, so for the SCR methods the primary penalty is the `gamma` penalty.
- In the plotting helper, the heatmap always maps x to `lambda_omega`, and y to `lambda_primary`.
- Therefore, the correct plot labels are:
  - MRCE: x-axis `lambda_Omega`, y-axis `lambda_beta`
  - Legacy_PG and Aggressive_PG: x-axis `lambda_Omega`, y-axis `lambda_gamma`

## Metric Definitions

### Validation/Test MSE

- Raw-scale prediction mean:
  `Y_hat = 1 alpha_raw + X_raw beta_raw`.
- MSE on a split with `n` rows and `q` responses:
  `MSE = ||Y_raw - Y_hat||_F^2 / (n q)`.

### Conditional Mean and CMSE

- Define the raw natural-form intercept
  `eta0_hat = (ybar_train - xbar_train beta_raw) Omega_hat = alpha_raw Omega_hat`.
- For SCR methods, `gamma_raw = D_x^{-1} gamma_hat`.
- For MRCE, `beta_raw` is estimated directly and `gamma_raw = beta_raw Omega_hat`.
- The conditional mean for response `j` is
  `mu_cond[i, j] = (eta0_hat[j] + x_i^T gamma_raw[, j] - sum_{l != j} Omega_hat[j, l] Y_raw[i, l]) / Omega_hat[j, j]`.
- CMSE is
  `CMSE = (1 / (n q)) sum_i sum_j (Y_raw[i, j] - mu_cond[i, j])^2`.

## Solver Settings

- MRCE uses the original package settings used in the final runner:
  - `cov.tol = 1e-4`
  - `cov.maxit = 1000`
  - `maxit.out = 1000`
  - `maxit.in = 1000`
  - `tol.out = 1e-8`
  - `tol.in = 1e-8`
  - `eps = 1e-5`
  - `standardize = FALSE`
  - `silent = TRUE`
- `Legacy_PG` uses `outer_maxit = 5000`, `min_iter = 10`, `solver_tol = 1e-4`, and the legacy/full Omega inner-iteration budget.
- `Aggressive_PG` uses the same outer settings, but `omega_maxit = 1` for the Omega proximal inner step.
- Both PG methods use sparse Omega output in the final package.

## Paper-Facing Figures

- The concise HTML/PDF use only seed `390640` paper-facing figures.
- Validation-MSE PNG: one row with MRCE, Legacy_PG, and Aggressive_PG, plus a stacked right-side legend column. MRCE uses red/white; PG uses blue/white; validation panels keep the red selected-model marker.
- Elapsed-time PNGs: four files total, namely MRCE legend, MRCE plot, PG legend, and the two-panel PG row. No elapsed-time panel uses a red selected-model marker.

## Final 100-Seed Summary

- `MRCE`: validation MSE  (), test MSE  (), test CMSE  (), elapsed time  sec.
- `Legacy_PG`: validation MSE  (), test MSE  (), test CMSE  (), elapsed time  sec.
- `Aggressive_PG`: validation MSE  (), test MSE  (), test CMSE  (), elapsed time  sec.

## PNG Files

- `ultimate_percival_3method_seed390640_validation_mse_row.png`
  Paper-facing combined validation-MSE PNG for seed 390640. Left-to-right plots are MRCE, Legacy_PG, and Aggressive_PG. The right-side legend column stacks the MRCE red/white legend above the shared PG blue/white legend. Red markers show the selected validation-MSE model.
- `ultimate_percival_3method_seed390640_fit_elapsed_time_mrce_legend.png`
  Paper-facing standalone MRCE elapsed-time legend PNG using the red/white color scale.
- `ultimate_percival_3method_seed390640_fit_elapsed_time_mrce_plot.png`
  Paper-facing standalone MRCE elapsed-time heatmap PNG using the red/white color scale and no red marker.
- `ultimate_percival_3method_seed390640_fit_elapsed_time_pg_legend.png`
  Paper-facing standalone PG elapsed-time legend PNG using the shared blue/white color scale.
- `ultimate_percival_3method_seed390640_fit_elapsed_time_pg_row.png`
  Paper-facing combined PG elapsed-time PNG for seed 390640. Left-to-right plots are Legacy_PG and Aggressive_PG. No red markers are shown.

## Main Output Files

- HTML report: `ultimate_percival_3method_report_seed20260328.html`
- PDF report: `ultimate_percival_3method_report_seed20260328.pdf`
- Aggregate CSV: `ultimate_percival_3method_aggregate_seed20260328.csv`
- Summary CSV: `ultimate_percival_3method_summary_seed20260328.csv`
- Full tuning-grid CSV: `ultimate_percival_3method_tune_grid_seed20260328.csv`
- Histogram PNG: `ultimate_percival_3method_test_cmse_histogram_seed20260328.png`
- Histogram HTML: `ultimate_percival_3method_test_cmse_histogram_seed20260328.html`

## Notes For GPT-5.4

- Do not say tuning was performed by CMSE; it was validation-MSE only.
- Do not say the report heatmaps are 100-seed averages; the concise report figures use only seed 390640.
- When discussing axes, state that x is `lambda_Omega`; y is `lambda_beta` for MRCE and `lambda_gamma` for the SCR methods.
