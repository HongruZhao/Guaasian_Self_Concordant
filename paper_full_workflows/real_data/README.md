# Ultimate Percival

This is the cleaned final 3-method package for the 77-protein real-data study.

Kept methods:
- `MRCE`
- `Legacy_PG`
- `Aggressive_PG`

Study settings:
- 100 archived seeds from master seed `20260328`
- shared per-mouse `5/5/5` train/validation/test splits
- train-only centering and scaling of `X`
- train-only centering of `Y` for fitting
- validation tuned by `validation_mse` only
- test reporting includes both `test_mse` and `test_cmse`

Run:
```bash
Rscript sec_realdata_workflow.R
```

Useful env vars:
- `RUN_SEED` default `20260328`
- `N_SEEDS` default `100`
- `GRID_SIZE` fixed `7`
- `RATIO_LAMBDA` fixed `1e-5`
- `SEED_WORKERS`
- `MRCE_GRID_N_CORES`

Outputs are written into `outputs_final/`. The canonical per-grid matrix CSV includes only the kept methods and records `validation_mse`, `test_mse`, `fit_elapsed_time_sec`, and the selected grid point.
