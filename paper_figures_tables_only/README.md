# Paper Figures And Tables Only

This folder contains only the minimal code needed to regenerate the paper's Figures/Tables that
have matching code in the repo.

Included scripts:

- `fig_pen_gauss_1d.R`
- `tab_sim_solver_benchmark.R`
- `fig_solver_benchmark_grid.R`
- `tab_realdata_summary.R`
- `fig_realdata_validation.R`
- `fig_realdata_time.R`

Notebook source:

- `source_notebooks/fig_pen_gauss_1d_local_not_global_original.ipynb`
  This was the source notebook used to recover Figure 1. The final runnable script is
  `fig_pen_gauss_1d.R`, which keeps only the Figure 1 logic and excludes the unrelated
  exploratory notebook cell.

These scripts are intentionally artifact-specific. They do not include model fitting, tuning,
benchmark branches, or report-generation logic that is unrelated to the target Figure/Table.

This folder is self-contained by default:

- `inputs/simulation/solver_targeted_final_metrics_seed20260321.csv`
- `inputs/real_data/ultimate_percival_3method_aggregate_seed20260328.csv`
- `inputs/real_data/ultimate_percival_3method_tune_grid_seed20260328.csv`

LaTeX-ready PNGs:

- `outputs/plot/`
  This directory contains all paper PNGs using the exact filenames referenced by `main.tex`
  under `plot/...`.

Run from the repo root with:

```bash
Rscript paper_figures_tables_only/fig_pen_gauss_1d.R
Rscript paper_figures_tables_only/tab_sim_solver_benchmark.R
Rscript paper_figures_tables_only/fig_solver_benchmark_grid.R
Rscript paper_figures_tables_only/tab_realdata_summary.R
Rscript paper_figures_tables_only/fig_realdata_validation.R
Rscript paper_figures_tables_only/fig_realdata_time.R
```

Optional overrides:

- `PAPER_INPUT_METRICS`
- `PAPER_INPUT_AGGREGATE`
- `PAPER_INPUT_TUNE_GRID`
- `PAPER_OUTPUT_DIR`
- `PAPER_EXAMPLE_SEED`
