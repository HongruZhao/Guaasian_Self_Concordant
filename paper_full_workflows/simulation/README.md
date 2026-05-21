# Simulation Full Workflow

Files in this folder:

- `sec_sim_sparse_engine.R`
  The full sparse simulation engine and solver environment.
- `tab_sim_solver_benchmark__fig_solver_benchmark_grid_workflow.R`
  A cleaned workflow script for the fixed-data targeted benchmark used for Table 1 and the metrics behind Figure 2.
- `fig_solver_benchmark_grid_plot_from_metrics.R`
  The clean plotting script for the Figure 2 simulation panels.

This folder intentionally excludes the duplicate Lancelot plotting variant and
the older temporary report-building scripts.

Run with:

```bash
PAPER_WORKERS=9 Rscript paper_full_workflows/simulation/tab_sim_solver_benchmark__fig_solver_benchmark_grid_workflow.R
Rscript paper_full_workflows/simulation/fig_solver_benchmark_grid_plot_from_metrics.R
```
