# Paper Full Workflows

This folder keeps only the complete code paths needed for the paper's two main empirical sections:

- `simulation/`: full simulation workflow code behind Table 1 and Figure 2
- `real_data/`: full real-data workflow code behind Table 2 and Figures 3-4

The goal here is to keep the full runnable workflows together in one clean place.
If you want the smallest artifact-only scripts for each Figure/Table, use `../paper_figures_tables_only/`.

Run from the repo root with:

```bash
paper_full_workflows/run_paper_full_workflows_9cpu.sh
```

Or run the steps manually:

```bash
Rscript paper_full_workflows/simulation/tab_sim_solver_benchmark__fig_solver_benchmark_grid_workflow.R
Rscript paper_full_workflows/simulation/fig_solver_benchmark_grid_plot_from_metrics.R
Rscript paper_full_workflows/real_data/sec_realdata_workflow.R
```

The 9-CPU runner uses:

- `PAPER_WORKERS=9` for the simulation benchmark
- `SEED_WORKERS=3` and `MRCE_GRID_N_CORES=3` for the real-data workflow
