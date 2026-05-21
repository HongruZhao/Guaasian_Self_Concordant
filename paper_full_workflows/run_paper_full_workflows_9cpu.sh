#!/usr/bin/env bash
set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
LOG_DIR="${PAPER_LOG_DIR:-"${SCRIPT_DIR}/logs"}"
RUN_TAG="${PAPER_RUN_TAG:-"$(date +%Y%m%d_%H%M%S)"}"
LOG_FILE="${LOG_DIR}/paper_full_workflows_9cpu_${RUN_TAG}.log"

mkdir -p "${LOG_DIR}"
exec > >(tee -a "${LOG_FILE}") 2>&1

export PAPER_WORKERS="${PAPER_WORKERS:-9}"
export SEED_WORKERS="${SEED_WORKERS:-3}"
export MRCE_GRID_N_CORES="${MRCE_GRID_N_CORES:-3}"
export OMP_NUM_THREADS="${OMP_NUM_THREADS:-1}"
export OPENBLAS_NUM_THREADS="${OPENBLAS_NUM_THREADS:-1}"
export MKL_NUM_THREADS="${MKL_NUM_THREADS:-1}"
export VECLIB_MAXIMUM_THREADS="${VECLIB_MAXIMUM_THREADS:-1}"

echo "Started paper full workflows at $(date)"
echo "Log file: ${LOG_FILE}"
echo "PAPER_WORKERS=${PAPER_WORKERS}"
echo "SEED_WORKERS=${SEED_WORKERS}"
echo "MRCE_GRID_N_CORES=${MRCE_GRID_N_CORES}"

cd "${SCRIPT_DIR}"

echo
echo "[1/3] Running simulation benchmark for tab:sim_solver_benchmark and fig:solver_benchmark_grid metrics"
Rscript simulation/tab_sim_solver_benchmark__fig_solver_benchmark_grid_workflow.R

echo
echo "[2/3] Rendering fig:solver_benchmark_grid from simulation metrics"
Rscript simulation/fig_solver_benchmark_grid_plot_from_metrics.R

echo
echo "[3/3] Running real-data workflow for tab:realdata_summary, fig:realdata_validation, and fig:realdata_time"
Rscript real_data/sec_realdata_workflow.R

echo
echo "Finished paper full workflows at $(date)"
