#!/bin/bash
# ==============================================================================
# SLURM job: Process-level streamflow, storage, and Pareto tradeoff diagnostics
#
# Description:
#     Runs scripts 11 (streamflow process metrics and routing storage caches),
#     12 (2D spherical GRACE, WaPOR/SMAP/ESA CCI/ASCAT audits, SIMGM 2D budget),
#     and 13 (period-matched Pareto tradeoffs and refined process figures).
# Inputs:
#     Outputs from jobs 02 and 04 in results/, plus read-only simulations and
#     satellite/ABH observations resolved via configs/paths.yaml.
# Outputs:
#     results/process_metrics/ (tables, caches, figures) and logs/.
# Usage:
#     sbatch jobs/job_05_process_metrics_and_tradeoffs.slurm
# Dependencies:
#     Conda environment postproc_env; package src/noahmp_hymap_eval.
# Provenance:
#     Adapted from the NoahMP_Morocco simulation repository
#     (tag hydro-eval-sims-v1). See docs/NAMING_MAP.md.
# Author:
#     M. El Aabaribaoune (@um6p)
# Created: 2026-12-08    Last modified: 2026-12-10
# ==============================================================================
#SBATCH --job-name=eval_05_process_metrics
#SBATCH --account=empowermed-ahl6xm8o7mg-DEFAULT-CPU
#SBATCH --partition=compute
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --time=02:30:00
#SBATCH --output=logs/%x_%j.out
#SBATCH --error=logs/%x_%j.err

set -euo pipefail
REPO_DIR="${SLURM_SUBMIT_DIR:-$(pwd)}"
cd "$REPO_DIR"
mkdir -p logs results

export PYTHONDONTWRITEBYTECODE=1
export MPLCONFIGDIR="${REPO_DIR}/logs/.mplcache_${SLURM_JOB_ID:-local}"
export XDG_CACHE_HOME="${REPO_DIR}/logs/.xdgcache_${SLURM_JOB_ID:-local}"
mkdir -p "$MPLCONFIGDIR" "$XDG_CACHE_HOME"
export PYTHONPATH="${REPO_DIR}/src"

if [[ -z "${EVAL_PYTHON:-}" ]]; then
  if command -v conda >/dev/null 2>&1; then
    EVAL_PYTHON="$(conda info --base)/envs/postproc_env/bin/python"
  elif [[ -n "${CONDA_PREFIX:-}" ]]; then
    EVAL_PYTHON="${CONDA_PREFIX}/bin/python"
  else
    EVAL_PYTHON="$(command -v python3)"
  fi
fi

echo "[$(date -Iseconds)] START eval_05_process_metrics | python=$EVAL_PYTHON"
# Execution order required: script 11 writes routing_sws_monthly_mm_2016_2020.npz read by script 12
"$EVAL_PYTHON" -B -u scripts/11_streamflow_process_metrics.py
"$EVAL_PYTHON" -B -u scripts/12_surface_storage_and_smap_evaluation.py
"$EVAL_PYTHON" -B -u scripts/13_pareto_tradeoffs_figures.py
rm -rf "$MPLCONFIGDIR" "$XDG_CACHE_HOME"
echo "[$(date -Iseconds)] DONE eval_05_process_metrics"
