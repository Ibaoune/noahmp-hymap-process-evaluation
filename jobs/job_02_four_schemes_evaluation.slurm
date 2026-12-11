#!/bin/bash
# ==============================================================================
# SLURM job: Four-scheme 2016-2020 surface budget, streamflow, and selection
#
# Description:
#     Runs scripts 07, 08, and 09 to compute 2016-2020 water budgets, satellite
#     multivariable diagnostics (GLEAM, SMAP, GRACE), 10-station streamflow
#     metrics across both routers, and multi-criteria Pareto dominance.
# Inputs:
#     Read-only simulation outputs and observations resolved via configs/paths.yaml.
# Outputs:
#     results/four_schemes/, results/multicriteria/ (and logs/).
# Usage:
#     sbatch jobs/job_02_four_schemes_evaluation.slurm
# Dependencies:
#     Conda environment postproc_env; package src/noahmp_hymap_eval.
# Provenance:
#     Adapted from the NoahMP_Morocco simulation repository
#     (tag hydro-eval-sims-v1). See docs/NAMING_MAP.md.
# Author:
#     M. El Aabaribaoune (@um6p)
# Created: 2026-12-08    Last modified: 2026-12-10
# ==============================================================================
#SBATCH --job-name=eval_02_four_schemes
#SBATCH --account=empowermed-ahl6xm8o7mg-DEFAULT-CPU
#SBATCH --partition=compute
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --time=03:30:00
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

echo "[$(date -Iseconds)] START eval_02_four_schemes | python=$EVAL_PYTHON"
"$EVAL_PYTHON" -B -u scripts/07_surface_water_budget_four_schemes.py
"$EVAL_PYTHON" -B -u scripts/08_streamflow_metrics_four_schemes.py
"$EVAL_PYTHON" -B -u scripts/09_multicriteria_selection_2016_2020.py
rm -rf "$MPLCONFIGDIR" "$XDG_CACHE_HOME"
echo "[$(date -Iseconds)] DONE eval_02_four_schemes"
