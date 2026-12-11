#!/bin/bash
# ==============================================================================
# SLURM job: Targeted ERA5 forcing and drainage-slope sensitivity evaluation
#
# Description:
#     Runs scripts 14 (ERA5 vs IMERG precipitation sensitivity), 15 (Schaake96
#     SLOPE=0.35 drainage sensitivity), and 18 (sensitivity synthesis tables
#     and summary figures).
# Inputs:
#     Reference event/recession windows from job 05 and read-only sensitivity
#     simulation outputs resolved via configs/paths.yaml.
# Outputs:
#     results/sensitivity/{era5_forcing,drainage_slope,summary}/ and logs/.
# Usage:
#     sbatch jobs/job_06_sensitivity_evaluation_and_figures.slurm
# Dependencies:
#     Conda environment postproc_env; package src/noahmp_hymap_eval.
# Provenance:
#     Adapted from the NoahMP_Morocco simulation repository
#     (tag hydro-eval-sims-v1). See docs/NAMING_MAP.md.
# Author:
#     M. El Aabaribaoune (@um6p)
# Created: 2026-12-08    Last modified: 2026-12-10
# ==============================================================================
#SBATCH --job-name=eval_06_sensitivity_eval
#SBATCH --account=empowermed-ahl6xm8o7mg-DEFAULT-CPU
#SBATCH --partition=compute
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --time=01:30:00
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

echo "[$(date -Iseconds)] START eval_06_sensitivity_eval | python=$EVAL_PYTHON"
"$EVAL_PYTHON" -B -u scripts/14_sensitivity_era5_forcing.py --start-year 2014 --end-year 2020
"$EVAL_PYTHON" -B -u scripts/15_sensitivity_drainage_slope_schaake96.py --start-year 2013 --end-year 2020
"$EVAL_PYTHON" -B -u scripts/18_sensitivity_summary_figures.py
rm -rf "$MPLCONFIGDIR" "$XDG_CACHE_HOME"
echo "[$(date -Iseconds)] DONE eval_06_sensitivity_eval"
