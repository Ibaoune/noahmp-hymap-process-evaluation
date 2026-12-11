#!/bin/bash
# ==============================================================================
# SLURM job: Reference run evaluation and seasonal sensitivity extractions
#
# Description:
#     Runs scripts 05 (IMERG/MSWEP/ERA5 precipitation spread and historical
#     SIMGM multivariable evaluation), 16 (seasonal basin surface fluxes for
#     sensitivity runs), and 17 (seasonal Upper Sebou streamflow PBIAS).
# Inputs:
#     Read-only simulation outputs, precipitation NetCDFs, and observations via
#     configs/paths.yaml.
# Outputs:
#     results/reference_run/, results/sensitivity/summary/tables/ (and logs/).
# Usage:
#     sbatch jobs/job_03_reference_and_sensitivity_extracts.slurm
# Dependencies:
#     Conda environment postproc_env; package src/noahmp_hymap_eval.
# Provenance:
#     Adapted from the NoahMP_Morocco simulation repository
#     (tag hydro-eval-sims-v1). See docs/NAMING_MAP.md.
# Author:
#     M. El Aabaribaoune (@um6p)
# Created: 2026-12-08    Last modified: 2026-12-10
# ==============================================================================
#SBATCH --job-name=eval_03_ref_and_sens_extract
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
mkdir -p logs results/sensitivity/summary/tables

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

echo "[$(date -Iseconds)] START eval_03_ref_and_sens_extract | python=$EVAL_PYTHON"
"$EVAL_PYTHON" -B -u scripts/05_reference_run_multivariable_evaluation.py
"$EVAL_PYTHON" -B -u scripts/16_sensitivity_seasonal_basin_fluxes.py
"$EVAL_PYTHON" -B -u scripts/17_sensitivity_sebou_seasonal_streamflow.py \
  --out-pbias-csv results/sensitivity/summary/tables/sensitivity_sebou_seasonal_pbias.csv
rm -rf "$MPLCONFIGDIR" "$XDG_CACHE_HOME"
echo "[$(date -Iseconds)] DONE eval_03_ref_and_sens_extract"
