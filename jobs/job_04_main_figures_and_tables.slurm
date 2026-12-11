#!/bin/bash
# ==============================================================================
# SLURM job: Main and supplementary figures and synthesis tables
#
# Description:
#     Runs script 10 to compile four-scheme spin-up, WaPOR/ESA CCI/ASCAT/LAI
#     extensions, flood events, Pareto robustness, and all main (fig01-fig12)
#     and supplementary (figS01-figS04) manuscript figures.
# Inputs:
#     Outputs from jobs 01, 02, and 03 in results/, plus read-only simulation
#     and satellite datasets resolved via configs/paths.yaml.
# Outputs:
#     results/main_figures/, results/supplementary_figures/ (and logs/).
# Usage:
#     sbatch jobs/job_04_main_figures_and_tables.slurm
# Dependencies:
#     Conda environment postproc_env; package src/noahmp_hymap_eval.
# Provenance:
#     Adapted from the NoahMP_Morocco simulation repository
#     (tag hydro-eval-sims-v1). See docs/NAMING_MAP.md.
# Author:
#     M. El Aabaribaoune (@um6p)
# Created: 2026-12-08    Last modified: 2026-12-10
# ==============================================================================
#SBATCH --job-name=eval_04_main_figures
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

echo "[$(date -Iseconds)] START eval_04_main_figures | python=$EVAL_PYTHON"
"$EVAL_PYTHON" -B -u scripts/10_main_figures_and_tables.py
rm -rf "$MPLCONFIGDIR" "$XDG_CACHE_HOME"
echo "[$(date -Iseconds)] DONE eval_04_main_figures"
