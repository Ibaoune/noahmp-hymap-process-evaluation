#!/bin/bash
# ==============================================================================
# SLURM job: Routing hydraulic evaluation, spin-up checks, and 2018 pilot Pareto
#
# Description:
#     Runs scripts 01, 02, 03, 04 (for SIMTOP, Schaake96, BATS), and 06 on a
#     single compute node to produce routing hydraulic tables/figures, spin-up
#     convergence gates, and 2018 multi-router Pareto diagnostics.
# Inputs:
#     Read-only simulation outputs and observations resolved via configs/paths.yaml.
# Outputs:
#     results/hydraulics/, results/spinup/, results/multicriteria/ (and logs/).
# Usage:
#     sbatch jobs/job_01_hydraulics_and_spinup.slurm
# Dependencies:
#     Conda environment postproc_env; package src/noahmp_hymap_eval.
# Provenance:
#     Adapted from the NoahMP_Morocco simulation repository
#     (tag hydro-eval-sims-v1). See docs/NAMING_MAP.md.
# Author:
#     M. El Aabaribaoune (@um6p)
# Created: 2026-12-08    Last modified: 2026-12-10
# ==============================================================================
#SBATCH --job-name=eval_01_hydraulics_spinup
#SBATCH --account=empowermed-ahl6xm8o7mg-DEFAULT-CPU
#SBATCH --partition=compute
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --time=00:45:00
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

echo "[$(date -Iseconds)] START eval_01_hydraulics_spinup | python=$EVAL_PYTHON"
"$EVAL_PYTHON" -B -u scripts/01_hydraulic_parameters_provenance.py
"$EVAL_PYTHON" -B -u scripts/02_hydraulic_variants_evaluation.py
"$EVAL_PYTHON" -B -u scripts/03_routing_mass_balance_from_restarts.py
for SCH in R2_SIMTOP R3_SCHAAKE96 R4_BATS; do
  "$EVAL_PYTHON" -B -u scripts/04_spinup_convergence_check.py --scheme "$SCH"
done
"$EVAL_PYTHON" -B -u scripts/06_multicriteria_pareto_pilot_2018.py
rm -rf "$MPLCONFIGDIR" "$XDG_CACHE_HOME"
echo "[$(date -Iseconds)] DONE eval_01_hydraulics_spinup"
