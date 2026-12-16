#!/bin/bash
# ==============================================================================
# SLURM job: Build and audit the Augusto Getirana HyMAP review package
#
# Description:
#     Executes scripts/21_review_package.py on a single compute node to
#     regenerate all shareable (ABH-free) and internal figures, tables, PDFs,
#     MANIFEST.tsv, and automated privacy/naming checks.
# Inputs:
#     Validated Hydro-eval results, LDT hydraulic parameters, native HyMAP
#     binaries, 2018 routing/remap outputs, and docs/review_augusto/* resolved
#     via configs/paths.yaml.
# Outputs:
#     results/review_augusto/shareable/{augusto_hymap_review_shareable.pdf,figures/*,tables/*}
#     results/review_augusto/internal/{augusto_hymap_review_internal.pdf,figures/*,tables/*}
#     results/review_augusto/MANIFEST.tsv
# Usage:
#     sbatch jobs/job_07_augusto_review_dossier.slurm
# Dependencies:
#     Conda environment postproc_env; pandoc; weasyprint;
#     package src/noahmp_hymap_eval.
# Provenance:
#     Standalone post-processing in noahmp-hymap-process-evaluation.
# Author:
#     M. El Aabaribaoune (@um6p)
# Created: 2026-12-15    Last modified: 2026-12-16
# ==============================================================================
#SBATCH --job-name=augusto_review_dossier
#SBATCH --account=empowermed-ahl6xm8o7mg-DEFAULT-CPU
#SBATCH --partition=compute
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --time=00:25:00
#SBATCH --output=logs/%x_%j.out
#SBATCH --error=logs/%x_%j.err

set -euo pipefail
REPO_DIR="${SLURM_SUBMIT_DIR:-$(pwd)}"
cd "$REPO_DIR"
mkdir -p logs results/review_augusto

TMP_BASE="${REPO_DIR}/../../_transition/tmp/augusto_pkg_${SLURM_JOB_ID:-local}"
export PYTHONDONTWRITEBYTECODE=1
export TMPDIR="${TMP_BASE}/tmp"
export MPLCONFIGDIR="${TMP_BASE}/mpl"
export XDG_CACHE_HOME="${TMP_BASE}/xdg"
mkdir -p "$TMPDIR" "$MPLCONFIGDIR" "$XDG_CACHE_HOME"
export PYTHONPATH="${REPO_DIR}/src"

if [[ -z "${EVAL_PYTHON:-}" ]]; then
  if [[ -x "${HOME}/.conda/envs/postproc_env/bin/python" ]]; then
    EVAL_PYTHON="${HOME}/.conda/envs/postproc_env/bin/python"
  elif command -v conda >/dev/null 2>&1 && [[ -x "$(conda info --base)/envs/postproc_env/bin/python" ]]; then
    EVAL_PYTHON="$(conda info --base)/envs/postproc_env/bin/python"
  else
    EVAL_PYTHON="$(command -v python3)"
  fi
fi

echo "[$(date -Iseconds)] START augusto_review_dossier | python=$EVAL_PYTHON"
"$EVAL_PYTHON" -B -u scripts/21_review_package.py
rm -rf "$TMP_BASE"
echo "[$(date -Iseconds)] DONE augusto_review_dossier"
