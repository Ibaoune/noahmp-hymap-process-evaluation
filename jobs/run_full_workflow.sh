#!/bin/bash
# ==============================================================================
# Orchestrator for the full Noah-MP / HyMAP evaluation workflow on SLURM
#
# Description:
#     Submits the 6 post-processing SLURM jobs covering scripts 01 through 18
#     with strict afterok dependency chaining. Writes strictly to results/ and
#     logs/.
# Inputs:
#     SLURM job scripts in jobs/; optional EVAL_PYTHON environment variable.
# Outputs:
#     Complete evaluation tables, caches, and figures in results/ and logs/.
# Usage:
#     bash jobs/run_full_workflow.sh
# Dependencies:
#     SLURM (sbatch); Conda environment postproc_env.
# Provenance:
#     Adapted from the NoahMP_Morocco simulation repository
#     (tag hydro-eval-sims-v1). See docs/NAMING_MAP.md.
# Author:
#     M. El Aabaribaoune (@um6p)
# Created: 2026-12-08    Last modified: 2026-12-10
# ==============================================================================

set -euo pipefail

REPO_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
cd "$REPO_DIR"
mkdir -p logs results

export EVAL_PYTHON="${EVAL_PYTHON:-}"

J1=$(sbatch --parsable --export=ALL jobs/job_01_hydraulics_and_spinup.slurm)
J2=$(sbatch --parsable --export=ALL jobs/job_02_four_schemes_evaluation.slurm)
J3=$(sbatch --parsable --export=ALL jobs/job_03_reference_and_sensitivity_extracts.slurm)
J4=$(sbatch --parsable --export=ALL --dependency="afterok:${J1}:${J2}:${J3}" jobs/job_04_main_figures_and_tables.slurm)
J5=$(sbatch --parsable --export=ALL --dependency="afterok:${J2}:${J4}" jobs/job_05_process_metrics_and_tradeoffs.slurm)
J6=$(sbatch --parsable --export=ALL --dependency="afterok:${J3}:${J5}" jobs/job_06_sensitivity_evaluation_and_figures.slurm)

echo "Submitted full Noah-MP / HyMAP evaluation workflow (6 jobs):"
echo "  J1 job_01_hydraulics_and_spinup                 = ${J1}"
echo "  J2 job_02_four_schemes_evaluation               = ${J2}"
echo "  J3 job_03_reference_and_sensitivity_extracts    = ${J3}"
echo "  J4 job_04_main_figures_and_tables               = ${J4} (afterok:${J1}:${J2}:${J3})"
echo "  J5 job_05_process_metrics_and_tradeoffs         = ${J5} (afterok:${J2}:${J4})"
echo "  J6 job_06_sensitivity_evaluation_and_figures    = ${J6} (afterok:${J3}:${J5})"
