# noahmp-hymap-process-evaluation

Reproducible, process-based hydrological evaluation of the four **Noah-MP v4.0.1** runoff and groundwater schemes (`SIMGM`, `SIMTOP`, `Schaake96`, `BATS`) coupled offline to **HyMAP-2** (`linres=0`) and **HyMAP-3** (`kinematic wave`, `floodplain dynamics=1`) over northern Morocco (`0.05°`, `2016–2020`), complemented by targeted **ERA5 hourly precipitation forcing** (`2014–2020`) and **Schaake96 subsurface drainage slope** (`SLOPE = 0.35`, `2013–2020`) sensitivity experiments.

> **Status:** All multi-year and targeted sensitivity evaluations completed (HyMAP-3 `Faster` retired). Private repository.

## Simulation Provenance

All LIS/Noah-MP/HyMAP simulation outputs, LDT parameter files, meteorological forcings, satellite products, and station observations remain **read-only** inside the companion simulation repository `NoahMP_Morocco`:
- Branch: `hydro-ref-hymap3`
- Reference tag: `hydro-eval-sims-v1`

No simulation data are duplicated or modified in `NoahMP_Morocco`. All generated tables, caches, figures, and SLURM logs stay strictly confined inside `results/` and `logs/` (git-ignored). See [docs/NAMING_MAP.md](docs/NAMING_MAP.md) for the complete mapping between functional workflow paths and simulation folders.

## Hydrometric Data Privacy (ABH)

Per [docs/data_privacy_abh_policy.md](docs/data_privacy_abh_policy.md), **no observed ABH streamflow data** (daily/monthly series, means, peaks, volumes, observed recession constants, zero-flow day counts, invertible `Qsim/PBIAS` pairs, or gauge hydrographs) are tracked in git. Legacy reports citing observed ABH statistics remain outside this repository and are blocked by `.gitignore`.

## Process-Based Evaluation Workflow

The analysis is organized sequentially by evaluated hydrological process:

| Stage | Process evaluated | Scripts | Output directory (`results/`) |
|---|---|---|---|
| **1. Routing hydraulics** | LDT parameter provenance, 5-cell channel–floodplain diagnostics, 2018 hydraulic variants (`FP0`, `FP1`, `RivHgt`, `RivMan`, `Local Inertia`), restart-based mass balance | `01`, `02`, `03` | `hydraulics/` |
| **2. Spin-up stability** | 11-year spin-up (`2005–2015`) convergence gates for `SIMTOP`, `Schaake96`, and `BATS` | `04` | `spinup/` |
| **3. Precipitation & reference run** | Inter-product precipitation spread (`IMERG`, `MSWEP`, `ERA5`) and 2016–2020 historical `SIMGM` multivariable/streamflow evaluation | `05` | `reference_run/` |
| **4. Four-scheme surface & streamflow** | 2016–2020 water budgets (instantaneous restarts), active vs frozen states, `GLEAM`/`SMAP`/`GRACE`, and 10-station streamflow across both routers | `07`, `08` | `four_schemes/` |
| **5. Multi-criteria selection** | 2018 pilot multi-router Pareto analysis and 2016–2020 four-scheme Pareto dominance | `06`, `09` | `multicriteria/` |
| **6. Main & supplementary synthesis** | Multi-year synthesis tables (`WaPOR`, `ESA CCI`, `ASCAT`, `Copernicus LAI`, flood events, Pareto robustness) and manuscript figures (`fig01–fig12`, `figS01–figS04`) | `10` | `main_figures/`, `supplementary_figures/` |
| **7. Process-level diagnostics & tradeoffs** | Strict zero-flow low flows, exhaustive recession taxonomy, extended non-overlapping flood windows, exact 2D spherical `GRACE` + routing storage, period-matched Pareto tradeoffs, and refined figures (`figS05`) | `11`, `12`, `13` | `process_metrics/` |
| **8. Targeted sensitivities** | Hourly `ERA5` vs `IMERG` forcing sensitivity (`BATS`, `Schaake96`), `Schaake96 SLOPE=0.35` drainage sensitivity, seasonal basin fluxes, Upper Sebou seasonal PBIAS, and summary figures | `14`, `15`, `16`, `17`, `18` | `sensitivity/` |
| **9. Reproducibility check** | Automated numerical (`<= 1e-6`) and visual check against `data/reference/validation_baseline/` (copied from `NoahMP_Morocco` tag `hydro-eval-sims-v1`) via `docs/NAMING_MAP.md` | `99` | `reproducibility_check_*.csv` |

## Script Inventory

| Script | Role |
|---|---|
| `scripts/01_hydraulic_parameters_provenance.py` | LDT vs native HyMAP binary parameter provenance, longitudinal profiles, and 5-cell diagnostic |
| `scripts/02_hydraulic_variants_evaluation.py` | 2018 evaluation of HyMAP-3 hydraulic variants vs HyMAP-2 L0 (mass balance, storage, 8 stations) |
| `scripts/03_routing_mass_balance_from_restarts.py` | Instantaneous restart-based 2018 routing mass balance and negative-flow classification |
| `scripts/04_spinup_convergence_check.py` | 2005–2015 spin-up stability diagnostics and pass/fail gate JSONs (`--scheme`) |
| `scripts/05_reference_run_multivariable_evaluation.py` | Multi-product precipitation comparison (`IMERG`/`MSWEP`/`ERA5`) and 2016–2020 `SIMGM` baseline evaluation |
| `scripts/06_multicriteria_pareto_pilot_2018.py` | 2018 pilot multi-criteria matrix and Pareto dominance across routing configurations |
| `scripts/07_surface_water_budget_four_schemes.py` | 2016–2020 surface water budget, active vs frozen states, `GLEAM`, `SMAP` (D8), `GRACE`, and `LAI` |
| `scripts/08_streamflow_metrics_four_schemes.py` | 2016–2020 streamflow metrics across 10 gauges, flood thresholds, low flows, FDC, and recessions |
| `scripts/09_multicriteria_selection_2016_2020.py` | 2016–2020 four-scheme multi-criteria matrix and Pareto dominance across both routers |
| `scripts/10_main_figures_and_tables.py` | Spin-up comparison, `WaPOR`/`ESA CCI`/`ASCAT`/`LAI` extensions, floods, Pareto robustness, and `fig01–fig12`, `figS01–figS04` |
| `scripts/11_streamflow_process_metrics.py` | Strict zero-flow low flows, exhaustive recession taxonomy, extended non-overlapping flood windows, routing caches |
| `scripts/12_surface_storage_and_smap_evaluation.py` | 2D spherical `GRACE` (+ routing SWS), `WaPOR` mask audit, period-matched `SMAP`, `ESA CCI`/`ASCAT` flags, 2D `SIMGM` budget |
| `scripts/13_pareto_tradeoffs_figures.py` | Period-matched Pareto robustness, before/after comparison table, and refined tradeoff/diagnostic figures (`figS05`) |
| `scripts/14_sensitivity_era5_forcing.py` | Hourly `ERA5` vs `IMERG` forcing sensitivity evaluation (`BATS`, `Schaake96`, `2014–2020`) |
| `scripts/15_sensitivity_drainage_slope_schaake96.py` | `Schaake96` subsurface drainage `SLOPE=0.35` sensitivity evaluation (`2013–2020`) |
| `scripts/16_sensitivity_seasonal_basin_fluxes.py` | Cosine-latitude-weighted seasonal (`Oct–May` vs `JJAS`) basin surface fluxes across sensitivity runs |
| `scripts/17_sensitivity_sebou_seasonal_streamflow.py` | Seasonal (`Oct–May` vs `JJAS`) Upper Sebou streamflow PBIAS across sensitivity runs |
| `scripts/18_sensitivity_summary_figures.py` | Sensitivity synthesis tables and 6 summary figures (`fig_sens01–fig_sens06`) |
| `scripts/99_reproducibility_check.py` | Automated numerical and pixel-level reproducibility verification via `docs/NAMING_MAP.md` |

## Repository Structure

```text
noahmp-hymap-process-evaluation/
├── README.md                  # Scientific overview and reproduction guide
├── PLAN.md                    # Dependency graph and architecture plan
├── VALIDATION.md              # Full regeneration & reproducibility report
├── environment.yml            # Exported Conda environment (postproc_env)
├── .gitignore                 # Strict data, generated output, and ABH exclusions
├── configs/
│   ├── paths.yaml             # Portable relative paths (zero absolute paths)
│   └── experiments.yaml       # Domain, periods, schemes, stations, tolerances
├── src/noahmp_hymap_eval/
│   ├── __init__.py
│   ├── paths.py               # Centralized path loader + write-safety guard
│   ├── grid.py                # D8 masking, conservative regridding, metrics, restarts
│   └── sensitivity_common.py  # Shared sensitivity evaluation routines
├── scripts/
│   ├── 01_..18_*.py           # Sequential process-based evaluation pipeline
│   └── 99_reproducibility_check.py
├── jobs/
│   ├── job_01_hydraulics_and_spinup.slurm
│   ├── job_02_four_schemes_evaluation.slurm
│   ├── job_03_reference_and_sensitivity_extracts.slurm
│   ├── job_04_main_figures_and_tables.slurm
│   ├── job_05_process_metrics_and_tradeoffs.slurm
│   ├── job_06_sensitivity_evaluation_and_figures.slurm
│   └── run_full_workflow.sh   # Ordered SLURM submission (6 jobs)
├── docs/                      # 11 ABH-clean technical docs + NAMING_MAP.md
├── manuscript/                # Reserved for manuscript sources (.gitkeep)
├── data/reference/            # Local reference baseline & 2018 pilot CSVs (git-ignored)
├── results/                   # Locally generated outputs (git-ignored)
└── logs/                      # Local SLURM logs (git-ignored)
```

## Path Configuration

By default, `configs/paths.yaml` resolves `noahmp_root: "../../NoahMP_Morocco"` canonically via `realpath`. Override paths without touching tracked files using either:
- Environment variables: `NOAHMP_ROOT`, `OBS_ROOT`, `OUTPUT_ROOT`, `WORKFLOW_LOGS_ROOT`, `EVAL_PYTHON`
- Or a local git-ignored file: `configs/paths.local.yaml`

Validation precipitation datasets (`MSWEP/mswep_1979_2020.nc` and `ERA5/era5_total_precipitation.nc`) are stored locally under `${NOAHMP_ROOT}/data/validation/precipitation/` (with SHA-256 checksums documented in `PROVENANCE.md`), ensuring 100% standalone reproducibility.

## Reproduction

### 1. Python Environment
```bash
conda env create -f environment.yml
# Or reuse an existing postproc_env installation:
export EVAL_PYTHON="$(conda info --base)/envs/postproc_env/bin/python"
```

### 2. Run Full Workflow on SLURM (Post-Processing Only)
```bash
bash jobs/run_full_workflow.sh
```

Dependency graph of the 6 submitted jobs:
1. `job_01_hydraulics_and_spinup.slurm` (`01`, `02`, `03`, `04` × 3, `06`)
2. `job_02_four_schemes_evaluation.slurm` (`07`, `08`, `09`)
3. `job_03_reference_and_sensitivity_extracts.slurm` (`05`, `16`, `17`)
4. `job_04_main_figures_and_tables.slurm` (`10`, after `job_01`, `job_02`, `job_03`)
5. `job_05_process_metrics_and_tradeoffs.slurm` (`11`, `12`, `13`, after `job_02`, `job_04`)
6. `job_06_sensitivity_evaluation_and_figures.slurm` (`14`, `15`, `18`, after `job_03`, `job_05`)

### 3. Verify Reproducibility
```bash
PYTHONPATH=src "$EVAL_PYTHON" scripts/99_reproducibility_check.py
```
