# Architecture and Validation Plan — `noahmp-hymap-process-evaluation`

- **Scope:** Standalone, reproducible process-based hydrological evaluation of Noah-MP v4.0.1 (`SIMGM`, `SIMTOP`, `Schaake96`, `BATS`) coupled offline to HyMAP-2 (`linres=0`) and HyMAP-3 (`kinematic`, `FP1`) over northern Morocco (`2016–2020`), plus hourly ERA5 precipitation forcing and Schaake96 `SLOPE = 0.35` drainage sensitivity runs. HyMAP-3 `Faster` is retired.
- **Simulation repository (read-only):** `NoahMP_Morocco` (branch `hydro-ref-hymap3`, tag `hydro-eval-sims-v1`).
- **Naming crosswalk:** All correspondences between functional names in this repository and original simulation/analysis paths in `NoahMP_Morocco` are documented in `docs/NAMING_MAP.md`.

---

## 1. Deliverable Dependency Graph

### 1.1 Routing Hydraulics, Spin-up Gates, and 2018 Pilot Selection
| Script (`scripts/`) | Inputs resolved via `configs/paths.yaml` | Outputs in `results/` |
|---|---|---|
| `01_hydraulic_parameters_provenance.py` | LDT input NetCDFs, native HyMAP binaries, 2018 benchmark routing runs | `hydraulics/tables/{ldt_hydraulic_parameter_provenance,channel_floodplain_five_cells_2018}.csv`, `hydraulics/figures/{ldt_parameter_maps,longitudinal_profiles_and_distributions,channel_floodplain_five_cells}.{png,pdf}` |
| `02_hydraulic_variants_evaluation.py` | 2018 hydraulic routing variants, remapped runoff, ABH observations, 2018 pilot flux/streamflow tables | `hydraulics/tables/{routing_mass_balance_stability,routing_storage_and_flooded_area,streamflow_and_flood_metrics_eight_stations,flood_events_detail,lowflow_metrics_eight_stations,recessions_paired_and_common,recessions_segments_detail,scheme_ranking_stability}_2018.csv`, `hydraulics/figures/{hydrographs_hydraulic_variants,storage_retention_comparison,hydraulic_scorecard}_2018.{png,pdf}` |
| `03_routing_mass_balance_from_restarts.py` | 2018 HyMAP restart files and remapped runoff (via helpers in `02`) | `hydraulics/tables/{routing_mass_balance_restarts,routing_negative_flow_classification}_2018.csv` |
| `04_spinup_convergence_check.py` | 2005–2015 spin-up restarts and annual validation JSONs (`R2_SIMTOP`, `R3_SCHAAKE96`, `R4_BATS`) | `spinup/tables/spinup_diagnostics_{scheme}_2005_2015.csv`, `spinup/gates/{scheme}_spinup_gate_summary.json` |
| `06_multicriteria_pareto_pilot_2018.py` | `hydraulics/tables/*.csv`, 2018 pilot runoff/multicriteria tables, daily ABH observations | `multicriteria/tables/{multicriteria_matrix,pareto_dominance}_pilot_2018.csv`, `multicriteria/figures/pareto_tradeoffs_pilot_2018.{png,pdf}` |

### 1.2 Precipitation Intercomparison & Historical Reference Run (`SIMGM`, 2016–2020)
| Script (`scripts/`) | Inputs resolved via `configs/paths.yaml` | Outputs in `results/` |
|---|---|---|
| `05_reference_run_multivariable_evaluation.py` | `SIMGM` 2016–2020 surface/routing outputs, local `MSWEP` and `ERA5` precipitation NetCDFs, `GLEAM`, `WaPOR`, `SMAP`, `GRACE`, ABH observations | `reference_run/tables/` (`8` CSVs, incl. `precip_domain_common_support_2016_2020.csv` and `precip_basins_2016_2020.csv` read by `10`), `reference_run/figures/` (`4` PNG/PDF pairs) |

### 1.3 Four-Scheme Multi-Year Evaluation (`2016–2020`)
| Script (`scripts/`) | Inputs | Outputs in `results/` |
|---|---|---|
| `07_surface_water_budget_four_schemes.py` | 4-scheme 2016–2020 surface outputs and Jan-1 restarts, `GLEAM`, `SMAP`, `GRACE`, LDT/LIS grids | `four_schemes/tables/` (`9` CSVs), `four_schemes/cache/smap_2016_2020.npz`, `four_schemes/figures/surface_water_budget_2016_2020.png` |
| `08_streamflow_metrics_four_schemes.py` | 8 harmonized 2016–2020 routing runs (4 schemes × 2 routers), ABH observations, daily surface series from `07` | `four_schemes/tables/` (`6` CSVs), `four_schemes/figures/hydrographs_four_schemes_HYMAP2L0_2016_2020.png` |
| `09_multicriteria_selection_2016_2020.py` | Surface and streamflow tables from `07` and `08` | `multicriteria/tables/{multicriteria_matrix,pareto_dominance}_2016_2020.csv` |

### 1.4 Synthesis Figures, Process-Level Diagnostics, and Tradeoffs
| Script (`scripts/`) | Inputs | Outputs in `results/` |
|---|---|---|
| `10_main_figures_and_tables.py` | Outputs from `01`, `02`, `04`, `05`, `07`, `08`, `09`; 4-scheme surface/routing runs; `WaPOR`, `ESA CCI`, `ASCAT`, `Copernicus LAI`; ABH observations | `main_figures/tables/` (`8` CSVs), `main_figures/fig01..fig12*.{png,pdf}`, `supplementary_figures/figS01..figS04*.{png,pdf}` |
| `11_streamflow_process_metrics.py` | 8 harmonized routing runs, ABH daily observations, daily surface series from `07` | `process_metrics/tables/` (`7` CSVs), `process_metrics/cache/{routing_ten_stations_daily,routing_sws_monthly_mm}_2016_2020.npz` |
| `12_surface_storage_and_smap_evaluation.py` | 4-scheme surface outputs/restarts, `GRACE`, `WaPOR`, `ESA CCI`, `ASCAT`, `smap_2016_2020.npz` (`07`), `routing_sws_monthly_mm_2016_2020.npz` (`11`) | `process_metrics/tables/` (`7` CSVs), `process_metrics/cache/{noahmp_aggregates_2016_2020,simgm_2020_wb_tiles}.npz` |
| `13_pareto_tradeoffs_figures.py` | Tables from `07`, `08`, `10`, `11`, `12` and `simgm_2020_wb_tiles.npz` | `process_metrics/tables/` (`3` CSVs), `process_metrics/figures/{fig05,fig06,fig08,fig11,fig12,figS05}*.{png,pdf}` |

### 1.5 Targeted Forcing and Subsurface Drainage Sensitivities
| Script (`scripts/`) | Inputs | Outputs in `results/` |
|---|---|---|
| `src/noahmp_hymap_eval/sensitivity_common.py` | Shared sensitivity evaluator reading extended flood and recession windows from `11` | Library module (no direct outputs) |
| `14_sensitivity_era5_forcing.py` | Hourly `ERA5` sensitivity surface/routing outputs (`BATS`, `Schaake96`, 2014–2020) vs `IMERG` baselines | `sensitivity/era5_forcing/` (`8` CSVs) |
| `15_sensitivity_drainage_slope_schaake96.py` | `Schaake96 SLOPE=0.35` surface/routing outputs (2013–2020) vs default `SLOPE=0.10` and `BATS` | `sensitivity/drainage_slope/` (`8` CSVs) |
| `16_sensitivity_seasonal_basin_fluxes.py` | Surface outputs of baseline and sensitivity runs, LDT D8 masks | `sensitivity/summary/tables/sensitivity_seasonal_and_basin_fluxes.csv` |
| `17_sensitivity_sebou_seasonal_streamflow.py` | Routing outputs of baseline and sensitivity runs, monthly ABH observations | `sensitivity/summary/tables/sensitivity_sebou_seasonal_pbias.csv` |
| `18_sensitivity_summary_figures.py` | Tables from `14`, `15`, `16` and `ERA5` forcing audit CSV | `sensitivity/summary/tables/` (`3` CSVs), `sensitivity/summary/figures/fig_sens01..06*.{png,pdf}` |

---

## 2. Out-of-Scope Simulation Scripts (Retained in `NoahMP_Morocco`)

- Model execution, forcing preparation, runoff remapping, and SLURM simulation chaining scripts remain in `NoahMP_Morocco`.
- Historical 2018 single-year evaluation scripts and legacy archival ZIP scripts remain in `NoahMP_Morocco` as historical record.

---

## 3. Data Privacy and Git Tracking Rules

| Category | Scope | Git status |
|---|---|---|
| Source code & orchestration | `src/noahmp_hymap_eval/*.py`, `scripts/*.py`, `jobs/*.{slurm,sh}` | Tracked (zero hardcoded observed ABH values) |
| Configuration & docs | `README.md`, `PLAN.md`, `VALIDATION.md`, `environment.yml`, `.gitignore`, `configs/*.yaml`, `docs/*.md` (`12` files) | Tracked (zero observed ABH values, zero absolute paths) |
| Excluded legacy reports | `12` source reports citing observed ABH statistics (listed in `docs/NAMING_MAP.md`) | Excluded and blocked by `.gitignore` |
| Generated results & logs | `results/`, `logs/` (tables, caches, figures, SLURM logs) | Ignored by `.gitignore`; regenerated locally |

---

## 4. Reproducibility Validation Strategy

1. Execute all 6 post-processing SLURM jobs via `bash jobs/run_full_workflow.sh` (1 node, `<= 4 h`, outputs strictly in `results/`, font caches inside `logs/`).
2. Run `scripts/99_reproducibility_check.py`, which reads `docs/NAMING_MAP.md` and checks every regenerated table, cache, spin-up JSON, and figure against both `NoahMP_Morocco` originals and any pre-rename baseline (`<= 1e-6` relative numeric tolerance; pixel-level PNG check).
3. Record deliverable-by-deliverable results in `VALIDATION.md` without exposing observed ABH values.
