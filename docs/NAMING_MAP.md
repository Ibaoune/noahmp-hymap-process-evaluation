# Naming Map and Provenance Reference

This file is the **single authoritative crosswalk** between the functional names used in this repository (`noahmp-hymap-process-evaluation`) and the legacy internal phase names (`H0–H12`, `H8.2`, `H8.3`, `H9`, `H10`, `H11`, `H12`, `rev`, `p2eval`) kept in the read-only `NoahMP_Morocco` simulation repository (branch `hydro-ref-hymap3`, tag `hydro-eval-sims-v1`, base commit `f2f0edfa1c30c1987ee89d5856eda12696cab449`).

> **Machine-readable tables:** `scripts/99_reproducibility_check.py` parses Section 5 (`Output Deliverables Crosswalk`) directly to verify numerical and visual reproducibility against both `NoahMP_Morocco/experiments/NorthMor/` and `results_before_rename/`. Do not alter the 3-column pipe-table syntax in Section 5.

---

## 1. Process-to-Simulation Directory Correspondence (`NoahMP_Morocco`)

Following the functional renaming of `NoahMP_Morocco/experiments/NorthMor/` (see `NoahMP_Morocco/docs/NAMING_MAP.md`), `configs/paths.yaml` points exclusively to the descriptive simulation paths below, while retired analysis deliverables and 2018 pilot input tables are stored locally under `data/reference/` (git-ignored, SHA-256 verified in `data/reference/MANIFEST_sha256.tsv`):

| Evaluated process | Legacy path (`NoahMP_Morocco`, tag `hydro-eval-sims-v1`) | Current functional path (`NoahMP_Morocco` or `data/reference/`) |
|---|---|---|
| Routing hydraulic parameter provenance & 2018 variants | `experiments/NorthMor/h8_2_hydraulics/`, `routing/ldt_hymap/`, `routing/output/h82_*`, `benchmark_h2_*`, `hymap3_noahmp_*` | `experiments/NorthMor/routing_sensitivity_hydraulics_2018/`, `routing/ldt_hymap/`, `routing/output/hydraulics_*`, `benchmark_2018_*`, `hymap3_noahmp_*` |
| 2018 floodplain dynamics sensitivity (`FP0`) | `experiments/NorthMor/h8_1_floodplain/`, `routing/configs/lis_hymap3_*_fp0.config` | `experiments/NorthMor/routing_sensitivity_floodplain_2018/` |
| 11-year spin-up (2005–2015) & 4-scheme production (2016–2020) | `experiments/NorthMor/SPINUP/SPINUP_OPL/`, `matrix_2016_2020/OPL_noirr_2016_2020/`, `h8_3_multiyear_ref/` | `experiments/NorthMor/spinup_reference_2005_2015/SPINUP_OPL/`, `smap_assimilation_2016_2020/OPL_noirr_2016_2020/`, `runoff_schemes_2005_2020/` |
| 4-scheme harmonized routing (HyMAP-2 L0 & HyMAP-3 FP1, 2016–2020) | `experiments/NorthMor/routing/output/h83_HYMAP2L0_*`, `h83_HYMAP3FP1_*` | `experiments/NorthMor/routing/output/runoff_schemes_hymap2_l0_*`, `runoff_schemes_hymap3_fp1_*` |
| Historical SIMGM routing (2016–2020) | `experiments/NorthMor/routing/output/OPL_linres0_2016_2020`, `OPL_2016_2020_corrigee`, `HYMAP3_OPL_2016_2020` | `experiments/NorthMor/routing/output/OPL_linres0_2016_2020`, `OPL_2016_2020_corrigee`, `HYMAP3_OPL_2016_2020` *(unchanged)* |
| 2018 pilot simulations & pre-computed pilot tables | `experiments/NorthMor/opl_hydrology_sensitivity/`, `sensitivity_runoff_2018/`, `h4_h7_evaluation/` | Simulations merged in `experiments/NorthMor/runoff_schemes_pilot_2018/`; 5 pilot input CSVs copied to `data/reference/pilot_2018_inputs/` |
| ERA5 hourly precipitation forcing sensitivity (2014–2020) | `experiments/NorthMor/h11_sensitivity/h11_1_precip_era5/`, `routing/output/h11_1_HYMAP2L0_*` | `experiments/NorthMor/sensitivity_forcing_and_drainage/era5_forcing/`, `routing/output/era5_forcing_hymap2_l0_*` |
| Schaake96 subsurface drainage `SLOPE=0.35` sensitivity (2013–2020) | `experiments/NorthMor/h11_sensitivity/h11_2_schaake_slope/`, `routing/output/h11_2_HYMAP2L0_*` | `experiments/NorthMor/sensitivity_forcing_and_drainage/drainage_slope_schaake96/`, `routing/output/drainage_slope_hymap2_l0_*` |
| Retired analysis directories (validation baseline) | `experiments/NorthMor/{h4_h7_evaluation,h8_2_hydraulics,h8_3_multiyear_ref,h9_multiyear,h10_multicriteria,h11_sensitivity,h12_final}` | Frozen validation baseline copied to `data/reference/validation_baseline/` (178 files, SHA-256 verified) |
| Validation precipitation datasets (MSWEP, ERA5) | `data/validation/precipitation/MSWEP/mswep_1979_2020.nc`, `ERA5/era5_total_precipitation.nc` | `data/validation/precipitation/MSWEP/mswep_1979_2020.nc`, `ERA5/era5_total_precipitation.nc` *(unchanged)* |

---

## 2. Package, Scripts, and Jobs Crosswalk

### 2.1 Python package (`src/`)

| Previous path | Functional path | Origin in `NoahMP_Morocco` |
|---|---|---|
| `src/p2eval/__init__.py` | `src/noahmp_hymap_eval/__init__.py` | Created for standalone repository |
| `src/p2eval/paths.py` | `src/noahmp_hymap_eval/paths.py` | Created for standalone repository |
| `src/p2eval/grid.py` | `src/noahmp_hymap_eval/grid.py` | Factored verbatim from `h9_multiyear/scripts/h9_multiyear_analysis.py` & `h9_surface_4schemes.py` |
| `src/p2eval/h11_common.py` | `src/noahmp_hymap_eval/sensitivity_common.py` | `experiments/NorthMor/h11_sensitivity/h11_eval_common.py` |

### 2.2 Analysis scripts (`scripts/`)

| Previous name (Phase 1b/1c) | Functional name (Phase 1d) | Original path in `NoahMP_Morocco/experiments/NorthMor/` |
|---|---|---|
| `01_h8_2_ab_provenance_and_cells.py` | `01_hydraulic_parameters_provenance.py` | `h8_2_hydraulics/scripts/h8_2_ab_provenance_and_cells.py` |
| `02_h8_2_cde_evaluate.py` | `02_hydraulic_variants_evaluation.py` | `h8_2_hydraulics/scripts/h8_2_cde_evaluate.py` |
| `03_h8_2_restart_balance.py` | `03_routing_mass_balance_from_restarts.py` | `h8_2_hydraulics/scripts/h8_2_restart_balance.py` |
| `04_validate_h83_spinup.py` | `04_spinup_convergence_check.py` | `h8_3_multiyear_ref/scripts/validate_h83_spinup.py` |
| `05_h9_multiyear_analysis.py` | `05_reference_run_multivariable_evaluation.py` | `h9_multiyear/scripts/h9_multiyear_analysis.py` |
| `06_h10_multicriteria_pareto_2018.py` | `06_multicriteria_pareto_pilot_2018.py` | `h10_multicriteria/scripts/h10_multicriteria_pareto.py` |
| `07_h9_surface_4schemes.py` | `07_surface_water_budget_four_schemes.py` | `h9_multiyear/scripts/h9_surface_4schemes.py` |
| `08_h9_hydrometry_4schemes.py` | `08_streamflow_metrics_four_schemes.py` | `h9_multiyear/scripts/h9_hydrometry_4schemes.py` |
| `09_h10_final_4schemes_2016_2020.py` | `09_multicriteria_selection_2016_2020.py` | `h10_multicriteria/scripts/h10_final_4schemes_2016_2020.py` |
| `10_h9_h12_final_exploitation.py` | `10_main_figures_and_tables.py` | `h12_final/scripts/h9_h12_final_exploitation.py` |
| `11_h9_rev_hydrometry.py` | `11_streamflow_process_metrics.py` | `h12_final/revision/scripts/h9_rev_hydrometry.py` |
| `12_h9_rev_surface.py` | `12_surface_storage_and_smap_evaluation.py` | `h12_final/revision/scripts/h9_rev_surface.py` |
| `13_h9_rev_pareto_and_figs.py` | `13_pareto_tradeoffs_figures.py` | `h12_final/revision/scripts/h9_rev_pareto_and_figs.py` |
| `14_eval_h11_1_precip.py` | `14_sensitivity_era5_forcing.py` | `h11_sensitivity/h11_1_precip_era5/scripts/eval_h11_1_precip.py` |
| `15_eval_h11_2_slope035.py` | `15_sensitivity_drainage_slope_schaake96.py` | `h11_sensitivity/h11_2_schaake_slope/scripts/eval_h11_2_slope035.py` |
| `16_extract_h11_seasonal_basin_fluxes.py` | `16_sensitivity_seasonal_basin_fluxes.py` | `h11_sensitivity/extract_h11_seasonal_basin_fluxes.py` |
| `17_extract_h11_sebou_seasonal_q.py` | `17_sensitivity_sebou_seasonal_streamflow.py` | `h11_sensitivity/extract_h11_sebou_seasonal_q.py` |
| `18_build_h11_final_deliverables.py` | `18_sensitivity_summary_figures.py` | `h11_sensitivity/build_h11_final_deliverables.py` |
| `99_compare_results.py` | `99_reproducibility_check.py` | Created for standalone repository |

### 2.3 SLURM job scripts (`jobs/`)

| Previous name | Functional name | Scripts executed |
|---|---|---|
| `jobs/job_01_h82_h83_h10.slurm` | `jobs/job_01_hydraulics_and_spinup.slurm` | `01`, `02`, `03`, `04` (×3), `06` |
| `jobs/job_02_h9_h10_4sch.slurm` | `jobs/job_02_four_schemes_evaluation.slurm` | `07`, `08`, `09` |
| `jobs/job_03_h11_extract.slurm` | `jobs/job_03_reference_and_sensitivity_extracts.slurm` | `05`, `16`, `17` |
| `jobs/job_04_h12_main.slurm` | `jobs/job_04_main_figures_and_tables.slurm` | `10` |
| `jobs/job_05_h12_rev.slurm` | `jobs/job_05_process_metrics_and_tradeoffs.slurm` | `11`, `12`, `13` |
| `jobs/job_06_h11_eval_pkg.slurm` | `jobs/job_06_sensitivity_evaluation_and_figures.slurm` | `14`, `15`, `18` |
| `jobs/submit_all_postproc.sh` | `jobs/run_full_workflow.sh` | Submits `job_01`–`job_06` with `afterok` dependencies |

---

## 3. Documentation Crosswalk (`docs/`)

| Previous name | Functional name | Original path in `NoahMP_Morocco` |
|---|---|---|
| `docs/DATA_PRIVACY_ABH_POLICY.md` | `docs/data_privacy_abh_policy.md` | `docs/DATA_PRIVACY_ABH_POLICY.md` |
| `docs/DATA.md` | `docs/datasets_inventory.md` | `docs/DATA.md` |
| `docs/RUNS.md` | `docs/simulation_runs_catalog.md` | `docs/RUNS.md` |
| `docs/AUGUSTO_HYMAP_TECHNICAL_NOTE.md` | `docs/hymap_routing_technical_note.md` | `docs/AUGUSTO_HYMAP_TECHNICAL_NOTE.md` |
| `docs/H8_3_SPINUP_AND_REFERENCE_RUNS.md` | `docs/spinup_and_reference_runs.md` | `docs/H8_3_SPINUP_AND_REFERENCE_RUNS.md` |
| `docs/H10_MULTICRITERIA_SELECTION.md` | `docs/multicriteria_scheme_selection.md` | `docs/H10_MULTICRITERIA_SELECTION.md` |
| `docs/H12_FINAL_HYDROLOGICAL_SYNTHESIS.md` | `docs/hydrological_evaluation_synthesis.md` | `docs/H12_FINAL_HYDROLOGICAL_SYNTHESIS.md` |
| `docs/H8_H12_HANDOFF.md` | `docs/workflow_notes.md` | `docs/H8_H12_HANDOFF.md` |
| `docs/PAPER_HYDROLOGY_OUTLINE.md` | `docs/manuscript_outline.md` | `docs/PAPER_HYDROLOGY_OUTLINE.md` |
| `docs/PROTOCOL_H11_1.md` | `docs/protocol_sensitivity_era5_forcing.md` | `experiments/NorthMor/h11_sensitivity/h11_1_precip_era5/PROTOCOL_H11_1.md` |
| `docs/PROTOCOL_H11_2.md` | `docs/protocol_sensitivity_drainage_slope.md` | `experiments/NorthMor/h11_sensitivity/h11_2_schaake_slope/PROTOCOL_H11_2.md` |

*Excluded legacy reports (remain strictly in `NoahMP_Morocco/docs/` due to observed ABH statistics):* `H3_EVALUATION_PROTOCOL.md`, `H4_H7_NOAHMP_HYDROLOGICAL_EVALUATION_2018.md`, `H4_H7_SCIENTIFIC_SYNTHESIS.md`, `H8_1_FLOODPLAIN_SENSITIVITY.md`, `H8_2_HYDRAULIC_CONFIGURATION.md`, `H8_H12_PROGRESS_LOG.md`, `H9_MULTIYEAR_EVALUATION_2016_2020.md`, `H11_TARGETED_SENSITIVITY.md`, `H11_RESULTS_SYNTHESIS.md`, `NOAHMP_HYMAP_REFERENCE_CONFIGURATION.md`, `FINAL_REVISION_LOG.md`, `CHANGELOG.md`.

---

## 4. Results Directory Crosswalk (`results/`)

| Previous directory (`results_before_rename/` & `NoahMP_Morocco/experiments/NorthMor/`) | Functional directory (`results/`) |
|---|---|
| `h8_2_hydraulics/` | `hydraulics/` |
| `h8_3_multiyear_ref/` | `spinup/` |
| `h9_multiyear/tables/`, `h9_multiyear/figures/` | `reference_run/tables/`, `reference_run/figures/` |
| `h9_multiyear/tables_4schemes_2016_2020/`, `figures_4schemes_2016_2020/`, `cache/` | `four_schemes/tables/`, `four_schemes/figures/`, `four_schemes/cache/` |
| `h10_multicriteria/` | `multicriteria/` |
| `h12_final/tables/`, `figures_main/` | `main_figures/tables/`, `main_figures/` |
| `h12_final/figures_supplementary/` | `supplementary_figures/` |
| `h12_final/revision/` | `process_metrics/` |
| `h11_sensitivity/h11_1_precip_era5/tables/` | `sensitivity/era5_forcing/` |
| `h11_sensitivity/h11_2_schaake_slope/tables/` | `sensitivity/drainage_slope/` |
| `h11_sensitivity/final_summary/` | `sensitivity/summary/` |

---

## 5. Output Deliverables Crosswalk (Machine-Readable)

### 5.1 CSV Tables (`MAP_CSV`)

| legacy_rel_path | functional_rel_path | producer |
|---|---|---|
| `h8_2_hydraulics/tables/H8_2_A_parameter_provenance_table.csv` | `hydraulics/tables/ldt_hydraulic_parameter_provenance.csv` | `01` |
| `h8_2_hydraulics/tables/H8_2_B_five_cells_diagnostic_2018.csv` | `hydraulics/tables/channel_floodplain_five_cells_2018.csv` | `01` |
| `h8_2_hydraulics/tables/H8_2_D1_mass_balance_stability_2018.csv` | `hydraulics/tables/routing_mass_balance_stability_2018.csv` | `02` |
| `h8_2_hydraulics/tables/H8_2_D1b_restart_based_mass_balance_2018.csv` | `hydraulics/tables/routing_mass_balance_restarts_2018.csv` | `03` |
| `h8_2_hydraulics/tables/H8_2_D1c_negative_flow_classification_2018.csv` | `hydraulics/tables/routing_negative_flow_classification_2018.csv` | `03` |
| `h8_2_hydraulics/tables/H8_2_D2_stocks_and_flooded_area_2018.csv` | `hydraulics/tables/routing_storage_and_flooded_area_2018.csv` | `02` |
| `h8_2_hydraulics/tables/H8_2_D3_general_and_flood_metrics_8stations_2018.csv` | `hydraulics/tables/streamflow_and_flood_metrics_eight_stations_2018.csv` | `02` |
| `h8_2_hydraulics/tables/H8_2_D4_flood_events_detail_2018.csv` | `hydraulics/tables/flood_events_detail_2018.csv` | `02` |
| `h8_2_hydraulics/tables/H8_2_D5_lowflow_metrics_8stations_2018.csv` | `hydraulics/tables/lowflow_metrics_eight_stations_2018.csv` | `02` |
| `h8_2_hydraulics/tables/H8_2_D6_recessions_paired_and_common_2018.csv` | `hydraulics/tables/recessions_paired_and_common_2018.csv` | `02` |
| `h8_2_hydraulics/tables/H8_2_D6_recessions_segments_detail_2018.csv` | `hydraulics/tables/recessions_segments_detail_2018.csv` | `02` |
| `h8_2_hydraulics/tables/H8_2_D7_scheme_ranking_stability_2018.csv` | `hydraulics/tables/scheme_ranking_stability_2018.csv` | `02` |
| `h8_3_multiyear_ref/tables/H8_3_spinup_diagnostics_R2_SIMTOP_2005_2015.csv` | `spinup/tables/spinup_diagnostics_R2_SIMTOP_2005_2015.csv` | `04` |
| `h8_3_multiyear_ref/tables/H8_3_spinup_diagnostics_R3_SCHAAKE96_2005_2015.csv` | `spinup/tables/spinup_diagnostics_R3_SCHAAKE96_2005_2015.csv` | `04` |
| `h8_3_multiyear_ref/tables/H8_3_spinup_diagnostics_R4_BATS_2005_2015.csv` | `spinup/tables/spinup_diagnostics_R4_BATS_2005_2015.csv` | `04` |
| `h9_multiyear/tables/H9_1_precip_domain_2016_2020_common_support.csv` | `reference_run/tables/precip_domain_common_support_2016_2020.csv` | `05` |
| `h9_multiyear/tables/H9_1_precip_basins_2016_2020.csv` | `reference_run/tables/precip_basins_2016_2020.csv` | `05` |
| `h9_multiyear/tables/H9_2_et_gleam_2016_2020_simgm.csv` | `reference_run/tables/et_gleam_simgm_2016_2020.csv` | `05` |
| `h9_multiyear/tables/H9_2_et_wapor_2018_2020_simgm.csv` | `reference_run/tables/et_wapor_simgm_2018_2020.csv` | `05` |
| `h9_multiyear/tables/H9_2_sm_smap_2016_2020_simgm_d8.csv` | `reference_run/tables/sm_smap_simgm_d8_2016_2020.csv` | `05` |
| `h9_multiyear/tables/H9_2_grace_twsa_2016_2020_simgm.csv` | `reference_run/tables/twsa_grace_simgm_2016_2020.csv` | `05` |
| `h9_multiyear/tables/H9_2_water_balance_simgm_2016_2020.csv` | `reference_run/tables/water_balance_simgm_2016_2020.csv` | `05` |
| `h9_multiyear/tables/H9_3_hydrometry_2016_2020_10stations.csv` | `reference_run/tables/streamflow_ten_stations_simgm_2016_2020.csv` | `05` |
| `h9_multiyear/tables_4schemes_2016_2020/H9F_daily_series_zone_scheme.csv` | `four_schemes/tables/daily_surface_series_zone_scheme_2016_2020.csv` | `07` |
| `h9_multiyear/tables_4schemes_2016_2020/H9F_water_balance_instantaneous_stocks.csv` | `four_schemes/tables/water_budget_four_schemes_2016_2020.csv` | `07` |
| `h9_multiyear/tables_4schemes_2016_2020/H9F_states_active_vs_ghost_jan1.csv` | `four_schemes/tables/states_active_vs_frozen_jan1_2016_2020.csv` | `07` |
| `h9_multiyear/tables_4schemes_2016_2020/H9F_TWS_content_check.csv` | `four_schemes/tables/tws_content_check_2016_2020.csv` | `07` |
| `h9_multiyear/tables_4schemes_2016_2020/H9F_ET_vs_GLEAM_common_support.csv` | `four_schemes/tables/et_vs_gleam_common_support_2016_2020.csv` | `07` |
| `h9_multiyear/tables_4schemes_2016_2020/H9F_SM1_vs_SMAP_union_AMPM_D8.csv` | `four_schemes/tables/sm_surface_vs_smap_d8_2016_2020.csv` | `07` |
| `h9_multiyear/tables_4schemes_2016_2020/H9F_TWSA_vs_GRACE_common_months.csv` | `four_schemes/tables/twsa_vs_grace_common_months_2016_2020.csv` | `07` |
| `h9_multiyear/tables_4schemes_2016_2020/H9F_TWSA_monthly_series.csv` | `four_schemes/tables/twsa_monthly_series_2016_2020.csv` | `07` |
| `h9_multiyear/tables_4schemes_2016_2020/H9F_LAI_and_deep_SM_intercomparison.csv` | `four_schemes/tables/lai_and_deep_sm_intercomparison_2016_2020.csv` | `07` |
| `h9_multiyear/tables_4schemes_2016_2020/H9H_fixed_observed_thresholds_2016_2020.csv` | `four_schemes/tables/fixed_observed_thresholds_2016_2020.csv` | `08` |
| `h9_multiyear/tables_4schemes_2016_2020/H9H_hydrometry_metrics_10stations.csv` | `four_schemes/tables/streamflow_metrics_ten_stations_2016_2020.csv` | `08` |
| `h9_multiyear/tables_4schemes_2016_2020/H9H_flood_thresholds_daily.csv` | `four_schemes/tables/flood_thresholds_daily_2016_2020.csv` | `08` |
| `h9_multiyear/tables_4schemes_2016_2020/H9H_lowflows_daily.csv` | `four_schemes/tables/lowflows_daily_2016_2020.csv` | `08` |
| `h9_multiyear/tables_4schemes_2016_2020/H9H_fdc_daily.csv` | `four_schemes/tables/flow_duration_curves_daily_2016_2020.csv` | `08` |
| `h9_multiyear/tables_4schemes_2016_2020/H9H_recessions_paired_daily.csv` | `four_schemes/tables/recessions_paired_daily_2016_2020.csv` | `08` |
| `h10_multicriteria/tables/H10_1_multicriteria_matrix_multi_router.csv` | `multicriteria/tables/multicriteria_matrix_pilot_2018.csv` | `06` |
| `h10_multicriteria/tables/H10_2_pareto_dominance_by_router.csv` | `multicriteria/tables/pareto_dominance_pilot_2018.csv` | `06` |
| `h10_multicriteria/tables/H10_final_matrix_2016_2020.csv` | `multicriteria/tables/multicriteria_matrix_2016_2020.csv` | `09` |
| `h10_multicriteria/tables/H10_final_pareto_2016_2020.csv` | `multicriteria/tables/pareto_dominance_2016_2020.csv` | `09` |
| `h12_final/tables/H8_3_spinup_comparative_4schemes_2005_2015.csv` | `main_figures/tables/spinup_comparative_four_schemes_2005_2015.csv` | `10` |
| `h12_final/tables/H8_3_continuity_spinup_to_prod_2016.csv` | `main_figures/tables/spinup_to_production_continuity_2016.csv` | `10` |
| `h12_final/tables/H9F_ET_components_and_QsQsb_basins_2016_2020.csv` | `main_figures/tables/et_components_and_runoff_partition_basins_2016_2020.csv` | `10` |
| `h12_final/tables/H9F_ET_vs_WaPOR_2018_2020_4schemes.csv` | `main_figures/tables/et_vs_wapor_four_schemes_2018_2020.csv` | `10` |
| `h12_final/tables/H9F_SM1_vs_ESACCI_ASCAT_2016_2020_4schemes.csv` | `main_figures/tables/sm_surface_vs_esacci_ascat_four_schemes_2016_2020.csv` | `10` |
| `h12_final/tables/H9F_LAI_vs_Copernicus_2016_2018_4schemes.csv` | `main_figures/tables/lai_vs_copernicus_four_schemes_2016_2018.csv` | `10` |
| `h12_final/tables/H9H_flood_events_2016_2020_daily.csv` | `main_figures/tables/flood_events_daily_2016_2020.csv` | `10` |
| `h12_final/tables/H10_pareto_robustness_full_2016_2020.csv` | `main_figures/tables/pareto_robustness_full_2016_2020.csv` | `10` |
| `h12_final/revision/tables/H9H_rev_lowflows_daily.csv` | `process_metrics/tables/lowflows_process_daily_2016_2020.csv` | `11` |
| `h12_final/revision/tables/H9H_rev_recessions_segments_detail.csv` | `process_metrics/tables/recessions_segments_detail_2016_2020.csv` | `11` |
| `h12_final/revision/tables/H9H_rev_recessions_summary_by_period.csv` | `process_metrics/tables/recessions_summary_by_period_2016_2020.csv` | `11` |
| `h12_final/revision/tables/H9H_rev_recessions_common_valid.csv` | `process_metrics/tables/recessions_common_valid_2016_2020.csv` | `11` |
| `h12_final/revision/tables/H9H_rev_recessions_threshold_sensitivity.csv` | `process_metrics/tables/recessions_threshold_sensitivity_2016_2020.csv` | `11` |
| `h12_final/revision/tables/H9H_rev_flood_events_2016_2020.csv` | `process_metrics/tables/flood_events_extended_windows_2016_2020.csv` | `11` |
| `h12_final/revision/tables/H9H_rev_flood_events_summary.csv` | `process_metrics/tables/flood_events_extended_summary_2016_2020.csv` | `11` |
| `h12_final/revision/tables/H9F_rev_GRACE_common_support_2D.csv` | `process_metrics/tables/grace_common_support_2d_2016_2020.csv` | `12` |
| `h12_final/revision/tables/H9F_rev_GRACE_monthly_series_2D.csv` | `process_metrics/tables/grace_monthly_series_2d_2016_2020.csv` | `12` |
| `h12_final/revision/tables/H9F_rev_WaPOR_mask_audit.csv` | `process_metrics/tables/wapor_mask_audit_2018_2020.csv` | `12` |
| `h12_final/revision/tables/H9F_rev_WaPOR_common_2018_2020.csv` | `process_metrics/tables/wapor_common_support_2018_2020.csv` | `12` |
| `h12_final/revision/tables/H9F_rev_SMAP_period_matched_and_regrid.csv` | `process_metrics/tables/smap_period_matched_and_regrid_2016_2020.csv` | `12` |
| `h12_final/revision/tables/H9F_rev_ESACCI_ASCAT_flag_audit.csv` | `process_metrics/tables/esacci_ascat_flag_audit_2016_2020.csv` | `12` |
| `h12_final/revision/tables/H9F_rev_SIMGM_2D_wb_audit.csv` | `process_metrics/tables/simgm_2d_water_balance_audit_2016_2020.csv` | `12` |
| `h12_final/revision/tables/H10_rev_matrix_period_matched.csv` | `process_metrics/tables/multicriteria_matrix_period_matched_2016_2020.csv` | `13` |
| `h12_final/revision/tables/H10_rev_pareto_robustness_matched.csv` | `process_metrics/tables/pareto_robustness_period_matched_2016_2020.csv` | `13` |
| `h12_final/revision/tables/FINAL_BEFORE_AFTER_METRICS.csv` | `process_metrics/tables/refinement_before_after_metrics.csv` | `13` |
| `h11_sensitivity/h11_1_precip_era5/tables/H11_1_surface_annual.csv` | `sensitivity/era5_forcing/era5_surface_annual.csv` | `14` |
| `h11_sensitivity/h11_1_precip_era5/tables/H11_1_restarts_relaxation.csv` | `sensitivity/era5_forcing/era5_restarts_relaxation.csv` | `14` |
| `h11_sensitivity/h11_1_precip_era5/tables/H11_1_hydrometry_10st.csv` | `sensitivity/era5_forcing/era5_streamflow_ten_stations.csv` | `14` |
| `h11_sensitivity/h11_1_precip_era5/tables/H11_1_lowflows_daily.csv` | `sensitivity/era5_forcing/era5_lowflows_daily.csv` | `14` |
| `h11_sensitivity/h11_1_precip_era5/tables/H11_1_floods_ext_nonoverlap.csv` | `sensitivity/era5_forcing/era5_floods_extended_nonoverlap.csv` | `14` |
| `h11_sensitivity/h11_1_precip_era5/tables/H11_1_recessions_detail.csv` | `sensitivity/era5_forcing/era5_recessions_detail.csv` | `14` |
| `h11_sensitivity/h11_1_precip_era5/tables/H11_1_recessions_summary.csv` | `sensitivity/era5_forcing/era5_recessions_summary.csv` | `14` |
| `h11_sensitivity/h11_1_precip_era5/tables/H11_1_summary_ERA5_vs_IMERG.csv` | `sensitivity/era5_forcing/era5_vs_imerg_summary.csv` | `14` |
| `h11_sensitivity/h11_2_schaake_slope/tables/H11_2_surface_annual.csv` | `sensitivity/drainage_slope/slope035_surface_annual.csv` | `15` |
| `h11_sensitivity/h11_2_schaake_slope/tables/H11_2_restarts_relaxation_2013_2021.csv` | `sensitivity/drainage_slope/slope035_restarts_relaxation_2013_2021.csv` | `15` |
| `h11_sensitivity/h11_2_schaake_slope/tables/H11_2_hydrometry_10st.csv` | `sensitivity/drainage_slope/slope035_streamflow_ten_stations.csv` | `15` |
| `h11_sensitivity/h11_2_schaake_slope/tables/H11_2_lowflows_daily.csv` | `sensitivity/drainage_slope/slope035_lowflows_daily.csv` | `15` |
| `h11_sensitivity/h11_2_schaake_slope/tables/H11_2_floods_ext_nonoverlap.csv` | `sensitivity/drainage_slope/slope035_floods_extended_nonoverlap.csv` | `15` |
| `h11_sensitivity/h11_2_schaake_slope/tables/H11_2_recessions_detail.csv` | `sensitivity/drainage_slope/slope035_recessions_detail.csv` | `15` |
| `h11_sensitivity/h11_2_schaake_slope/tables/H11_2_recessions_summary.csv` | `sensitivity/drainage_slope/slope035_recessions_summary.csv` | `15` |
| `h11_sensitivity/h11_2_schaake_slope/tables/H11_2_summary_SLOPE035_vs_ref.csv` | `sensitivity/drainage_slope/slope035_vs_default_summary.csv` | `15` |
| `h11_sensitivity/final_summary/tables/H11_seasonal_and_basin_fluxes.csv` | `sensitivity/summary/tables/sensitivity_seasonal_and_basin_fluxes.csv` | `16` |
| `h11_sensitivity/final_summary/tables/H11_sebou_seasonal_pbias.csv` | `sensitivity/summary/tables/sensitivity_sebou_seasonal_pbias.csv` | `17` |
| `h11_sensitivity/final_summary/tables/H11_1_ERA5_LDT_forcing_audit.csv` | `sensitivity/summary/tables/era5_ldt_forcing_audit.csv` | `18` |
| `h11_sensitivity/final_summary/tables/H11_SPINUP_AND_WB_SUMMARY.csv` | `sensitivity/summary/tables/sensitivity_spinup_and_water_budget_summary.csv` | `18` |
| `h11_sensitivity/final_summary/tables/H11_BEFORE_AFTER_SYNTHESIS.csv` | `sensitivity/summary/tables/sensitivity_before_after_synthesis.csv` | `18` |

### 5.2 NPZ Caches (`MAP_NPZ`)

| legacy_rel_path | functional_rel_path | producer |
|---|---|---|
| `h9_multiyear/cache/smap_2016_2020.npz` | `four_schemes/cache/smap_2016_2020.npz` | `07` |
| `h12_final/revision/cache/routing_10st_daily_2016_2020.npz` | `process_metrics/cache/routing_ten_stations_daily_2016_2020.npz` | `11` |
| `h12_final/revision/cache/routing_sws_monthly_mm_2016_2020.npz` | `process_metrics/cache/routing_sws_monthly_mm_2016_2020.npz` | `11` |
| `h12_final/revision/cache/noahmp_rev_aggregates_2016_2020.npz` | `process_metrics/cache/noahmp_aggregates_2016_2020.npz` | `12` |
| `h12_final/revision/cache/simgm_2020_wb_tiles.npz` | `process_metrics/cache/simgm_2020_wb_tiles.npz` | `12` |

### 5.3 Spin-up Gate JSONs (`MAP_JSON`)

| legacy_rel_path | functional_rel_path | producer |
|---|---|---|
| `h8_3_multiyear_ref/validated/R2_SIMTOP/SPINUP_GATE_SUMMARY.json` | `spinup/gates/R2_SIMTOP_spinup_gate_summary.json` | `04` |
| `h8_3_multiyear_ref/validated/R3_SCHAAKE96/SPINUP_GATE_SUMMARY.json` | `spinup/gates/R3_SCHAAKE96_spinup_gate_summary.json` | `04` |
| `h8_3_multiyear_ref/validated/R4_BATS/SPINUP_GATE_SUMMARY.json` | `spinup/gates/R4_BATS_spinup_gate_summary.json` | `04` |

### 5.4 Figures (`MAP_FIG`)

| legacy_rel_path | functional_rel_path | producer |
|---|---|---|
| `h8_2_hydraulics/figures/H8_2_fig1_ldt_parameter_maps.png` | `hydraulics/figures/ldt_parameter_maps.png` | `01` |
| `h8_2_hydraulics/figures/H8_2_fig1_ldt_parameter_maps.pdf` | `hydraulics/figures/ldt_parameter_maps.pdf` | `01` |
| `h8_2_hydraulics/figures/H8_2_fig2_longitudinal_profiles_and_distributions.png` | `hydraulics/figures/longitudinal_profiles_and_distributions.png` | `01` |
| `h8_2_hydraulics/figures/H8_2_fig2_longitudinal_profiles_and_distributions.pdf` | `hydraulics/figures/longitudinal_profiles_and_distributions.pdf` | `01` |
| `h8_2_hydraulics/figures/H8_2_fig3_channel_floodplain_5cells.png` | `hydraulics/figures/channel_floodplain_five_cells.png` | `01` |
| `h8_2_hydraulics/figures/H8_2_fig3_channel_floodplain_5cells.pdf` | `hydraulics/figures/channel_floodplain_five_cells.pdf` | `01` |
| `h8_2_hydraulics/figures/H8_2_fig4_hydrographs_hydraulic_configs_2018.png` | `hydraulics/figures/hydrographs_hydraulic_variants_2018.png` | `02` |
| `h8_2_hydraulics/figures/H8_2_fig4_hydrographs_hydraulic_configs_2018.pdf` | `hydraulics/figures/hydrographs_hydraulic_variants_2018.pdf` | `02` |
| `h8_2_hydraulics/figures/H8_2_fig5_stocks_retention_comparison_2018.png` | `hydraulics/figures/storage_retention_comparison_2018.png` | `02` |
| `h8_2_hydraulics/figures/H8_2_fig5_stocks_retention_comparison_2018.pdf` | `hydraulics/figures/storage_retention_comparison_2018.pdf` | `02` |
| `h8_2_hydraulics/figures/H8_2_fig6_hydraulic_scorecard_2018.png` | `hydraulics/figures/hydraulic_scorecard_2018.png` | `02` |
| `h8_2_hydraulics/figures/H8_2_fig6_hydraulic_scorecard_2018.pdf` | `hydraulics/figures/hydraulic_scorecard_2018.pdf` | `02` |
| `h9_multiyear/figures/H9_fig1_precip_interannual_2016_2020.png` | `reference_run/figures/precip_interannual_2016_2020.png` | `05` |
| `h9_multiyear/figures/H9_fig1_precip_interannual_2016_2020.pdf` | `reference_run/figures/precip_interannual_2016_2020.pdf` | `05` |
| `h9_multiyear/figures/H9_fig2_multivariable_2016_2020_simgm.png` | `reference_run/figures/multivariable_simgm_2016_2020.png` | `05` |
| `h9_multiyear/figures/H9_fig2_multivariable_2016_2020_simgm.pdf` | `reference_run/figures/multivariable_simgm_2016_2020.pdf` | `05` |
| `h9_multiyear/figures/H9_fig3_hydrographs_2016_2020_simgm.png` | `reference_run/figures/hydrographs_simgm_2016_2020.png` | `05` |
| `h9_multiyear/figures/H9_fig3_hydrographs_2016_2020_simgm.pdf` | `reference_run/figures/hydrographs_simgm_2016_2020.pdf` | `05` |
| `h9_multiyear/figures/H9_fig4_temporal_robustness_2016_2020.png` | `reference_run/figures/temporal_robustness_simgm_2016_2020.png` | `05` |
| `h9_multiyear/figures/H9_fig4_temporal_robustness_2016_2020.pdf` | `reference_run/figures/temporal_robustness_simgm_2016_2020.pdf` | `05` |
| `h9_multiyear/figures_4schemes_2016_2020/H9F_fig1_budget_2016_2020.png` | `four_schemes/figures/surface_water_budget_2016_2020.png` | `07` |
| `h9_multiyear/figures_4schemes_2016_2020/H9H_fig1_hydrographs_4schemes_HYMAP2L0_2016_2020.png` | `four_schemes/figures/hydrographs_four_schemes_HYMAP2L0_2016_2020.png` | `08` |
| `h10_multicriteria/figures/H10_fig1_pareto_tradeoffs_multi_router.png` | `multicriteria/figures/pareto_tradeoffs_pilot_2018.png` | `06` |
| `h10_multicriteria/figures/H10_fig1_pareto_tradeoffs_multi_router.pdf` | `multicriteria/figures/pareto_tradeoffs_pilot_2018.pdf` | `06` |
| `h12_final/figures_main/F01_domain_network_stations.png` | `main_figures/fig01_domain_network_stations.png` | `10` |
| `h12_final/figures_main/F01_domain_network_stations.pdf` | `main_figures/fig01_domain_network_stations.pdf` | `10` |
| `h12_final/figures_main/F02_noahmp_schemes_and_matrix.png` | `main_figures/fig02_noahmp_schemes_and_matrix.png` | `10` |
| `h12_final/figures_main/F02_noahmp_schemes_and_matrix.pdf` | `main_figures/fig02_noahmp_schemes_and_matrix.pdf` | `10` |
| `h12_final/figures_main/F03_spinup_evolution_2005_2015.png` | `main_figures/fig03_spinup_evolution_2005_2015.png` | `10` |
| `h12_final/figures_main/F03_spinup_evolution_2005_2015.pdf` | `main_figures/fig03_spinup_evolution_2005_2015.pdf` | `10` |
| `h12_final/figures_main/F04_precip_interannual_2016_2020.png` | `main_figures/fig04_precip_interannual_2016_2020.png` | `10` |
| `h12_final/figures_main/F04_precip_interannual_2016_2020.pdf` | `main_figures/fig04_precip_interannual_2016_2020.pdf` | `10` |
| `h12_final/figures_main/F05_multivariable_ET_SM_GRACE_2016_2020.png` | `main_figures/fig05_multivariable_et_sm_grace_2016_2020.png` | `10` |
| `h12_final/figures_main/F05_multivariable_ET_SM_GRACE_2016_2020.pdf` | `main_figures/fig05_multivariable_et_sm_grace_2016_2020.pdf` | `10` |
| `h12_final/figures_main/F06_Qs_Qsb_partition_and_water_balance_2016_2020.png` | `main_figures/fig06_runoff_partition_water_balance_2016_2020.png` | `10` |
| `h12_final/figures_main/F06_Qs_Qsb_partition_and_water_balance_2016_2020.pdf` | `main_figures/fig06_runoff_partition_water_balance_2016_2020.pdf` | `10` |
| `h12_final/figures_main/F07_hydrographs_multiyear_2016_2020.png` | `main_figures/fig07_hydrographs_multiyear_2016_2020.png` | `10` |
| `h12_final/figures_main/F07_hydrographs_multiyear_2016_2020.pdf` | `main_figures/fig07_hydrographs_multiyear_2016_2020.pdf` | `10` |
| `h12_final/figures_main/F08_floods_lowflows_recessions_2016_2020.png` | `main_figures/fig08_floods_lowflows_recessions_2016_2020.png` | `10` |
| `h12_final/figures_main/F08_floods_lowflows_recessions_2016_2020.pdf` | `main_figures/fig08_floods_lowflows_recessions_2016_2020.pdf` | `10` |
| `h12_final/figures_main/F09_fdc_and_router_comparison_2016_2020.png` | `main_figures/fig09_fdc_and_router_comparison_2016_2020.png` | `10` |
| `h12_final/figures_main/F09_fdc_and_router_comparison_2016_2020.pdf` | `main_figures/fig09_fdc_and_router_comparison_2016_2020.pdf` | `10` |
| `h12_final/figures_main/F10_interannual_robustness_wet_vs_dry.png` | `main_figures/fig10_interannual_robustness_wet_vs_dry.png` | `10` |
| `h12_final/figures_main/F10_interannual_robustness_wet_vs_dry.pdf` | `main_figures/fig10_interannual_robustness_wet_vs_dry.pdf` | `10` |
| `h12_final/figures_main/F11_multicriteria_pareto_2016_2020.png` | `main_figures/fig11_multicriteria_pareto_2016_2020.png` | `10` |
| `h12_final/figures_main/F11_multicriteria_pareto_2016_2020.pdf` | `main_figures/fig11_multicriteria_pareto_2016_2020.pdf` | `10` |
| `h12_final/figures_main/F12_conceptual_mechanisms_and_tradeoffs.png` | `main_figures/fig12_conceptual_mechanisms_and_tradeoffs.png` | `10` |
| `h12_final/figures_main/F12_conceptual_mechanisms_and_tradeoffs.pdf` | `main_figures/fig12_conceptual_mechanisms_and_tradeoffs.pdf` | `10` |
| `h12_final/figures_supplementary/FS01_spinup_4layers_and_LAI.png` | `supplementary_figures/figS01_spinup_soil_layers_and_lai.png` | `10` |
| `h12_final/figures_supplementary/FS01_spinup_4layers_and_LAI.pdf` | `supplementary_figures/figS01_spinup_soil_layers_and_lai.pdf` | `10` |
| `h12_final/figures_supplementary/FS02a_ldt_parameter_maps.png` | `supplementary_figures/figS02a_ldt_parameter_maps.png` | `01→10` |
| `h12_final/figures_supplementary/FS02a_ldt_parameter_maps.pdf` | `supplementary_figures/figS02a_ldt_parameter_maps.pdf` | `01→10` |
| `h12_final/figures_supplementary/FS02b_longitudinal_profiles.png` | `supplementary_figures/figS02b_longitudinal_profiles.png` | `01→10` |
| `h12_final/figures_supplementary/FS02b_longitudinal_profiles.pdf` | `supplementary_figures/figS02b_longitudinal_profiles.pdf` | `01→10` |
| `h12_final/figures_supplementary/FS03a_channel_floodplain_5cells.png` | `supplementary_figures/figS03a_channel_floodplain_five_cells.png` | `01→10` |
| `h12_final/figures_supplementary/FS03a_channel_floodplain_5cells.pdf` | `supplementary_figures/figS03a_channel_floodplain_five_cells.pdf` | `01→10` |
| `h12_final/figures_supplementary/FS03b_hydraulic_scorecard_2018.png` | `supplementary_figures/figS03b_hydraulic_scorecard_2018.png` | `02→10` |
| `h12_final/figures_supplementary/FS03b_hydraulic_scorecard_2018.pdf` | `supplementary_figures/figS03b_hydraulic_scorecard_2018.pdf` | `02→10` |
| `h12_final/figures_supplementary/FS04_10stations_kge_pbias_heatmap_2016_2020.png` | `supplementary_figures/figS04_ten_stations_kge_pbias_heatmap_2016_2020.png` | `10` |
| `h12_final/figures_supplementary/FS04_10stations_kge_pbias_heatmap_2016_2020.pdf` | `supplementary_figures/figS04_ten_stations_kge_pbias_heatmap_2016_2020.pdf` | `10` |
| `h12_final/revision/figures/F05_multivariable_ET_SM_GRACE_2016_2020.png` | `process_metrics/figures/fig05_multivariable_et_sm_grace_2016_2020.png` | `13` |
| `h12_final/revision/figures/F05_multivariable_ET_SM_GRACE_2016_2020.pdf` | `process_metrics/figures/fig05_multivariable_et_sm_grace_2016_2020.pdf` | `13` |
| `h12_final/revision/figures/F06_Qs_Qsb_partition_and_water_balance_2016_2020.png` | `process_metrics/figures/fig06_runoff_partition_water_balance_2016_2020.png` | `13` |
| `h12_final/revision/figures/F06_Qs_Qsb_partition_and_water_balance_2016_2020.pdf` | `process_metrics/figures/fig06_runoff_partition_water_balance_2016_2020.pdf` | `13` |
| `h12_final/revision/figures/F08_floods_lowflows_recessions_2016_2020.png` | `process_metrics/figures/fig08_floods_lowflows_recessions_2016_2020.png` | `13` |
| `h12_final/revision/figures/F08_floods_lowflows_recessions_2016_2020.pdf` | `process_metrics/figures/fig08_floods_lowflows_recessions_2016_2020.pdf` | `13` |
| `h12_final/revision/figures/F11_multicriteria_pareto_2016_2020.png` | `process_metrics/figures/fig11_multicriteria_pareto_2016_2020.png` | `13` |
| `h12_final/revision/figures/F11_multicriteria_pareto_2016_2020.pdf` | `process_metrics/figures/fig11_multicriteria_pareto_2016_2020.pdf` | `13` |
| `h12_final/revision/figures/F12_conceptual_mechanisms_and_tradeoffs.png` | `process_metrics/figures/fig12_conceptual_mechanisms_and_tradeoffs.png` | `13` |
| `h12_final/revision/figures/F12_conceptual_mechanisms_and_tradeoffs.pdf` | `process_metrics/figures/fig12_conceptual_mechanisms_and_tradeoffs.pdf` | `13` |
| `h12_final/revision/figures/FS05_revision_diagnostics_floods_recessions_simgm_wb.png` | `process_metrics/figures/figS05_process_diagnostics_floods_recessions_simgm_wb.png` | `13` |
| `h12_final/revision/figures/FS05_revision_diagnostics_floods_recessions_simgm_wb.pdf` | `process_metrics/figures/figS05_process_diagnostics_floods_recessions_simgm_wb.pdf` | `13` |
| `h11_sensitivity/final_summary/figures/F_H11_01_ERA5_vs_IMERG_surface_wb.png` | `sensitivity/summary/figures/fig_sens01_era5_vs_imerg_surface_wb.png` | `18` |
| `h11_sensitivity/final_summary/figures/F_H11_01_ERA5_vs_IMERG_surface_wb.pdf` | `sensitivity/summary/figures/fig_sens01_era5_vs_imerg_surface_wb.pdf` | `18` |
| `h11_sensitivity/final_summary/figures/F_H11_02_ERA5_vs_IMERG_hydrometry.png` | `sensitivity/summary/figures/fig_sens02_era5_vs_imerg_streamflow.png` | `18` |
| `h11_sensitivity/final_summary/figures/F_H11_02_ERA5_vs_IMERG_hydrometry.pdf` | `sensitivity/summary/figures/fig_sens02_era5_vs_imerg_streamflow.pdf` | `18` |
| `h11_sensitivity/final_summary/figures/F_H11_03_ERA5_vs_IMERG_floods_lowflows_recessions.png` | `sensitivity/summary/figures/fig_sens03_era5_vs_imerg_extremes_recessions.png` | `18` |
| `h11_sensitivity/final_summary/figures/F_H11_03_ERA5_vs_IMERG_floods_lowflows_recessions.pdf` | `sensitivity/summary/figures/fig_sens03_era5_vs_imerg_extremes_recessions.pdf` | `18` |
| `h11_sensitivity/final_summary/figures/F_H11_04_SLOPE035_relaxation_and_surface.png` | `sensitivity/summary/figures/fig_sens04_slope035_relaxation_and_surface.png` | `18` |
| `h11_sensitivity/final_summary/figures/F_H11_04_SLOPE035_relaxation_and_surface.pdf` | `sensitivity/summary/figures/fig_sens04_slope035_relaxation_and_surface.pdf` | `18` |
| `h11_sensitivity/final_summary/figures/F_H11_05_SLOPE035_hydrometry_tradeoff.png` | `sensitivity/summary/figures/fig_sens05_slope035_streamflow_tradeoff.png` | `18` |
| `h11_sensitivity/final_summary/figures/F_H11_05_SLOPE035_hydrometry_tradeoff.pdf` | `sensitivity/summary/figures/fig_sens05_slope035_streamflow_tradeoff.pdf` | `18` |
| `h11_sensitivity/final_summary/figures/F_H11_06_H11_before_after_summary.png` | `sensitivity/summary/figures/fig_sens06_sensitivity_before_after_summary.png` | `18` |
| `h11_sensitivity/final_summary/figures/F_H11_06_H11_before_after_summary.pdf` | `sensitivity/summary/figures/fig_sens06_sensitivity_before_after_summary.pdf` | `18` |

---

## 6. Label & Column Alias Map (for Reproducibility Checks)

During functional renaming, shorthand router/experiment labels, two routing output directory prefixes (`h82_`, `benchmark_h2_`), and one legacy column name inside CSV tables (`H2_L0`, `H3_FP1`, `H3_KINE_FP1`, `H3_KINE_FP0`, `H3_KINE_HGT`, `H3_INER_FP1`, `H3_INER_FP2`, `H3_KINE_MAN`, `H3_KINE_HM`, `H3 Kine FP1 (std)`, `H3 Kine FP0 (H8.1)`, `H3 Kine FP1 +RivHgt`, `H3 Iner FP1 (orig)`, `H3 Iner FP2 (merged)`, `H3 Kine FP1 +RivMan`, `H3 Kine FP1 +HgtMan`, `H8.1`, `RefH2`, `H2_L0_SIMGM_5y`, `H2_L1_SIMGM_5y`, `H3_FP1_SIMGM_5y`, `H11.1`, `H11.2`, `SCH96_IMERG`, `SCH96_ERA5`, `SCH96_S035`, `flddph1_at_peak_reconstructed_m`, `h82_`, `benchmark_h2_`) were expanded to explicit functional names (`HyMAP2_L0`, `HyMAP3_FP1`, `HyMAP3_KINE_FP1`, `HyMAP3_KINE_FP0`, `HyMAP3_KINE_HGT`, `HyMAP3_INER_FP1`, `HyMAP3_INER_FP2`, `HyMAP3_KINE_MAN`, `HyMAP3_KINE_HM`, `HyMAP-3 Kine FP1 (std)`, `HyMAP-3 Kine FP0 (no-fp)`, `HyMAP-3 Kine FP1 +RivHgt`, `HyMAP-3 Iner FP1 (orig)`, `HyMAP-3 Iner FP2 (merged)`, `HyMAP-3 Kine FP1 +RivMan`, `HyMAP-3 Kine FP1 +HgtMan`, `NoFloodplain`, `Ref2D`, `HyMAP2_L0_SIMGM_5y`, `HyMAP2_L1_SIMGM_5y`, `HyMAP3_FP1_SIMGM_5y`, `ERA5_forcing`, `SLOPE035`, `SCHAAKE96_IMERG`, `SCHAAKE96_ERA5`, `SCHAAKE96_SLOPE035`, `fld_depth_l1_at_peak_reconstructed_m`, `hydraulics_`, `benchmark_2018_`), and `NoahMP_Morocco` spin-up JSON reference paths are `h8_3_multiyear_ref/SPINUP_{scheme}_2005_2015/validated/SPINUP_GATE_SUMMARY.json`. `scripts/99_reproducibility_check.py` normalizes these known string/column aliases while asserting exact (`<= 1e-6`) numeric identity across every numeric column.
