# Repository Status — `noahmp-hymap-process-evaluation`

**Last updated:** `2026-12-16`

---

## 1. Scientific Question and Manuscript Status

**Scientific question:** How do the four **Noah-MP v4.0.1** runoff/groundwater schemes (`SIMGM`, `SIMTOP`, `Schaake96`, `BATS`) and two offline river routers (**HyMAP-2 `linres=0`** vs **HyMAP-3 `kinematic FP1`**) control runoff generation, flood peaks, recessions, low flows, and multi-variable water budgets over semi-arid Northern Morocco (`2016–2020`), and to what extent can forcing error (`IMERG` vs `ERA5`), LSM parameterization (`SLOPE`), and global HyMAP hydraulic parameters be separated?

- **Active branch / last pushed commit:** `main` / `2994ebc` (`2026-12-15`)
- **Manuscript status:** Multi-year `2016–2020` evaluation and targeted `ERA5`/`SLOPE` sensitivities are complete and validated (`VALIDATION.md`), and an outline exists in `docs/manuscript_outline.md`; `manuscript/` is currently empty (`.gitkeep`), awaiting expert feedback from Dr. Augusto Getirana (via the review package in `docs/review_augusto/`) and internal review with the team hydrologist before freezing the routing reference and drafting.

---

## 2. Repository Layout

```text
noahmp-hymap-process-evaluation/
├── configs/        # paths.yaml (NOAHMP_ROOT) and experiments.yaml (schemes, routers, 10-gauge metadata)
├── data/           # Git-ignored frozen reference archive (data/reference/) for 99_reproducibility_check.py
├── docs/           # Syntheses, protocols, manuscript_outline.md, NAMING_MAP.md, review_augusto/ (ABH-free)
├── jobs/           # SLURM batch scripts (01–06 core pipeline + 07 Augusto review package)
├── logs/           # Git-ignored SLURM logs
├── manuscript/     # Target folder for manuscript draft (currently empty)
├── results/        # Git-ignored generated tables, NPZ caches, figures, and review_augusto/{shareable,internal}/
├── scripts/        # Numbered pipeline scripts (01–18 core, 19–21 Augusto review package, 99_reproducibility_check.py)
├── src/            # Internal package noahmp_hymap_eval (paths, metrics, plotting helpers)
├── environment.yml # Conda environment specification (postproc_env)
├── PLAN.md         # Study plan
└── VALIDATION.md   # Deliverable reproducibility audit report
```

---

## 3. Dependencies

- **`NOAHMP_ROOT`:** `../../NoahMP_Morocco` (configured in `configs/paths.yaml`, overridable via environment variable)
- **Simulation tag used:** `NoahMP_Morocco` tag **`hydro-eval-sims-v1`** (commit `282b62c`)
- **Simulations read (read-only):** `spinup_reference_2005_2015/SPINUP_OPL`, `smap_assimilation_2016_2020/OPL_noirr_2016_2020` (`SIMGM`), `runoff_schemes_2005_2020/` (`SIMTOP`, `Schaake96`, `BATS` spin-ups + `2016–2020` runs), `runoff_schemes_pilot_2018/`, `routing/{output,ldt_hymap,runoff_remap_180x120}`, `routing_sensitivity_floodplain_2018/`, `routing_sensitivity_hydraulics_2018/`, and `sensitivity_forcing_and_drainage/{era5_forcing,drainage_slope_schaake96}`.
- **Reference data read in `NoahMP_Morocco`:** `data/Hymap_params_from_Augusto/extracted/lis_param`, `data/lis_input/lis_input_NorthMor_5km.nc`, `data/validation/precipitation/{MSWEP/mswep_1979_2020.nc,ERA5/era5_total_precipitation.nc}`, `data/validation/evapotranspiration/{GLEAM/raw,WaPOR/WaPOR_v3_AETI}`, `data/observations/SMAP_SPL3SMP_E`, `data/validation/soil_moisture/{ESA_CCI/raw,ASCAT/raw}`, `data/validation/vegetation/Copernicus_LAI/NorthMor`, `data/validation/water_storage/GRACE_GRACEFO/raw/`, and restricted ABH streamflow (`data/streamflow_clean/{obs_daily.csv,obs_monthly.csv}`).

---

## 4. Validation (`99_reproducibility_check.py`)

Re-executed on **`2026-12-16`** in `postproc_env` (`PYTHONPATH=src python -B scripts/99_reproducibility_check.py`):

- **Total checked: `180/180` deliverables (`0 FAIL`, `0 MISSING_NEW`, `max_rel_err = 0.0`):**
  - **CSV tables (`88/88`):** `86 PASS` (`max_rel_err = 0.0`) + `2 NO_REF` standalone additions (`lai_vs_copernicus_four_schemes_2016_2018.csv`, `sensitivity_sebou_seasonal_pbias.csv`).
  - **NPZ caches (`5/5`):** `5 PASS` (`max_rel_err = 0.0`).
  - **Spin-up gate JSONs (`3/3`):** `3 PASS` (`max_rel_err = 0.0`).
  - **Figures (`84/84` = `43` PNG + `41` PDF):** `58 PASS` + `26 PASS_TITLE_OR_FONT` (cleaned functional titles/legends; `43/43` PNG pixel-exact vs pre-rename clean run).
- **Summary output:** `results/reproducibility_check_reference.csv` (100% consistent with `VALIDATION.md`).

---

## 5. Key Results (Quantified and Sourced)

1. **Daily Bouregreg streamflow favors `HyMAP-2 L0` over `HyMAP-3 FP1` across every scheme (`2016–2020`):** Mean wet-season (`Oct–May`) KGE across Lalla Chafia and Sidi Jabeur reaches **`+0.362`** (`BATS`), **`+0.355`** (`SIMTOP`), **`+0.272`** (`Schaake96`), and **`+0.014`** (`SIMGM`) under `HyMAP-2 L0`, but drops to **`+0.144`**, **`+0.030`**, **`+0.022`**, and **`−0.229`** under `HyMAP-3 FP1`. *(Source: `results/multicriteria/tables/multicriteria_matrix_2016_2020.csv`)*
2. **High-flow-day skill (`P75`, `N = 457 d`; `P90`, `N = 183 d`) collapses under `HyMAP-3 FP1`:** At Lalla Chafia, `SIMTOP` `P75`/`P90` KGE falls from **`+0.502` / `+0.402`** (`HyMAP-2 L0`) to **`+0.101` / `−0.089`** (`HyMAP-3 FP1`); at Sidi Jabeur, `BATS` `P75`/`P90` KGE falls from **`+0.350` / `+0.249`** to **`−0.196` / `−0.330`**. *(Source: `results/four_schemes/tables/flood_thresholds_daily_2016_2020.csv`)*
3. **Recessions succeed under `HyMAP-2 L0` (`7/8` pairs `≥ 50%`) but fail under `HyMAP-3 FP1` (`1/8`):** Across `111` observed Bouregreg recession segments (`2016–2020`), mean strict monotonic reproduction is **`71.2%`** (`Schaake96`), **`68.6%`** (`SIMTOP`), **`63.2%`** (`BATS`), and **`53.4%`** (`SIMGM`) under `HyMAP-2 L0`, dropping to **`47.9%`**, **`39.5%`**, **`44.2%`**, and **`27.6%`** under `HyMAP-3 FP1`. *(Sources: `results/multicriteria/tables/multicriteria_matrix_2016_2020.csv`, `results/process_metrics/tables/recessions_summary_by_period_2016_2020.csv`)*
4. **Severe Upper Sebou negative bias under `IMERG` partially closes in `Oct–May` under `ERA5`:** Under `IMERG` (`2016–2020`), core Upper Sebou stations (`Azzaba`, `Ain Timedrine`, `Dar El Hamra`) show `PBIAS` of **`−77.3%` to `−83.7%`** under `SIMGM`/`Schaake96` (`−45.1%` to `−53.5%` under `BATS`, `−60.2%` to `−65.6%` under `SIMTOP`). Switching to hourly `ERA5` reduces `BATS` `Oct–May` bias to **`−5.19%`** (`Azzaba`) and **`−4.43%`** (`Ain Timedrine`), while overshooting `Pont de Mdez` (`+98.87%`) and leaving **`−29.15%` to `−30.63%`** `JJAS` deficits; `Schaake96` remains **`−77.8%` to `−78.8%`** (`Oct–May`). *(Sources: `results/four_schemes/tables/streamflow_metrics_ten_stations_2016_2020.csv`, `results/sensitivity/summary/tables/sensitivity_sebou_seasonal_pbias.csv`)*
5. **Global LDT hydraulic parameters hit semi-arid floor/ceiling limits on `99.94%` of active cells:** Across `15,937` active NorthMor cells, `rivhgt = 0.50 m` and `rivman = 0.10416 s m⁻¹/³` on **`15,927/15,937` (`99.94%`)**, `fldman` has median **`0.0411`** (`< rivman` on `100%` of cells), and `grarea / geom_area` spans **`0.0008–6.93`** (`31.5% < 0.5`, `19.8% > 1.5`). *(Sources: `results/hydraulics/tables/ldt_hydraulic_parameter_provenance.csv`, `results/review_augusto/shareable/tables/summary_hydraulic_params.csv`)*
6. **Isolated 2018 hydraulic sensitivities recover a major share of `HyMAP-3` distortion:** Raising `rivhgt` (`+RivHgt`) cuts domain `FloodStor` by **`−60%` to `−73%`** (`1,191 → 450 Mm³` `SIMTOP`), and lowering `rivman` to `0.035` cuts `FloodStor` by **`−46%` to `−48%`** while raising Lalla Chafia 2018 KGE (`SIMTOP +0.235 → +0.437`); `FP0` turns the floodplain into a static sink (`5,456–7,095 Mm³`), and `Local Inertia FP2` collapses (`Q = 0`, **`2.61–6.95%`** restart mass error). *(Sources: `results/hydraulics/tables/routing_mass_balance_restarts_2018.csv`, `results/hydraulics/tables/streamflow_and_flood_metrics_eight_stations_2018.csv`)*
7. **Surface water-budget closure & `SIMGM` dry-season baseflow excess:** `SIMTOP`, `Schaake96`, and `BATS` close annual domain water budgets within **`0.38–0.44 mm/yr`**, whereas `SIMGM` exhibits **`−1.88` to `−5.86 mm/yr`** `float32` `WA` rounding residuals and **`+431.1%` `JJAS` bias** at Lalla Chafia (`HyMAP-2 L0`). *(Sources: `results/four_schemes/tables/water_budget_four_schemes_2016_2020.csv`, `results/four_schemes/tables/streamflow_metrics_ten_stations_2016_2020.csv`)*

---

## 6. Known Issues and Open Points

1. **Upper Sebou bias (`−76%` to `−86%` on `Schaake96`/`SIMGM` mainstem/tributary gauges; `−45%` to `−54%` on `BATS`) requires an observed `P − ET vs Q` water balance:** Sensitivity tests with `ERA5` and `SLOPE=0.35` did not resolve `Schaake96` or the `JJAS` dry-season deficit. A standalone observational water-balance check (`P_obs/ERA5/MSWEP − ET_GLEAM/WaPOR` vs observed `Q`) is planned to separate precipitation undercatch from Middle Atlas karstic storage/inter-basin transfers and abstractions.
2. **Suspect LDT hydraulic parameters:** `rivman = 0.10416` on `99.94%` of active cells (`> fldman` median `0.0411` everywhere), `rivhgt = 0.50 m` on `15,927/15,937` cells, `rivwth_merged` narrowing incised gauges `2.5–3.8×` (and inflating `Dar El Hamra` to `884.5 m`), and `grarea / geom_area` spanning `0.0008–6.93` (~`0.4–7` across typical interior/mountain cells). Requires Dr. Augusto Getirana's guidance before finalizing HyMAP-3 physics conclusions.
3. **Runoff remapping volume loss (`~4%` domain, `−3.8%` to `−16.9%` per basin):** The 4-corner geometric remap (`121×181 → 120×180`) nearly conserves geometric flux (`S2/S1 = 100.0002%`), but applying `HYMAP_grid_area` (`grarea`) reduces domain volume by **`−3.86%`** (`S4/S3`, 2018 SIMGM OL; `−3.00%` 2018 BATS; plus `−1.59%` mask exclusion) and shifts Bouregreg/Upper Sebou sub-basin volumes by **`−3.8%` to `−16.9%`** under `SIMGM` (`Azzaba −9.5%`, `Ain Timedrine −10.1%`, `Pont de Mdez −9.2%`, `Dar El Hamra −15.8%`, `Pont Ait Aissa −16.9%`; `−4.1%` to `−15.5%` under `BATS`), with `−27.7%` under-weighting above `1,000 m`. *(Source: `results/review_augusto/shareable/tables/summary_remap_volume_by_basin.csv`)*
4. **Weak multi-criteria Pareto discrimination:** Over `2016–2020`, three schemes (`SIMTOP`, `Schaake96`, `BATS`) remain non-dominated under both routers without subjective weighting, and `SIMGM` re-enters the `No2018` front via wet/dry interannual bias compensation.
5. **Intermittency metrics to add:** Zero days `<= 0.10 m³/s` are simulated by any scheme, router, `ERA5`, or `SLOPE=0.35` run (`results/process_metrics/tables/lowflows_process_daily_2016_2020.csv`). Dedicated intermittency, zero-flow spell, and transmission-loss diagnostics remain to be designed with the team hydrologist.
6. **Technical items:** `scripts/10` indexes 2D `Copernicus_LAI` V1.0.1 arrays as 3D (`n_dekads = 0`, preserved verbatim for `0.0` reproducibility until manuscript table freeze); `11/61` unrun Wave-2 `simulation_runs` entries in `configs/paths.yaml` are gracefully skipped; `manuscript/` is empty.

---

## 7. Next Steps

1. **[Immediate — internal review]** Review the two-version Augusto Getirana dossier (`results/review_augusto/shareable/` and `results/review_augusto/internal/`) with the team hydrologist (intermittency protocol, station flow regimes, threshold period, ABH privacy scope).
2. **[External expert review]** Send the strictly ABH-free shareable PDF (`results/review_augusto/shareable/augusto_hymap_review_shareable.pdf`) and cover email (`docs/review_augusto/email_draft.md`) to Dr. Augusto Getirana.
3. **[Post-review]** Execute the observed `P − ET vs Q` Sebou balance check, add agreed intermittency metrics, decide on LDT parameter revision / HyMAP-3 Faster benchmarking, fix 2D `Copernicus_LAI` reading in `scripts/10`, and freeze the reference router (unblocking optional streamflow work in `smap-attributable-rescaling`).
4. **[Manuscript drafting]** Draft the full manuscript in `manuscript/` from `docs/manuscript_outline.md`.

---

## 8. Data Restrictions (ABH)

Governed by [`docs/data_privacy_abh_policy.md`](docs/data_privacy_abh_policy.md):
- **Never in Git or shareable dossiers:** Class A ABH series (`obs_daily.csv`, `obs_monthly.csv`) and Class B reconstructible derivatives (observed means, peaks, volumes, thresholds in `m³/s`, recession constants, zero-flow counts, observed hydrographs, or invertible `(Qsim, PBIAS)` pairs).
- **Allowed in Git and `results/review_augusto/shareable/` (Class C):** Dimensionless scores (`KGE`, `r`, `alpha`, `beta`, `PBIAS` alone), model-vs-model comparisons, simulated fluxes/storages, and LDT/HyMAP parameters.
- **Internal review copy (`results/review_augusto/internal/`):** Strictly git-ignored, watermarked `INTERNAL — ABH data, not for distribution`, and restricted to UM6P / team hydrologist review.
