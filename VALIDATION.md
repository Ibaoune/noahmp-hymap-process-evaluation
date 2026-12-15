# End-to-End Reproducibility Validation Report

**Repository:** `noahmp-hymap-process-evaluation`  
**Simulation reference:** `NoahMP_Morocco` (`main`, tag `hydro-eval-sims-v1`)  
**Validation date:** `2026-12-11`  
**Verification script:** `scripts/99_reproducibility_check.py`  
**Tolerance criterion:** exact match or relative numeric error `<= 1e-6`; pixel-by-pixel RGB comparison on PNG figures.  
**Data privacy compliance:** zero observed ABH discharge values, series, peaks, volumes, observed recession constants, or zero-flow counts appear in this report (see `docs/data_privacy_abh_policy.md`).

---

## 1. Executive Summary

The complete functional evaluation workflow (`scripts/01` through `scripts/18`) was executed from scratch in a clean `results/` directory via `jobs/run_full_workflow.sh` (6 chained SLURM post-processing jobs, `6/6 COMPLETED`, `ExitCode 0:0`, total wall-clock `02:31:32`). All **180 deliverables** (`88` CSV tables, `5` NPZ caches, `3` spin-up gate JSON summaries, and `84` figures [`43` PNG + `41` PDF]) were verified using `scripts/99_reproducibility_check.py` against two independent baselines via the machine-readable crosswalk in `docs/NAMING_MAP.md`:

| Deliverable category | Count | (a) vs. `NoahMP_Morocco` originals | (b) vs. pre-rename `results_before_rename/` | Max numeric relative error |
|---|---:|---|---|---:|
| CSV tables | 88 | **86 REPRODUCED** (`0.0`) + 2 `NO_REF` (standalone additions) | **88 REPRODUCED** (`0.0`) | `0.0` |
| NPZ caches | 5 | **5 REPRODUCED** (`0.0`) | **5 REPRODUCED** (`0.0`) | `0.0` |
| Spin-up gate JSONs | 3 | **3 REPRODUCED** (`0.0`, excl. timestamp/path) | **3 REPRODUCED** (`0.0`, excl. timestamp/path) | `0.0` |
| Figures (PNG) | 43 | **17 PIXEL-EXACT** + **26 TITLE/LEGEND-CLEANED** | **17 PIXEL-EXACT** + **26 TITLE/LEGEND-CLEANED** | `0.0` (underlying data) |
| Figures (PDF) | 41 | **41 VALID** (17 byte-identical, 24 title/legend-cleaned) | **41 VALID** (17 byte-identical, 24 title/legend-cleaned) | `0.0` (underlying data) |
| **Total** | **180** | **178/178 matched + 2 explained additions (0 FAIL)** | **180/180 matched (0 FAIL)** | **`0.0`** |

- **Zero failures (`0 FAIL`, `0 MISSING_NEW`).**
- **Zero unexplained discrepancies.**
- **Zero calculation changes:** every numerical column across all 88 tables, every array in all 5 NPZ caches, and every numerical field in all 3 spin-up JSON summaries reproduced with `max_rel_err = 0.0` and `0` NaN mismatches.
- **No external-project data dependencies:** precipitation intercomparison (`scripts/05_reference_run_multivariable_evaluation.py`) and figure `fig04` run directly from the local `MSWEP` and `ERA5` copies under `${NOAHMP_ROOT}/data/validation/precipitation/`.

---

## 2. SLURM Revalidation Jobs

All jobs ran on 1 compute node (`partition=compute`, Conda environment `postproc_env`, Python `3.11.15`, `MPLCONFIGDIR` and `XDG_CACHE_HOME` confined to `logs/`):

| Order | SLURM Job ID | Job script | Scripts executed | Dependency | State | Exit code | Elapsed |
|---:|---:|---|---|---|---|---|---:|
| 1 | `8593887` | `jobs/job_01_hydraulics_and_spinup.slurm` | `01`, `02`, `03`, `04` (×3), `06` | — | `COMPLETED` | `0:0` | `00:08:02` |
| 2 | `8593888` | `jobs/job_02_four_schemes_evaluation.slurm` | `07`, `08`, `09` | — | `COMPLETED` | `0:0` | `01:10:28` |
| 3 | `8593889` | `jobs/job_03_reference_and_sensitivity_extracts.slurm` | `05`, `16`, `17` | — | `COMPLETED` | `0:0` | `00:44:20` |
| 4 | `8593890` | `jobs/job_04_main_figures_and_tables.slurm` | `10` | `afterok:8593887:8593888:8593889` | `COMPLETED` | `0:0` | `00:44:56` |
| 5 | `8593891` | `jobs/job_05_process_metrics_and_tradeoffs.slurm` | `11`, `12`, `13` | `afterok:8593888:8593890` | `COMPLETED` | `0:0` | `00:13:50` |
| 6 | `8593892` | `jobs/job_06_sensitivity_evaluation_and_figures.slurm` | `14`, `15`, `18` | `afterok:8593889:8593891` | `COMPLETED` | `0:0` | `00:21:36` |

---

## 3. Explained Naming and Rendering Differences

All non-verbatim differences between regenerated deliverables and legacy baselines are strictly due to functional naming cleanup (no calculation change):

1. **Two CSV tables marked `NO_REF` vs. `NoahMP_Morocco` (both `REPRODUCED` with `0.0` error vs. `results_before_rename/`):**
   - `main_figures/tables/lai_vs_copernicus_four_schemes_2016_2018.csv` (`12` rows, script `10`): the historical `NoahMP_Morocco` batch job timed out while decompressing Copernicus LAI archives; the standalone job ran to completion and reproduced the exact pre-rename baseline (`0.0`).
   - `sensitivity/summary/tables/sensitivity_sebou_seasonal_pbias.csv` (`40` rows, script `17`): in `NoahMP_Morocco`, script `17` printed seasonal PBIAS to stdout; here `job_03` passes `--out-pbias-csv` to persist the aggregate (ABH-free) table, matching the pre-rename baseline (`0.0`).
2. **Normalized string/column aliases in 17 CSV tables (exact `0.0` numeric identity):**
   - Shorthand router/experiment codes in string columns and one reconstructed depth column name in `hydraulics/tables/channel_floodplain_five_cells_2018.csv` were expanded to explicit functional names (complete 27-entry alias map in `docs/NAMING_MAP.md` Section 6). All numeric values across every row and column match with `max_rel_err = 0.0`.
3. **26 PNG figures marked `PASS_TITLE_OR_FONT` (vs. 17 bit-exact `PIXEL_EXACT` PNGs):**
   - All **17 PNG figures** whose titles, legends, and tick labels contained no legacy phase codes (`hydrographs_four_schemes_HYMAP2L0_2016_2020`, `fig01`, `fig03`, `fig04`, `fig05`, `fig06`, `fig08`, `fig10`, `fig11`, `fig12`, `figS01`, `figS04`, and refined `fig05`, `fig06`, `fig08`, `fig11`, `fig12`) are **bit-for-bit pixel-identical (`MAD = 0.0000`, identical PNG byte size)** to both `NoahMP_Morocco` and `results_before_rename/`.
   - The remaining **26 PNG figures** (`01`: 3, `02`: 3, `05`: 4, `06`: 1, `07`: 1, `10`: 3 main + 4 supplementary copies from `01`/`02`, `13`: 1 supplementary, `18`: 6 sensitivity summary) had legacy phase codes stripped from their `suptitle`, legend, or tick text. On 24 of the 26 PNGs, canvas dimensions are identical (`pct_diff` typically `0.09%–2.52%`, up to `6.20%–10.79%` where expanded router names or legend placement shifted tight margins); on `channel_floodplain_five_cells.png` (and its copy `figS03a`), `bbox_inches="tight"` widened the canvas by `53 px` (`5037` vs `4984 px`) to accommodate the expanded router label. Every underlying data table and cache is `0.0` identical.

---

## 4. Deliverable-by-Deliverable Validation Summary

### 4.1 CSV Tables (`88` total)

| Output directory | Tables | Producer | Rows | vs. `NoahMP_Morocco` | vs. `results_before_rename/` | Max rel. err |
|---|---:|---|---:|---|---|---:|
| `hydraulics/tables/` | 12 | `01`, `02`, `03` | 10–400 | 12/12 `REPRODUCED` (1 exact, 11 label-normalized) | 12/12 `REPRODUCED` | `0.0` |
| `spinup/tables/` | 3 | `04` | 11 | 3/3 `REPRODUCED` (exact) | 3/3 `REPRODUCED` | `0.0` |
| `reference_run/tables/` | 8 | `05` | 5–200 | 8/8 `REPRODUCED` (7 exact, 1 label-normalized) | 8/8 `REPRODUCED` | `0.0` |
| `four_schemes/tables/` | 15 | `07`, `08` | 2–80,388 | 15/15 `REPRODUCED` (exact) | 15/15 `REPRODUCED` | `0.0` |
| `multicriteria/tables/` | 4 | `06`, `09` | 8–12 | 4/4 `REPRODUCED` (2 exact, 2 label-normalized) | 4/4 `REPRODUCED` | `0.0` |
| `main_figures/tables/` | 8 | `10` | 4–240 | 7/8 `REPRODUCED` (exact) + 1 `NO_REF` (`lai_vs_copernicus`) | 8/8 `REPRODUCED` | `0.0` |
| `process_metrics/tables/` | 17 | `11`, `12`, `13` | 3–888 | 17/17 `REPRODUCED` (exact) | 17/17 `REPRODUCED` | `0.0` |
| `sensitivity/era5_forcing/` | 8 | `14` | 24–444 | 8/8 `REPRODUCED` (exact) | 8/8 `REPRODUCED` | `0.0` |
| `sensitivity/drainage_slope/` | 8 | `15` | 12–333 | 8/8 `REPRODUCED` (exact) | 8/8 `REPRODUCED` | `0.0` |
| `sensitivity/summary/tables/` | 5 | `16`, `17`, `18` | 7–495 | 4/5 `REPRODUCED` (2 exact, 2 label-normalized) + 1 `NO_REF` (`sebou_seasonal_pbias`) | 5/5 `REPRODUCED` | `0.0` |

### 4.2 NPZ Caches (`5` total)

| Cache path (under `results/`) | Producer | Arrays | vs. `NoahMP_Morocco` | vs. `results_before_rename/` | Max rel. err |
|---|---|---:|---|---|---:|
| `four_schemes/cache/smap_2016_2020.npz` | `07` | 1 | `REPRODUCED` (exact) | `REPRODUCED` (exact) | `0.0` |
| `process_metrics/cache/routing_ten_stations_daily_2016_2020.npz` | `11` | 80 | `REPRODUCED` (exact) | `REPRODUCED` (exact) | `0.0` |
| `process_metrics/cache/routing_sws_monthly_mm_2016_2020.npz` | `11` | 20 | `REPRODUCED` (exact) | `REPRODUCED` (exact) | `0.0` |
| `process_metrics/cache/noahmp_aggregates_2016_2020.npz` | `12` | 58 | `REPRODUCED` (exact) | `REPRODUCED` (exact) | `0.0` |
| `process_metrics/cache/simgm_2020_wb_tiles.npz` | `12` | 4 | `REPRODUCED` (exact) | `REPRODUCED` (exact) | `0.0` |

### 4.3 Spin-up Gate JSON Summaries (`3` total)

| Gate JSON path (under `results/`) | Producer | Fields compared | vs. `NoahMP_Morocco` | vs. `results_before_rename/` | Max rel. err |
|---|---|---:|---|---|---:|
| `spinup/gates/R2_SIMTOP_spinup_gate_summary.json` | `04` | 10 | `REPRODUCED` (exact excl. timestamp/path) | `REPRODUCED` | `0.0` |
| `spinup/gates/R3_SCHAAKE96_spinup_gate_summary.json` | `04` | 10 | `REPRODUCED` (exact excl. timestamp/path) | `REPRODUCED` | `0.0` |
| `spinup/gates/R4_BATS_spinup_gate_summary.json` | `04` | 10 | `REPRODUCED` (exact excl. timestamp/path) | `REPRODUCED` | `0.0` |

### 4.4 Figures (`84` files: `43` PNG + `41` PDF)

| Figure group (under `results/`) | Producer | Files (PNG / PDF) | Pixel-exact PNGs | Title/legend-cleaned PNGs | PDF status |
|---|---|---:|---:|---:|---|
| `hydraulics/figures/` | `01`, `02` | 6 / 6 | 0 | 6 | 6/6 `VALID` |
| `reference_run/figures/` | `05` | 4 / 4 | 0 | 4 | 4/4 `VALID` |
| `four_schemes/figures/` | `07`, `08` | 2 / 0 | 1 | 1 | — |
| `multicriteria/figures/` | `06` | 1 / 1 | 0 | 1 | 1/1 `VALID` |
| `main_figures/` (`fig01`–`fig12`) | `10` | 12 / 12 | **9** (`fig01,03,04,05,06,08,10,11,12`) | 3 (`fig02,07,09`) | 12/12 `VALID` |
| `supplementary_figures/` (`figS01`–`figS04`) | `10` (`01`/`02` copies) | 6 / 6 | **2** (`figS01,figS04`) | 4 (`figS02a,S02b,S03a,S03b`) | 6/6 `VALID` |
| `process_metrics/figures/` (refined main + `figS05`) | `13` | 6 / 6 | **5** (`fig05,06,08,11,12`) | 1 (`figS05`) | 6/6 `VALID` |
| `sensitivity/summary/figures/` (`fig_sens01`–`06`) | `18` | 6 / 6 | 0 | 6 | 6/6 `VALID` |
| **Total** | — | **43 / 41** | **17** | **26** | **41/41 `VALID`** |

---

## 5. Post-Validation Cleanup and Repository Hygiene

- Following 100% validation against both `NoahMP_Morocco` and `results_before_rename/`, the temporary `results_before_rename/` directory was removed, leaving only the clean regenerated `results/` tree on Lustre (strictly git-ignored).
- Machine-readable audit tables remain stored locally (git-ignored) at `results/reproducibility_check_noahmp_morocco.csv` and `results/reproducibility_check_before_rename.csv`.

---

## 6. Revalidation after simulation-directory renaming (`2026-12-14`)

Following the functional renaming of `NoahMP_Morocco/experiments/NorthMor/` (see `docs/NAMING_MAP.md` Section 1 & Section 6 for the complete crosswalk), retirement of legacy analysis folders from `NoahMP_Morocco`, and local archiving of the 178 validation baseline deliverables and 5 pilot-2018 input CSVs into `data/reference/` (SHA-256 verified in `data/reference/MANIFEST_sha256.tsv`), the entire 6-job workflow (`scripts/01`–`scripts/18`) was re-executed from scratch into a fresh `results/` directory (with zero calculation changes in any script):

| Order | SLURM Job ID | Job script | Scripts executed | State | Exit code | Elapsed |
|---:|---:|---|---|---|---:|---:|
| 1 | `8607271` | `jobs/job_01_hydraulics_and_spinup.slurm` | `01`, `02`, `03`, `04` (×3), `06` | `COMPLETED` | `0:0` | `00:08:12` |
| 2 | `8607272` | `jobs/job_02_four_schemes_evaluation.slurm` | `07`, `08`, `09` | `COMPLETED` | `0:0` | `01:08:54` |
| 3 | `8607273` | `jobs/job_03_reference_and_sensitivity_extracts.slurm` | `05`, `16`, `17` | `COMPLETED` | `0:0` | `00:37:41` |
| 4 | `8607834` | `jobs/job_04_main_figures_and_tables.slurm` | `10` | `COMPLETED` | `0:0` | `00:46:00` |
| 5 | `8607835` | `jobs/job_05_process_metrics_and_tradeoffs.slurm` | `11`, `12`, `13` | `COMPLETED` | `0:0` | `00:11:33` |
| 6 | `8607836` | `jobs/job_06_sensitivity_evaluation_and_figures.slurm` | `14`, `15`, `18` | `COMPLETED` | `0:0` | `00:22:52` |

### Verification Results (`scripts/99_reproducibility_check.py --baseline-dir results_before_rename`)

- **Against `data/reference/validation_baseline/` (`180` deliverables, `exit code 0`):** Exact same classification as Section 1 — **`0 FAIL`**, **`0 MISSING_NEW`**, **`max_rel_err = 0.0`**:
  - `CSV` (`88`): **`86 PASS` + `2 NO_REF`** (`max_rel_err = 0.0`, including the 2 routing output directory prefix aliases added in `docs/NAMING_MAP.md` Section 6 for `routing_mass_balance_{stability,restarts}_2018.csv`)
  - `NPZ` (`5`): **`5/5 PASS`** (`max_rel_err = 0.0`)
  - `JSON` (`3`): **`3/3 PASS`** (`max_rel_err = 0.0`)
  - `FIG` (`84`): **`58 PASS`** (`17` pixel-exact PNG + `41` valid PDF) + **`26 PASS_TITLE_OR_FONT`**
- **Against `results_before_rename/` (`180` deliverables, `exit code 0`):**
  - **`CSV` (`88`): `88/88 PASS` (`max_rel_err = 0.0`)**
  - **`NPZ` (`5`): `5/5 PASS` (`max_rel_err = 0.0`)**
  - **`JSON` (`3`): `3/3 PASS` (`max_rel_err = 0.0`)**
  - **`FIG` (`84`): `84/84 PASS` (`43/43` PNG pixel-exact + `41/41` PDF valid)**
- **Cleanup:** `results_before_rename/` removed after verification; machine-readable check tables saved at `results/reproducibility_check_reference.csv` and `results/reproducibility_check_before_rename.csv`.

---

## 7. Revalidation after validation-data cropping (`2026-12-15`)

Following the spatial cropping of three heavy validation datasets in `NoahMP_Morocco/data/validation/` to the `[27.0–39.0° N, −13.0..+2.0° E]` box around NorthMor (bit-for-bit verified across all timesteps/pixels; see `NoahMP_Morocco/docs/DATA.md` Section 7):

- `ERA5/era5_total_precipitation.nc` (`221×421` -> `49×61`, same filename, `31,499/31,499` timesteps bit-identical)
- `MSWEP/mswep_1979_2020.nc` (`220×220` -> `120×140`, same filename, `15,341/15,341` timesteps bit-identical)
- `Copernicus_LAI/NorthMor/` (`506` plain NetCDF4 files `4032×5040` replacing global ZIPs; `configs/paths.yaml` key `copernicus_lai_dir` repointed and `scripts/10_main_figures_and_tables.py` updated to read plain `.nc` files directly with zero calculation change)

All affected deliverables were re-executed on SLURM and audited via `scripts/99_reproducibility_check.py`:

| Stage | SLURM Job ID | Scripts executed | Datasets exercised | State | Exit code | Elapsed |
| :--- | ---: | :--- | :--- | :---: | :---: | ---: |
| D4c (ERA5 + MSWEP) | `8617933` | `05`, `14`, `18`, `99` | Cropped `ERA5` & `MSWEP` | `COMPLETED` | `0:0` *(P2 checks)* | `00:41:04` |
| D4c + D5c (ERA5 + MSWEP + Copernicus LAI) | `8618543` | `10`, `99` | Cropped `ERA5`, `MSWEP`, `Copernicus_LAI/NorthMor/` | `COMPLETED` | `0:0` | `00:31:41` |

### Verification Results (`scripts/99_reproducibility_check.py`)

- **Against `data/reference/validation_baseline/` (`180` deliverables, `exit code 0`, `0` stderr):** Exact same classification as Sections 1 and 6 — **`0 FAIL`**, **`0 MISSING_NEW`**, **`max_rel_err = 0.0`**:
  - `CSV` (`88`): **`86 PASS` + `2 NO_REF`** (`max_rel_err = 0.0`)
  - `NPZ` (`5`): **`5/5 PASS`** (`max_rel_err = 0.0`)
  - `JSON` (`3`): **`3/3 PASS`** (`max_rel_err = 0.0`)
  - `FIG` (`84`): **`58 PASS`** (`17` pixel-exact PNG including `fig04_precip_interannual_2016_2020.png` + `41` valid PDF) + **`26 PASS_TITLE_OR_FONT`**
- Zero regressions and zero calculation changes.
