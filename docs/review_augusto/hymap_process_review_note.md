# Process-Based Evaluation of Noah-MP Runoff Schemes and HyMAP-3 Semi-Arid Hydraulics over Northern Morocco

<div class="meta-box">
<strong>Prepared for:</strong> Dr. Augusto Getirana (NASA GSFC) &nbsp;|&nbsp;
<strong>From:</strong> M. El Aabaribaoune (UM6P, Morocco) &nbsp;|&nbsp;
<strong>Date:</strong> 2026-12-16<br/>
<strong>Model framework:</strong> NASA LISF 7.5 — Noah-MP v4.0.1 (4 runoff schemes) coupled offline to HyMAP-2 (<code>linres=0</code>) and HyMAP-3 (<code>kinematic</code>, <code>FP1</code>)<br/>
<strong>Repository &amp; baseline:</strong> <code>noahmp-hymap-process-evaluation</code> reading <code>NoahMP_Morocco</code> (tag <code>hydro-eval-sims-v1</code>)<br/>
<strong>Data-privacy note:</strong> This shareable technical dossier contains <strong>zero observed hydrometric discharge series, observed volumes/means, or observed hydrographs</strong> (strictly dimensionless skill scores, model-vs-model comparisons, simulated storages, and LDT/HyMAP parameters only).
</div>

## Executive Summary

Following your guidance to diagnose our Northern Morocco simulations by hydrological process — wet-season KGE and its components, high-flow days above observed P75/P90 thresholds, dry-season baseflow response, and recessions — using the `0.05°` MERIT-Hydro HyMAP parameter binaries you shared, we completed a multi-year (`2016–2020`) evaluation across all four **Noah-MP v4.0.1** runoff/groundwater schemes (`SIMGM`, `SIMTOP`, `Schaake96`, `BATS`) coupled offline to both **HyMAP-2 (`linres=0`)** and **HyMAP-3 (`kinematic`, `FP1`)**, complemented by targeted `2017–2018` hydraulic/floodplain sensitivity experiments and `2014–2020` `ERA5` forcing and drainage-slope (`SLOPE=0.35`) tests.

Four findings motivate this technical consultation:

1. **Global LDT hydraulic parameters hit semi-arid floor/ceiling limits across `99.94%` of active cells:** `rivhgt = 0.50 m` and `rivman = 0.10416 s m⁻¹/³` on `15,927 / 15,937` active cells (`> fldman` median `0.0411` everywhere), while `rivwth_merged` narrows incised ephemeral channels `2.5–3.8×` and inflates a single gauge (`Dar El Hamra`) to `884.5 m`.
2. **MERIT unit-catchment `grarea` differs sharply from regular spherical cell area (`0.0008–6.93×`), shifting remapped sub-basin runoff volumes by `−3.8%` to `−16.9%` across Bouregreg and Upper Sebou** (`−3.0%` to `−3.9%` domain-wide, `−27.7%` above `1,000 m`).
3. **Under native LDT parameters, `HyMAP-3 FP1` severely attenuates daily Bouregreg flood peaks (`−53%` to `−76%`), delays peaks by `1–10 d`, and breaks daily recession reproduction (`1/8` pairs `>= 50%` vs `7/8` under `HyMAP-2 L0`),** while isolated `+RivHgt` and `+RivMan=0.035` tests recover half to three-quarters of the excess floodplain storage and substantially restore daily skill.
4. **Upper Sebou exhibits a severe negative volume bias (`−45%` to `−84%` under `IMERG`)** that hourly `ERA5` closes during `Oct–May` for `BATS` at mainstem gauges (`−4.4%` to `−5.2%`) while leaving a `−29%` to `−31%` dry-season `JJAS` deficit and unresolved `Schaake96` deficits, pointing to interacting mountain precipitation, karstic groundwater, and structural controls.

We present our configuration, LDT parameter and remapping diagnostics, process-based evaluation, Upper Sebou analysis, and 2018 routing sensitivity tests below, and conclude with **seven concrete questions** for your expert advice.

---

## 1. Experimental Setup

The study covers Northern Morocco (`NorthMor`, `30–36° N, 10–1° W`), spanning two contrasting Mediterranean semi-arid river systems: the Atlantic, strongly seasonal/intermittent **Bouregreg** basin and the mountainous, partially karstic **Upper Sebou** headwaters (plus the coastal **Ksob** gauge).

- **Land surface model:** **Noah-MP v4.0.1** within **NASA LISF 7.5** on a regular `0.05°` (`~5 km`) lat-lon grid (`121 × 181` nodes; `16,030` active land cells; four soil layers `0.1 / 0.3 / 0.6 / 1.0 m`, dynamic vegetation `DVEG = 2`), forced by hourly **MERRA-2** meteorology combined with **GPM IMERG Final V07B** precipitation.
- **Four Noah-MP runoff/groundwater schemes (`opt_run`):**
  - `SIMGM` (`opt_run = 1`, Niu et al., 2007 — explicit unconfined aquifer `WA`),
  - `SIMTOP` (`opt_run = 2`, Niu et al., 2005 — TOPMODEL equilibrium water table),
  - `Schaake96` (`opt_run = 3`, free drainage with default `SLOPE = 0.10`),
  - `BATS` (`opt_run = 4`, free drainage).
- **Spin-up and evaluation windows:** Each scheme completed a dedicated **11-year spin-up (`2005–2015`)** verified against multi-variable stability gates (`3/3 PASS` for `SIMTOP`, `Schaake96`, `BATS`; `SIMGM` from the 11-year reference open loop), followed by **`2016–2020`** production runs (`2018` wet at the `92.5th` percentile of annual precipitation; `2017`, `2019`, `2020` dry). Targeted sensitivity runs test hourly `0.25°` **ERA5** precipitation (`2014–2020`, `BATS` & `Schaake96`) and enhanced subsurface drainage **`SLOPE = 0.35`** (`2013–2020`, `Schaake96`).
- **Offline river routing:** Both routers run on the half-cell shifted **`120 × 180`** (`0.05°`, `30.025–35.975° N`, `−9.975..−1.025° E`) MERIT-Hydro HyMAP grid (`15,937` active basin cells; $\sum \text{grarea} = 406,875\text{ km}^2$) at a `15 min` routing timestep from an identical `2015-01-01` cold-start (`2015` hydraulic spin-up; `2016–2020` evaluation):
  - **Provisional hydrometric reference:** **HyMAP-2** with linear reservoirs disabled (`linres = 0`, kinematic wave).
  - **Comparison target:** **HyMAP-3** (`linres = 0`, kinematic wave, active floodplain dynamics `FP1`, native LDT parameters).
- **Hydrometric validation network (`10` gauges across `3` basins):** Two **daily** core gauges in Bouregreg (`Lalla Chafia` `3,333 km²`, `Sidi Jabeur` `3,131 km²`) and eight **monthly** gauges (`6` core Upper Sebou + `2` secondary `2016–2017` gauges in Sebou/Masser and Ksob); core Upper Sebou synthesis focuses on the four mainstem/tributary gauges (`Azzaba` `4,649 km²`, `Ain Timedrine` `4,438 km²`, `Pont de Mdez` `3,421 km²`, `Dar El Hamra` `655 km²`).

| Component | Configuration Summary |
| :--- | :--- |
| **LSM & routing grids** | Noah-MP `121 × 181` (`16,030` land cells, `0.05°`) → 4-corner geometric remap (`0.25`) → offline HyMAP `120 × 180` (`15,937` active cells, `grarea` weighting, `15 min` timestep). |
| **Forcing & periods** | `MERRA-2` + `GPM IMERG V07B` (`2005–2015` spin-up; `2016–2020` evaluation); targeted `2014–2020` `ERA5` (`BATS`, `Schaake96`) and `2013–2020` `SLOPE=0.35` (`Schaake96`). |
| **Noah-MP schemes** | `SIMGM` (`opt_run=1`), `SIMTOP` (`2`), `Schaake96` (`3`), `BATS` (`4`); `DVEG=2`, 4 soil layers (`2.0 m` total depth). |
| **Multi-year routers** | `HyMAP-2 L0` (`linres=0`, provisional reference) vs `HyMAP-3 Kine FP1` (native LDT, witness/target). |
| **2017–2018 routing tests** | Isolated variants on identical runoff (`SIMTOP`, `BATS`, plus `SIMGM`/`Schaake96` for `+RivHgt`): `FP0` (`flddyn=0`), `+RivHgt`, `+RivMan=0.035`, `Local Inertia FP1`, `Local Inertia FP2`. |
| **Gauge network (`10` total)** | **Daily (`2`, Bouregreg):** Lalla Chafia, Sidi Jabeur. **Monthly (`8`, Upper Sebou + Ksob):** 4 core synthesis gauges (`AZ, AT, PM, DH`), 2 headwater core (`Ait Khabbach`, `Pont Ait Aissa`), 2 secondary `2016–2017` (`El Mers`, `Adamna`). |

<div class="page-break"></div>

## 2. LDT Hydraulic Parameters and Runoff Remapping Effect

### 2.1 LDT Build Verification and Parameter Distributions

Our routing parameter file `lis_input_corrigee.d01.nc` was built with **LDT** (`LISF 7.5`, `"LSM parameter processing"`, `HYMAP params spatial transform: none`, `30.025–35.975° N`, `−9.975..−1.025° E`, `dx = dy = 0.05°`) directly ingesting all 17 native `0.05°` MERIT-Hydro binaries from your archive (`lis_rivwth_merged_005.bin`, `lis_rivhgt_005.bin`, `lis_rivman_005.bin`, `lis_fldman_005.bin`, `lis_rivlen_005.bin`, 10-level `lis_fldhgt_merged_005.bin`, `lis_grarea_005.bin`, `lis_uparea_005.bin`, `lis_qrefer_005.bin`, flow directions, and elevation). Direct binary-vs-LDT comparison confirms **`max |LDT − native binary| = 0.0`** on every active hydraulic variable (ruling out any LDT preprocessing error). The only post-LDT edit is converting `HYMAP_baseflow_time_delay` from seconds to days (`÷ 86400`), which is inactive under `linres = 0`.

| LDT Parameter (`15,937` active cells) | Native Binary | Min | P05 | Median | Mean | P95 | Max | Key Semi-Arid Diagnostic |
| :--- | :--- | ---: | ---: | ---: | ---: | ---: | ---: | :--- |
| `rivman` (`s m⁻¹/³`) | `lis_rivman_005.bin` | `0.1015` | `0.1042` | `0.1042` | `0.1042` | `0.1042` | `0.1042` | **`99.94%` (`15,927`) pinned at `0.10416`**; `> fldman` on `100%` of cells |
| `rivhgt` (`m`) | `lis_rivhgt_005.bin` | `0.500` | `0.500` | `0.500` | `0.500` | `0.500` | `0.554` | **`99.94%` (`15,927`) at `0.50 m` floor** (low mean `Q_ref` med `0.044 m³/s`) |
| `fldman` (`s m⁻¹/³`) | `lis_fldman_005.bin` | `0.0350` | `0.0350` | `0.0411` | `0.0470` | `0.0705` | `0.0780` | Land-cover lookup; smoother than channel `rivman` everywhere |
| `rivwth` merged (`m`) | `lis_rivwth_merged_005.bin` | `5.0` | `5.0` | `5.0` | `41.3` | `25.4` | `14,264` | Narrows LC (`37.4 → 13.2 m`) & SJ (`33.8 → 13.6 m`); inflates DH (`884.5 m`) |
| `rivwth` pure (`m`) | `lis_rivwth_005.bin` | `5.0` | `5.0` | `5.0` | `8.7` | `28.3` | `148.5` | Pure allometric width (`13 Q_ref^0.5`, no reservoir spikes) |
| `grarea / geom_area` | `lis_grarea_005.bin` / `0.05°` | `0.0008` | `0.126` | `0.782` | `0.979` | `2.472` | `6.929` | `31.5% < 0.5`, `19.8% > 1.5`, `9.8% > 2.0`; interior typical `~0.4–7` |

![Figure 1: Spatial maps (left; triangles = daily Bouregreg gauges, circles = core monthly Upper Sebou gauges) and frequency histograms (right) of the five key LDT hydraulic parameters across the 15,937 active NorthMor cells: (a) rivman vs fldman, (b) rivhgt vs +RivHgt sensitivity, (c) fldman, (d) rivwth_merged vs pure allometric rivwth_pure, and (e) MERIT unit-catchment ratio grarea / spherical 0.05° cell area.](FIG_01_PATH)

Three parameter features stand out immediately in Figure 1:

1. **Allometric floor/ceiling lock:** Because semi-arid Moroccan basins have low multi-year mean reference discharge (`lis_qrefer_005.bin` median `0.044 m³/s`), the global power law $H = \max(0.50,\; 0.04853\,Q_{\text{ref}}^{0.50})$ hits the `0.50 m` floor on **`15,927 / 15,937` cells (`99.94%`)**, including major gauging stations draining `3,000–4,650 km²`. Because `rivman` scales linearly with `rivhgt`, channel roughness is simultaneously locked at its headwater ceiling **`0.10416`**, making mainstem channels hydraulically rougher than their floodplains (`fldman` median `0.0411`) across **`100%`** of the domain.
2. **Satellite-merged width artifacts:** Merging GRWL/satellite widths (`lis_rivwth_merged_005.bin`) narrows ephemeral/incised channels by `2.5–3.8×` relative to pure allometry (`Lalla Chafia`: `37.4 → 13.2 m`; `Sidi Jabeur`: `33.8 → 13.6 m`), severely shrinking bankfull storage capacity (`0.069` and `0.047 Mm³`), while inflating `Dar El Hamra` (`655 km²`) to **`884.5 m`** (likely a reservoir/waterbody mask).
3. **Irregular MERIT unit-catchment area `grarea`:** Across active cells, `grarea / geom_area` ranges from `0.0008` to `6.929` (`P05 = 0.126`, `median = 0.782`, `P95 = 2.472`), with systematic elevation dependence (`> 1.0` in plains/hills, `0.916` above `1,000 m`).

<div class="page-break"></div>

### 2.2 Runoff Remapping and Basin-Scale Volume Effect (`grarea` vs Geometric Area)

Daily Noah-MP runoff (`Qs_tavg`, `Qsb_tavg`, `kg m⁻² s⁻¹`) on the `121 × 181` LSM grid is transferred to the half-cell shifted `120 × 180` HyMAP grid via 4-corner nodal averaging (`0.25` weights). A four-stage mass-conservation audit (`S1` common-footprint LSM source → `S2` full `120 × 180` geometric remap → `S3` `15,937`-cell active HyMAP mask → `S4` `grarea`-weighted input to HyMAP) shows:

- **Geometric remap itself nearly conserves domain flux:** `S2 / S1 = 100.0002%` (`2018` Open-Loop).
- **Mask mismatch excludes `1.59%` (`184.0 hm³` in 2018 OL)** along `49` disconnected land cells, while `98` coastal ocean cells enter the HyMAP mask (`10.6 hm³`).
- **Applying `grarea` (`S4` vs `S3`) reduces domain runoff volume by `−3.86%` (`2018` SIMGM OL; `−3.00%` `2018` BATS) and introduces a strong elevation gradient:** plains (`< 200 m`) and hills (`200–500 m`) are up-weighted by `+11.2%` and `+7.9%` on 2018 baseflow increments, whereas mid-mountains (`500–1,000 m`) and high mountains (`>= 1,000 m`) are under-weighted by **`−6.6%`** and **`−27.7%`**.
- **Per-basin volume losses reach `−3.8%` to `−16.9%` across Bouregreg and Upper Sebou gauges under `SIMGM`** (`−4.1%` to `−15.5%` in Upper Sebou under `BATS`; `−16.9%` at `Pont Ait Aissa` and `−15.8%` at `Dar El Hamra` under `SIMGM`), directly adding to the modeled negative volume bias in mountain headwaters (Figure 2 and table below).

| Catchment / Domain | Basin | Active Cells | `sum(grarea)` (`km²`) | `sum(geom)` (`km²`) | Area Diff (`%`) | 2018 `BATS` Vol `S4/S3` (`%`) | 2018 `SIMGM` Vol `S4/S3` (`%`) | Mean Elev. (`m`) |
| :--- | :--- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| **Active domain (all)** | NorthMor | `15,937` | `406,875.0` | `415,751.1` | `−2.13%` | `−3.00%` | `−3.86%` | `821` |
| **Lalla Chafia** | Bouregreg | `133` | `3,333.3` | `3,432.1` | `−2.88%` | `−3.05%` | `−4.94%` | `665` |
| **Sidi Jabeur** | Bouregreg/Grou | `121` | `3,130.6` | `3,132.8` | `−0.07%` | `−0.84%` | `−3.81%` | `662` |
| **Azzaba** | Sebou | `182` | `4,649.2` | `4,691.6` | `−0.90%` | `−4.24%` | `−9.48%` | `1,432` |
| **Ain Timedrine** | Sebou | `175` | `4,437.6` | `4,511.5` | `−1.64%` | `−5.11%` | `−10.13%` | `1,452` |
| **Pont de Mdez** | Sebou | `135` | `3,420.6` | `3,483.6` | `−1.81%` | `−4.74%` | `−9.16%` | `1,577` |
| **Dar El Hamra** | Sebou/Zloul | `26` | `654.7` | `668.0` | `−1.99%` | `−8.91%` | `−15.76%` | `1,126` |
| **Ait Khabbach** | Sebou/Guigou | `53` | `1,339.6` | `1,369.4` | `−2.17%` | `−6.25%` | `−8.68%` | `1,777` |
| **Pont Ait Aissa** | Sebou/Guigou | `11` | `253.1` | `284.7` | `−11.12%` | `−15.51%` | `−16.93%` | `2,008` |
| **El Mers** | Sebou/Masser | `37` | `969.7` | `954.5` | `+1.60%` | `−4.05%` | `−12.13%` | `1,663` |
| **Adamna** | Ksob | `57` | `1,616.7` | `1,505.4` | `+7.39%` | `+2.32%` | `+5.53%` | `534` |

*(Values computed directly from `lis_input_corrigee.d01.nc` and full-year 2018 remapped runoff files in `summary_remap_volume_by_basin.csv`.)*

![Figure 2: Effect of regular-grid 4-corner runoff remapping combined with MERIT unit-catchment area (grarea) weighting: (a) per-basin and domain-wide area difference (grarea vs spherical 0.05° area) and 2018 BATS/SIMGM runoff volume shift (S4 vs S3); (b) elevation-band grarea weighting across the 15,937 active NorthMor cells.](FIG_02_PATH)

<div class="page-break"></div>

## 3. Process-Based Hydrological Evaluation (`2016–2020`)

Following your recommendation to evaluate performance by hydrological process rather than relying on a single annual score, Figure 3 synthesizes dimensionless skill metrics across all `4 Noah-MP schemes × 2 routers`, strictly separated between the two **daily** Bouregreg gauges (panel a) and the four core **monthly** Upper Sebou gauges (panel b).

![Figure 3: Process-based evaluation heatmap (2016–2020) across the four Noah-MP schemes and both routers, separated into (a) daily Bouregreg gauges (wet-season Oct–May KGE/r/α/β, observed P75 and P90 high-flow-day KGE & PBIAS, dry-season JJAS KGE & β, strict monotonic recession reproduction rate & |log10 τ|) and (b) four core monthly Upper Sebou gauges. All entries are strictly dimensionless.](FIG_03_PATH)

### 3.1 Wet-Season KGE (`Oct–May`) and High-Flow Days (`> P75` and `> P90`)

- **Daily Bouregreg (`Lalla Chafia` & `Sidi Jabeur`):** Under **`HyMAP-2 L0`**, wet-season `Oct–May` KGE reaches **`+0.36`** for `BATS` (mean `r = 0.67`, `α = 0.97`, `β = 1.27`) and **`+0.36`** for `SIMTOP` (`r = 0.70`, `α = 0.48`, `β = 1.07`), followed by `Schaake96` (`+0.27`) and `SIMGM` (`+0.01`). On high-flow days exceeding observed **`P75` (`N = 457 d`)** and **`P90` (`N = 183 d`)**, `SIMTOP` (`LC P75 KGE = +0.50`, `P90 = +0.40`) and `BATS` (`LC P90 = +0.43`, `SJ P75 = +0.35`, `SJ P90 = +0.25`) capture flood timing well while still underestimating extreme volumes at `Sidi Jabeur` (`P90 PBIAS = −46%` to `−84%`).
- **Degradation under `HyMAP-3 FP1`:** Switching to **`HyMAP-3 FP1`** degrades daily wet-season KGE across every scheme by **`−0.22` to `−0.33`** (`BATS +0.36 → +0.14`; `SIMTOP +0.36 → +0.03`; `Schaake96 +0.27 → +0.02`; `SIMGM +0.01 → −0.23`), driven by a sharp drop in correlation (`r: 0.49–0.70 → 0.22–0.43`) and variability (`α` reduced by `31–45%`). High-flow-day skill collapses (`SIMTOP LC P75/P90 KGE: +0.50/+0.40 → +0.10/−0.09`; `BATS SJ P75/P90: +0.35/+0.25 → −0.20/−0.33`). Across `20` non-overlapping `2016–2020` flood events, median simulated-to-observed peak ratio falls from `0.58 → 0.17` (`BATS`) and `0.27 → 0.12` (`SIMTOP`), while median lag increases from `0 d` to `+3.5–8.5 d`.
- **Contrast on monthly Upper Sebou gauges:** At monthly aggregation (Figure 3b), routing differences almost vanish (`|ΔKGE| <= 0.04`), demonstrating that monthly evaluation hides major sub-weekly hydraulic distortion.

### 3.2 Recessions, Low Flows, and Intermittency

- **Recessions (`111` observed segments: `59` LC + `52` SJ):** Under **`HyMAP-2 L0`**, **`7/8` scheme–gauge pairs** exceed the `50%` strict monotonic exponential reproduction threshold (`57.6%–78.8%`; led by `Schaake96` at `71.2%` mean and `BATS` with closest timescale `|log10 τ| = 0.18`). Under **`HyMAP-3 FP1`**, only **`1/8` pair** reaches `50%` (`Schaake96` at SJ = `50.0%`; all other pairs `19.2%–45.8%`), and simulated recession constants stretch to **`5.0–17.6×`** observed timescales at Sidi Jabeur due to slow drainage from floodplain storage.
- **Dry-season (`JJAS`) baseflow excess and structural lack of intermittency:** Except `Schaake96` (`Dry β = 1.26` LC, `0.70` SJ), all Noah-MP schemes severely overestimate summer Bouregreg baseflow under `HyMAP-2 L0` (`Dry β = 1.76–5.31`, peaking at **`+431%` `JJAS` bias** for `SIMGM` at Lalla Chafia). `HyMAP-3 FP1` worsens summer `β` by an additional `+0.13` to `+0.80` as stored winter/spring floodplain water bleeds into `JJAS`. Most importantly, **zero simulated days `<= 0.10 m³/s`** occur across all four schemes, both routers, `ERA5`, and `SLOPE = 0.35`, revealing a structural gap in representing ephemeral dry-bed cessation and river-bed transmission losses.

### 3.3 Multi-Criteria Pareto Front Across Schemes

Over `2016–2020`, multi-criteria Pareto dominance across wet-season KGE, dry-season MAE, recession reproduction, Upper Sebou KGE, ET bias (`GLEAM`/`WaPOR`), and `SMAP` soil-moisture correlation leaves **three schemes non-dominated (`SIMTOP`, `Schaake96`, `BATS`)** under both routers (with `SIMGM` re-entering the `No2018` front via wet/dry interannual bias compensation). Rather than forcing an arbitrary single-scheme winner, our evaluation retains distinct diagnostic roles (`BATS` for flood dynamics/Upper Sebou volume, `Schaake96` for dry-season/recession realism, `SIMTOP` for balanced daily Bouregreg skill, `SIMGM` as the historical LIS groundwater reference).

<div class="page-break"></div>

## 4. The Upper Sebou Case: Severe Negative Bias and Diagnostic Plan

Across the four core Upper Sebou stations (`Azzaba`, `Ain Timedrine`, `Dar El Hamra`, `Pont de Mdez`) under `IMERG` forcing (`2016–2020`), **all four Noah-MP schemes exhibit a strong negative volume bias** (Figure 4a):

- **`Schaake96` and `SIMGM`:** `−77.3%` to `−83.7%` at `Azzaba`, `Ain Timedrine`, and `Dar El Hamra` (`−58.0%` to `−61.9%` at `Pont de Mdez`; `−74.1%` to `−80.8%` at `Pont Ait Aissa`).
- **`SIMTOP`:** `−60.2%` to `−65.6%` at the three main gauges (`−22.1%` at `Pont de Mdez`).
- **`BATS`:** `−45.1%` to `−53.5%` at the three main gauges (`+5.0%` at `Pont de Mdez`).

![Figure 4: Upper Sebou negative bias diagnostic (2016–2020, HyMAP-2 L0, strictly dimensionless): (a) multi-year PBIAS (%) across the four core gauges for all four Noah-MP schemes under IMERG; (b) seasonal Oct–May (bars) vs JJAS (diamonds) PBIAS (%) response to hourly ERA5 precipitation forcing (BATS, Schaake96) and enhanced subsurface drainage SLOPE=0.35 (Schaake96).](FIG_04_PATH)

### 4.1 Competing Physical & Technical Hypotheses

We evaluate four non-exclusive hypotheses for the Upper Sebou deficit:

1. **Orographic precipitation undercatch in `IMERG`:** Satellite precipitation products notoriously underestimate winter orographic precipitation over the Middle Atlas (`1,500–2,800 m`). Our hourly **`ERA5`** sensitivity test confirms this is a first-order driver for `BATS` during the wet season (`Oct–May`): bias closes from `−41.0% → −5.2%` at `Azzaba` and `−40.9% → −4.4%` at `Ain Timedrine` (`KGE` rising to `+0.82`), and improves `Dar El Hamra` (`−56.1% → −19.3%`). However, `ERA5` simultaneously overshoots headwater `Pont de Mdez` (`+31.6% → +98.9%`), indicating strong spatial rainfall gradients that coarse `0.25°` `ERA5` cannot resolve.
2. **Middle Atlas karstic groundwater storage and inter-basin transfers:** Even where `ERA5` closes `Oct–May` flow under `BATS`, a **`−29.2%` to `−30.6%` `JJAS` dry-season deficit** persists at `Azzaba` and `Ain Timedrine`, consistent with major limestone karst springs (e.g., Ribaa–Bittit / Middle Atlas causse aquifers) that sustain perennial summer baseflow beyond local surface-catchment divides.
3. **LSM drainage parameterization and `ET` partitioning:** Switching `Schaake96` to `ERA5` (`−78%` `Oct–May`) or raising subsurface drainage slope (`SLOPE = 0.10 → 0.35`, `−70%` `Oct–May`) fails to close the Sebou deficit because `Schaake96` partitions most extra precipitation into soil storage and `ET` rather than runoff.
4. **Water abstractions and remapping/`grarea` losses:** Agricultural withdrawals and small diversions affect low flows (acting opposite to the observed excess relative to model, though inter-basin transfers/spring tapping complicate the balance), while the non-conservative `grarea` weighting independently removes **`−4.1%` to `−16.9%`** of remapped runoff across Upper Sebou sub-basins (Section 2.2).

### 4.2 Planned Discriminating Diagnostic (`P − ET` vs `Q`)

Before introducing any parameter tuning, we will compute an independent **observational catchment water balance** (`P − ET` from station/ERA5/MSWEP precipitation and GLEAM/WaPOR ET versus observed catchment runoff depth) across the Upper Sebou gauges (separating `Oct–May` and `JJAS`). If observational `P − ET` falls below observed catchment runoff depth over the topographic watershed, inter-basin karst inflows or mountain precipitation undercatch are definitively established independent of Noah-MP; if they match closely, LSM runoff partitioning and `grarea` weighting losses dominate.

<div class="page-break"></div>

## 5. Routing Sensitivity: HyMAP-2 vs HyMAP-3, Floodplain Storage, and Hydraulics (`2018`)

### 5.1 Pure Simulation-vs-Simulation Comparison (`HyMAP-2 L0` vs `HyMAP-3 Kine FP1`)

To isolate pure routing behavior independent of observations, Figure 5 compares **HyMAP-2 L0** and **HyMAP-3 Kine FP1** driven by the exact same remapped Noah-MP runoff over wet year `2018`.

![Figure 5: Pure simulation-vs-simulation comparison between HyMAP-2 L0 and HyMAP-3 Kine FP1 on identical Noah-MP runoff (2018): (a) normalized spring flood hydrographs Q / Q_peak(HyMAP-2) for BATS and SIMTOP (simulated series only), (b) HyMAP-3 / HyMAP-2 peak discharge ratio and (c) peak delay (HyMAP-3 minus HyMAP-2, days) across five major 2018 flood events and all four runoff schemes (median and min–max range).](FIG_05_PATH)

Across `5` major 2018 flood events × `4` schemes (`20` pairs per gauge), `HyMAP-3 FP1` attenuates peaks to a median of **`0.28–0.47×`** (`−53%` to `−72%`) of `HyMAP-2 L0` at Lalla Chafia (median lag **`+3 to +8 d`**, range `+2 to +9 d`) and **`0.24–0.36×`** (`−64%` to `−76%`) at Sidi Jabeur (median lag **`+1 to +10 d`**, up to `+17 d`). A five-cell diagnostic (`channel_floodplain_five_cells_2018.csv`) reveals the exact mechanism:

- At **`Dar El Hamra`** (where `rivwth_merged = 884.5 m` yields a large `2.87 Mm³` bankfull capacity and zero overbank spilling), **HyMAP-2 L0 and HyMAP-3 FP1 are 100% identical** (`FloodStor = 0.000`, cell residence time `1.999 d`).
- At **`Lalla Chafia`** and **`Sidi Jabeur`**, where `rivhgt = 0.50 m` and narrowed `rivwth_merged` (`13.2–13.6 m`) leave bankfull capacity at just `0.069` and `0.047 Mm³`, overbank spilling is nearly continuous: `HyMAP-3 FP1` stores **`17.5×–26.8×` more cell `FloodStor`** (`1.47 vs 0.084 Mm³` LC; `0.94 vs 0.035 Mm³` SJ) and stretches median cell residence time **`9.4×–10.8×`** (`0.26 → 2.48 d` LC; `0.29 → 3.10 d` SJ).

### 5.2 Floodplain Deactivation (`FP0`) vs Active Floodplain (`FP1`)

From the existing `routing_sensitivity_floodplain_2018/` experiments, setting `HYMAP3 floodplain dynamics: 0` (`FP0`) does **not** recover `HyMAP-2` timing. Inspection of `HYMAP3_model_core.F90` and Figure 6a show that `HYMAP3_calc_fldstg_lev` still transfers overbank water into floodplain storage unconditionally while `HYMAP3_no_floodplain_flow` sets `fldout = 0`. This turns the floodplain into a **static lateral sink**: domain mean `FloodStor` climbs **`4.6×–5.5×`** relative to `FP1` (`1,191 → 5,456 Mm³` `SIMTOP`; `1,285 → 7,095 Mm³` `BATS`, still rising by `+2,469` and `+3,825 Mm³` at year-end), cutting outlet volume by `13–17%`, collapsing LC `KGE` to `+0.02–0.09`, and pushing peak lags to `+9–13 d`. `FP0` was therefore rejected.

![Figure 6: (a) Daily 2018 domain-total FloodStor time series (log scale, Mm³) contrasting the FP0 static-sink runaway against standard FP1, Local Inertia FP1, isolated parameter sensitivities (+RivHgt, +RivMan=0.035), and HyMAP-2 L0; (b) 2018 hydraulic-variants dimensionless scorecard at Lalla Chafia alongside domain FloodStor and instantaneous restart mass-balance residuals.](FIG_06_PATH)

### 5.3 Isolated Hydraulic Parameter & Solver Sensitivities (`routing_sensitivity_hydraulics_2018/`)

| 2018 Configuration (`16 MPI`) | Mass Error (rst %) | `FloodStor` Mean (`Mm³`, SIMTOP / BATS) | LC KGE (`SIMTOP / BATS`) | LC `r` (`SIMTOP / BATS`) | LC Peak Ratio (`SIMTOP / BATS`) | LC Lag (`d`) | Walltime (`min`) |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| `HyMAP-2 L0` (ref) | `0.000%` | `250*` | **`+0.59 / +0.14`** | `0.79 / 0.72` | `0.62 / 1.35` | `0 / 0` | `~10` |
| `HyMAP-3 Kine FP1` (orig LDT) | `0.000–0.001%` | `1,191 / 1,285` | `+0.24 / +0.21` | `0.42 / 0.58` | `0.29 / 0.52` | `+6 / +3` | `12` |
| `HyMAP-3 Kine FP0` (`flddyn=0`) | `0.001–0.002%` | **`5,456 / 7,095`** | `+0.09 / +0.02` | `0.26 / 0.34` | `0.24 / 0.38` | `+10 / +9` | `12` |
| **`HyMAP-3 Kine +RivHgt`** | **`0.000–0.001%`** | **`450 / 514 (−62%)`** | **`+0.34 / +0.24`** | `0.53 / 0.63` | `0.40 / 0.67` | **`+3 / +4`** | `12` |
| **`HyMAP-3 Kine +RivMan=0.035`** | **`0.000–0.001%`** | **`617 / 688 (−48%)`** | **`+0.44 / +0.27`** | **`0.65 / 0.73`** | `0.43 / 0.83` | **`+3 / +2`** | `12` |
| `HyMAP-3 Local Inertia FP1` | `0.023–0.036%` | `1,775 / 2,013 (+53%)` | `+0.11 / +0.05` | `0.28 / 0.44` | `0.25 / 0.40` | `+10 / +8` | `40` |
| `HyMAP-3 Local Inertia FP2` | **`2.61–6.95%`** | `20,796 / 25,122` | `Q = 0` | `Q = 0` | `0.00 / 0.00` | — | `85–112` |

*\*`HyMAP-2 L0` domain `FloodStor` and instantaneous restart residual reported for the `SIMGM` benchmark (`250 Mm³`, `0.000%`).*

- **`+RivHgt`** ($H = \max(0.50,\; 0.80\,Q_{\text{ref}}^{0.39})$, raising LC `0.50 → 1.82 m` and SJ `→ 1.68 m`) cuts domain `FloodStor` by **`−60%` to `−73%`**, halves peak lags (`+6 → +3 d`), and boosts LC `KGE` (`SIMTOP +0.24 → +0.34`, `Schaake96 +0.28 → +0.37`).
- **`+RivMan=0.035`** yields the largest single-parameter skill gain — cutting `FloodStor` by **`−46%` to `−48%`**, lifting LC `KGE` (`SIMTOP +0.24 → +0.44`, `BATS +0.21 → +0.27`), restoring daily correlation (`SIMTOP r: 0.42 → 0.65`; `BATS r: 0.58 → 0.73`), and shortening peak lags to `+2–3 d` at zero runtime penalty (`12 min`).
- **`Local Inertia FP1`** degrades skill (`+49%` to `+57%` `FloodStor`, `1,368–1,827` negative flow cell-days linked to `fslpmax = 1e-5` throttling steep valleys in `HYMAP3_model_core.F90:L424`, `3.3×` slower), while **`Local Inertia FP2`** (`HYMAP3_merge_river_floodplain`) collapses (`Q = 0 m³/s` at all gauges, `23,588–29,408` negative cell-days, and **`2.61–6.95%` instantaneous restart mass-balance failure** vs **`<= 0.002%`** for all kinematic runs).

<div class="page-break"></div>

## 6. Seven Concrete Questions for Your Guidance

1. **Are the native LDT default parameter values expected in semi-arid domains (Fig. 1)?**
   Because semi-arid mean `Q_ref` is very small (median `0.044 m³/s`), `99.94%` of active NorthMor cells hit `rivhgt = 0.50 m` and `rivman = 0.10416` — leaving `rivman > fldman` (`0.035–0.078`) on `100%` of cells — while `rivwth_merged` narrows incised gauges `2.5–3.8×` and inflates `Dar El Hamra` to `884.5 m`. Are these floor/ceiling values an expected consequence of global allometry applied to semi-arid regions, or should they be flagged as out-of-regime defaults requiring regional regeneration?
2. **Which geomorphological relations do you recommend for channel roughness (`rivman`), bankfull height (`rivhgt`), and width (`rivwth`)?**
   For Mediterranean flash-flood basins where mean flow is low yet annual peaks are large, do you recommend deriving `rivhgt` from an upper-quantile/bankfull discharge (e.g., `Q_2yr` or a regionalized power law), decoupling `rivman` from the `rivhgt` floor (e.g., spatially varying `0.03–0.05` along mainstems), and reverting from `lis_rivwth_merged_005.bin` to pure allometric `lis_rivwth_005.bin` (or capping waterbody artifacts)?
3. **How should river-bed transmission losses and dry-bed intermittency be treated in HyMAP-3 (Fig. 3)?**
   None of our Noah-MP + HyMAP configurations simulates a single day `<= 0.10 m³/s` at the Bouregreg daily gauges, and `HyMAP-3 FP1` further elevates dry-season `JJAS` discharge via delayed floodplain drainage. Are there HyMAP-3 physics options (e.g., open-water/floodplain evaporation, infiltration/transmission-loss parameterizations) or coupling practices you recommend for intermittent semi-arid rivers?
4. **Is active floodplain dynamics (`FP1`) physically relevant in steep, incised semi-arid valleys here (Figs. 5 & 6)?**
   Are the strong `HyMAP-3 FP1` peak attenuation (`−53%` to `−76%`) and `~4.8×` excess storage primarily artifacts of underestimated bankfull capacity (`rivhgt = 0.50 m`, narrow `rivwth_merged`, `rivman = 0.104`), or also inherent to HyMAP-3's floodplain conveyance formulation (including `fslpmax = 1e-5` under local inertia and the `FP2` mass-balance failure `2.6–6.9%` on steep valleys)? Also, is the `FP0` static-sink behavior (`HYMAP3_calc_fldstg_lev` spilling water while `fldout = 0`) intended behavior?
5. **What is the recommended treatment of runoff remapping and MERIT IHU `grarea` mismatch (Fig. 2)?**
   Because MERIT unit-catchment `grarea / geom_area` ranges `0.0008–6.93` per cell and reduces Upper Sebou sub-basin volumes by `−4%` to `−17%` (`−27.7%` above `1,000 m`) under 4-corner geometric remapping, what coupling workflow do you recommend: mapping Noah-MP pixels directly onto MERIT IHU polygons, running Noah-MP on the exact `120 × 180` HyMAP grid (or online LIS coupling), or rescaling cell runoff by `geom_area / grarea`?
6. **Is testing your faster version of HyMAP-3 (option "3", *HyMAP-3 Faster*) worthwhile for this domain?**
   Would benchmarking your faster HyMAP-3 version bring hydraulic/numerical improvements for steep semi-arid valleys (e.g., local inertia / floodplain stability) beyond computational speedup, and would you recommend testing it now before we freeze our multi-year routing reference and any future ensemble SMAP DA routing?
7. **Recommended framing for finalizing the manuscript:**
   Given that our primary manuscript objective is separating runoff-generation uncertainty (four Noah-MP schemes) from routing uncertainty, would you advise (a) retaining `HyMAP-2 (linres=0)` as the primary hydrometric reference accompanied by our `HyMAP-3` parameter/hydraulic diagnostic, or (b) first running a full `2016–2020` `HyMAP-3` suite with revised semi-arid LDT parameters before submission?

---

## 7. Planned Next Steps on Our Side

<div class="callout">
<ol style="margin:0; padding-left:14pt;">
<li><strong>Internal review with our team hydrologist:</strong> Align on semi-arid intermittency metrics, per-station flow-regime classification, threshold reference period, and data-sharing boundaries before sending this dossier.</li>
<li><strong>Upper Sebou independent water balance:</strong> Quantify observed <code>P − ET</code> versus observed <code>Q</code> to separate mountain precipitation undercatch from karstic spring inflows and abstractions.</li>
<li><strong>Parameter revision / HyMAP-3 Faster decision:</strong> Following your feedback, decide whether to test a revised semi-arid LDT parameter set (decoupled <code>rivman</code>, regionalized <code>rivhgt</code>, pure/capped <code>rivwth</code>, conservative IHU runoff coupling) and/or benchmark <em>HyMAP-3 Faster</em> across <code>2016–2020</code>.</li>
</ol>
</div>
