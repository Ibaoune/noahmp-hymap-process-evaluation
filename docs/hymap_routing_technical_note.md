# Technical Note — HyMAP-3 River–Floodplain Hydraulics in Semi-Arid Northern Morocco

**Prepared for:** Dr. Augusto Getirana (NASA GSFC)  
**Status:** Draft technical note for internal review (**NOT sent**)  
**Domain:** NorthMor (5 km / `0.05°`, `120×180` HyMAP grid; Bouregreg, Sebou, Gharb basins, Morocco)  
**LISF Setup:** Offline routing driven by identical remapped Noah-MP 4.0.1 (`Qs_tavg`, `Qsb_tavg`, `15 mn`, `linres=0`) over 2017–2018 (2017 spin-up, 2018 evaluation against ABH daily/monthly gauges).

---

## 1. Context and Summary of Findings

While evaluating the transition from **HyMAP-2 (`linres=0`)** to **HyMAP-3 (`kinematic`, `linres=0`, `floodplain dynamics=1`)** using the exact native `0.05°` binaries you kindly provided (`data/Hymap_params_from_Augusto/extracted/lis_param/`), we verified bit-for-bit agreement between the native binaries and our LDT input (`max|bin - LDT| = 0.0`, confirming no LDT preprocessing error). However, **HyMAP-3 standard (`FP1`) exhibits severe flood peak attenuation (−60% to −81%), 3–10 day peak delays, 3×–10× slower recessions, and ~3×–5× larger floodplain storage** than HyMAP-2 (`linres=0`) on the exact same Noah-MP runoff inputs.

Through source-code inspection (`HYMAP3_model_core.F90`, `HYMAP3_modelMod.F90`), a 5-cell diagnostic, and 10 isolated hydraulic sensitivity runs, we traced this behavior to **four specific mechanisms**:

1. **Semi-arid allometric floor/ceiling lock in the global parameter files:**
   - Because semi-arid Moroccan basins have low reference discharge (`lis_qrefer_005.bin`: median `0.044 m³/s`, max `130.4 m³/s`), the native bankfull height law $H = \max(0.50,\; 0.04853\,Q_{\text{ref}}^{0.50})$ hits the **`0.50 m` floor on 99.94% of active cells (15,927 / 15,937)** — including major gauges (`Lalla Chafia` 3,342 km², `Sidi Jabeur` 3,139 km², `Azzaba` 4,661 km², and Gharb).
   - Because `lis_rivman_005.bin` scales linearly with `rivhgt`, **channel Manning roughness is pinned at its headwater ceiling `0.10416` on 99.94% of cells**, exceeding the land-cover-derived `fldman` (`0.035–0.078`, median `0.0411`) everywhere.
   - Merging satellite/GRWL widths (`lis_rivwth_merged_005.bin` vs allometric `lis_rivwth_005.bin`) narrows key semi-arid incised channels by **2.5×–6×** (`37.4 → 13.2 m` at Lalla Chafia; `33.8 → 13.6 m` at Sidi Jabeur; `68.3 → 11.5 m` in Gharb) while inflating `Dar El Hamra` (`656 km²`) to **`884.5 m`** (likely a reservoir/waterbody mask).
2. **Channel–floodplain divergence between HyMAP-2 and HyMAP-3 (`hydraulics_fig3`):**
   - At `Dar El Hamra` (where `rivwth = 884.5 m` prevents any overbank spilling), **HyMAP-2 and HyMAP-3 are 100% identical** (`Q_max = 2.528 m³/s`, `FloodStor = 0.000`, residence time `1.999 d`).
   - At `Lalla Chafia` and `Sidi Jabeur`, where bankfull storage is tiny (`0.047–0.069 Mm³`), overbank flow occurs almost continuously: `HyMAP3_FP1` accumulates **7.8×–8.0× more `FloodStor`** (`3.07` vs `0.39 Mm³` at Lalla Chafia) and increases cell median residence time **9.4×–10.8×** (`0.26 → 2.48 d` LC; `0.29 → 3.10 d` SJ), slashing peak discharge (`68.9 → 20.8 m³/s` LC; `31.8 → 6.0 m³/s` SJ).
3. **Isolated HyMAP-3 sensitivity results (`SIMTOP` & `BATS`, 2018; `hydraulics_fig4`–`fig6`):**

| Configuration | Mass error (%) | `FloodStor` mean (Mm³, SIMTOP / BATS) | Lalla Chafia KGE (SIMTOP / BATS) | LC Peak ratio (SIMTOP / BATS) | LC lag (d) | Walltime (min) |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: |
| `HyMAP-2 linres=0` | 0.012 | 250 *(SIMGM)* | **+0.593** / +0.138 | 0.624 / 1.349 | **0 / 0** | ~10 |
| `HyMAP-3 Kine FP1` (orig LDT) | 0.011 | 1,191 / 1,285 | +0.235 / +0.212 | 0.289 / 0.522 | +6 / +3 | 12 |
| `HyMAP-3 Kine FP0` (`flddyn=0`) | 0.032 | **5,456 / 7,095** | +0.090 / +0.022 | 0.244 / 0.381 | +10 / +9 | 12 |
| **`HyMAP-3 Kine FP1 + RivHgt`** | **0.010** | **450 / 514 (−62%)** | **+0.342 / +0.241** | **0.399 / 0.668** | **+3 / +4** | **12** |
| **`HyMAP-3 Kine FP1 + RivMan=0.035`** | **0.004** | **617 / 688 (−48%)** | **+0.437 / +0.268** | **0.425 / 0.829** | **+3 / +2** | **12** |
| `HyMAP-3 Local Inertia FP1` | 0.001 | 1,775 / 2,013 (+50%) | +0.107 / +0.050 | 0.252 / 0.398 | +10 / +8 | 40 |
| **`HyMAP-3 Local Inertia FP2`** | **2.6–6.9%** | **20,796 / 25,122** | **NaN (`Q=0`)** | **0.000 / 0.000** | — | **85–112** |

4. **Critical technical observations in `HYMAP3_model_core.F90`:**
   - Under `FP0` (`HYMAP3 floodplain dynamics: 0`), `HYMAP3_calc_fldstg_lev` is still called unconditionally while `HYMAP3_no_floodplain_flow` zeroes `fldout`, turning the floodplain into a **static lateral sink** (`FloodStor` climbs to `5,456–7,095 Mm³`).
   - Under `local inertia` + `FP1`, `fslpmax = 1e-5` (`HYMAP3_model_core.F90:L424`) severely throttles floodplain conveyance on steep Moroccan valleys (`+50%` `FloodStor`, `1,368–1,827` negative cell-days).
   - Under `local inertia` + `FP2` (`HYMAP3_merge_river_floodplain`, `L409–413`), discharge collapses to **`0.0 m³/s`** at Bouregreg gauges, `Vout` drops by **97%**, `23,588–29,408` negative cell-days occur, and **mass conservation breaks (`2.6%–6.9%` residual)**.

---

## 2. Reference Figures Attached in Archive (`03_figures_main/`)

1. `ldt_parameter_maps.pdf` — Spatial distribution of `rivhgt`, `rivman`, `fldman`, `rivwth`, and `fldhgt[0]` across NorthMor.
2. `longitudinal_profiles_and_distributions.pdf` — Bouregreg & Sebou longitudinal hydraulic profiles (`rivwth_merged` vs pure allometric width, `rivhgt`, `rivman`).
3. `channel_floodplain_five_cells.pdf` — 5-cell channel–floodplain diagnostic comparing `HyMAP-2 L0` vs `HyMAP-3 FP1`.
4. `hydrographs_hydraulic_variants_2018.pdf` & `hydraulic_scorecard_2018.pdf` — Impact of `RivHgt`, `RivMan`, `Local Inertia FP1/FP2` vs `HyMAP-2 L0`.

---

## 3. Concrete Questions for Your Guidance

1. **Semi-arid parameter generation:** For ephemeral/semi-arid Mediterranean basins where mean `Q_ref` is small but flash floods reach `200–350 m³/s`, would you recommend regenerating `rivhgt` and `rivman` using an upper-quantile/bankfull discharge (e.g., `Q_2yr` or higher power-law prefactor) and decoupling `rivman` from the `0.104` floor-triggered ceiling?
2. **`rivwth_merged` vs pure allometric `rivwth`:** Given that satellite/GRWL width merging narrows dry-season ephemeral beds (and inflates reservoir cells like Dar El Hamra to `884 m`), do you advise reverting to pure allometric `lis_rivwth_005.bin` (or capping waterbody artifacts) in semi-arid regional domains?
3. **`local inertia + FP2` (`HYMAP3_merge_river_floodplain`) behavior:** Is `FP2` expected to be numerically compatible with `0.05°` steep-valley MERIT profiles and `rivhgt = 0.50 m`, or is there a known issue/patch in newer LISF / HyMAP-3 Faster releases?
4. **HyMAP-3 Faster availability:** Would migrating to HyMAP-3 Faster address any of the `FP1`/`local inertia` floodplain conveyance differences, or is the primary benefit computational speedup for multi-year ensemble DA?
