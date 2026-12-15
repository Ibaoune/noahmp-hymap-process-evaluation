#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Main manuscript tables, multi-sensor extensions, and figures 01-12 / S01-S04.

Description:
    Synthesizes comparative 2005-2015 spin-up tables, 2015->2016 continuity,
    WaPOR/ESA CCI/ASCAT/Copernicus LAI evaluations, ET component partitioning,
    2016-2020 flood events, Pareto robustness, and figures fig01-fig12 / figS01-figS04.
Inputs:
    Upstream tables/figures in results/{hydraulics,spinup,reference_run,four_schemes,
    multicriteria}/ plus read-only simulation and satellite datasets via configs/paths.yaml.
Outputs:
    results/main_figures/tables/*.csv (8 tables), results/main_figures/fig01..fig12.{png,pdf},
    and results/supplementary_figures/figS01..figS04.{png,pdf}.
Usage:
    python scripts/10_main_figures_and_tables.py
Dependencies:
    NumPy, pandas, netCDF4, rasterio, Matplotlib; noahmp_hymap_eval.paths.
Provenance:
    Adapted from the NoahMP_Morocco simulation repository
    (tag hydro-eval-sims-v1). See docs/NAMING_MAP.md.
Author:
    M. El Aabaribaoune (@um6p)
Created: 2026-12-08    Last modified: 2026-12-10
"""

import glob
import json
import os
import re
import tempfile
import warnings
import zipfile
warnings.filterwarnings("ignore")

import numpy as np
import pandas as pd
import netCDF4 as nc
import rasterio
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.dates as mdates
from matplotlib.lines import Line2D
from matplotlib.patches import FancyBboxPatch

import sys as _sys
from pathlib import Path as _Path
_sys.path.insert(0, str(_Path(__file__).resolve().parents[1] / 'src'))
from noahmp_hymap_eval.paths import load_paths as _load_eval_paths  # noqa: E402
_PATHS = _load_eval_paths()
BASE = str(_PATHS.noahmp_root)
MULTIYEAR_DIR = str(_PATHS.input_key("multiyear_schemes_root"))
SIMGM_SPINUP_DIR = str(_PATHS.input_key("simgm_spinup"))
SIMGM_PROD_DIR = str(_PATHS.input_key("simgm_2016_2020"))
ROUT_OUT_DIR = str(_PATHS.input_key("routing_output"))
ROUTING_MAP = _PATHS.sim_run("four_schemes_routing_2016_2020")
SPINUP_TAB_OUT = str(_PATHS.out_key("spinup", "tables"))
REF_TAB_DIR = str(_PATHS.out_key("reference_run", "tables"))
FOUR_SCHEMES_T = str(_PATHS.out_key("four_schemes", "tables"))
MC_T = str(_PATHS.out_key("multicriteria", "tables"))
FIG_MAIN = str(_PATHS.out_key("main_figures", mkdir=True))
TAB_OUT = f"{FIG_MAIN}/tables"
FIG_SUPP = str(_PATHS.out_key("supplementary_figures", mkdir=True))
for d in [TAB_OUT, FIG_MAIN, FIG_SUPP]:
    os.makedirs(d, exist_ok=True)

LDT_HYMAP = str(_PATHS.input_key("ldt_hymap"))
LIS_INPUT = str(_PATHS.input_key("lis_input"))
ROUT_OUT = ROUT_OUT_DIR
OBS_D = str(_PATHS.obs("obs_daily.csv"))
OBS_M = str(_PATHS.obs("obs_monthly.csv"))
WAPOR_DIR = str(_PATHS.input_key("wapor_dir"))
ESACCI_DIR = str(_PATHS.input_key("esacci_dir"))
ASCAT_DIR = str(_PATHS.input_key("ascat_dir"))
COPLAI_DIR = str(_PATHS.input_key("copernicus_lai_dir"))

SCHEMES = ["SIMGM", "SIMTOP", "SCHAAKE96", "BATS"]
DISP = {"SIMGM": "SIMGM", "SIMTOP": "SIMTOP", "SCHAAKE96": "Schaake96", "BATS": "BATS"}
COL = {"SIMGM": "#1f77b4", "SIMTOP": "#2ca02c", "SCHAAKE96": "#ff7f0e", "BATS": "#9467bd"}
OBS_COL = "#111111"
DZ = np.array([0.1, 0.3, 0.6, 1.0])

STATIONS = [
    {"id": "b_l_chafia",     "nom": "Lalla Chafia",   "bassin": "Bouregreg",      "r": 75, "c": 71,  "freq": "daily",   "tier": "core"},
    {"id": "b_s_jabeur",     "nom": "Sidi Jabeur",    "bassin": "Bouregreg/Grou", "r": 71, "c": 71,  "freq": "daily",   "tier": "core"},
    {"id": "ain_timedrine",  "nom": "Ain Timedrine",  "bassin": "Sebou",          "r": 74, "c": 108, "freq": "monthly", "tier": "core"},
    {"id": "ait_khabbach",   "nom": "Ait Khabbach",   "bassin": "Sebou/Guigou",   "r": 68, "c": 103, "freq": "monthly", "tier": "core"},
    {"id": "azzaba",         "nom": "Azzaba",         "bassin": "Sebou",          "r": 75, "c": 108, "freq": "monthly", "tier": "core"},
    {"id": "dar_el_hamra",   "nom": "Dar El Hamra",   "bassin": "Sebou/Zloul",    "r": 75, "c": 112, "freq": "monthly", "tier": "core"},
    {"id": "pont_de_mdez",   "nom": "Pont de Mdez",   "bassin": "Sebou",          "r": 72, "c": 109, "freq": "monthly", "tier": "core"},
    {"id": "pont_ait_aissa", "nom": "Pont Ait Aissa", "bassin": "Sebou/Guigou",   "r": 62, "c": 98,  "freq": "monthly", "tier": "core"},
    {"id": "el_mers",        "nom": "El Mers",        "bassin": "Sebou/Masser",   "r": 68, "c": 112, "freq": "monthly", "tier": "sec_16_17"},
    {"id": "adamna",         "nom": "Adamna",         "bassin": "Ksob",           "r": 29, "c": 6,   "freq": "monthly", "tier": "sec_16_17"},
]
SEBOU_CORE = ["ain_timedrine", "azzaba", "pont_de_mdez", "dar_el_hamra"]

plt.rcParams.update({
    "font.family": "sans-serif",
    "font.sans-serif": ["DejaVu Sans"],
    "axes.edgecolor": "#333333",
    "axes.linewidth": 0.85,
})


def save_fig(fig, name, supp=False):
    out_dir = FIG_SUPP if supp else FIG_MAIN
    for ext in ["png", "pdf"]:
        fig.savefig(os.path.join(out_dir, f"{name}.{ext}"),
                    dpi=300 if ext == "png" else None, bbox_inches="tight")
    plt.close(fig)
    print(f"  [FIG {'SUPP' if supp else 'MAIN'}] {name}.png/.pdf", flush=True)


def build_d8_mask(fdx, fdy, active, r0, c0):
    ny, nx = active.shape
    up = {}
    for r, c in zip(*np.where(active)):
        nx_i, ny_i = int(fdx[r, c]), int(fdy[r, c])
        if nx_i > 0 and ny_i > 0:
            up.setdefault((ny_i - 1, nx_i - 1), []).append((int(r), int(c)))
    m = np.zeros((ny, nx), bool)
    st = [(int(r0), int(c0))]
    while st:
        cur = st.pop()
        if m[cur]:
            continue
        m[cur] = True
        for p in up.get(cur, []):
            if not m[p]:
                st.append(p)
    return m


# ---------------------------------------------------------------------------
# 1. Spin-up comparative 4 schemes (2005-2015) + continuity 2015->2016
# ---------------------------------------------------------------------------
def build_spinup_4schemes():
    print("\n[1/5] Bilan comparatif spin-up 2005-2015 (4 schemas) & continuite...", flush=True)
    dfs = []
    for tag, sch in [("R2_SIMTOP", "SIMTOP"), ("R3_SCHAAKE96", "SCHAAKE96"), ("R4_BATS", "BATS")]:
        df = pd.read_csv(f"{SPINUP_TAB_OUT}/spinup_diagnostics_{tag}_2005_2015.csv")
        df["scheme"] = sch
        dfs.append(df)

    # Reconstruct identical table for historical R1_SIMGM (SPINUP_OPL 2005-2015)
    sp_root = SIMGM_SPINUP_DIR
    r1_rows = []
    prev_act = None
    prev_smc4 = None
    prev_wa = None
    for yr in range(2005, 2016):
        rst_fp = f"{sp_root}/restarts/LIS_RST_NOAHMP401_{yr+1}01010000.d01.nc"
        with nc.Dataset(rst_fp) as ds:
            smc = np.asarray(ds["SMC"][:], float)
            swe = float(np.mean(ds["SNEQV"][:]))
            can = float(np.mean(ds["CANWAT"][:]))
            wa = float(np.mean(ds["WA"][:]))
            wt = float(np.mean(ds["WT"][:]))
            zwt = float(np.mean(ds["ZWT"][:]))
            lai = float(np.mean(ds["LAI"][:]))
        soil = float(np.mean(np.sum(smc * DZ[:, None] * 1000.0, axis=0)))
        act = soil + swe + can + wa  # WA is ACTIVE in SIMGM!
        # Read daily fluxes for year yr
        hfiles = sorted(glob.glob(f"{sp_root}/output/{yr}/SURFACEMODEL/*/LIS_HIST_*.d01.nc"))
        P = ET = Qs = Qsb = 0.0
        for f in hfiles:
            with nc.Dataset(f) as d:
                g = lambda v: float(np.nanmean(np.squeeze(d[v][:].filled(np.nan)))) * 86400.0
                P += g("Rainf_tavg") + g("Snowf_tavg")
                ET += g("Evap_tavg")
                Qs += g("Qs_tavg")
                Qsb += g("Qsb_tavg")
        d_act = (act - prev_act) if prev_act is not None else np.nan
        res = (P - ET - Qs - Qsb - d_act) if np.isfinite(d_act) else np.nan
        r1_rows.append({
            "scheme": "SIMGM", "year": yr,
            "P_mm": round(P, 2), "ET_mm": round(ET, 2), "Qs_mm": round(Qs, 2), "Qsb_mm": round(Qsb, 2),
            "Qtot_mm": round(Qs + Qsb, 2), "Qsb_share_pct": round(Qsb / max(1e-9, Qs + Qsb) * 100.0, 2),
            "SMC_L1": round(float(np.mean(smc[0])), 5), "SMC_L2": round(float(np.mean(smc[1])), 5),
            "SMC_L3": round(float(np.mean(smc[2])), 5), "SMC_L4": round(float(np.mean(smc[3])), 5),
            "SoilStor_0_2m_mm": round(soil, 3), "SWE_mm": round(swe, 3), "CanWat_mm": round(can, 3),
            "ActiveStor_mm": round(act, 3), "LAI_end": round(lai, 4),
            "WA_mm": round(wa, 3), "WT_mm": round(wt, 3), "ZWT_m": round(zwt, 4),
            "dActiveStor_mm": round(d_act, 3) if np.isfinite(d_act) else np.nan,
            "WB_Residual_mm": round(res, 2) if np.isfinite(res) else np.nan,
            "dSMC_L4": round(float(np.mean(smc[3])) - prev_smc4, 5) if prev_smc4 is not None else np.nan,
            "dWA_mm": round(wa - prev_wa, 3) if prev_wa is not None else np.nan,
        })
        prev_act = act
        prev_smc4 = float(np.mean(smc[3]))
        prev_wa = wa
    df_sp = pd.concat([pd.DataFrame(r1_rows)] + dfs, ignore_index=True)
    df_sp.to_csv(f"{TAB_OUT}/spinup_comparative_four_schemes_2005_2015.csv", index=False)

    # Continuity check: 2016-01-01 end-of-spinup restart vs 2016-01-01/02 production start!
    cont_rows = []
    for sch, rst_sp, hist_16 in [
        ("SIMGM",     f"{sp_root}/restarts/LIS_RST_NOAHMP401_201601010000.d01.nc",
                      f"{SIMGM_PROD_DIR}/output/2016-01/SURFACEMODEL/201601/LIS_HIST_201601020000.d01.nc"),
        ("SIMTOP",    f"{MULTIYEAR_DIR}/SPINUP_R2_SIMTOP_2005_2015/restarts/LIS_RST_NOAHMP401_201601010000.d01.nc",
                      f"{MULTIYEAR_DIR}/OPL_R2_SIMTOP_2016_2020/output/2016/SURFACEMODEL/201601/LIS_HIST_201601020000.d01.nc"),
        ("SCHAAKE96", f"{MULTIYEAR_DIR}/SPINUP_R3_SCHAAKE96_2005_2015/restarts/LIS_RST_NOAHMP401_201601010000.d01.nc",
                      f"{MULTIYEAR_DIR}/OPL_R3_SCHAAKE96_2016_2020/output/2016/SURFACEMODEL/201601/LIS_HIST_201601020000.d01.nc"),
        ("BATS",      f"{MULTIYEAR_DIR}/SPINUP_R4_BATS_2005_2015/restarts/LIS_RST_NOAHMP401_201601010000.d01.nc",
                      f"{MULTIYEAR_DIR}/OPL_R4_BATS_2016_2020/output/2016/SURFACEMODEL/201601/LIS_HIST_201601020000.d01.nc"),
    ]:
        with nc.Dataset(rst_sp) as dr, nc.Dataset(hist_16) as dh:
            smc_r = np.asarray(dr["SMC"][:], float)
            smc_h = np.squeeze(dh["SoilMoist_tavg"][:].filled(np.nan))
            cont_rows.append({
                "scheme": sch,
                "rst_20160101_SMC_L1": round(float(np.mean(smc_r[0])), 5),
                "day1_2016_SMC_L1": round(float(np.nanmean(smc_h[0])), 5),
                "rst_20160101_SMC_L4": round(float(np.mean(smc_r[3])), 5),
                "day1_2016_SMC_L4": round(float(np.nanmean(smc_h[3])), 5),
                "delta_SMC_L4_jump": round(float(np.nanmean(smc_h[3]) - np.mean(smc_r[3])), 6),
                "rst_20160101_WA": round(float(np.mean(dr["WA"][:])), 2),
                "rst_20160101_ZWT": round(float(np.mean(dr["ZWT"][:])), 4),
            })
    pd.DataFrame(cont_rows).to_csv(f"{TAB_OUT}/spinup_to_production_continuity_2016.csv", index=False)
    print("  -> Spin-up 4 schemes & continuity CSVs saved.", flush=True)
    return df_sp


# ---------------------------------------------------------------------------
# 2. Multivariable Extensions (WaPOR, ESA CCI, ASCAT, Copernicus LAI, ET comps)
# ---------------------------------------------------------------------------
def build_multivariable_extensions(land, lat, lon, masks):
    print("\n[2/5] Extensions multivariables 2016-2020 (WaPOR, ESA CCI, ASCAT, Copernicus LAI, composantes ET)...", flush=True)
    ny, nx = land.shape
    dates = pd.date_range("2016-01-01", "2020-12-31", freq="D")
    T = len(dates)

    # Index surface files for all 4 schemes
    def get_hist_map(sch):
        roots = ([f"{SIMGM_PROD_DIR}/output"]
                 if sch == "SIMGM" else
                 [f"{MULTIYEAR_DIR}/OPL_{'R2_SIMTOP' if sch=='SIMTOP' else ('R3_SCHAAKE96' if sch=='SCHAAKE96' else 'R4_BATS')}_2016_2020/output"])
        mp = {}
        for r in roots:
            for f in glob.glob(os.path.join(r, "**", "LIS_HIST_*.d01.nc"), recursive=True):
                m = re.search(r"LIS_HIST_(\d{8})", f)
                if m:
                    mp[m.group(1)] = f
        return mp

    # Single efficient read pass for WaPOR (2018-2020 annual ET), ET components (basin daily), SM1 2D (ESA CCI & ASCAT), LAI 2D (Copernicus 2016-2018)
    et_ann_2d = {s: {y: np.zeros((ny, nx)) for y in [2018, 2019, 2020]} for s in SCHEMES}
    sm1_2d = {s: np.full((T, ny, nx), np.nan, np.float32) for s in SCHEMES}
    et_comp_rows = []
    # Also store LAI basin daily for Copernicus comparison (2016-2018)
    lai_bas = {s: {z: np.zeros(T) for z in ["DOMAIN", "b_l_chafia", "b_s_jabeur", "azzaba"]} for s in SCHEMES}

    for sch in SCHEMES:
        hmap = get_hist_map(sch)
        comp = {z: {y: {"Wet": [0., 0., 0., 0., 0., 0.], "Dry": [0., 0., 0., 0., 0., 0.]} for y in range(2016, 2021)}
                for z in ["DOMAIN", "b_l_chafia", "b_s_jabeur", "azzaba"]}
        for i, d in enumerate(dates):
            fp = hmap[(d + pd.Timedelta(days=1)).strftime("%Y%m%d")]
            with nc.Dataset(fp) as ds:
                g = lambda v: np.squeeze(ds[v][:].filled(np.nan)).astype(np.float64)
                ev = g("Evap_tavg") * 86400.0
                ec = g("ECanop_tavg") * 86400.0
                tv = g("TVeg_tavg") * 86400.0
                es = g("ESoil_tavg") * 86400.0
                qs = g("Qs_tavg") * 86400.0
                qsb = g("Qsb_tavg") * 86400.0
                sm1 = np.squeeze(ds["SoilMoist_tavg"][0].filled(np.nan)).astype(np.float32)
                lai = g("LAI_tavg")
            sm1_2d[sch][i] = sm1
            if d.year in (2018, 2019, 2020):
                et_ann_2d[sch][d.year] += np.nan_to_num(ev, nan=0.0)
            seas = "Wet" if d.month in (10, 11, 12, 1, 2, 3, 4, 5) else "Dry"
            for z in ["DOMAIN", "b_l_chafia", "b_s_jabeur", "azzaba"]:
                mk = masks[z]
                lai_bas[sch][z][i] = float(np.nanmean(lai[mk]))
                c_arr = comp[z][d.year][seas]
                c_arr[0] += float(np.nanmean(ev[mk]))
                c_arr[1] += float(np.nanmean(ec[mk]))
                c_arr[2] += float(np.nanmean(tv[mk]))
                c_arr[3] += float(np.nanmean(es[mk]))
                c_arr[4] += float(np.nanmean(qs[mk]))
                c_arr[5] += float(np.nanmean(qsb[mk]))
        for z in ["DOMAIN", "b_l_chafia", "b_s_jabeur", "azzaba"]:
            for y in range(2016, 2021):
                for seas in ["Wet", "Dry", "Annual"]:
                    vals = (np.array(comp[z][y]["Wet"]) + np.array(comp[z][y]["Dry"])) if seas == "Annual" else np.array(comp[z][y][seas])
                    ev_s, ec_s, tv_s, es_s, qs_s, qsb_s = vals
                    et_comp_rows.append({
                        "scheme": sch, "zone": z, "year": y, "season": seas,
                        "ET_mm": round(ev_s, 1), "ECanop_mm": round(ec_s, 1), "TVeg_mm": round(tv_s, 1), "ESoil_mm": round(es_s, 1),
                        "T_over_ET_pct": round(tv_s / max(1e-6, ev_s) * 100.0, 1),
                        "Qs_mm": round(qs_s, 2), "Qsb_mm": round(qsb_s, 2), "Qtot_mm": round(qs_s + qsb_s, 2),
                        "Qsb_share_pct": round(qsb_s / max(1e-6, qs_s + qsb_s) * 100.0, 1),
                    })
        print(f"  [PASS] Read 5-yr 2D fields for {sch}", flush=True)
    pd.DataFrame(et_comp_rows).to_csv(f"{TAB_OUT}/et_components_and_runoff_partition_basins_2016_2020.csv", index=False)

    # 2A. WaPOR v3 (2018-2020, GDAL metadata scale/nodata) for all 4 schemes
    wapor_rows = []
    for yr in [2018, 2019, 2020]:
        wfp = f"{WAPOR_DIR}/WaPOR_v3_AETI_{yr}.tif"
        if not os.path.exists(wfp):
            continue
        with rasterio.open(wfp) as src:
            raw = src.read(1).astype(np.float64)
            scale = src.scales[0] if src.scales and src.scales[0] is not None else 1.0
            offset = src.offsets[0] if src.offsets and src.offsets[0] is not None else 0.0
            nd = src.nodata
            tf = src.transform
            H_w, W_w = raw.shape
        val_w = np.where((raw != nd) & np.isfinite(raw), raw * scale + offset, np.nan)
        val_w = np.where(val_w > 0, val_w, np.nan)
        ys_w = tf.f + (np.arange(H_w) + 0.5) * tf.e
        xs_w = tf.c + (np.arange(W_w) + 0.5) * tf.a
        iy_m = np.round((ys_w - lat[0]) / 0.05).astype(int)
        ix_m = np.round((xs_w - lon[0]) / 0.05).astype(int)
        oky = (iy_m >= 0) & (iy_m < ny)
        okx = (ix_m >= 0) & (ix_m < nx)
        sub_v = val_w[np.ix_(oky, okx)]
        sub_iy, sub_ix = iy_m[oky], ix_m[okx]
        w_005 = np.full((ny, nx), np.nan)
        for jy in np.unique(sub_iy):
            slab = sub_v[sub_iy == jy, :]
            for jx in np.unique(sub_ix):
                blk = slab[:, sub_ix == jx]
                fin = np.isfinite(blk)
                if np.any(fin):
                    w_005[jy, jx] = float(np.mean(blk[fin]))
        cm = land & np.isfinite(w_005)
        for z in ["DOMAIN", "b_l_chafia", "b_s_jabeur", "azzaba"]:
            zm = masks[z] & cm
            if zm.sum() < 5:
                continue
            mw = float(np.mean(w_005[zm]))
            for sch in SCHEMES:
                ms = float(np.mean(et_ann_2d[sch][yr][zm]))
                r_sp = float(np.corrcoef(et_ann_2d[sch][yr][zm], w_005[zm])[0, 1])
                wapor_rows.append({
                    "year": yr, "zone": z, "scheme": sch, "n_cells_005": int(zm.sum()),
                    "ET_sim_mm": round(ms, 1), "WaPOR_AETI_mm": round(mw, 1),
                    "bias_mm": round(ms - mw, 1), "bias_pct": round((ms - mw) / mw * 100.0, 1),
                    "r_spatial": round(r_sp, 3),
                })
    pd.DataFrame(wapor_rows).to_csv(f"{TAB_OUT}/et_vs_wapor_four_schemes_2018_2020.csv", index=False)

    # 2B. ESA CCI v08.1 (0.25 deg) & ASCAT SWI (0.10 deg) on common pixels/dates (2016-2020)
    sm_ext_rows = []
    # ESA CCI (0.25 deg)
    cci_sample = f"{ESACCI_DIR}/ESACCI-SOILMOISTURE-L3S-SSMV-COMBINED-20180315000000-fv08.1.nc"
    if os.path.exists(cci_sample):
        with nc.Dataset(cci_sample) as d:
            clat = d["lat"][:].astype(float)
            clon = d["lon"][:].astype(float)
        iyc = np.where((clat >= lat.min() - 0.15) & (clat <= lat.max() + 0.15))[0]
        ixc = np.where((clon >= lon.min() - 0.15) & (clon <= lon.max() + 0.15))[0]
        cl_c, co_c = clat[iyc], clon[ixc]
        obs_cci = np.full((T, len(cl_c), len(co_c)), np.nan, np.float32)
        for i, dt in enumerate(dates):
            fp = f"{ESACCI_DIR}/ESACCI-SOILMOISTURE-L3S-SSMV-COMBINED-{dt:%Y%m%d}000000-fv08.1.nc"
            if os.path.exists(fp):
                with nc.Dataset(fp) as d:
                    v = np.squeeze(d["sm"][0, iyc[0]:iyc[-1]+1, ixc[0]:ixc[-1]+1].filled(np.nan)).astype(np.float32)
                    obs_cci[i] = np.where((v >= 0.01) & (v <= 0.60), v, np.nan)
        # Map LSM 0.05 -> 0.25 deg pixels
        c2c = {}
        for r in range(ny):
            jc = int(np.argmin(np.abs(cl_c - lat[r])))
            for c in range(nx):
                if land[r, c]:
                    c2c.setdefault((jc, int(np.argmin(np.abs(co_c - lon[c])))), []).append((r, c))
        sim_cci = {}
        for sch in SCHEMES:
            arr = np.full((T, len(cl_c), len(co_c)), np.nan, np.float32)
            for (jc, kc), rcs in c2c.items():
                rr = np.array([x[0] for x in rcs]); cc = np.array([x[1] for x in rcs])
                arr[:, jc, kc] = np.nanmean(sm1_2d[sch][:, rr, cc], axis=1)
            sim_cci[sch] = arr
        v_all = np.isfinite(obs_cci)
        for sch in SCHEMES:
            v_all &= np.isfinite(sim_cci[sch])
        for z in ["DOMAIN", "b_l_chafia", "b_s_jabeur", "azzaba"]:
            pw = {k: sum(masks[z][r, c] for r, c in rcs) for k, rcs in c2c.items() if any(masks[z][r, c] for r, c in rcs)}
            pl = list(pw); w = np.array([pw[p] for p in pl], float)
            js = np.array([p[0] for p in pl]); ks = np.array([p[1] for p in pl])
            vm = v_all[:, js, ks]; om = obs_cci[:, js, ks]
            cov = (vm * w).sum(1) / w.sum(); okd = cov >= 0.5
            for sch in SCHEMES:
                sm_ = sim_cci[sch][:, js, ks]
                ww = vm[okd] * w
                bo = (np.where(vm[okd], om[okd], 0) * w).sum(1) / ww.sum(1)
                bs = (np.where(vm[okd], sm_[okd], 0) * w).sum(1) / ww.sum(1)
                r_b = float(np.corrcoef(bs, bo)[0, 1])
                bias_b = float(np.mean(bs - bo))
                ub_b = float(np.sqrt(np.mean(((bs - bs.mean()) - (bo - bo.mean()))**2)))
                rp, ubp = [], []
                for q in range(len(pl)):
                    mp = vm[:, q]
                    if mp.sum() >= 60:
                        a_, b_ = sm_[:, q][mp], om[:, q][mp]
                        if a_.std() > 1e-6 and b_.std() > 1e-6:
                            rp.append(np.corrcoef(a_, b_)[0, 1])
                            ubp.append(np.sqrt(np.mean(((a_ - a_.mean()) - (b_ - b_.mean()))**2)))
                sm_ext_rows.append({
                    "product": "ESA_CCI_v08.1_0p25deg", "zone": z, "scheme": sch,
                    "n_pixels": len(pl), "n_days_cov50": int(okd.sum()),
                    "r_basin_mean": round(r_b, 3), "bias_basin": round(bias_b, 4), "ubRMSE_basin": round(ub_b, 4),
                    "r_pixel_median": round(float(np.median(rp)), 3) if rp else np.nan,
                    "ubRMSE_pixel_median": round(float(np.median(ubp)), 4) if ubp else np.nan,
                })

    # ASCAT SWI_005 (0.10 deg, V3.1.1, sampled every 3 days for speed on 5 yrs -> ~609 days!)
    asc_files = sorted(glob.glob(f"{ASCAT_DIR}/c_gls_SWI_20*_GLOBE_ASCAT_V3.1.1_nc"))
    if asc_files:
        def read_ascat_nc(zf_path):
            with zipfile.ZipFile(zf_path) as zf:
                nm = [n for n in zf.namelist() if n.endswith(".nc")][0]
                with tempfile.NamedTemporaryFile(suffix=".nc") as tf:
                    tf.write(zf.read(nm)); tf.flush()
                    with nc.Dataset(tf.name) as d:
                        return d["lat"][:].astype(float), d["lon"][:].astype(float), np.squeeze(d["SWI_005"][0].filled(np.nan)).astype(np.float32)
        try:
            alat, alon, _ = read_ascat_nc(asc_files[0])
            iya = np.where((alat >= lat.min() - 0.12) & (alat <= lat.max() + 0.12))[0]
            ixa = np.where((alon >= lon.min() - 0.12) & (alon <= lon.max() + 0.12))[0]
            al_c, ao_c = alat[iya], alon[ixa]
            asc_by_dt = {}
            for fp in asc_files:
                m = re.search(r"SWI_(\d{8})", os.path.basename(fp))
                if m and "20160101" <= m.group(1) <= "20201231":
                    asc_by_dt[m.group(1)] = fp
            sample_idx = list(range(0, T, 3))
            obs_asc = np.full((len(sample_idx), len(al_c), len(ao_c)), np.nan, np.float32)
            for si, ti in enumerate(sample_idx):
                k = dates[ti].strftime("%Y%m%d")
                if k in asc_by_dt:
                    try:
                        with zipfile.ZipFile(asc_by_dt[k]) as zf:
                            nm = [n for n in zf.namelist() if n.endswith(".nc")][0]
                            with tempfile.NamedTemporaryFile(suffix=".nc") as tf:
                                tf.write(zf.read(nm)); tf.flush()
                                with nc.Dataset(tf.name) as d:
                                    v = np.squeeze(d["SWI_005"][0, iya[0]:iya[-1]+1, ixa[0]:ixa[-1]+1].filled(np.nan)).astype(np.float32)
                                    obs_asc[si] = np.where((v >= 0.0) & (v <= 100.0), v, np.nan)
                    except Exception:
                        pass
            c2a = {}
            for r in range(ny):
                ja = int(np.argmin(np.abs(al_c - lat[r])))
                for c in range(nx):
                    if land[r, c]:
                        c2a.setdefault((ja, int(np.argmin(np.abs(ao_c - lon[c])))), []).append((r, c))
            sim_asc = {}
            for sch in SCHEMES:
                arr = np.full((len(sample_idx), len(al_c), len(ao_c)), np.nan, np.float32)
                for (ja, ka), rcs in c2a.items():
                    rr = np.array([x[0] for x in rcs]); cc = np.array([x[1] for x in rcs])
                    arr[:, ja, ka] = np.nanmean(sm1_2d[sch][sample_idx][:, rr, cc], axis=1)
                sim_asc[sch] = arr
            va = np.isfinite(obs_asc)
            for sch in SCHEMES:
                va &= np.isfinite(sim_asc[sch])
            for z in ["DOMAIN", "b_l_chafia", "b_s_jabeur", "azzaba"]:
                pw = {k: sum(masks[z][r, c] for r, c in rcs) for k, rcs in c2a.items() if any(masks[z][r, c] for r, c in rcs)}
                pl = list(pw); w = np.array([pw[p] for p in pl], float)
                js = np.array([p[0] for p in pl]); ks = np.array([p[1] for p in pl])
                vm = va[:, js, ks]; om = obs_asc[:, js, ks]
                cov = (vm * w).sum(1) / w.sum(); okd = cov >= 0.5
                for sch in SCHEMES:
                    sm_ = sim_asc[sch][:, js, ks]
                    ww = vm[okd] * w
                    bo = (np.where(vm[okd], om[okd], 0) * w).sum(1) / ww.sum(1)
                    bs = (np.where(vm[okd], sm_[okd], 0) * w).sum(1) / ww.sum(1)
                    r_b = float(np.corrcoef(bs, bo)[0, 1]) if okd.sum() > 20 else np.nan
                    rp = []
                    for q in range(len(pl)):
                        mp = vm[:, q]
                        if mp.sum() >= 30:
                            a_, b_ = sm_[:, q][mp], om[:, q][mp]
                            if a_.std() > 1e-6 and b_.std() > 1e-6:
                                rp.append(np.corrcoef(a_, b_)[0, 1])
                    sm_ext_rows.append({
                        "product": "ASCAT_SWI005_0p10deg_3d", "zone": z, "scheme": sch,
                        "n_pixels": len(pl), "n_days_cov50": int(okd.sum()),
                        "r_basin_mean": round(r_b, 3) if np.isfinite(r_b) else np.nan,
                        "bias_basin": np.nan, "ubRMSE_basin": np.nan,
                        "r_pixel_median": round(float(np.median(rp)), 3) if rp else np.nan,
                        "ubRMSE_pixel_median": np.nan,
                    })
        except Exception as e:
            print("  [WARN] ASCAT skipped:", e, flush=True)
    pd.DataFrame(sm_ext_rows).to_csv(f"{TAB_OUT}/sm_surface_vs_esacci_ascat_four_schemes_2016_2020.csv", index=False)

    # 2C. Copernicus LAI 300m (available dekads 2016-2018; note 2019 missing, MODIS empty!)
    cop_rows = []
    cop_files = sorted(glob.glob(f"{COPLAI_DIR}/c_gls_LAI300*_201[678]*"))
    cop_by_dt = {}
    for fp in cop_files:
        m = re.search(r"LAI300.*?_(\d{8})", os.path.basename(fp))
        if m:
            cop_by_dt[m.group(1)] = fp
    if cop_by_dt:
        dkeys = sorted(cop_by_dt.keys())[::2]  # ~50 dekads across 2016-2018 for speed
        # Read grid once (supports both cropped plain .nc and legacy zipped raw archives)
        fp0 = cop_by_dt[dkeys[0]]
        if zipfile.is_zipfile(fp0):
            with zipfile.ZipFile(fp0) as zf:
                nm = [n for n in zf.namelist() if n.endswith(".nc")][0]
                with tempfile.NamedTemporaryFile(suffix=".nc") as tf:
                    tf.write(zf.read(nm)); tf.flush()
                    with nc.Dataset(tf.name) as d:
                        clat = d["lat"][:].astype(float); clon = d["lon"][:].astype(float)
                        iy = np.where((clat >= 32.5) & (clat <= 34.5))[0]
                        ix = np.where((clon >= -7.0) & (clon <= -4.0))[0]
                        cl_s, co_s = clat[iy], clon[ix]
        else:
            with nc.Dataset(fp0) as d:
                clat = d["lat"][:].astype(float); clon = d["lon"][:].astype(float)
                iy = np.where((clat >= 32.5) & (clat <= 34.5))[0]
                ix = np.where((clon >= -7.0) & (clon <= -4.0))[0]
                cl_s, co_s = clat[iy], clon[ix]
        # Basin masks on Copernicus subgrid (nearest 0.05 deg LSM cell)
        cmasks = {}
        iy_lsm = np.clip(np.round((cl_s - lat[0]) / 0.05).astype(int), 0, ny - 1)
        ix_lsm = np.clip(np.round((co_s - lon[0]) / 0.05).astype(int), 0, nx - 1)
        for z in ["b_l_chafia", "b_s_jabeur", "azzaba"]:
            cmasks[z] = masks[z][np.ix_(iy_lsm, ix_lsm)]
        c_dts, c_vals = [], {z: [] for z in cmasks}
        for dk in dkeys:
            try:
                fdk = cop_by_dt[dk]
                if zipfile.is_zipfile(fdk):
                    with zipfile.ZipFile(fdk) as zf:
                        nm = [n for n in zf.namelist() if n.endswith(".nc")][0]
                        with tempfile.NamedTemporaryFile(suffix=".nc") as tf:
                            tf.write(zf.read(nm)); tf.flush()
                            with nc.Dataset(tf.name) as d:
                                arr = np.ma.filled(d["LAI"][0, iy[0]:iy[-1]+1, ix[0]:ix[-1]+1], np.nan).astype(np.float32)
                else:
                    with nc.Dataset(fdk) as d:
                        arr = np.ma.filled(d["LAI"][0, iy[0]:iy[-1]+1, ix[0]:ix[-1]+1], np.nan).astype(np.float32)
                arr[(arr < 0) | (arr > 7.0)] = np.nan
                c_dts.append(pd.Timestamp(f"{dk[:4]}-{dk[4:6]}-{dk[6:8]}"))
                for z, mk in cmasks.items():
                    v = arr[mk]
                    c_vals[z].append(float(np.nanmean(v)) if np.any(np.isfinite(v)) else np.nan)
            except Exception:
                continue
        c_idx = [(dt - dates[0]).days for dt in c_dts]
        for z in cmasks:
            co = np.array(c_vals[z], float)
            for sch in SCHEMES:
                si = lai_bas[sch][z][c_idx]
                ok = np.isfinite(co) & np.isfinite(si)
                r_l = float(np.corrcoef(si[ok], co[ok])[0, 1]) if ok.sum() >= 10 else np.nan
                cop_rows.append({
                    "zone": z, "scheme": sch, "period": "2016-2018_avail_dekads", "n_dekads": int(ok.sum()),
                    "LAI_sim_mean": round(float(np.mean(si[ok])), 3), "LAI_cop_mean": round(float(np.mean(co[ok])), 3),
                    "bias_LAI": round(float(np.mean(si[ok] - co[ok])), 3), "r_LAI": round(r_l, 3),
                })
    pd.DataFrame(cop_rows).to_csv(f"{TAB_OUT}/lai_vs_copernicus_four_schemes_2016_2018.csv", index=False)
    print("  -> WaPOR, ESA CCI, ASCAT, Copernicus LAI & ET components CSVs saved.", flush=True)


# ---------------------------------------------------------------------------
# 3. Multi-year storm-isolated flood events (2016-2020, 8 harmonized routings)
# ---------------------------------------------------------------------------
def build_multiyear_flood_events():
    print("\n[3/5] Extraction des crues majeures isolees 2016-2020 (8 routages harmonises)...", flush=True)
    dates = pd.date_range("2016-01-01", "2020-12-31", freq="D")
    df_od = pd.read_csv(OBS_D)
    df_od["date"] = pd.to_datetime(df_od["date"])
    obs_d = {sid: df_od[(df_od["station_id"] == sid) & (df_od["q_m3s"] >= 0)].set_index("date")["q_m3s"].reindex(dates).values.astype(float)
             for sid in ["b_l_chafia", "b_s_jabeur"]}

    # Read daily streamflow for all 8 harmonized routings (2016-2020)
    q_8 = {}
    for rtr in ["HYMAP2L0", "HYMAP3FP1"]:
        for sch in SCHEMES:
            sub = ROUTING_MAP[rtr][sch]
            q_8[(rtr, sch)] = {st["id"]: np.zeros(len(dates)) for st in STATIONS}
            for i, d in enumerate(dates):
                nd = d + pd.Timedelta(days=1)
                fp = f"{ROUT_OUT}/{sub}/ROUTING/{nd:%Y%m}/LIS_HIST_{nd:%Y%m%d0000}.d01.nc"
                with nc.Dataset(fp) as ds:
                    sf = np.squeeze(ds["Streamflow_tavg"][:].filled(np.nan))
                    for st in STATIONS:
                        q_8[(rtr, sch)][st["id"]][i] = float(sf[st["r"], st["c"]])

    # Identify independent major flood peaks (top peaks separated by >= 14 days, Qobs > P98) per station
    ev_rows = []
    for sid, sname in [("b_l_chafia", "Lalla Chafia"), ("b_s_jabeur", "Sidi Jabeur")]:
        o = obs_d[sid]
        p97 = float(np.nanpercentile(o, 97))
        # Greedy peak selection separated by >= 15 days
        cand = np.argsort(np.nan_to_num(o, nan=-1.0))[::-1]
        sel_peaks = []
        for idx in cand:
            if o[idx] < p97:
                break
            if all(abs(idx - p) >= 15 for p in sel_peaks):
                sel_peaks.append(int(idx))
            if len(sel_peaks) >= 10:
                break
        sel_peaks = sorted(sel_peaks)
        for ei, pk_i in enumerate(sel_peaks, 1):
            i0 = max(0, pk_i - 5)
            i1 = min(len(dates) - 1, pk_i + 10)
            dts_w = dates[i0:i1 + 1]
            oo = o[i0:i1 + 1]
            pk_o = float(np.nanmax(oo))
            d_o = dts_w[int(np.nanargmax(oo))]
            vl_o = float(np.nansum(oo) * 86400.0 / 1e6)
            for rtr in ["HYMAP2L0", "HYMAP3FP1"]:
                for sch in SCHEMES:
                    ss = q_8[(rtr, sch)][sid][i0:i1 + 1]
                    pk_s = float(np.nanmax(ss))
                    d_s = dts_w[int(np.nanargmax(ss))]
                    vl_s = float(np.nansum(ss) * 86400.0 / 1e6)
                    ev_rows.append({
                        "station_id": sid, "station_name": sname, "event_id": f"E{ei:02d}_{d_o:%Y%m%d}",
                        "year": d_o.year, "win_start": dts_w[0].strftime("%Y-%m-%d"), "win_end": dts_w[-1].strftime("%Y-%m-%d"),
                        "router": rtr, "scheme": sch,
                        "Qobs_peak": round(pk_o, 2), "Qsim_peak": round(pk_s, 2),
                        "Peak_ratio": round(pk_s / pk_o, 3), "Err_peak_pct": round((pk_s - pk_o) / pk_o * 100.0, 1),
                        "Vobs_Mm3": round(vl_o, 2), "Vsim_Mm3": round(vl_s, 2),
                        "Err_vol_pct": round((vl_s - vl_o) / vl_o * 100.0, 1),
                        "Lag_days": int((d_s - d_o).days),
                        "at_left_edge": bool(d_s == dts_w[0]), "at_right_edge": bool(d_s == dts_w[-1]),
                    })
    df_ev = pd.DataFrame(ev_rows)
    df_ev.to_csv(f"{TAB_OUT}/flood_events_daily_2016_2020.csv", index=False)
    print(f"  -> {len(df_ev)} flood-event evaluations saved.", flush=True)
    return q_8, obs_d, df_ev


# ---------------------------------------------------------------------------
# 4. Full Pareto Robustness Analysis (2016-2020)
# ---------------------------------------------------------------------------
def build_pareto_robustness():
    print("\n[4/5] Analyse complete de robustesse Pareto (2016-2020)...", flush=True)
    df_hyd = pd.read_csv(f"{FOUR_SCHEMES_T}/streamflow_metrics_ten_stations_2016_2020.csv")
    df_low = pd.read_csv(f"{FOUR_SCHEMES_T}/lowflows_daily_2016_2020.csv")
    df_rec = pd.read_csv(f"{FOUR_SCHEMES_T}/recessions_paired_daily_2016_2020.csv")
    df_et = pd.read_csv(f"{FOUR_SCHEMES_T}/et_vs_gleam_common_support_2016_2020.csv")
    df_sm = pd.read_csv(f"{FOUR_SCHEMES_T}/sm_surface_vs_smap_d8_2016_2020.csv")
    df_gr = pd.read_csv(f"{FOUR_SCHEMES_T}/twsa_vs_grace_common_months_2016_2020.csv")

    def pcheck(sub, crits):
        out = {}
        for sa in SCHEMES:
            db, dm = [], []
            for sb in SCHEMES:
                if sa == sb:
                    continue
                ge, gt, le, lt = True, False, True, False
                for col, hib in crits:
                    va, vb = sub.loc[sa, col], sub.loc[sb, col]
                    if not (np.isfinite(va) and np.isfinite(vb)):
                        if np.isfinite(va) and not np.isfinite(vb):
                            gt, le = True, False
                        elif not np.isfinite(va) and np.isfinite(vb):
                            ge, lt = False, True
                        continue
                    d = (va - vb) if hib else (vb - va)
                    if d < -1e-9: ge = False
                    if d > 1e-9:  gt = True
                    if d > 1e-9:  le = False
                    if d < -1e-9: lt = True
                if ge and gt: dm.append(sb)
                if le and lt: db.append(sb)
            out[sa] = (len(db) == 0, ";".join(db) if db else "NONE", ";".join(dm) if dm else "NONE")
        return out

    rob_rows = []
    for rtr in ["HYMAP2L0", "HYMAP3FP1"]:
        for per_name, hyd_per, low_per in [
            ("ALL_2016_2020", "ALL", "Dry_JJAS"),
            ("No2018_4yrs", "No2018", "Dry_JJAS"),
            ("DryYrs_17_19_20", "DryYrs_17_19_20", "DryYrs_17_19_20_JJAS"),
            ("WetYr_2018", "2018_Explo", "Dry_JJAS"),
        ]:
            # Build per-scheme summary for this (router, period)
            s_rows = []
            for sch in SCHEMES:
                sh = df_hyd[(df_hyd["router"] == rtr) & (df_hyd["scheme"] == sch) & (df_hyd["period"] == hyd_per)]
                brg = sh[sh["station_id"].isin(["b_l_chafia", "b_s_jabeur"])]
                seb = sh[sh["station_id"].isin(SEBOU_CORE)]
                lw = df_low[(df_low["router"] == rtr) & (df_low["scheme"] == sch) & (df_low["period"] == low_per)]
                rc = df_rec[(df_rec["router"] == rtr) & (df_rec["scheme"] == sch)]
                et_b = df_et[(df_et["scheme"] == sch) & (df_et["zone"].isin(["b_l_chafia", "b_s_jabeur"])) & (df_et["season"] == "Annual")]
                sm_b = df_sm[(df_sm["scheme"] == sch) & (df_sm["zone"].isin(["b_l_chafia", "b_s_jabeur"])) & (df_sm["period"] == "ALL")]
                gr_s = df_gr[df_gr["scheme"] == sch]["r_TWSA"].iloc[0]
                tau_ok = rc[rc["status"] == "reproduit"]["tau_ratio_med"].dropna()
                s_rows.append({
                    "scheme": sch,
                    "KGE_brg": float(brg["KGE"].mean()),
                    "AbsPBIAS_brg": float(brg["PBIAS"].abs().mean()),
                    "MAE_jjas": float(lw["MAE_daily_m3s"].mean()),
                    "KGE_seb": float(seb["KGE"].mean()),
                    "AbsET": float(et_b["bias_pct"].abs().mean()),
                    "SMAP_r": float(sm_b["r_basin_mean"].mean()),
                    "GRACE_r": float(gr_s),
                    "Rec_err": float(np.mean(np.abs(np.log10(tau_ok)))) if len(tau_ok) > 0 else np.nan,
                })
            sdf = pd.DataFrame(s_rows).set_index("scheme")
            for cset_name, crits in [
                ("Core_Hydro_4crit", [("KGE_brg", True), ("AbsPBIAS_brg", False), ("MAE_jjas", False), ("KGE_seb", True)]),
                ("Core_Plus_ET_SMAP", [("KGE_brg", True), ("AbsPBIAS_brg", False), ("MAE_jjas", False), ("KGE_seb", True), ("AbsET", False), ("SMAP_r", True)]),
                ("Bouregreg_Only", [("KGE_brg", True), ("AbsPBIAS_brg", False), ("MAE_jjas", False)]),
                ("With_Recessions", [("KGE_brg", True), ("AbsPBIAS_brg", False), ("MAE_jjas", False), ("KGE_seb", True), ("Rec_err", False)]),
            ]:
                pr = pcheck(sdf, crits)
                front = [s for s in SCHEMES if pr[s][0]]
                rob_rows.append({
                    "router": rtr, "period": per_name, "criterion_set": cset_name,
                    "pareto_front": ";".join(front),
                    "SIMGM_dom_by": pr["SIMGM"][1],
                    "SIMTOP_opt": pr["SIMTOP"][0], "SCHAAKE96_opt": pr["SCHAAKE96"][0], "BATS_opt": pr["BATS"][0],
                })
    df_rob = pd.DataFrame(rob_rows)
    df_rob.to_csv(f"{TAB_OUT}/pareto_robustness_full_2016_2020.csv", index=False)
    print(df_rob.to_string(index=False), flush=True)
    return df_rob


# ---------------------------------------------------------------------------
# 5. Curated Publication Figures (F01..F12 Main + FS01..FS04 Supplementary)
# ---------------------------------------------------------------------------
def build_all_figures(df_sp, q_8, obs_d, df_ev, land, lat, lon, masks):
    print("\n[5/5] Generation des figures principales (F01..F12) et supplementaires (FS01..FS04)...", flush=True)
    dates = pd.date_range("2016-01-01", "2020-12-31", freq="D")
    df_wb = pd.read_csv(f"{FOUR_SCHEMES_T}/water_budget_four_schemes_2016_2020.csv")
    df_et = pd.read_csv(f"{FOUR_SCHEMES_T}/et_vs_gleam_common_support_2016_2020.csv")
    df_wap = pd.read_csv(f"{TAB_OUT}/et_vs_wapor_four_schemes_2018_2020.csv")
    df_sm = pd.read_csv(f"{FOUR_SCHEMES_T}/sm_surface_vs_smap_d8_2016_2020.csv")
    df_gr_ts = pd.read_csv(f"{FOUR_SCHEMES_T}/twsa_monthly_series_2016_2020.csv")
    df_gr = pd.read_csv(f"{FOUR_SCHEMES_T}/twsa_vs_grace_common_months_2016_2020.csv")
    df_hyd = pd.read_csv(f"{FOUR_SCHEMES_T}/streamflow_metrics_ten_stations_2016_2020.csv")
    df_low = pd.read_csv(f"{FOUR_SCHEMES_T}/lowflows_daily_2016_2020.csv")
    df_rec = pd.read_csv(f"{FOUR_SCHEMES_T}/recessions_paired_daily_2016_2020.csv")
    df_fdc = pd.read_csv(f"{FOUR_SCHEMES_T}/flow_duration_curves_daily_2016_2020.csv")
    df_mc = pd.read_csv(f"{MC_T}/multicriteria_matrix_2016_2020.csv")
    df_comp = pd.read_csv(f"{TAB_OUT}/et_components_and_runoff_partition_basins_2016_2020.csv")
    df_p_dom = pd.read_csv(f"{REF_TAB_DIR}/precip_domain_common_support_2016_2020.csv")
    df_p_bas = pd.read_csv(f"{REF_TAB_DIR}/precip_basins_2016_2020.csv")

    # --- F01: Domain, elevation, river network & 10 ABH stations ---
    with nc.Dataset(LDT_HYMAP) as ds:
        elev = ds["HYMAP_grid_elevation"][:].filled(np.nan)
        uparea = ds["HYMAP_drain_area"][:].filled(0.0) / 1e6
        lat_h = ds["lat"][:]; lon_h = ds["lon"][:]
    fig, ax = plt.subplots(figsize=(10.5, 6.2))
    im = ax.pcolormesh(lon_h, lat_h, elev, cmap="terrain", vmin=0, vmax=2800, shading="auto")
    cb = fig.colorbar(im, ax=ax, shrink=0.85, pad=0.02)
    cb.set_label("Élévation MERIT (m)")
    # Overlay major rivers (uparea > 500 km2)
    riv = np.where(uparea > 500, uparea, np.nan)
    ax.contour(lon_h, lat_h, np.isfinite(riv).astype(float), levels=[0.5], colors="#1b4f72", linewidths=0.9, alpha=0.85)
    # Plot 10 stations
    for st in STATIONS:
        la, lo = float(lat_h[st["r"], st["c"]]), float(lon_h[st["r"], st["c"]])
        mk = "^" if st["freq"] == "daily" else ("o" if st["tier"] == "core" else "s")
        fc = "#e41a1c" if st["freq"] == "daily" else ("#ff7f00" if st["tier"] == "core" else "#777777")
        ax.scatter(lo, la, s=85, marker=mk, facecolor=fc, edgecolor="#111111", lw=1.0, zorder=10)
        dx = 0.08 if st["id"] not in ("ain_timedrine", "b_s_jabeur") else -0.10
        dy = 0.06 if st["id"] not in ("pont_de_mdez", "b_s_jabeur") else -0.11
        ha = "left" if dx > 0 else "right"
        ax.text(lo + dx, la + dy, st["nom"], fontsize=7.8, fontweight="bold", ha=ha,
                bbox=dict(boxstyle="round,pad=0.15", fc="white", ec="none", alpha=0.75), zorder=11)
    handles = [
        Line2D([0], [0], marker="^", color="w", markerfacecolor="#e41a1c", markeredgecolor="#111", ms=8, label="Bouregreg — Journalier (2 stations cœur)"),
        Line2D([0], [0], marker="o", color="w", markerfacecolor="#ff7f00", markeredgecolor="#111", ms=8, label="Haut-Sebou — Mensuel (6 stations cœur)"),
        Line2D([0], [0], marker="s", color="w", markerfacecolor="#777777", markeredgecolor="#111", ms=7, label="Secondaire 2016–2017 (El Mers, Adamna)"),
    ]
    ax.legend(handles=handles, loc="lower right", fontsize=8.2, frameon=True)
    ax.set_xlabel("Longitude (°E)"); ax.set_ylabel("Latitude (°N)")
    ax.set_title("F01 — Domaine NorthMor (0,05°), réseau hydrographique MERIT (>500 km²) et 10 stations ABH qualifiées", fontsize=11, fontweight="bold")
    save_fig(fig, "fig01_domain_network_stations")

    # --- F02: Conceptual diagram of 4 Noah-MP runoff schemes + Experimental Matrix ---
    fig, ax = plt.subplots(figsize=(14.5, 6.2))
    ax.axis("off")
    ax.set_xlim(0, 100); ax.set_ylim(0, 56)
    ax.text(50, 53.5, "F02 — Architecture physique des 4 schémas hydrologiques Noah-MP 4.0.1 et matrice expérimentale pluriannuelle",
            ha="center", va="center", fontsize=12, fontweight="bold")
    cards = [
        ("R1 — SIMGM (opt_run=1)", "#1f77b4",
         "• Surface Qs : TOPMODEL (FSAT = 0,38·exp(-3·(ZWT-2)))\n"
         "• Drainage Qsb : Nappe libre active WA/WT/ZWT\n"
         "  QDIS = 5·exp(-10,5)·exp(-6·(ZWT-2))\n"
         "• États actifs : SMC(0-2m) + WA/WT/ZWT\n"
         "• Biais clé : drainage estival chronique +\n"
         "  arrondi float32 sur WA≈4800 mm (-2 à -6 mm/an)"),
        ("R2 — SIMTOP (opt_run=2)", "#2ca02c",
         "• Surface Qs : TOPMODEL (FSAT = 0,38·exp(-ZWT))\n"
         "• Drainage Qsb : Table d'eau diagnostique ZWTEQ\n"
         "  (100 couches/6m), Qsb = 4·exp(-10,5)·exp(-2·ZWT)\n"
         "• États actifs : SMC(0-2m) + ZWT (WA/WT fantômes)\n"
         "• Profil : meilleur compromis volumes Bouregreg,\n"
         "  mais baseflow élevé en années sèches (+84 % LC)"),
        ("R3 — Schaake96 (opt_run=3)", "#ff7f0e",
         "• Surface Qs : Excès d'infiltration (INFIL, KDT)\n"
         "• Drainage Qsb : Gravitaire libre bridé par\n"
         "  SLOPETYP=1 -> SLOPE=0,10 codé en dur\n"
         "• États actifs : SMC(0-2m) seul (WA/WT/ZWT fantômes)\n"
         "• Profil : imbattu en étiages JJAS & récessions,\n"
         "  sous-estime Sidi Jabeur (-53 %) et Sebou (-76 %)"),
        ("R4 — BATS (opt_run=4)", "#9467bd",
         "• Surface Qs : Saturation en puissance 4\n"
         "  FSAT = max(0,01 ; SMCTOT)^4\n"
         "• Drainage Qsb : Drainage libre direct (×10 Schaake)\n"
         "  QDRAIN = (1 - FCRMAX) · WCND(4)\n"
         "• États actifs : SMC(0-2m) seul (WA/WT/ZWT fantômes)\n"
         "• Profil : meilleur crues, Sebou, ET & années sèches\n"
         "  SJ, mais forte surproduction Lalla Chafia (+66 %)"),
    ]
    for idx, (title, c, body) in enumerate(cards):
        x0 = 2 + idx * 24.5
        rect = FancyBboxPatch((x0, 21), 22.8, 29, boxstyle="round,pad=0.6", facecolor="#f9f9fb", edgecolor=c, lw=2.0)
        ax.add_patch(rect)
        ax.text(x0 + 11.4, 48.0, title, ha="center", va="center", fontsize=9.2, fontweight="bold", color=c)
        ax.text(x0 + 0.8, 44.5, body, ha="left", va="top", fontsize=7.6, linespacing=1.35, color="#222222")
    # Experimental matrix banner at bottom
    mat_box = FancyBboxPatch((2, 2.5), 96, 15.5, boxstyle="round,pad=0.6", facecolor="#eef4f9", edgecolor="#2c3e50", lw=1.4)
    ax.add_patch(mat_box)
    ax.text(50, 15.8, "Protocole expérimental harmonisé pluriannuel (61 jobs SLURM COMPLETED, ExitCode 0:0)",
            ha="center", va="center", fontsize=9.8, fontweight="bold", color="#1b4f72")
    ax.text(4, 12.8,
            "1. Forçages communs : MERRA-2 + GPM IMERG V07B (repli MERRA-2 sur lacunes) | Domaine NorthMor 0,05° (121×181 LSM, 120×180 HyMAP) | 0 irrigation, 0 DA.\n"
            "2. Spin-up propre 2005–2015 (11 ans) + Porte scientifique PASS (3/3)  →  Production Open-Loop 2016–2020 (5 ans contrastés : 2016 int., 2018 humide, 2017/2019/2020 secs).\n"
            "3. Remappage conservatif 2015–2020 + 8 routages harmonisés (coldstart 2015-01-01, LDT original) : 4 × HyMAP-2 linres=0 (réf. hydrométrique) + 4 × HyMAP-3 FP1 (réf. technique).\n"
            "4. Évaluation pluriannuelle (GLEAM, WaPOR, SMAP D8, ESA CCI, ASCAT, GRACE, Copernicus LAI, 10 stations ABH)  →  Sélection multicritère Pareto (sans score pondéré arbitraire).",
            ha="left", va="top", fontsize=8.0, linespacing=1.42, color="#1a1a1a")
    save_fig(fig, "fig02_noahmp_schemes_and_matrix")

    # --- F03: Spin-up 2005-2015 comparative evolution (4 schemes) ---
    fig, axes = plt.subplots(2, 2, figsize=(14, 8.2), sharex=True)
    for sch in SCHEMES:
        sub = df_sp[df_sp["scheme"] == sch].sort_values("year")
        axes[0, 0].plot(sub["year"], sub["SMC_L4"], "o-", color=COL[sch], lw=1.8, label=DISP[sch])
        axes[0, 1].plot(sub["year"], sub["SoilStor_0_2m_mm"], "o-", color=COL[sch], lw=1.8, label=DISP[sch])
        axes[1, 0].plot(sub["year"], sub["Qsb_mm"], "o-", color=COL[sch], lw=1.8, label=DISP[sch])
        axes[1, 1].plot(sub["year"], sub["WB_Residual_mm"], "s-", color=COL[sch], lw=1.6, label=DISP[sch])
    axes[0, 0].set_title("Humidité sol profond SMC_L4 (1–2 m) en fin d'année", fontweight="bold", fontsize=10)
    axes[0, 0].set_ylabel("SMC_L4 (m³/m³)")
    axes[0, 1].set_title("Stock colonne de sol 0–2 m (fin d'année)", fontweight="bold", fontsize=10)
    axes[0, 1].set_ylabel("Stock sol 0–2 m (mm)")
    # Twin axis for WA (SIMGM active only) on axes[0, 1]
    ax_wa = axes[0, 1].twinx()
    sub_gm = df_sp[df_sp["scheme"] == "SIMGM"].sort_values("year")
    ax_wa.plot(sub_gm["year"], sub_gm["WA_mm"], "--^", color="#0b3c5d", lw=1.3, ms=4, label="WA SIMGM (actif, axe D)")
    ax_wa.set_ylabel("Nappe libre WA SIMGM (mm)", color="#0b3c5d")
    ax_wa.tick_params(axis="y", labelcolor="#0b3c5d")
    axes[1, 0].set_title("Drainage souterrain annuel Qsb (domaine NorthMor)", fontweight="bold", fontsize=10)
    axes[1, 0].set_ylabel("Qsb (mm/an)")
    axes[1, 1].axhline(0, color="#333", ls="--", lw=0.8)
    axes[1, 1].set_title("Résidu annuel de fermeture de masse (stocks instantanés)", fontweight="bold", fontsize=10)
    axes[1, 1].set_ylabel("P − ET − Qs − Qsb − ΔS (mm/an)")
    for ax in axes.flat:
        ax.grid(alpha=0.25)
    axes[0, 0].legend(fontsize=8.5, ncol=2)
    ax_wa.legend(loc="lower right", fontsize=8)
    fig.suptitle("F03 — Spin-ups spécifiques 2005–2015 des 4 schémas Noah-MP : états actifs, drainage et fermeture", fontsize=12, fontweight="bold")
    fig.tight_layout(rect=[0, 0, 1, 0.95])
    save_fig(fig, "fig03_spinup_evolution_2005_2015")

    # --- F04: Interannual precip variability 2016-2020 (Domain + LC + Azzaba) ---
    fig, axes = plt.subplots(1, 3, figsize=(15, 4.7))
    yrs = np.arange(2016, 2021); w = 0.25
    ax = axes[0]
    ax.axhline(df_p_dom["MSWEP_1981_2020_mean_mm"].iloc[0], color="#444", ls="--", lw=1.0, label="Moy. MSWEP 1981–2020 (281 mm)")
    ax.bar(yrs - w, df_p_dom["IMERG_025_mm"], w, color="#1f77b4", label="IMERG (0,25°)")
    ax.bar(yrs,     df_p_dom["MSWEP_025_mm"], w, color="#2ca02c", label="MSWEP (0,25°)")
    ax.bar(yrs + w, df_p_dom["ERA5_025_mm"],  w, color="#ff7f0e", label="ERA5 (0,25°)")
    for xi, cls in zip(yrs, df_p_dom["Hydroclimatic_class"]):
        tag = "Int." if "Inter" in cls else ("Hum." if "Hum" in cls else "Sec")
        ax.text(xi, 15, tag, ha="center", fontsize=8, fontweight="bold", color="white")
    ax.set_title("Domaine NorthMor (support commun 0,25°)", fontweight="bold", fontsize=10)
    ax.set_ylabel("Précipitations (mm/an)"); ax.set_xticks(yrs); ax.grid(axis="y", alpha=0.25); ax.legend(fontsize=7.5)
    for ax, sid, ttl in [(axes[1], "b_l_chafia", "Bouregreg — Lalla Chafia"), (axes[2], "azzaba", "Haut-Sebou — Azzaba")]:
        sb = df_p_bas[df_p_bas["station_id"] == sid].sort_values("year")
        ax.bar(yrs - w, sb["IMERG_mm"], w, color="#1f77b4", label="IMERG")
        ax.bar(yrs,     sb["MSWEP_mm"], w, color="#2ca02c", label="MSWEP")
        ax.bar(yrs + w, sb["ERA5_mm"],  w, color="#ff7f0e", label="ERA5")
        ax.set_title(ttl, fontweight="bold", fontsize=10); ax.set_xticks(yrs); ax.grid(axis="y", alpha=0.25); ax.legend(fontsize=8)
    fig.suptitle("F04 — Variabilité interannuelle et incertitude des précipitations 2016–2020 (IMERG, MSWEP, ERA5)", fontsize=12, fontweight="bold")
    fig.tight_layout(rect=[0, 0, 1, 0.94])
    save_fig(fig, "fig04_precip_interannual_2016_2020")

    # --- F05: Multivariable ET (GLEAM & WaPOR), SM (SMAP D8) & GRACE TWSA (4 schemes, 2016-2020) ---
    fig, axes = plt.subplots(2, 2, figsize=(14.5, 8.5))
    # Panel 1: GLEAM Wet vs Dry 5-yr mean bias by basin & scheme
    ax = axes[0, 0]
    g_dom = df_et[df_et["zone"] == "DOMAIN"].groupby(["scheme", "season"])["bias_basin_mean_mm"].mean().unstack()
    x = np.arange(len(SCHEMES)); ww = 0.32
    ax.bar(x - ww/2, [g_dom.loc[s, "Wet_OctMay"] for s in SCHEMES], ww, color="#2b6cb0", label="Saison humide (Oct–Mai)")
    ax.bar(x + ww/2, [g_dom.loc[s, "Dry_JJAS"] for s in SCHEMES], ww, color="#c53030", label="Saison sèche (JJAS)")
    ax.axhline(0, color="#222", lw=0.8)
    ax.set_xticks(x); ax.set_xticklabels([DISP[s] for s in SCHEMES])
    ax.set_ylabel("Biais moyen 2016–2020 vs GLEAM (mm/saison)")
    ax.set_title("Contraste saisonnier du biais ET (Domaine, 0,10° commun)", fontweight="bold", fontsize=10)
    ax.grid(axis="y", alpha=0.25); ax.legend(fontsize=8)

    # Panel 2: WaPOR 2018 vs 2019 vs 2020 bias at Lalla Chafia & Azzaba
    ax = axes[0, 1]
    for si, sch in enumerate(SCHEMES):
        sub = df_wap[(df_wap["zone"] == "b_l_chafia") & (df_wap["scheme"] == sch)].sort_values("year")
        ax.bar(np.arange(3) + (si - 1.5)*0.19, sub["bias_pct"], 0.19, color=COL[sch], label=DISP[sch])
    ax.axhline(0, color="#222", lw=0.8)
    ax.set_xticks([0, 1, 2]); ax.set_xticklabels(["2018 (Humide)", "2019 (Sec)", "2020 (Sec)"])
    ax.set_ylabel("Biais ET vs WaPOR v3 (%)")
    ax.set_title("Inversion du biais ET vs WaPOR v3 — Lalla Chafia (2018–2020)", fontweight="bold", fontsize=10)
    ax.grid(axis="y", alpha=0.25); ax.legend(fontsize=8, ncol=2)

    # Panel 3: SMAP 2016-2020 r_basin vs r_pixel_median
    ax = axes[1, 0]
    zs = ["DOMAIN", "b_l_chafia", "b_s_jabeur", "azzaba"]
    zlbl = ["NorthMor", "Lalla Chafia", "Sidi Jabeur", "Azzaba"]
    sm_all = df_sm[df_sm["period"] == "ALL"]
    for si, sch in enumerate(SCHEMES):
        sub = sm_all[sm_all["scheme"] == sch].set_index("zone")
        ax.bar(np.arange(4) + (si - 1.5)*0.19, [sub.loc[z, "r_basin_mean"] for z in zs], 0.19, color=COL[sch], label=DISP[sch])
        ax.scatter(np.arange(4) + (si - 1.5)*0.19, [sub.loc[z, "r_pixel_median"] for z in zs], color="#111", s=22, zorder=6)
    ax.set_xticks(np.arange(4)); ax.set_xticklabels(zlbl)
    ax.set_ylim(0.35, 0.96); ax.set_ylabel("Corrélation r vs SMAP AM/PM (D8, 9 km)")
    ax.set_title("Humidité sol surface SM1 vs SMAP (barres=bassin, points=méd. pixel)", fontweight="bold", fontsize=10)
    ax.grid(axis="y", alpha=0.25); ax.legend(fontsize=8, ncol=2)

    # Panel 4: GRACE TWSA 2016-2020 (43 valid months, gap preserved!)
    ax = axes[1, 1]
    all_mo = pd.date_range("2016-01-15", "2020-12-15", freq="MS") + pd.Timedelta(days=14)
    gr_ref = df_gr_ts[df_gr_ts["scheme"] == "SIMGM"].copy()
    gr_ref["dt"] = pd.to_datetime(gr_ref["year"].astype(str) + "-" + gr_ref["month"].astype(str).str.zfill(2) + "-15")
    g_re = gr_ref.set_index("dt")["GRACE_TWSA_mm"].reindex(all_mo)
    ax.plot(all_mo, g_re, "o-", color=OBS_COL, ms=3.5, lw=1.6, label="GRACE/FO JPL (43/60 mois)")
    for sch in SCHEMES:
        sub = df_gr_ts[df_gr_ts["scheme"] == sch].copy()
        sub["dt"] = pd.to_datetime(sub["year"].astype(str) + "-" + sub["month"].astype(str).str.zfill(2) + "-15")
        r_g = df_gr[df_gr["scheme"] == sch]["r_TWSA"].iloc[0]
        ax.plot(all_mo, sub.set_index("dt")["model_TWSA_mm"].reindex(all_mo), "-", color=COL[sch], lw=1.4, label=f"{DISP[sch]} (r={r_g:.2f})")
    ax.axhline(0, color="#666", ls="--", lw=0.7)
    ax.set_ylabel("Anomalie TWSA (mm)"); ax.set_title("Stock d'eau total actif vs GRACE/GRACE-FO (lacunes préservées)", fontweight="bold", fontsize=10)
    ax.xaxis.set_major_formatter(mdates.DateFormatter("%Y")); ax.grid(alpha=0.25); ax.legend(fontsize=7.6, ncol=2)
    fig.suptitle("F05 — Évaluation multivariable indépendante des 4 schémas Noah-MP (2016–2020)", fontsize=12, fontweight="bold")
    fig.tight_layout(rect=[0, 0, 1, 0.95])
    save_fig(fig, "fig05_multivariable_et_sm_grace_2016_2020")

    # --- F06: Qs/Qsb partitioning & Water Balance (2016-2020) ---
    fig, axes = plt.subplots(2, 2, figsize=(14.5, 8.2))
    # Panel 1: Stacked Qs + Qsb annual at Lalla Chafia (5-yr mean) & Domain (5-yr mean)
    ax = axes[0, 0]
    lc_ann = df_comp[(df_comp["zone"] == "b_l_chafia") & (df_comp["season"] == "Annual")].groupby("scheme")[["Qs_mm", "Qsb_mm"]].mean()
    x = np.arange(len(SCHEMES))
    ax.bar(x, [lc_ann.loc[s, "Qs_mm"] for s in SCHEMES], 0.55, color="#4e79a7", label="Ruissellement surface Qs")
    ax.bar(x, [lc_ann.loc[s, "Qsb_mm"] for s in SCHEMES], 0.55, bottom=[lc_ann.loc[s, "Qs_mm"] for s in SCHEMES], color="#f28e2b", label="Drainage souterrain Qsb")
    for xi, s in enumerate(SCHEMES):
        tot = lc_ann.loc[s, "Qs_mm"] + lc_ann.loc[s, "Qsb_mm"]
        sh = lc_ann.loc[s, "Qsb_mm"] / tot * 100.0
        ax.text(xi, tot + 2, f"{tot:.0f} mm\n({sh:.0f}% Qsb)", ha="center", fontsize=8, fontweight="bold")
    ax.set_xticks(x); ax.set_xticklabels([DISP[s] for s in SCHEMES]); ax.set_ylabel("Écoulement moyen 2016–2020 (mm/an)")
    ax.set_title("Partition Qs / Qsb — Bouregreg (Lalla Chafia, moy. 5 ans)", fontweight="bold", fontsize=10)
    ax.grid(axis="y", alpha=0.25); ax.legend(fontsize=8.5)

    # Panel 2: Annual Qsb_share (%) across 2016-2020 (Domain)
    ax = axes[0, 1]
    for sch in SCHEMES:
        sub = df_wb[df_wb["scheme"] == sch].sort_values("year")
        ax.plot(sub["year"], sub["Qsb_share_annual_pct"], "o-", color=COL[sch], lw=1.9, label=DISP[sch])
    ax.set_xticks(yrs); ax.set_ylabel("Part annuelle Qsb / (Qs+Qsb) (%)")
    ax.set_title("Évolution interannuelle de la part souterraine (Domaine)", fontweight="bold", fontsize=10)
    ax.grid(alpha=0.25); ax.legend(fontsize=8.5, ncol=2)

    # Panel 3: Annual Q/P (%) across 2016-2020
    ax = axes[1, 0]
    for sch in SCHEMES:
        sub = df_wb[df_wb["scheme"] == sch].sort_values("year")
        ax.plot(sub["year"], sub["Q_over_P"] * 100.0, "o-", color=COL[sch], lw=1.9, label=DISP[sch])
    ax.set_xticks(yrs); ax.set_ylabel("Coefficient d'écoulement Q / P (%)")
    ax.set_title("Rendement hydrologique annuel Q/P (Domaine, 2016–2020)", fontweight="bold", fontsize=10)
    ax.grid(alpha=0.25); ax.legend(fontsize=8.5, ncol=2)

    # Panel 4: True instantaneous water balance residual (highlighting float32 WA in SIMGM!)
    ax = axes[1, 1]
    for si, sch in enumerate(SCHEMES):
        sub = df_wb[df_wb["scheme"] == sch].sort_values("year")
        ax.bar(yrs + (si - 1.5)*0.19, sub["WB_residual_mm"], 0.19, color=COL[sch], label=DISP[sch])
    ax.axhline(0, color="#222", lw=0.8)
    ax.set_xticks(yrs); ax.set_ylabel("Résidu P − ET − Qs − Qsb − ΔS_inst (mm/an)")
    ax.set_title("Fermeture du bilan hydrique (effet arrondi float32 WA sous SIMGM)", fontweight="bold", fontsize=10)
    ax.grid(axis="y", alpha=0.25); ax.legend(fontsize=8, ncol=2)
    fig.suptitle("F06 — Partition Qs/Qsb, rendement hydrologique et bilans hydriques vrais (2016–2020)", fontsize=12, fontweight="bold")
    fig.tight_layout(rect=[0, 0, 1, 0.95])
    save_fig(fig, "fig06_runoff_partition_water_balance_2016_2020")

    # --- F07: 5-year Hydrographs (Bouregreg daily LC & SJ + Sebou monthly Azzaba & Pont de Mdez) ---
    df_om = pd.read_csv(OBS_M)
    ym_idx = [(y, m) for y in range(2016, 2021) for m in range(1, 13)]
    dts_mo = pd.to_datetime([f"{y}-{m:02d}-15" for y, m in ym_idx])
    fig, axes = plt.subplots(2, 2, figsize=(16, 8.6))
    for ax, sid, ttl in [(axes[0, 0], "b_l_chafia", "Lalla Chafia — journalier (Bouregreg)"),
                         (axes[0, 1], "b_s_jabeur", "Sidi Jabeur — journalier (Bouregreg/Grou)")]:
        ax.plot(dates, obs_d[sid], color=OBS_COL, lw=1.25, label="Obs ABH", zorder=10)
        for sch in SCHEMES:
            ax.plot(dates, q_8[("HYMAP2L0", sch)][sid], "-", color=COL[sch], lw=1.0, alpha=0.9, label=f"{DISP[sch]} (HyMAP-2 L0)")
            ax.plot(dates, q_8[("HYMAP3FP1", sch)][sid], "--", color=COL[sch], lw=0.85, alpha=0.65)
        ax.axvspan(pd.Timestamp("2018-01-01"), pd.Timestamp("2018-12-31"), color="#fff3cd", alpha=0.35)
        ax.set_title(ttl, fontweight="bold", fontsize=10); ax.set_ylabel("Débit (m³/s)")
        ax.xaxis.set_major_formatter(mdates.DateFormatter("%Y")); ax.grid(alpha=0.25)
    axes[0, 0].legend(fontsize=7.6, ncol=2, loc="upper right")

    for ax, sid, ttl in [(axes[1, 0], "azzaba", "Azzaba — mensuel (Haut-Sebou)"),
                         (axes[1, 1], "pont_de_mdez", "Pont de Mdez — mensuel (Haut-Sebou)")]:
        sub_o = df_om[(df_om["station_id"] == sid) & (df_om["annee"].between(2016, 2020))].set_index(["annee", "mois"])["q_m3s"]
        o_m = np.array([float(sub_o.loc[k]) if k in sub_o.index else np.nan for k in ym_idx])
        ax.plot(dts_mo, o_m, "o-", color=OBS_COL, ms=3, lw=1.4, label="Obs ABH")
        for sch in SCHEMES:
            sd2 = pd.Series(q_8[("HYMAP2L0", sch)][sid], index=dates).resample("MS").mean().values
            sd3 = pd.Series(q_8[("HYMAP3FP1", sch)][sid], index=dates).resample("MS").mean().values
            ax.plot(dts_mo, sd2, "-", color=COL[sch], lw=1.3, label=f"{DISP[sch]} (HyMAP-2 L0)")
            ax.plot(dts_mo, sd3, "--", color=COL[sch], lw=0.95, alpha=0.7)
        ax.axvspan(pd.Timestamp("2018-01-01"), pd.Timestamp("2018-12-31"), color="#fff3cd", alpha=0.35)
        ax.set_title(ttl, fontweight="bold", fontsize=10); ax.set_ylabel("Débit mensuel (m³/s)")
        ax.xaxis.set_major_formatter(mdates.DateFormatter("%Y")); ax.grid(alpha=0.25)
    fig.suptitle("F07 — Hydrogrammes pluriannuels 2016–2020 des 4 schémas (trait plein = HyMAP-2 L0 ; tireté = HyMAP-3 FP1)", fontsize=12, fontweight="bold")
    fig.tight_layout(rect=[0, 0, 1, 0.96])
    save_fig(fig, "fig07_hydrographs_multiyear_2016_2020")

    # --- F08: Floods (peaks/lags), Low Flows (MAE JJAS), & Paired Recessions (2016-2020) ---
    fig, axes = plt.subplots(1, 3, figsize=(15.5, 4.9))
    x = np.arange(len(SCHEMES)); w = 0.34
    # Panel 1: Median Flood Peak Ratio (10 major events 2016-2020, LC+SJ)
    ax = axes[0]
    ev_m = df_ev.groupby(["router", "scheme"])["Peak_ratio"].median().unstack()
    ax.bar(x - w/2, [ev_m.loc["HYMAP2L0", s] for s in SCHEMES], w, color=[COL[s] for s in SCHEMES], edgecolor="#111", label="HyMAP-2 L0 (plein)")
    ax.bar(x + w/2, [ev_m.loc["HYMAP3FP1", s] for s in SCHEMES], w, color=[COL[s] for s in SCHEMES], alpha=0.45, hatch="//", edgecolor="#111", label="HyMAP-3 FP1 (hachuré)")
    ax.axhline(1.0, color="#111", ls="--", lw=0.9)
    ax.set_xticks(x); ax.set_xticklabels([DISP[s] for s in SCHEMES]); ax.set_ylabel("Ratio pic médian Qsim/Qobs (20 crues)")
    ax.set_title("Crues majeures 2016–2020 (LC + SJ)", fontweight="bold", fontsize=10); ax.grid(axis="y", alpha=0.25)

    # Panel 2: Daily JJAS MAE (All 5 yrs vs Dry yrs 17/19/20) under HYMAP2L0 & HYMAP3FP1
    ax = axes[1]
    lw_j = df_low[df_low["period"] == "Dry_JJAS"].groupby(["router", "scheme"])["MAE_daily_m3s"].mean().unstack()
    ax.bar(x - w/2, [lw_j.loc["HYMAP2L0", s] for s in SCHEMES], w, color=[COL[s] for s in SCHEMES], edgecolor="#111")
    ax.bar(x + w/2, [lw_j.loc["HYMAP3FP1", s] for s in SCHEMES], w, color=[COL[s] for s in SCHEMES], alpha=0.45, hatch="//", edgecolor="#111")
    ax.set_xticks(x); ax.set_xticklabels([DISP[s] for s in SCHEMES]); ax.set_ylabel("MAE journalière JJAS (m³/s, ↓ mieux)")
    ax.set_title("Étiages JJAS 2016–2020 (Bouregreg)", fontweight="bold", fontsize=10); ax.grid(axis="y", alpha=0.25)

    # Panel 3: Recession reproduction rate (%) — showing ALL < 50% under HYMAP3FP1!
    ax = axes[2]
    rc_m = df_rec.groupby(["router", "scheme"])["repro_rate_pct"].mean().unstack()
    ax.bar(x - w/2, [rc_m.loc["HYMAP2L0", s] for s in SCHEMES], w, color=[COL[s] for s in SCHEMES], edgecolor="#111")
    ax.bar(x + w/2, [rc_m.loc["HYMAP3FP1", s] for s in SCHEMES], w, color=[COL[s] for s in SCHEMES], alpha=0.45, hatch="//", edgecolor="#111")
    ax.axhline(50.0, color="#c0392b", ls="--", lw=1.1, label="Seuil reproductibilité (50 %)")
    ax.set_xticks(x); ax.set_xticklabels([DISP[s] for s in SCHEMES]); ax.set_ylabel("Taux reproduction récessions (%)")
    ax.set_title("Récessions appariées 2016–2020 (LC + SJ)", fontweight="bold", fontsize=10); ax.grid(axis="y", alpha=0.25); ax.legend(fontsize=8)
    handles = [
        Line2D([0], [0], color="#444", lw=6, label="Barre pleine = HyMAP-2 L0"),
        Line2D([0], [0], color="#aaa", lw=6, label="Barre hachurée = HyMAP-3 FP1"),
    ]
    axes[0].legend(handles=handles, fontsize=7.8, loc="upper left")
    fig.suptitle("F08 — Signatures hydrologiques 2016–2020 : crues majeures, étiages JJAS et récessions appariées", fontsize=12, fontweight="bold")
    fig.tight_layout(rect=[0, 0, 1, 0.94])
    save_fig(fig, "fig08_floods_lowflows_recessions_2016_2020")

    # --- F09: Flow Duration Curves (LC & SJ) + HyMAP-2 vs HyMAP-3 Direct Comparison ---
    fig, axes = plt.subplots(1, 3, figsize=(15.5, 4.9))
    for ax, sid, ttl in [(axes[0], "b_l_chafia", "FDC — Lalla Chafia (2016–2020)"),
                         (axes[1], "b_s_jabeur", "FDC — Sidi Jabeur (2016–2020)")]:
        sub_o = df_fdc[(df_fdc["station_id"] == sid) & (df_fdc["router"] == "HYMAP2L0") & (df_fdc["scheme"] == "SIMGM")].sort_values("exceedance_pct")
        ax.semilogy(sub_o["exceedance_pct"], np.maximum(sub_o["Qobs_m3s"], 0.01), "ko-", lw=1.8, ms=4, label="Obs ABH")
        for sch in SCHEMES:
            s2 = df_fdc[(df_fdc["station_id"] == sid) & (df_fdc["router"] == "HYMAP2L0") & (df_fdc["scheme"] == sch)].sort_values("exceedance_pct")
            s3 = df_fdc[(df_fdc["station_id"] == sid) & (df_fdc["router"] == "HYMAP3FP1") & (df_fdc["scheme"] == sch)].sort_values("exceedance_pct")
            ax.semilogy(s2["exceedance_pct"], np.maximum(s2["Qsim_m3s"], 0.01), "-", color=COL[sch], lw=1.6, label=DISP[sch])
            ax.semilogy(s3["exceedance_pct"], np.maximum(s3["Qsim_m3s"], 0.01), "--", color=COL[sch], lw=1.1, alpha=0.75)
        ax.set_xlabel("Probabilité de dépassement (%)"); ax.set_ylabel("Débit (m³/s, échelle log)")
        ax.set_title(ttl, fontweight="bold", fontsize=10); ax.grid(True, which="both", alpha=0.22)
    axes[0].legend(fontsize=7.8, loc="lower left")

    ax = axes[2]
    for sch in SCHEMES:
        k2 = df_mc[(df_mc["router"] == "HYMAP2L0") & (df_mc["scheme"] == sch)].iloc[0]
        k3 = df_mc[(df_mc["router"] == "HYMAP3FP1") & (df_mc["scheme"] == sch)].iloc[0]
        ax.scatter(k2["KGE_all_Bouregreg"], k3["KGE_all_Bouregreg"], s=110, color=COL[sch], edgecolor="#111", zorder=6)
        ax.annotate(DISP[sch], (k2["KGE_all_Bouregreg"], k3["KGE_all_Bouregreg"]), xytext=(6, 4), textcoords="offset points", fontsize=8.5, fontweight="bold", color=COL[sch])
    ax.plot([-0.3, 0.5], [-0.3, 0.5], "k--", lw=0.9, label="1:1 (égalité HyMAP-2 = HyMAP-3)")
    ax.set_xlim(-0.05, 0.45); ax.set_ylim(-0.25, 0.25)
    ax.set_xlabel("KGE 2016–2020 sous HyMAP-2 L0 (Bouregreg)"); ax.set_ylabel("KGE 2016–2020 sous HyMAP-3 FP1")
    ax.set_title("Impact systématique HyMAP-2 vs HyMAP-3", fontweight="bold", fontsize=10); ax.grid(alpha=0.25); ax.legend(fontsize=8)
    fig.suptitle("F09 — Courbes de débits classés (FDC) et impact du routeur HyMAP-2 L0 vs HyMAP-3 FP1 (2016–2020)", fontsize=12, fontweight="bold")
    fig.tight_layout(rect=[0, 0, 1, 0.94])
    save_fig(fig, "fig09_fdc_and_router_comparison_2016_2020")

    # --- F10: Interannual Robustness (2016..2020, 2018 vs DryYrs 2017/2019/2020) ---
    fig, axes = plt.subplots(2, 2, figsize=(14.5, 8.2))
    df_hymap2 = df_hyd[df_hyd["router"] == "HYMAP2L0"]
    yr_strs = [str(y) for y in range(2016, 2021)]
    for ax, sid, met, ttl, refy in [
        (axes[0, 0], "b_l_chafia", "KGE",   "Lalla Chafia — KGE annuel (HyMAP-2 L0)", 0.0),
        (axes[0, 1], "b_l_chafia", "PBIAS", "Lalla Chafia — PBIAS annuel (%, HyMAP-2 L0)", 0.0),
        (axes[1, 0], "b_s_jabeur", "KGE",   "Sidi Jabeur — KGE annuel (HyMAP-2 L0)", 0.0),
        (axes[1, 1], "azzaba",     "PBIAS", "Haut-Sebou (Azzaba) — PBIAS annuel (%)", 0.0),
    ]:
        for sch in SCHEMES:
            sub = df_hymap2[(df_hymap2["station_id"] == sid) & (df_hymap2["scheme"] == sch) & (df_hymap2["period"].isin(yr_strs))].set_index("period")
            ax.plot(yrs, [sub.loc[y, met] for y in yr_strs], "o-", color=COL[sch], lw=1.9, label=DISP[sch])
        ax.axhline(refy, color="#222", ls="--", lw=0.8)
        ax.axvspan(2017.7, 2018.3, color="#fff3cd", alpha=0.5, label="2018 (Humide)" if ax == axes[0, 0] else None)
        ax.set_xticks(yrs); ax.set_title(ttl, fontweight="bold", fontsize=10); ax.grid(alpha=0.25)
    axes[0, 0].legend(fontsize=8, ncol=2)
    fig.suptitle("F10 — Robustesse interannuelle 2016–2020 : contraste années humide (2018) vs sèches (2017, 2019, 2020)", fontsize=12, fontweight="bold")
    fig.tight_layout(rect=[0, 0, 1, 0.95])
    save_fig(fig, "fig10_interannual_robustness_wet_vs_dry")

    # --- F11: Final 2016-2020 Multicriteria Pareto Trade-offs (HYMAP2L0 & HYMAP3FP1) ---
    fig, axes = plt.subplots(2, 2, figsize=(13.8, 9.2))
    planes = [
        ("KGE_wet_Bouregreg", "MAE_daily_JJAS_Bouregreg_m3s", "KGE humide Bouregreg (↑ mieux)", "MAE journalière JJAS (m³/s, ↓ mieux)", "Compromis Crues vs Étiages (2016–2020)"),
        ("KGE_dryYrs_Bouregreg", "AbsPBIAS_all_Bouregreg_pct", "KGE années sèches 17/19/20 (↑ mieux)", "|PBIAS| 5 ans Bouregreg (%, ↓ mieux)", "Robustesse années sèches vs Bilan volumique"),
        ("AbsET_bias_Bouregreg_pct", "KGE_all_SebouCore", "|Biais ET GLEAM| (%, ↓ mieux)", "KGE 5 ans Haut-Sebou (↑ mieux)", "Cohérence ET vs Performance Haut-Sebou"),
        ("Rec_repro_rate_pct", "KGE_all_Bouregreg", "Taux reproduction récessions (%, ↑ mieux)", "KGE 5 ans Bouregreg (↑ mieux)", "Fidélité des récessions vs KGE global"),
    ]
    rmk = {"HYMAP2L0": "o", "HYMAP3FP1": "s"}
    for ax, (xc, yc, xl, yl, ttl) in zip(axes.flat, planes):
        for rtr in ["HYMAP2L0", "HYMAP3FP1"]:
            sub = df_mc[df_mc["router"] == rtr]
            for _, row in sub.iterrows():
                ax.scatter(row[xc], row[yc], s=110, color=COL[row["scheme"]], marker=rmk[rtr], edgecolor="#111", lw=0.9, zorder=6)
                if rtr == "HYMAP2L0":
                    ax.annotate(DISP[row["scheme"]], (row[xc], row[yc]), xytext=(6, 4), textcoords="offset points",
                                fontsize=8.5, fontweight="bold", color=COL[row["scheme"]])
        ax.set_xlabel(xl, fontsize=9); ax.set_ylabel(yl, fontsize=9)
        ax.set_title(ttl, fontweight="bold", fontsize=10); ax.grid(alpha=0.25)
    handles = [Line2D([0], [0], marker="o", color="w", markerfacecolor=COL[s], markeredgecolor="#111", ms=8, label=DISP[s]) for s in SCHEMES]
    handles += [Line2D([0], [0], marker="o", color="w", markerfacecolor="#777", markeredgecolor="#111", ms=8, label="HyMAP-2 L0"),
                Line2D([0], [0], marker="s", color="w", markerfacecolor="#777", markeredgecolor="#111", ms=8, label="HyMAP-3 FP1")]
    fig.legend(handles=handles, loc="lower center", ncol=6, fontsize=8.5, frameon=True, bbox_to_anchor=(0.5, 0.01))
    fig.suptitle("F11 — Fronts de Pareto multicritères finaux 2016–2020 (4 schémas × 2 routeurs harmonisés)", fontsize=12, fontweight="bold")
    fig.tight_layout(rect=[0, 0.06, 1, 0.95])
    save_fig(fig, "fig11_multicriteria_pareto_2016_2020")

    # --- F12: Conceptual synthesis of physical mechanisms, trade-offs & SMAP DA implications ---
    fig, ax = plt.subplots(figsize=(14.5, 6.0))
    ax.axis("off"); ax.set_xlim(0, 100); ax.set_ylim(0, 54)
    ax.text(50, 51.5, "F12 — Synthèse conceptuelle : mécanismes démontrés, compensations d'erreurs et implications DA SMAP",
            ha="center", va="center", fontsize=11.8, fontweight="bold")
    blocks = [
        (2, 26, 30, 22, "#1f77b4", "1. Forçages & Processus non modélisés",
         "• 2018 = 92,5e centile ; 2017/19/20 = sécheresse\n"
         "• Décrochage IMERG en années sèches (-20 à -37 %)\n"
         "• Moyen Atlas : déficit IMERG vs ERA5 (-146 à\n"
         "  -198 mm/an) + karst estival → déficit permanent\n"
         "  Haut-Sebou (-35 à -76 %) sur tous schémas\n"
         "• Inversion ET vs WaPOR 2019-2020 : irrigation\n"
         "  réelle non représentée (crop=0)"),
        (35, 26, 30, 22, "#2ca02c", "2. Production hydrologique Noah-MP (5 ans)",
         "• Front Pareto 5 ans invariant : {SIMTOP, Schaake96, BATS}\n"
         "• SIMGM dominé par SIMTOP (drainage WA chronique\n"
         "  +127 à +136 % à LC en 2019-20 ; arrondi float32 WA)\n"
         "• SURPRISE HORS 2018 : BATS domine SIMTOP (31/32 vs\n"
         "  22/32) et mène en années sèches (KGE +0,20 vs +0,06),\n"
         "  Sidi Jabeur (5/5 ans) et Sebou, mais +66 % à LC\n"
         "• Schaake96 (32/32) imbattu en étiages JJAS (0,92 m³/s)\n"
         "  et années sèches LC (-18 %), bridé par SLOPE=0,10"),
        (68, 26, 30, 22, "#d95f02", "3. Routage HyMAP & Compensations",
         "• HyMAP-3 FP1 + LDT global (rivhgt=0,50 m,\n"
         "  rivman=0,104) : <50 % récessions reproduites\n"
         "  sur 5 ans pour TOUS les schémas !\n"
         "• HyMAP-2 L0 : 53–71 % récessions, lag ~0 j,\n"
         "  classement schémas préservé\n"
         "• Attention compensation : HyMAP-3 masque la\n"
         "  sur-pointe de BATS à LC (KGE 0,21 vs 0,20) tout\n"
         "  en détruisant la dynamique de crue/récession"),
    ]
    for x0, y0, bw, bh, c, ttl, txt in blocks:
        ax.add_patch(FancyBboxPatch((x0, y0), bw, bh, boxstyle="round,pad=0.5", fc="#fafafa", ec=c, lw=1.8))
        ax.text(x0 + bw/2, y0 + bh - 2.0, ttl, ha="center", va="center", fontsize=9.0, fontweight="bold", color=c)
        ax.text(x0 + 0.8, y0 + bh - 4.5, txt, ha="left", va="top", fontsize=7.6, linespacing=1.36)
    ax.add_patch(FancyBboxPatch((2, 2.5), 96, 20, boxstyle="round,pad=0.6", fc="#f4eef8", ec="#6c3483", lw=1.6))
    ax.text(50, 20.2, "4. Recommandation finale & Implications directes pour l'assimilation de données SMAP (EnKF)",
            ha="center", va="center", fontsize=9.8, fontweight="bold", color="#5b2c6f")
    ax.text(4, 17.5,
            "• Aucun schéma unique ne domine tous les régimes : sélection Pareto 2016–2020 = binôme BATS (principal, 31/32, domine SIMTOP hors 2018, meilleur SJ/Sebou/crues/ET)\n"
            "  + Schaake96 (complémentaire, 32/32, étiages JJAS/récessions/LC sec) ; SIMTOP conservé comme compromis volumique 5 ans (19,2 %) et SIMGM comme archive DA (HyMAP-2 L0).\n"
            "• SM1 quasi identique vs SMAP (r = 0,880–0,882 LC) ≠ réponse hydrologique identique à l'EnKF : les incréments sur SMC(0–2 m) se propagent vers SMCTOT^4 + QDRAIN (BATS),\n"
            "  QDRAIN=0,1·K (Schaake96), ZWTEQ (SIMTOP), ou restent amortis par WA≈4800 mm (SIMGM). Recalcul impératif des CDF 2016–2020 propres au schéma !",
            ha="left", va="top", fontsize=8.0, linespacing=1.45)
    save_fig(fig, "fig12_conceptual_mechanisms_and_tradeoffs")

    # --- SUPPLEMENTARY FS01: Spin-up 4-layer SM & LAI ---
    fig, axes = plt.subplots(2, 2, figsize=(13.5, 7.6), sharex=True)
    for sch in SCHEMES:
        sub = df_sp[df_sp["scheme"] == sch].sort_values("year")
        axes[0, 0].plot(sub["year"], sub["SMC_L1"], "o-", color=COL[sch], lw=1.6, label=DISP[sch])
        axes[0, 1].plot(sub["year"], sub["SMC_L2"], "o-", color=COL[sch], lw=1.6)
        axes[1, 0].plot(sub["year"], sub["SMC_L3"], "o-", color=COL[sch], lw=1.6)
        axes[1, 1].plot(sub["year"], sub["LAI_end"], "o-", color=COL[sch], lw=1.6)
    for ax, ttl in zip(axes.flat, ["SMC_L1 (0–0,1 m)", "SMC_L2 (0,1–0,4 m)", "SMC_L3 (0,4–1,0 m)", "LAI fin d'année (m²/m²)"]):
        ax.set_title(ttl, fontweight="bold", fontsize=10); ax.grid(alpha=0.25)
    axes[0, 0].legend(fontsize=8.5, ncol=2)
    fig.suptitle("FS01 — Évolution de l'humidité du sol (couches 1 à 3) et du LAI pendant le spin-up 2005–2015", fontsize=11.5, fontweight="bold")
    fig.tight_layout(rect=[0, 0, 1, 0.95])
    save_fig(fig, "figS01_spinup_soil_layers_and_lai", supp=True)

    # --- SUPPLEMENTARY FS04: 10-station KGE & PBIAS Heatmap (2016-2020, 4 schemes x 2 routers) ---
    fig, axes = plt.subplots(1, 2, figsize=(15, 5.8))
    h_all = df_hyd[df_hyd["period"] == "ALL"].copy()
    h_all["col_lbl"] = h_all["router"].str.replace("HYMAP", "H") + "\n" + h_all["scheme"].map(DISP)
    st_ord = [s["id"] for s in STATIONS]
    st_lbl = [f"{s['nom']} ({'J' if s['freq']=='daily' else 'M'})" for s in STATIONS]
    for ax, met, cmap, vmin, vmax, ttl in [
        (axes[0], "KGE", "RdYlGn", -0.5, 0.6, "KGE 2016–2020 (10 stations ABH)"),
        (axes[1], "PBIAS", "RdBu_r", -100, 100, "PBIAS (%) 2016–2020 (10 stations ABH)"),
    ]:
        piv = h_all.pivot(index="station_id", columns="col_lbl", values=met).reindex(st_ord)
        im = ax.imshow(piv.values, cmap=cmap, vmin=vmin, vmax=vmax, aspect="auto")
        fig.colorbar(im, ax=ax, shrink=0.85)
        ax.set_yticks(range(len(st_ord))); ax.set_yticklabels(st_lbl, fontsize=8.5)
        ax.set_xticks(range(len(piv.columns))); ax.set_xticklabels(piv.columns, fontsize=7.8)
        for ri in range(piv.shape[0]):
            for ci in range(piv.shape[1]):
                v = piv.values[ri, ci]
                if np.isfinite(v):
                    ax.text(ci, ri, f"{v:.2f}" if met == "KGE" else f"{v:+.0f}", ha="center", va="center", fontsize=7.2, color="#111")
        ax.set_title(ttl, fontweight="bold", fontsize=10.5)
    fig.suptitle("FS04 — Synthèse 10 stations ABH (2016–2020) : 4 schémas × 2 routeurs harmonisés", fontsize=12, fontweight="bold")
    fig.tight_layout(rect=[0, 0, 1, 0.94])
    save_fig(fig, "figS04_ten_stations_kge_pbias_heatmap_2016_2020", supp=True)


def main():
    with nc.Dataset(LDT_HYMAP) as ds:
        fdx = ds["HYMAP_flow_direction_x"][:].filled(-9999).astype(np.int32)
        fdy = ds["HYMAP_flow_direction_y"][:].filled(-9999).astype(np.int32)
        act = ds["HYMAP_basin_mask"][:].filled(0) > 0
        lat_h = ds["lat"][:].astype(float); lon_h = ds["lon"][:].astype(float)
    with nc.Dataset(LIS_INPUT) as ds:
        land = ds["LANDMASK"][:].astype(float) > 0.5
        lat = ds["lat"][:, 0].astype(float); lon = ds["lon"][0, :].astype(float)
    masks = {"DOMAIN": land}
    for st in STATIONS:
        bm_h = build_d8_mask(fdx, fdy, act, st["r"], st["c"])
        bm = np.zeros(land.shape, bool)
        for rh, ch in zip(*np.where(bm_h)):
            rl = int(np.argmin(np.abs(lat - lat_h[rh, ch])))
            cl = int(np.argmin(np.abs(lon - lon_h[rh, ch])))
            if land[rl, cl]:
                bm[rl, cl] = True
        masks[st["id"]] = bm

    df_sp = build_spinup_4schemes()
    build_multivariable_extensions(land, lat, lon, masks)
    q_8, obs_d, df_ev = build_multiyear_flood_events()
    build_pareto_robustness()
    build_all_figures(df_sp, q_8, obs_d, df_ev, land, lat, lon, masks)
    # Copy supplementary hydraulic figures (figS02a..figS03b) regenerees par 01 et 02
    import shutil as _shutil
    _hyd_fig = str(_PATHS.out_key("hydraulics", "figures"))
    for _src_stem, _dst_stem in [
        ("ldt_parameter_maps", "figS02a_ldt_parameter_maps"),
        ("longitudinal_profiles_and_distributions", "figS02b_longitudinal_profiles"),
        ("channel_floodplain_five_cells", "figS03a_channel_floodplain_five_cells"),
        ("hydraulic_scorecard_2018", "figS03b_hydraulic_scorecard_2018"),
    ]:
        for _ext in ("png", "pdf"):
            _s = os.path.join(_hyd_fig, f"{_src_stem}.{_ext}")
            if os.path.isfile(_s):
                _shutil.copy2(_s, os.path.join(FIG_SUPP, f"{_dst_stem}.{_ext}"))
    print("\nALL MAIN TABLES & FIGURES COMPLETED!", flush=True)


if __name__ == "__main__":
    main()
