#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Physical and hydrometric evaluation of HyMAP-3 hydraulic variants (2018).

Description:
    Evaluates 2018 routing mass conservation, numerical stability, channel and
    floodplain storage, streamflow metrics, flood events, low flows, paired
    recessions, and Noah-MP scheme ranking stability across HyMAP variants.
Inputs:
    Configs keys: ldt_hymap, routing_output, remap_2018_base, obs_daily_csv,
    obs_monthly_csv, pilot_2018_hymap2_csv, pilot_2018_fluxes_csv,
    hydraulics_logs_dir, hydraulics_2018_variants (via configs/paths.yaml).
Outputs:
    results/hydraulics/tables/*.csv (8 tables) and results/hydraulics/figures/*.{png,pdf}.
Usage:
    python scripts/02_hydraulic_variants_evaluation.py
Dependencies:
    NumPy, pandas, netCDF4, Matplotlib; internal module noahmp_hymap_eval.paths.
Provenance:
    Adapted from the NoahMP_Morocco simulation repository
    (tag hydro-eval-sims-v1). See docs/NAMING_MAP.md.
Author:
    M. El Aabaribaoune (@um6p)
Created: 2026-12-08    Last modified: 2026-12-10
"""

import os
import re
import glob
import warnings
warnings.filterwarnings("ignore")

import numpy as np
import pandas as pd
import netCDF4 as nc
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.dates as mdates

import sys as _sys
from pathlib import Path as _Path
_sys.path.insert(0, str(_Path(__file__).resolve().parents[1] / 'src'))
from noahmp_hymap_eval.paths import load_paths as _load_eval_paths  # noqa: E402
_PATHS = _load_eval_paths()
BASE_DIR = str(_PATHS.noahmp_root)
LDT_ORIG = str(_PATHS.input_key("ldt_hymap"))
ROUT_OUT = str(_PATHS.input_key("routing_output"))
REMAP_BASE = str(_PATHS.input_key("remap_2018_base"))
OBS_DAILY_CSV = str(_PATHS.obs("obs_daily.csv"))
OBS_MONTHLY_CSV = str(_PATHS.obs("obs_monthly.csv"))
HYMAP2_CSV = str(_PATHS.input_key("pilot_2018_hymap2_csv"))
FLUX_BASIN_CSV = str(_PATHS.input_key("pilot_2018_fluxes_csv"))

HYD_ROOT = str(_PATHS.out_key("hydraulics", mkdir=True))
TAB_DIR = os.path.join(HYD_ROOT, "tables")
FIG_DIR = os.path.join(HYD_ROOT, "figures")
LOG_DIR = str(_PATHS.input_key("hydraulics_logs_dir"))
for d in [TAB_DIR, FIG_DIR]:
    os.makedirs(d, exist_ok=True)

SCHEMES = [
    ("R1", "SIMGM",     "OL_R1_SIMGM",     "#1f77b4"),
    ("R2", "SIMTOP",    "OL_R2_SIMTOP",    "#2ca02c"),
    ("R3", "Schaake96", "OL_R3_SCHAAKE96", "#ff7f0e"),
    ("R4", "BATS",      "OL_R4_BATS",      "#9467bd"),
]
SCHEME_ORDER = [s[1] for s in SCHEMES]
SCHEME_COLORS = {s[1]: s[3] for s in SCHEMES}
COLOR_OBS = "#111111"

# Candidate routing runs registry: (config_id, config_label, scheme_lbl, output_subdir, wave_tag)
RUN_REGISTRY = [tuple(row) for row in _PATHS.sim_run("hydraulics_2018_variants")]

CFG_COLORS = {
    "HyMAP2_L0":       "#1b9e77",
    "HyMAP3_KINE_FP1": "#7570b3",
    "HyMAP3_KINE_FP0": "#999999",
    "HyMAP3_KINE_HGT": "#d95f02",
    "HyMAP3_KINE_MAN": "#e7298a",
    "HyMAP3_KINE_HM":  "#66a61e",
    "HyMAP3_INER_FP1": "#e6ab02",
    "HyMAP3_INER_FP2": "#e41a1c",
}

STATIONS = [
    {"id": "b_l_chafia",     "nom": "Lalla Chafia",   "bassin": "Bouregreg",      "r": 75, "c": 71,  "freq": "daily",   "area_km2": 3333.35},
    {"id": "b_s_jabeur",     "nom": "Sidi Jabeur",    "bassin": "Bouregreg/Grou", "r": 71, "c": 71,  "freq": "daily",   "area_km2": 3130.55},
    {"id": "ain_timedrine",  "nom": "Ain Timedrine",  "bassin": "Sebou",          "r": 74, "c": 108, "freq": "monthly", "area_km2": 4437.57},
    {"id": "ait_khabbach",   "nom": "Ait Khabbach",   "bassin": "Sebou/Guigou",   "r": 68, "c": 103, "freq": "monthly", "area_km2": 1340.00},
    {"id": "azzaba",         "nom": "Azzaba",         "bassin": "Sebou",          "r": 75, "c": 108, "freq": "monthly", "area_km2": 4649.00},
    {"id": "dar_el_hamra",   "nom": "Dar El Hamra",   "bassin": "Sebou/Zloul",    "r": 75, "c": 112, "freq": "monthly", "area_km2": 654.75},
    {"id": "pont_de_mdez",   "nom": "Pont de Mdez",   "bassin": "Sebou",          "r": 72, "c": 109, "freq": "monthly", "area_km2": 3420.62},
    {"id": "pont_ait_aissa", "nom": "Pont Ait Aissa", "bassin": "Sebou/Guigou",   "r": 62, "c": 98,  "freq": "monthly", "area_km2": 253.09},
]

FLOOD_EVENTS = [
    ("Jan_2018",  "2018-01-06", "2018-01-18"),
    ("Mar_2018",  "2018-03-01", "2018-03-24"),
    ("Apr_2018",  "2018-04-22", "2018-05-05"),
    ("Nov1_2018", "2018-10-28", "2018-11-11"),
    ("Nov2_2018", "2018-11-17", "2018-12-08"),
]

plt.rcParams.update({
    "font.family": "sans-serif",
    "font.sans-serif": ["DejaVu Sans"],
    "axes.edgecolor": "#333333",
    "axes.linewidth": 0.8,
})


def save_fig(fig, name):
    for ext in ["png", "pdf"]:
        fig.savefig(os.path.join(FIG_DIR, f"{name}.{ext}"),
                    dpi=300 if ext == "png" else None, bbox_inches="tight")
    plt.close(fig)
    print(f"  [FIG] {name}.png/.pdf", flush=True)


def build_d8_mask(fdx_1b, fdy_1b, active_mask, r_out, c_out):
    ny, nx = active_mask.shape
    upstream = {}
    ys, xs = np.where(active_mask)
    for r, c in zip(ys, xs):
        nx_i, ny_i = int(fdx_1b[r, c]), int(fdy_1b[r, c])
        if nx_i > 0 and ny_i > 0:
            upstream.setdefault((ny_i - 1, nx_i - 1), []).append((int(r), int(c)))
    mask = np.zeros((ny, nx), dtype=bool)
    stack = [(int(r_out), int(c_out))]
    while stack:
        cur = stack.pop()
        if mask[cur]:
            continue
        mask[cur] = True
        for up in upstream.get(cur, []):
            if not mask[up]:
                stack.append(up)
    return mask


def kge_2009(sim, obs):
    ok = np.isfinite(sim) & np.isfinite(obs)
    if np.sum(ok) < 3:
        return np.nan, np.nan, np.nan, np.nan
    s, o = sim[ok], obs[ok]
    mu_s, mu_o = np.mean(s), np.mean(o)
    sd_s, sd_o = np.std(s, ddof=1), np.std(o, ddof=1)
    if sd_o <= 1e-12 or abs(mu_o) <= 1e-12 or sd_s <= 1e-12:
        return np.nan, np.nan, (sd_s / sd_o if sd_o > 1e-12 else np.nan), (mu_s / mu_o if abs(mu_o) > 1e-12 else np.nan)
    r = float(np.corrcoef(s, o)[0, 1])
    alpha = float(sd_s / sd_o)
    beta = float(mu_s / mu_o)
    return float(1.0 - np.sqrt((r - 1.0)**2 + (alpha - 1.0)**2 + (beta - 1.0)**2)), r, alpha, beta


def basic_metrics(sim, obs, weights_days=None):
    ok = np.isfinite(sim) & np.isfinite(obs)
    n = int(np.sum(ok))
    if n < 2:
        return {k: np.nan for k in ["N", "Qobs_mean", "Qsim_mean", "Vobs_Mm3", "Vsim_Mm3",
                                    "KGE", "r", "alpha", "beta", "NSE", "RMSE", "MAE", "PBIAS"]}
    s, o = sim[ok], obs[ok]
    kge, r, alpha, beta = kge_2009(s, o)
    denom = float(np.sum((o - np.mean(o))**2))
    nse = float(1.0 - np.sum((s - o)**2) / denom) if denom > 1e-12 else np.nan
    rmse = float(np.sqrt(np.mean((s - o)**2)))
    mae = float(np.mean(np.abs(s - o)))
    if weights_days is not None:
        w = weights_days[ok]
        v_obs = float(np.sum(o * w * 86400.0) / 1e6)
        v_sim = float(np.sum(s * w * 86400.0) / 1e6)
        pbias = float((v_sim - v_obs) / v_obs * 100.0) if v_obs > 1e-12 else np.nan
        qobs_m, qsim_m = float(np.sum(o * w) / np.sum(w)), float(np.sum(s * w) / np.sum(w))
    else:
        v_obs = float(np.sum(o * 86400.0) / 1e6)
        v_sim = float(np.sum(s * 86400.0) / 1e6)
        pbias = float((np.sum(s - o) / np.sum(o)) * 100.0) if np.sum(o) > 1e-12 else np.nan
        qobs_m, qsim_m = float(np.mean(o)), float(np.mean(s))
    return {"N": n, "Qobs_mean": qobs_m, "Qsim_mean": qsim_m, "Vobs_Mm3": v_obs, "Vsim_Mm3": v_sim,
            "KGE": kge, "r": r, "alpha": alpha, "beta": beta, "NSE": nse, "RMSE": rmse, "MAE": mae, "PBIAS": pbias}


def bn_slope(q_arr, p_arr):
    dq = q_arr[:-1] - q_arr[1:]
    qbar = 0.5 * (q_arr[:-1] + q_arr[1:])
    ok = np.isfinite(dq) & np.isfinite(qbar) & (dq > 1e-4) & (qbar > 0.1) & (p_arr[1:] < 1.0)
    if np.sum(ok) < 15:
        return np.nan
    b, _ = np.polyfit(np.log(qbar[ok]), np.log(dq[ok]), 1)
    return float(b)


def parse_slurm_walltime(subdir):
    """Extract elapsed walltime (min) from latest slurm_*.err file if available."""
    errs = sorted(glob.glob(os.path.join(LOG_DIR, f"slurm_{subdir}_*.err")), key=os.path.getmtime)
    if not errs:
        return np.nan
    try:
        txt = open(errs[-1], "r", errors="ignore").read()
        m = re.search(r"Elapsed \(wall clock\) time.*?:\s*(?:(\d+):)?(\d+):(\d+(?:\.\d+)?)", txt)
        if m:
            h = float(m.group(1) or 0)
            mn = float(m.group(2))
            sc = float(m.group(3))
            return round(h * 60.0 + mn + sc / 60.0, 2)
    except Exception:
        pass
    return np.nan


def main():
    print("=" * 88, flush=True)
    print(" EVALUATION COMPLETE DES CONFIGURATIONS HYDRAULIQUES HYMAP-3 (2018)", flush=True)
    print("=" * 88, flush=True)

    with nc.Dataset(LDT_ORIG) as ds:
        grarea_2d = ds["HYMAP_grid_area"][:].filled(0.0).astype(np.float64)
        fdx_2d = ds["HYMAP_flow_direction_x"][:].filled(-9999).astype(np.int32)
        fdy_2d = ds["HYMAP_flow_direction_y"][:].filled(-9999).astype(np.int32)
        active_mask = ds["HYMAP_basin_mask"][:].filled(0) > 0
    outlet_mask = active_mask & (fdx_2d <= 0)
    grarea_act = grarea_2d[active_mask]
    basin_masks = {st["id"]: build_d8_mask(fdx_2d, fdy_2d, active_mask, st["r"], st["c"]) for st in STATIONS}

    dates_2018 = pd.date_range("2018-01-01", "2018-12-31", freq="D")
    n_days = len(dates_2018)
    months = dates_2018.month.values
    wet_mask = np.isin(months, [10, 11, 12, 1, 2, 3, 4, 5])
    marapr_mask = np.isin(months, [3, 4])
    jjas_mask = np.isin(months, [6, 7, 8, 9])
    days_in_month = np.array([31, 28, 31, 30, 31, 30, 31, 31, 30, 31, 30, 31], dtype=np.float64)

    # Detect completed 2D runs
    avail_runs = []
    for cfg_id, cfg_lbl, sch, subdir, wtag in RUN_REGISTRY:
        end_nc = os.path.join(ROUT_OUT, subdir, "ROUTING/201901/LIS_HIST_201901010000.d01.nc")
        if os.path.exists(end_nc):
            avail_runs.append((cfg_id, cfg_lbl, sch, subdir, wtag))
            print(f"  [OK] {cfg_id:12s} | {sch:9s} | {subdir}", flush=True)
    print(f"Total completed 2D runs detected: {len(avail_runs)}", flush=True)

    # Pre-read remapped Noah-MP runoff inputs once per scheme
    vin_dom = {}
    vin_bas = {lbl: {st["id"]: 0.0 for st in STATIONS} for lbl in SCHEME_ORDER}
    for _, lbl, exp_id, _ in SCHEMES:
        remap_dir = os.path.join(REMAP_BASE, exp_id, "SURFACEMODEL")
        v_tot = 0.0
        for dt in dates_2018:
            nd = dt + pd.Timedelta(days=1)
            fp = os.path.join(remap_dir, nd.strftime("%Y%m"), f"LIS_HIST_{nd.strftime('%Y%m%d0000')}.d01.nc")
            with nc.Dataset(fp) as dsr:
                qs = np.squeeze(dsr["Qs_tavg"][:].filled(0.0)).astype(np.float64)
                qsb = np.squeeze(dsr["Qsb_tavg"][:].filled(0.0)).astype(np.float64)
                qtot = (qs + qsb) * grarea_2d / 1000.0 * 86400.0
                v_tot += float(np.sum(qtot[active_mask]))
                for st in STATIONS:
                    vin_bas[lbl][st["id"]] += float(np.sum(qtot[basin_masks[st["id"]]]))
        vin_dom[lbl] = v_tot / 1e6  # Mm3

    # Read all 2D runs
    mass_rows = []
    stock_rows = []
    q_daily = {}
    fldq_daily = {}
    dom_ts = {}

    for cfg_id, cfg_lbl, sch, subdir, wtag in avail_runs:
        rkey = (cfg_id, sch)
        q_daily[rkey] = {st["id"]: np.zeros(n_days) for st in STATIONS}
        fldq_daily[rkey] = {st["id"]: np.zeros(n_days) for st in STATIONS}
        rivs_dom = np.zeros(n_days)
        flds_dom = np.zeros(n_days)
        fldf_dom = np.zeros(n_days)
        rivd_dom = np.zeros(n_days)
        fldd_dom = np.zeros(n_days)
        vout_dom = 0.0
        vout_fld_dom = 0.0
        n_nan = n_neg = 0
        q_dom_max = 0.0
        q_dom_min = 1e9
        bas_rs = {st["id"]: np.zeros(n_days) for st in STATIONS}
        bas_fs = {st["id"]: np.zeros(n_days) for st in STATIONS}

        # Initial stock at 2018-01-01 00:00 (from 2017-12-31 file)
        init_fp = os.path.join(ROUT_OUT, subdir, "ROUTING/201801/LIS_HIST_201801010000.d01.nc")
        with nc.Dataset(init_fp) as dsi:
            s_init = float(np.sum(np.squeeze(dsi["RiverStor_tavg"][:].filled(0.0))[active_mask] +
                                  np.squeeze(dsi["FloodStor_tavg"][:].filled(0.0))[active_mask])) / 1e6

        for i, dt in enumerate(dates_2018):
            nd = dt + pd.Timedelta(days=1)
            fp = os.path.join(ROUT_OUT, subdir, "ROUTING", nd.strftime("%Y%m"), f"LIS_HIST_{nd.strftime('%Y%m%d0000')}.d01.nc")
            with nc.Dataset(fp) as ds:
                sf = np.squeeze(ds["Streamflow_tavg"][:].filled(np.nan)).astype(np.float64)
                fq = np.squeeze(ds["FloodQ_tavg"][:].filled(0.0)).astype(np.float64) if "FloodQ_tavg" in ds.variables else np.zeros_like(sf)
                rs = np.squeeze(ds["RiverStor_tavg"][:].filled(0.0)).astype(np.float64)
                fs = np.squeeze(ds["FloodStor_tavg"][:].filled(0.0)).astype(np.float64)
                ff = np.squeeze(ds["FloodedFrac_tavg"][:].filled(0.0)).astype(np.float64) if "FloodedFrac_tavg" in ds.variables else np.zeros_like(sf)
                rd = np.squeeze(ds["RiverDepth_tavg"][:].filled(0.0)).astype(np.float64) if "RiverDepth_tavg" in ds.variables else np.zeros_like(sf)
                fd = np.squeeze(ds["FloodDepth_tavg"][:].filled(0.0)).astype(np.float64) if "FloodDepth_tavg" in ds.variables else np.zeros_like(sf)

                sf_act = sf[active_mask]
                n_nan += int(np.sum(~np.isfinite(sf_act)))
                n_neg += int(np.sum(sf_act[np.isfinite(sf_act)] < -1e-6))
                if np.any(np.isfinite(sf_act)):
                    q_dom_max = max(q_dom_max, float(np.nanmax(sf_act)))
                    q_dom_min = min(q_dom_min, float(np.nanmin(sf_act)))

                vout_dom += float(np.nansum(sf[outlet_mask]) * 86400.0 / 1e6)
                vout_fld_dom += float(np.nansum(fq[outlet_mask]) * 86400.0 / 1e6)
                rivs_dom[i] = float(np.sum(rs[active_mask]) / 1e6)
                flds_dom[i] = float(np.sum(fs[active_mask]) / 1e6)
                fldf_dom[i] = float(np.sum(ff[active_mask] * grarea_act) / np.sum(grarea_act) * 100.0)
                rivd_dom[i] = float(np.mean(rd[active_mask]))
                fldd_dom[i] = float(np.mean(fd[active_mask]))

                for st in STATIONS:
                    sid = st["id"]
                    q_daily[rkey][sid][i] = sf[st["r"], st["c"]]
                    fldq_daily[rkey][sid][i] = fq[st["r"], st["c"]]
                    bm = basin_masks[sid]
                    bas_rs[sid][i] = float(np.sum(rs[bm]) / 1e6)
                    bas_fs[sid][i] = float(np.sum(fs[bm]) / 1e6)

        s_end = rivs_dom[-1] + flds_dom[-1]
        ds_dom = s_end - s_init
        vin = vin_dom[sch]
        eps_mm3 = vin - vout_dom - ds_dom
        eps_pct = abs(eps_mm3) / vin * 100.0 if vin > 0 else np.nan
        dom_ts[rkey] = {"rivsto": rivs_dom, "fldsto": flds_dom, "fldfrc": fldf_dom}

        mass_rows.append({
            "config": cfg_id, "config_label": cfg_lbl, "scheme": sch, "wave": wtag,
            "subdir": subdir, "walltime_min": parse_slurm_walltime(subdir),
            "n_nan_cells_days": n_nan, "n_neg_cells_days": n_neg,
            "Q_dom_min_m3s": round(q_dom_min, 5), "Q_dom_max_m3s": round(q_dom_max, 2),
            "Vin_Mm3": round(vin, 2), "Vout_outlets_Mm3": round(vout_dom, 2),
            "dS_dom_Mm3": round(ds_dom, 2), "Residual_Mm3": round(eps_mm3, 2),
            "Abs_Residual_pct": round(eps_pct, 3),
            "RiverStor_mean_Mm3": round(float(np.mean(rivs_dom)), 2),
            "FloodStor_mean_Mm3": round(float(np.mean(flds_dom)), 2),
            "FloodStor_max_Mm3": round(float(np.max(flds_dom)), 2),
            "FloodStor_JJAS_mean_Mm3": round(float(np.mean(flds_dom[jjas_mask])), 2),
            "FloodedFrac_mean_pct": round(float(np.mean(fldf_dom)), 3),
            "FloodedFrac_max_pct": round(float(np.max(fldf_dom)), 3),
            "FloodQ_share_outlets_pct": round(vout_fld_dom / vout_dom * 100.0, 2) if vout_dom > 0 else 0.0,
        })

        for st in STATIONS:
            sid = st["id"]
            qb = q_daily[rkey][sid]
            fqb = fldq_daily[rkey][sid]
            vout_b = float(np.sum(qb) * 86400.0 / 1e6)
            vout_fqb = float(np.sum(fqb) * 86400.0 / 1e6)
            stock_rows.append({
                "config": cfg_id, "scheme": sch, "station_id": sid, "station_name": st["nom"],
                "Vin_basin_Mm3": round(vin_bas[sch][sid] / 1e6, 2),
                "Vout_basin_Mm3": round(vout_b, 2),
                "FloodQ_share_pct": round(vout_fqb / vout_b * 100.0, 2) if vout_b > 0 else 0.0,
                "RiverStor_mean_Mm3": round(float(np.mean(bas_rs[sid])), 3),
                "FloodStor_mean_Mm3": round(float(np.mean(bas_fs[sid])), 3),
                "FloodStor_max_Mm3": round(float(np.max(bas_fs[sid])), 3),
                "FloodStor_JJAS_Mm3": round(float(np.mean(bas_fs[sid][jjas_mask])), 3),
            })

    df_mass = pd.DataFrame(mass_rows)
    df_mass.to_csv(os.path.join(TAB_DIR, "routing_mass_balance_stability_2018.csv"), index=False)
    df_stck = pd.DataFrame(stock_rows)
    df_stck.to_csv(os.path.join(TAB_DIR, "routing_storage_and_flooded_area_2018.csv"), index=False)

    # Load ABH obs + basin precip + HyMAP-2 4-scheme 8-station benchmark
    df_obs_d = pd.read_csv(OBS_DAILY_CSV)
    df_obs_d["date"] = pd.to_datetime(df_obs_d["date"])
    df_obs_d = df_obs_d[(df_obs_d["date"] >= "2018-01-01") & (df_obs_d["date"] <= "2018-12-31") & (df_obs_d["q_m3s"] >= 0)]
    obs_daily = {st["id"]: df_obs_d[df_obs_d["station_id"] == st["id"]].set_index("date")["q_m3s"].reindex(dates_2018).values.astype(np.float64)
                 for st in STATIONS if st["freq"] == "daily"}

    df_obs_m = pd.read_csv(OBS_MONTHLY_CSV)
    df_obs_m = df_obs_m[(df_obs_m["annee"] == 2018) & df_obs_m["q_m3s"].notna() & (df_obs_m["q_m3s"] >= 0)]
    obs_monthly = {}
    for st in STATIONS:
        if st["freq"] == "monthly":
            sub = df_obs_m[df_obs_m["station_id"] == st["id"]].set_index("mois")["q_m3s"]
            obs_monthly[st["id"]] = np.array([float(sub.loc[m]) if m in sub.index else np.nan for m in range(1, 13)], dtype=np.float64)

    df_flux = pd.read_csv(FLUX_BASIN_CSV)
    df_flux["date"] = pd.to_datetime(df_flux["date"])

    df_hymap2 = pd.read_csv(HYMAP2_CSV)
    df_hymap2["date"] = pd.to_datetime(df_hymap2["date"])
    hymap2_col_map = {"SIMGM": "q_sim_OL_R1_SIMGM", "SIMTOP": "q_sim_OL_R2_SIMTOP",
                  "Schaake96": "q_sim_OL_R3_SCHAAKE96", "BATS": "q_sim_OL_R4_BATS"}
    q_hymap2_d = {lbl: {} for lbl in SCHEME_ORDER}
    q_hymap2_m = {lbl: {} for lbl in SCHEME_ORDER}
    for st in STATIONS:
        sid = st["id"]
        sub = df_hymap2[df_hymap2["station_id"] == sid].copy()
        if st["freq"] == "daily":
            sub = sub.set_index("date").reindex(dates_2018)
            for lbl in SCHEME_ORDER:
                q_hymap2_d[lbl][sid] = sub[hymap2_col_map[lbl]].values.astype(np.float64)
        else:
            sub_m = sub.groupby("mois")[list(hymap2_col_map.values())].mean()
            for lbl in SCHEME_ORDER:
                q_hymap2_m[lbl][sid] = np.array([float(sub_m.loc[m, hymap2_col_map[lbl]]) if m in sub_m.index else np.nan for m in range(1, 13)], dtype=np.float64)

    # Unified list of (cfg_id, sch) pairs (include HyMAP2_L0 for all 4 schemes)
    eval_pairs = [("HyMAP2_L0", s) for s in SCHEME_ORDER]
    for cfg_id, _, sch, _, _ in avail_runs:
        if (cfg_id, sch) not in eval_pairs:
            eval_pairs.append((cfg_id, sch))

    def get_series(cfg_id, sch, st):
        sid = st["id"]
        if cfg_id == "HyMAP2_L0":
            return q_hymap2_d[sch][sid] if st["freq"] == "daily" else q_hymap2_m[sch][sid]
        arr = q_daily[(cfg_id, sch)][sid]
        if st["freq"] == "daily":
            return arr
        return np.array([float(np.mean(arr[months == m])) for m in range(1, 13)], dtype=np.float64)

    # D3 & D4: General, Flood & Storm-Isolated Event Metrics (BOTH left & right edge flags!)
    gen_rows = []
    ev_rows = []
    low_rows = []
    for st in STATIONS:
        sid = st["id"]
        if st["freq"] == "daily":
            obs = obs_daily[sid]
            vobs = np.isfinite(obs)
            p90 = float(np.nanpercentile(obs, 90))
            m90 = vobs & (obs > p90)
            q95_o = float(np.nanpercentile(obs[vobs], 5))
            for cfg_id, sch in eval_pairs:
                sim = get_series(cfg_id, sch, st)
                ma = basic_metrics(sim, obs)
                mw = basic_metrics(sim[wet_mask], obs[wet_mask])
                mma = basic_metrics(sim[marapr_mask], obs[marapr_mask])
                m90_m = basic_metrics(sim[m90], obs[m90])

                pk_ratios, vl_ratios, lags = [], [], []
                n_left = n_right = n_any = 0
                for ename, c0, c1 in FLOOD_EVENTS:
                    em = (dates_2018 >= c0) & (dates_2018 <= c1) & vobs
                    dts = dates_2018[em]
                    pk_o = float(np.max(obs[em]))
                    d_o = dts[int(np.argmax(obs[em]))]
                    pk_s = float(np.max(sim[em]))
                    d_s = dts[int(np.argmax(sim[em]))]
                    at_left = bool(d_s == pd.Timestamp(c0))
                    at_right = bool(d_s == pd.Timestamp(c1))
                    n_left += int(at_left)
                    n_right += int(at_right)
                    n_any += int(at_left or at_right)
                    vl_o = float(np.sum(obs[em]) * 86400.0 / 1e6)
                    vl_s = float(np.sum(sim[em]) * 86400.0 / 1e6)
                    lag = int((d_s - d_o).days)
                    pk_ratios.append(pk_s / pk_o if pk_o > 0 else np.nan)
                    vl_ratios.append(vl_s / vl_o if vl_o > 0 else np.nan)
                    lags.append(lag)
                    ev_rows.append({
                        "station_id": sid, "station_name": st["nom"], "event": ename,
                        "win_start": c0, "win_end": c1, "config": cfg_id, "scheme": sch,
                        "Qobs_peak_m3s": round(pk_o, 2), "Qsim_peak_m3s": round(pk_s, 2),
                        "Peak_ratio": round(pk_s / pk_o, 3) if pk_o > 0 else np.nan,
                        "Err_peak_pct": round((pk_s - pk_o) / pk_o * 100.0, 1) if pk_o > 0 else np.nan,
                        "Vobs_Mm3": round(vl_o, 2), "Vsim_Mm3": round(vl_s, 2),
                        "Err_vol_pct": round((vl_s - vl_o) / vl_o * 100.0, 1) if vl_o > 0 else np.nan,
                        "Date_obs_peak": d_o.strftime("%Y-%m-%d"), "Date_sim_peak": d_s.strftime("%Y-%m-%d"),
                        "Lag_days": lag, "at_left_edge": at_left, "at_right_edge": at_right,
                        "at_any_edge": bool(at_left or at_right),
                    })

                gen_rows.append({
                    "station_id": sid, "station_name": st["nom"], "freq": "daily",
                    "config": cfg_id, "scheme": sch,
                    "KGE_ann": round(ma["KGE"], 3), "r_ann": round(ma["r"], 3),
                    "alpha_ann": round(ma["alpha"], 3), "beta_ann": round(ma["beta"], 3),
                    "NSE_ann": round(ma["NSE"], 3), "RMSE_ann": round(ma["RMSE"], 2),
                    "PBIAS_ann_pct": round(ma["PBIAS"], 1),
                    "KGE_wet": round(mw["KGE"], 3), "r_wet": round(mw["r"], 3), "PBIAS_wet_pct": round(mw["PBIAS"], 1),
                    "KGE_MarApr": round(mma["KGE"], 3), "PBIAS_MarApr_pct": round(mma["PBIAS"], 1),
                    "Qmax_obs_m3s": round(float(np.nanmax(obs)), 1), "Qmax_sim_m3s": round(float(np.nanmax(sim)), 1),
                    "PBIAS_P90_pct": round(m90_m["PBIAS"], 1),
                    "med_Peak_ratio": round(float(np.nanmedian(pk_ratios)), 3),
                    "med_Vol_ratio": round(float(np.nanmedian(vl_ratios)), 3),
                    "med_Lag_days": round(float(np.nanmedian(lags)), 1),
                    "n_left_edge": n_left, "n_right_edge": n_right, "n_any_edge": n_any,
                })

                # Low flows (JJAS + Annual)
                m_j = vobs & jjas_mask
                so, oo = sim[m_j], obs[m_j]
                q95_s = float(np.nanpercentile(sim[vobs], 5))
                pb_j = (np.sum(so) - np.sum(oo)) / np.sum(oo) * 100.0 if np.sum(oo) > 1e-6 else np.nan
                low_rows.append({
                    "station_id": sid, "station_name": st["nom"], "freq": "daily", "period": "JJAS",
                    "config": cfg_id, "scheme": sch,
                    "Qobs_mean": round(float(np.mean(oo)), 3), "Qsim_mean": round(float(np.mean(so)), 3),
                    "Qmin_obs": round(float(np.min(oo)), 3), "Qmin_sim": round(float(np.min(so)), 3),
                    "PBIAS_JJAS_pct": round(float(pb_j), 1) if np.isfinite(pb_j) else np.nan,
                    "Q95exc_ann_obs": round(q95_o, 3), "Q95exc_ann_sim": round(q95_s, 3),
                    "days_le010_obs": int(np.sum(oo <= 0.10)), "days_le010_sim": int(np.sum(so <= 0.10)),
                    "days_le050_obs": int(np.sum(oo <= 0.50)), "days_le050_sim": int(np.sum(so <= 0.50)),
                    "days_le100_obs": int(np.sum(oo <= 1.00)), "days_le100_sim": int(np.sum(so <= 1.00)),
                })
        else:
            obs_m = obs_monthly[sid]
            wet_m = np.array([m in [10, 11, 12, 1, 2, 3, 4, 5] for m in range(1, 13)])
            jjas_m = np.array([m in [6, 7, 8, 9] for m in range(1, 13)])
            for cfg_id, sch in eval_pairs:
                sim_m = get_series(cfg_id, sch, st)
                ma = basic_metrics(sim_m, obs_m, weights_days=days_in_month)
                mw = basic_metrics(sim_m[wet_m], obs_m[wet_m], weights_days=days_in_month[wet_m])
                mj = basic_metrics(sim_m[jjas_m], obs_m[jjas_m], weights_days=days_in_month[jjas_m])
                gen_rows.append({
                    "station_id": sid, "station_name": st["nom"], "freq": "monthly",
                    "config": cfg_id, "scheme": sch,
                    "KGE_ann": round(ma["KGE"], 3), "r_ann": round(ma["r"], 3),
                    "alpha_ann": round(ma["alpha"], 3), "beta_ann": round(ma["beta"], 3),
                    "NSE_ann": round(ma["NSE"], 3), "RMSE_ann": round(ma["RMSE"], 2),
                    "PBIAS_ann_pct": round(ma["PBIAS"], 1),
                    "KGE_wet": round(mw["KGE"], 3), "r_wet": round(mw["r"], 3), "PBIAS_wet_pct": round(mw["PBIAS"], 1),
                    "KGE_MarApr": np.nan, "PBIAS_MarApr_pct": np.nan,
                    "Qmax_obs_m3s": round(float(np.nanmax(obs_m)), 2), "Qmax_sim_m3s": round(float(np.nanmax(sim_m)), 2),
                    "PBIAS_P90_pct": np.nan, "med_Peak_ratio": np.nan, "med_Vol_ratio": np.nan,
                    "med_Lag_days": np.nan, "n_left_edge": np.nan, "n_right_edge": np.nan, "n_any_edge": np.nan,
                })
                low_rows.append({
                    "station_id": sid, "station_name": st["nom"], "freq": "monthly", "period": "JJAS",
                    "config": cfg_id, "scheme": sch,
                    "Qobs_mean": round(mj["Qobs_mean"], 3), "Qsim_mean": round(mj["Qsim_mean"], 3),
                    "Qmin_obs": round(float(np.nanmin(obs_m)), 3), "Qmin_sim": round(float(np.nanmin(sim_m)), 3),
                    "PBIAS_JJAS_pct": round(mj["PBIAS"], 1) if np.isfinite(mj["PBIAS"]) else np.nan,
                    "Q95exc_ann_obs": np.nan, "Q95exc_ann_sim": np.nan,
                    "days_le010_obs": np.nan, "days_le010_sim": np.nan,
                    "days_le050_obs": np.nan, "days_le050_sim": np.nan,
                    "days_le100_obs": np.nan, "days_le100_sim": np.nan,
                })

    df_gen = pd.DataFrame(gen_rows)
    df_ev = pd.DataFrame(ev_rows)
    df_low = pd.DataFrame(low_rows)
    df_gen.to_csv(os.path.join(TAB_DIR, "streamflow_and_flood_metrics_eight_stations_2018.csv"), index=False)
    df_ev.to_csv(os.path.join(TAB_DIR, "flood_events_detail_2018.csv"), index=False)
    df_low.to_csv(os.path.join(TAB_DIR, "lowflow_metrics_eight_stations_2018.csv"), index=False)

    # D6: Paired + Common-Valid Recessions (strictly documenting invalid/non-monotone fits!)
    rec_seg_rows = []
    rec_sum_rows = []
    for st in STATIONS:
        if st["freq"] != "daily":
            continue
        sid = st["id"]
        obs = obs_daily[sid]
        p_day = df_flux[df_flux["station_id"] == sid].sort_values("date")["P_mm"].values
        segs = []
        i = 0
        while i < n_days - 1:
            if np.isfinite(obs[i]) and obs[i] > 0.1 and np.isfinite(obs[i + 1]) and obs[i + 1] < obs[i]:
                j = i + 1
                while (j < n_days - 1 and np.isfinite(obs[j + 1]) and obs[j + 1] <= obs[j]
                       and obs[j + 1] > 0.1 and p_day[j + 1] < 1.0):
                    j += 1
                i0 = i + 1
                L = j - i0 + 1
                if L >= 5:
                    t = np.arange(L, dtype=np.float64)
                    yo = np.log(obs[i0:j + 1])
                    slo, ino = np.polyfit(t, yo, 1)
                    ssto = float(np.sum((yo - np.mean(yo))**2))
                    r2o = float(1.0 - np.sum((yo - (ino + slo * t))**2) / ssto) if ssto > 1e-12 else 0.0
                    if (-slo) > 1e-4 and r2o >= 0.80:
                        segs.append((i0, j, L, float(-1.0 / slo), r2o))
                i = j
            else:
                i += 1
        b_obs = bn_slope(obs, p_day)

        for cfg_id, sch in eval_pairs:
            sim = get_series(cfg_id, sch, st)
            b_sim = bn_slope(sim, p_day)
            for idx_s, (i0, j, L, tau_o, r2o) in enumerate(segs):
                seg_s = sim[i0:j + 1]
                t = np.arange(L, dtype=np.float64)
                if np.any(~np.isfinite(seg_s)) or np.any(seg_s <= 1e-4):
                    status, tau_s, r2s = "invalid_zero_or_nan", np.nan, np.nan
                else:
                    ys = np.log(seg_s)
                    sls, ins = np.polyfit(t, ys, 1)
                    ssts = float(np.sum((ys - np.mean(ys))**2))
                    r2s = float(1.0 - np.sum((ys - (ins + sls * t))**2) / ssts) if ssts > 1e-12 else 0.0
                    if sls >= -1e-4:
                        status, tau_s = "non_monotone_rising_or_flat", np.nan
                    elif r2s < 0.80:
                        status, tau_s = "poor_exp_fit_r2_lt_080", float(-1.0 / sls)
                    else:
                        status, tau_s = "valid", float(-1.0 / sls)
                rec_seg_rows.append({
                    "station_id": sid, "station_name": st["nom"], "seg_idx": idx_s,
                    "start_date": dates_2018[i0].strftime("%Y-%m-%d"), "length_d": L,
                    "config": cfg_id, "scheme": sch, "tau_obs_d": round(tau_o, 2),
                    "tau_sim_d": round(tau_s, 2) if np.isfinite(tau_s) else np.nan,
                    "r2_sim": round(r2s, 3) if np.isfinite(r2s) else np.nan,
                    "status": status, "b_obs": round(b_obs, 3) if np.isfinite(b_obs) else np.nan,
                    "b_sim": round(b_sim, 3) if np.isfinite(b_sim) else np.nan,
                })

    df_rec_seg = pd.DataFrame(rec_seg_rows)
    # Identify common-valid segments across all configs available for each (station_id, scheme)
    for sid in ["b_l_chafia", "b_s_jabeur"]:
        for sch in SCHEME_ORDER:
            sub_ss = df_rec_seg[(df_rec_seg["station_id"] == sid) & (df_rec_seg["scheme"] == sch)]
            cfgs_here = sorted(sub_ss["config"].unique())
            # Exclude rejected HyMAP3_KINE_FP0 and hydraulically failed HyMAP3_INER_FP2 from common-valid intersection
            cfgs_active = [c for c in cfgs_here if c not in ("HyMAP3_KINE_FP0", "HyMAP3_INER_FP2")]
            valid_sets = [set(sub_ss[(sub_ss["config"] == c) & (sub_ss["status"] == "valid")]["seg_idx"]) for c in cfgs_active]
            common_ids = set.intersection(*valid_sets) if valid_sets else set()
            for cfg_id in cfgs_here:
                sc = sub_ss[sub_ss["config"] == cfg_id]
                v_all = sc[sc["status"] == "valid"]
                v_com = sc[(sc["status"] == "valid") & (sc["seg_idx"].isin(common_ids))]
                n_tot = len(sc)
                n_val = len(v_all)
                n_nonmono = int((sc["status"] == "non_monotone_rising_or_flat").sum())
                n_poor = int((sc["status"] == "poor_exp_fit_r2_lt_080").sum())
                rec_sum_rows.append({
                    "station_id": sid, "scheme": sch, "config": cfg_id,
                    "n_obs_segs": n_tot, "n_valid": n_val, "n_non_monotone": n_nonmono, "n_poor_r2": n_poor,
                    "tau_obs_med_all_d": round(float(sc["tau_obs_d"].median()), 2) if n_tot > 0 else np.nan,
                    "tau_sim_med_valid_d": round(float(v_all["tau_sim_d"].median()), 2) if n_val > 0 else np.nan,
                    "tau_ratio_med_valid": round(float((v_all["tau_sim_d"] / v_all["tau_obs_d"]).median()), 2) if n_val > 0 else np.nan,
                    "n_common_valid": len(v_com),
                    "tau_obs_med_common_d": round(float(v_com["tau_obs_d"].median()), 2) if len(v_com) > 0 else np.nan,
                    "tau_sim_med_common_d": round(float(v_com["tau_sim_d"].median()), 2) if len(v_com) > 0 else np.nan,
                    "dtau_med_common_d": round(float((v_com["tau_sim_d"] - v_com["tau_obs_d"]).median()), 2) if len(v_com) > 0 else np.nan,
                    "b_obs": sc["b_obs"].iloc[0] if n_tot > 0 else np.nan,
                    "b_sim": sc["b_sim"].iloc[0] if n_tot > 0 else np.nan,
                })
    df_rec_sum = pd.DataFrame(rec_sum_rows)
    df_rec_seg.to_csv(os.path.join(TAB_DIR, "recessions_segments_detail_2018.csv"), index=False)
    df_rec_sum.to_csv(os.path.join(TAB_DIR, "recessions_paired_and_common_2018.csv"), index=False)

    # D7: Scheme ranking stability across configurations
    rank_rows = []
    for cfg_id in sorted(df_gen["config"].unique()):
        sub_c = df_gen[df_gen["config"] == cfg_id]
        schs = sorted(sub_c["scheme"].unique())
        for metric_col, station_sel, ascending in [
            ("KGE_ann", ["b_l_chafia"], False),
            ("KGE_ann", ["b_s_jabeur"], False),
            ("KGE_wet", ["b_l_chafia", "b_s_jabeur"], False),
            ("KGE_ann", ["ain_timedrine", "azzaba", "pont_de_mdez", "dar_el_hamra"], False),
            ("med_Peak_ratio", ["b_l_chafia", "b_s_jabeur"], False),
        ]:
            vals = {}
            for s in schs:
                v = sub_c[(sub_c["scheme"] == s) & (sub_c["station_id"].isin(station_sel))][metric_col].mean()
                vals[s] = v
            ordered = sorted(schs, key=lambda x: (vals[x] if np.isfinite(vals[x]) else (-1e9 if not ascending else 1e9)),
                             reverse=not ascending)
            rank_rows.append({
                "config": cfg_id, "criterion": f"{metric_col}@{'+'.join(station_sel)}",
                "n_schemes": len(schs), "ranking_best_to_worst": " > ".join(ordered),
                **{f"val_{s}": round(float(vals[s]), 3) if s in vals and np.isfinite(vals[s]) else np.nan for s in SCHEME_ORDER}
            })
    df_rank = pd.DataFrame(rank_rows)
    df_rank.to_csv(os.path.join(TAB_DIR, "scheme_ranking_stability_2018.csv"), index=False)

    # -----------------------------------------------------------------------
    # FIGURES (hydrographs, storage retention, hydraulic scorecard)
    # -----------------------------------------------------------------------
    print("\nGenerating hydraulic variants figures...", flush=True)
    cfgs_plot = [c for c in ["HyMAP2_L0", "HyMAP3_KINE_FP1", "HyMAP3_KINE_HGT", "HyMAP3_KINE_MAN", "HyMAP3_KINE_HM", "HyMAP3_INER_FP1", "HyMAP3_INER_FP2"]
                 if c in df_gen["config"].unique()]

    # Fig 4: Hydrographs (2x2: Lalla Chafia & Sidi Jabeur for SIMTOP & BATS, Mar-May flood zoom + full year)
    fig, axes = plt.subplots(2, 2, figsize=(15, 8.5), sharex="col")
    for row_i, (sid, sname) in enumerate([("b_l_chafia", "Lalla Chafia (Bouregreg)"), ("b_s_jabeur", "Sidi Jabeur (Bouregreg/Grou)")]):
        obs = obs_daily[sid]
        for col_i, sch in enumerate(["SIMTOP", "BATS"]):
            ax = axes[row_i, col_i]
            ax.plot(dates_2018, obs, color=COLOR_OBS, lw=1.6, label="Obs ABH", zorder=10)
            for cfg in cfgs_plot:
                if (cfg, sch) not in eval_pairs:
                    continue
                sim = get_series(cfg, sch, {"id": sid, "freq": "daily"})
                lw = 1.6 if cfg in ("HyMAP2_L0", "HyMAP3_INER_FP2", "HyMAP3_KINE_HGT", "HyMAP3_KINE_HM") else 1.1
                ls = "--" if cfg == "HyMAP2_L0" else "-"
                ax.plot(dates_2018, sim, color=CFG_COLORS.get(cfg, "#555555"), lw=lw, ls=ls, label=cfg, alpha=0.9)
            ax.set_title(f"{sname} — {sch} (2018)", fontsize=10.5, fontweight="bold")
            ax.set_ylabel("Débit (m³/s)")
            ax.grid(alpha=0.25)
            ax.xaxis.set_major_formatter(mdates.DateFormatter("%b"))
            if row_i == 0 and col_i == 0:
                ax.legend(fontsize=8, ncol=2, frameon=True)
    fig.suptitle("Comparaison des hydrogrammes journaliers selon la configuration hydraulique HyMAP (2018)", fontsize=12, fontweight="bold")
    fig.tight_layout(rect=[0, 0, 1, 0.96])
    save_fig(fig, "hydrographs_hydraulic_variants_2018")

    # Fig 5: Domain FloodStor time series + Mass closure & Stocks bar comparison
    fig, axes = plt.subplots(1, 2, figsize=(14.5, 5.2))
    ax = axes[0]
    for cfg in [c for c in cfgs_plot if c != "HyMAP2_L0"]:
        if (cfg, "SIMTOP") in dom_ts:
            ax.plot(dates_2018, dom_ts[(cfg, "SIMTOP")]["fldsto"], color=CFG_COLORS.get(cfg, "#555555"),
                    lw=1.7, label=f"SIMTOP {cfg}")
    if ("HyMAP2_L0", "SIMGM") in dom_ts:
        ax.plot(dates_2018, dom_ts[("HyMAP2_L0", "SIMGM")]["fldsto"], color=CFG_COLORS["HyMAP2_L0"], lw=1.5, ls="--", label="SIMGM HyMAP-2 L0 (ref 2D)")
    ax.set_title("Stock en plaine d'inondation — Domaine NorthMor (2018)", fontsize=10.5, fontweight="bold")
    ax.set_ylabel("FloodStor domaine (Mm³)")
    ax.xaxis.set_major_formatter(mdates.DateFormatter("%b"))
    ax.grid(alpha=0.25)
    ax.legend(fontsize=8.5, frameon=True)

    ax = axes[1]
    sub_m = df_mass[df_mass["scheme"].isin(["SIMTOP", "BATS"]) & (df_mass["config"] != "HyMAP3_KINE_FP0")].copy()
    x = np.arange(len(sub_m))
    ax.bar(x - 0.18, sub_m["RiverStor_mean_Mm3"], width=0.36, color="#4e79a7", label="RiverStor moyen")
    ax.bar(x + 0.18, sub_m["FloodStor_mean_Mm3"], width=0.36, color="#f28e2b", label="FloodStor moyen")
    ax.set_xticks(x)
    ax.set_xticklabels([f"{r['config']}\n({r['scheme']})" for _, r in sub_m.iterrows()], fontsize=7.5, rotation=30, ha="right")
    ax.set_ylabel("Stock moyen annuel (Mm³)")
    ax.set_title("Partage RiverStor vs FloodStor (domaine NorthMor)", fontsize=10.5, fontweight="bold")
    ax.grid(axis="y", alpha=0.25)
    ax.legend(fontsize=8.5)
    fig.suptitle("Rétention hydraulique en chenal et plaine d'inondation selon les variantes HyMAP-3", fontsize=12, fontweight="bold")
    fig.tight_layout(rect=[0, 0, 1, 0.95])
    save_fig(fig, "storage_retention_comparison_2018")

    # Fig 6: Multi-metric scorecard (KGE_ann LC, KGE_ann SJ, Peak Ratio LC, Median Recession tau_ratio LC)
    fig, axes = plt.subplots(2, 2, figsize=(14.5, 8.5))
    panels = [
        ("KGE annuel — Lalla Chafia", df_gen[df_gen["station_id"] == "b_l_chafia"], "KGE_ann", 0.0, None),
        ("KGE annuel — Sidi Jabeur",  df_gen[df_gen["station_id"] == "b_s_jabeur"], "KGE_ann", 0.0, None),
        ("Ratio pic de crue médian (5 crues) — Lalla Chafia", df_gen[df_gen["station_id"] == "b_l_chafia"], "med_Peak_ratio", 1.0, None),
        ("Ratio récession τ_sim / τ_obs (segments valides) — Lalla Chafia", df_rec_sum[df_rec_sum["station_id"] == "b_l_chafia"], "tau_ratio_med_valid", 1.0, None),
    ]
    cfgs_bar = [c for c in cfgs_plot if c != "HyMAP3_KINE_FP0"]
    width = 0.19
    for ax, (title, df_src, col, ref_y, _) in zip(axes.flat, panels):
        x = np.arange(len(cfgs_bar))
        for si, sch in enumerate(SCHEME_ORDER):
            vals = []
            for cfg in cfgs_bar:
                row = df_src[(df_src["config"] == cfg) & (df_src["scheme"] == sch)]
                vals.append(float(row[col].iloc[0]) if len(row) > 0 and np.isfinite(row[col].iloc[0]) else np.nan)
            ax.bar(x + (si - 1.5) * width, vals, width=width, color=SCHEME_COLORS[sch], label=sch, alpha=0.9)
        ax.axhline(ref_y, color="#222222", lw=0.9, ls="--")
        ax.set_xticks(x)
        ax.set_xticklabels(cfgs_bar, fontsize=8.5, rotation=20, ha="right")
        ax.set_title(title, fontsize=10, fontweight="bold")
        ax.grid(axis="y", alpha=0.25)
    axes[0, 0].legend(fontsize=8.5, ncol=4, loc="upper left")
    fig.suptitle("Tableau de bord multicritère des variantes hydrauliques HyMAP et stabilité des schémas (2018)", fontsize=12, fontweight="bold")
    fig.tight_layout(rect=[0, 0, 1, 0.96])
    save_fig(fig, "hydraulic_scorecard_2018")

    print("\n=== SUMMARY MASS BALANCE & STOCKS ===", flush=True)
    print(df_mass[["config", "scheme", "walltime_min", "n_nan_cells_days", "Abs_Residual_pct", "RiverStor_mean_Mm3", "FloodStor_mean_Mm3", "FloodedFrac_max_pct"]].to_string(index=False), flush=True)
    print("\n=== SUMMARY BOUREGREG DAILY (LC & SJ) ===", flush=True)
    print(df_gen[df_gen["station_id"].isin(["b_l_chafia", "b_s_jabeur"])][
        ["station_id", "config", "scheme", "KGE_ann", "r_ann", "PBIAS_ann_pct", "Qmax_sim_m3s", "med_Peak_ratio", "med_Lag_days", "n_left_edge", "n_right_edge"]
    ].to_string(index=False), flush=True)
    print("\n=== SUMMARY RECESSIONS (LC & SJ) ===", flush=True)
    print(df_rec_sum[["station_id", "scheme", "config", "n_valid", "n_non_monotone", "tau_obs_med_all_d", "tau_sim_med_valid_d", "tau_ratio_med_valid", "n_common_valid", "dtau_med_common_d"]].to_string(index=False), flush=True)
    print("\nDONE HYDRAULIC VARIANTS EVALUATION!", flush=True)


if __name__ == "__main__":
    main()
