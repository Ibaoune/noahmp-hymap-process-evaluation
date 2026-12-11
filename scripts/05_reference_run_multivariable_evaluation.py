#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Multi-year precipitation intercomparison and SIMGM reference evaluation (2016-2020).

Description:
    Compares IMERG, MSWEP, and ERA5 precipitation on common 0.10/0.25 deg supports
    and evaluates the historical SIMGM reference simulation against GLEAM, WaPOR,
    SMAP (EASE-2 D8), GRACE TWSA, and 10 ABH gauging stations across wet/dry years.
Inputs:
    Configs keys: ldt_hymap, lis_input, simgm_2016_2020, routing_output, mswep_nc,
    era5_precip_nc, gleam_dir, wapor_dir, smap_dir, grace_nc, obs_daily_csv,
    obs_monthly_csv, reference_routing_2016_2020 (via configs/paths.yaml).
Outputs:
    results/reference_run/tables/*.csv (8 tables) and results/reference_run/figures/*.{png,pdf}.
Usage:
    python scripts/05_reference_run_multivariable_evaluation.py
Dependencies:
    NumPy, pandas, netCDF4, h5py, rasterio, Matplotlib; noahmp_hymap_eval.paths.
Provenance:
    Adapted from the NoahMP_Morocco simulation repository
    (tag hydro-eval-sims-v1). See docs/NAMING_MAP.md.
Author:
    M. El Aabaribaoune (@um6p)
Created: 2026-12-08    Last modified: 2026-12-10
"""

import os
import glob
import warnings
warnings.filterwarnings("ignore")

import numpy as np
import pandas as pd
import netCDF4 as nc
import h5py
import rasterio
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
LDT_FILE = str(_PATHS.input_key("ldt_hymap"))
LIS_INPUT = str(_PATHS.input_key("lis_input"))
OPL_SURF_DIR = str(_PATHS.input_key("simgm_2016_2020") / "output")
ROUT_OUT = str(_PATHS.input_key("routing_output"))
MSWEP_PATH = str(_PATHS.input_key("mswep_nc"))
ERA5_PATH = str(_PATHS.input_key("era5_precip_nc"))
GLEAM_DIR = str(_PATHS.input_key("gleam_dir"))
WAPOR_DIR = str(_PATHS.input_key("wapor_dir"))
SMAP_DIR = str(_PATHS.input_key("smap_dir"))
SMAP_SAMPLE_GLOB = _PATHS.input_val("smap_sample_glob")
SMAP_DAILY_PAT = _PATHS.input_val("smap_daily_pattern")
GRACE_PATH = str(_PATHS.input_key("grace_nc"))
OBS_DAILY_CSV = str(_PATHS.obs("obs_daily.csv"))
OBS_MONTHLY_CSV = str(_PATHS.obs("obs_monthly.csv"))
REF_ROUTING_RUNS = list(_PATHS.sim_run("reference_routing_2016_2020").items())

REF_ROOT = str(_PATHS.out_key("reference_run", mkdir=True))
TAB_DIR = os.path.join(REF_ROOT, "tables")
FIG_DIR = os.path.join(REF_ROOT, "figures")
for d in [TAB_DIR, FIG_DIR]:
    os.makedirs(d, exist_ok=True)

# 8 core stations + 2 secondary 2016-2017 stations (El Mers, Adamna)
STATIONS = [
    {"id": "b_l_chafia",     "nom": "Lalla Chafia",   "bassin": "Bouregreg",      "r": 75, "c": 71,  "freq": "daily",   "tier": "core",      "area_km2": 3333.35},
    {"id": "b_s_jabeur",     "nom": "Sidi Jabeur",    "bassin": "Bouregreg/Grou", "r": 71, "c": 71,  "freq": "daily",   "tier": "core",      "area_km2": 3130.55},
    {"id": "ain_timedrine",  "nom": "Ain Timedrine",  "bassin": "Sebou",          "r": 74, "c": 108, "freq": "monthly", "tier": "core",      "area_km2": 4437.57},
    {"id": "ait_khabbach",   "nom": "Ait Khabbach",   "bassin": "Sebou/Guigou",   "r": 68, "c": 103, "freq": "monthly", "tier": "core",      "area_km2": 1340.00},
    {"id": "azzaba",         "nom": "Azzaba",         "bassin": "Sebou",          "r": 75, "c": 108, "freq": "monthly", "tier": "core",      "area_km2": 4649.00},
    {"id": "dar_el_hamra",   "nom": "Dar El Hamra",   "bassin": "Sebou/Zloul",    "r": 75, "c": 112, "freq": "monthly", "tier": "core",      "area_km2": 654.75},
    {"id": "pont_de_mdez",   "nom": "Pont de Mdez",   "bassin": "Sebou",          "r": 72, "c": 109, "freq": "monthly", "tier": "core",      "area_km2": 3420.62},
    {"id": "pont_ait_aissa", "nom": "Pont Ait Aissa", "bassin": "Sebou/Guigou",   "r": 62, "c": 98,  "freq": "monthly", "tier": "core",      "area_km2": 253.09},
    {"id": "el_mers",        "nom": "El Mers",        "bassin": "Sebou/Masser",   "r": 68, "c": 112, "freq": "monthly", "tier": "sec_16_17", "area_km2": 972.22},
    {"id": "adamna",         "nom": "Adamna",         "bassin": "Ksob",           "r": 29, "c": 6,   "freq": "monthly", "tier": "sec_16_17", "area_km2": 1617.01},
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


def calc_metrics(sim, obs, weights=None):
    ok = np.isfinite(sim) & np.isfinite(obs)
    n = int(np.sum(ok))
    if n < 3:
        return {"N": n, "KGE": np.nan, "r": np.nan, "alpha": np.nan, "beta": np.nan,
                "NSE": np.nan, "RMSE": np.nan, "PBIAS": np.nan, "Qobs_mean": np.nan, "Qsim_mean": np.nan}
    s, o = sim[ok], obs[ok]
    kge, r, alpha, beta = kge_2009(s, o)
    denom = float(np.sum((o - np.mean(o))**2))
    nse = float(1.0 - np.sum((s - o)**2) / denom) if denom > 1e-12 else np.nan
    rmse = float(np.sqrt(np.mean((s - o)**2)))
    if weights is not None:
        w = weights[ok]
        vo, vs = float(np.sum(o * w)), float(np.sum(s * w))
        pb = (vs - vo) / vo * 100.0 if vo > 1e-12 else np.nan
        qo, qs = vo / float(np.sum(w)), vs / float(np.sum(w))
    else:
        pb = float((np.sum(s) - np.sum(o)) / np.sum(o) * 100.0) if np.sum(o) > 1e-12 else np.nan
        qo, qs = float(np.mean(o)), float(np.mean(s))
    return {"N": n, "KGE": kge, "r": r, "alpha": alpha, "beta": beta,
            "NSE": nse, "RMSE": rmse, "PBIAS": pb, "Qobs_mean": qo, "Qsim_mean": qs}


def conservative_regrid_2d(fine_yx, fine_lat, fine_lon, coarse_lat, coarse_lon, valid_fine):
    dlat_c = abs(float(coarse_lat[1] - coarse_lat[0]))
    dlon_c = abs(float(coarse_lon[1] - coarse_lon[0]))
    Yc, Xc = len(coarse_lat), len(coarse_lon)
    out = np.full((Yc, Xc), np.nan, dtype=np.float64)
    cov = np.zeros((Yc, Xc), dtype=np.float64)
    w_lat = np.cos(np.deg2rad(fine_lat))[:, None] * np.ones((1, len(fine_lon)))
    for jc, clat in enumerate(coarse_lat):
        iy = np.where((fine_lat >= clat - dlat_c / 2.0 - 1e-6) & (fine_lat <= clat + dlat_c / 2.0 + 1e-6))[0]
        if len(iy) == 0:
            continue
        for ic, clon in enumerate(coarse_lon):
            ix = np.where((fine_lon >= clon - dlon_c / 2.0 - 1e-6) & (fine_lon <= clon + dlon_c / 2.0 + 1e-6))[0]
            if len(ix) == 0:
                continue
            sub_v = valid_fine[np.ix_(iy, ix)]
            sub_w = w_lat[np.ix_(iy, ix)]
            w_tot = float(np.sum(sub_w))
            w_ok = float(np.sum(sub_w[sub_v]))
            if w_tot > 0:
                cov[jc, ic] = w_ok / w_tot
            if cov[jc, ic] >= 0.5 and w_ok > 0:
                sub_d = fine_yx[np.ix_(iy, ix)]
                out[jc, ic] = float(np.sum(sub_d[sub_v] * sub_w[sub_v]) / w_ok)
    return out, cov


def main():
    print("=" * 88, flush=True)
    print(" EVALUATION MULTI-ANNUELLE 2016-2020 (FORCAGES, MULTIVARIABLE, HYDROMETRIE)", flush=True)
    print("=" * 88, flush=True)

    # -----------------------------------------------------------------------
    # 0. Grid & D8 masks
    # -----------------------------------------------------------------------
    with nc.Dataset(LDT_FILE) as ds:
        grarea_2d = ds["HYMAP_grid_area"][:].filled(0.0).astype(np.float64)
        fdx_2d = ds["HYMAP_flow_direction_x"][:].filled(-9999).astype(np.int32)
        fdy_2d = ds["HYMAP_flow_direction_y"][:].filled(-9999).astype(np.int32)
        active_hymap = ds["HYMAP_basin_mask"][:].filled(0) > 0
        lat_h = ds["lat"][:].astype(np.float64)
        lon_h = ds["lon"][:].astype(np.float64)

    with nc.Dataset(LIS_INPUT) as ds:
        land_lsm = ds["LANDMASK"][:].astype(float) > 0.5
        lat_lsm = ds["lat"][:, 0].astype(np.float64)
        lon_lsm = ds["lon"][0, :].astype(np.float64)

    # Check exact alignment between LDT (120x180) and LIS_INPUT (121x181)
    print(f"Grid shapes: LDT={lat_h.shape}, LIS_INPUT={land_lsm.shape}, active_hymap={active_hymap.sum()}, land_lsm={land_lsm.sum()}", flush=True)
    basin_masks_hymap = {st["id"]: build_d8_mask(fdx_2d, fdy_2d, active_hymap, st["r"], st["c"]) for st in STATIONS}
    # Map HyMAP D8 masks (120x180) onto LSM grid (121x181) via exact coordinate matching
    basin_masks = {}
    for st in STATIONS:
        sid = st["id"]
        bm_h = basin_masks_hymap[sid]
        bm_l = np.zeros(land_lsm.shape, dtype=bool)
        rs_h, cs_h = np.where(bm_h)
        for rh, ch in zip(rs_h, cs_h):
            rl = int(np.argmin(np.abs(lat_lsm - lat_h[rh, ch])))
            cl = int(np.argmin(np.abs(lon_lsm - lon_h[rh, ch])))
            if land_lsm[rl, cl]:
                bm_l[rl, cl] = True
        basin_masks[sid] = bm_l

    dates_5y = pd.date_range("2016-01-01", "2020-12-31", freq="D")
    n_days = len(dates_5y)
    years = dates_5y.year.values
    months = dates_5y.month.values

    # -----------------------------------------------------------------------
    # 1. Read OPL_noirr_2016_2020 daily surface fields (P, ET, Qs, Qsb, SM1, TWS)
    # -----------------------------------------------------------------------
    print("\n[1/4] Lecture OPL_noirr_2016_2020 (1827 jours, SIMGM)...", flush=True)
    ny, nx = land_lsm.shape
    p_ann_imerg = {y: np.zeros((ny, nx), dtype=np.float64) for y in range(2016, 2021)}
    et_ann_opl = {y: np.zeros((ny, nx), dtype=np.float64) for y in range(2016, 2021)}
    et_wet_opl = {y: np.zeros((ny, nx), dtype=np.float64) for y in range(2016, 2021)}
    et_dry_opl = {y: np.zeros((ny, nx), dtype=np.float64) for y in range(2016, 2021)}

    # Daily basin & domain series
    p_day_bas = {st["id"]: np.zeros(n_days) for st in STATIONS}
    et_day_bas = {st["id"]: np.zeros(n_days) for st in STATIONS}
    qs_day_bas = {st["id"]: np.zeros(n_days) for st in STATIONS}
    qsb_day_bas = {st["id"]: np.zeros(n_days) for st in STATIONS}
    sm1_day_bas = {st["id"]: np.zeros(n_days) for st in STATIONS}
    p_day_dom = np.zeros(n_days)
    et_day_dom = np.zeros(n_days)
    qs_day_dom = np.zeros(n_days)
    qsb_day_dom = np.zeros(n_days)
    tws_mo_dom = {}  # (y,m) -> list of daily TWS (mm)

    # Also store daily SM1 2D for SMAP comparison (compact float32: 1827*121*181*4 = 160 MB)
    sm1_all = np.full((n_days, ny, nx), np.nan, dtype=np.float32)
    et_mo_2d = {}  # (y,m) -> sum mm

    w_cos = np.cos(np.deg2rad(lat_lsm))[:, None] * np.ones((1, nx))
    w_dom = w_cos[land_lsm]
    w_dom_sum = float(np.sum(w_dom))

    for i, dt in enumerate(dates_5y):
        nd = dt + pd.Timedelta(days=1)
        ym_folder = dt.strftime("%Y-%m")
        ym_sub = nd.strftime("%Y%m")
        fp = os.path.join(OPL_SURF_DIR, ym_folder, "SURFACEMODEL", ym_sub, f"LIS_HIST_{nd.strftime('%Y%m%d0000')}.d01.nc")
        if not os.path.exists(fp):
            # Fallback to dt's ym_sub if end-of-month file lives in previous folder
            fp_alt = os.path.join(OPL_SURF_DIR, nd.strftime("%Y-%m"), "SURFACEMODEL", ym_sub, f"LIS_HIST_{nd.strftime('%Y%m%d0000')}.d01.nc")
            fp = fp_alt if os.path.exists(fp_alt) else fp
        with nc.Dataset(fp) as ds:
            pr = (np.squeeze(ds["Rainf_tavg"][:].filled(0.0)) + np.squeeze(ds["Snowf_tavg"][:].filled(0.0))) * 86400.0
            ev = np.squeeze(ds["Evap_tavg"][:].filled(0.0)) * 86400.0
            qs = np.squeeze(ds["Qs_tavg"][:].filled(0.0)) * 86400.0
            qsb = np.squeeze(ds["Qsb_tavg"][:].filled(0.0)) * 86400.0
            sm = ds["SoilMoist_inst"][:] if "SoilMoist_inst" in ds.variables else ds["SoilMoist_tavg"][:]
            sm_arr = np.squeeze(sm.filled(np.nan))
            sm1 = sm_arr[0] if sm_arr.ndim == 3 else sm_arr
            sm1_all[i] = sm1.astype(np.float32)

            # TWS (mm): sum(SoilMoist * dz * 1000) + SWE + CanopInt + TWS/WA if present
            if "TWS_tavg" in ds.variables:
                tws_2d = np.squeeze(ds["TWS_tavg"][:].filled(np.nan))
            else:
                dz = np.array([0.1, 0.3, 0.6, 1.0])[:, None, None]
                tws_2d = np.nansum(sm_arr * dz * 1000.0, axis=0)
                if "SWE_tavg" in ds.variables:
                    tws_2d += np.squeeze(ds["SWE_tavg"][:].filled(0.0))
                if "GWS_tavg" in ds.variables:
                    tws_2d += np.squeeze(ds["GWS_tavg"][:].filled(0.0))
            tws_mo_dom.setdefault((dt.year, dt.month), []).append(float(np.nansum(tws_2d[land_lsm] * w_dom) / w_dom_sum))

        y, m = dt.year, dt.month
        p_ann_imerg[y] += pr
        et_ann_opl[y] += ev
        if m in (10, 11, 12, 1, 2, 3, 4, 5):
            et_wet_opl[y] += ev
        else:
            et_dry_opl[y] += ev
        et_mo_2d[(y, m)] = et_mo_2d.get((y, m), np.zeros((ny, nx), dtype=np.float64)) + ev

        p_day_dom[i] = float(np.sum(pr[land_lsm] * w_dom) / w_dom_sum)
        et_day_dom[i] = float(np.sum(ev[land_lsm] * w_dom) / w_dom_sum)
        qs_day_dom[i] = float(np.sum(qs[land_lsm] * w_dom) / w_dom_sum)
        qsb_day_dom[i] = float(np.sum(qsb[land_lsm] * w_dom) / w_dom_sum)
        for st in STATIONS:
            sid = st["id"]
            bm = basin_masks[sid]
            wb = w_cos[bm]
            wbs = float(np.sum(wb))
            p_day_bas[sid][i] = float(np.sum(pr[bm] * wb) / wbs)
            et_day_bas[sid][i] = float(np.sum(ev[bm] * wb) / wbs)
            qs_day_bas[sid][i] = float(np.sum(qs[bm] * wb) / wbs)
            qsb_day_bas[sid][i] = float(np.sum(qsb[bm] * wb) / wbs)
            sm1_day_bas[sid][i] = float(np.nanmean(sm1[bm]))

    # -----------------------------------------------------------------------
    # 2. Multi-year Precipitation Comparison (IMERG vs MSWEP vs ERA5, 2016-2020)
    # -----------------------------------------------------------------------
    print("\n[2/4] Comparaison precipitations multi-annuelles 2016-2020 (IMERG, MSWEP, ERA5)...", flush=True)
    with nc.Dataset(MSWEP_PATH) as ds:
        lat_m = ds["lat"][:].astype(np.float64)
        lon_m = ds["lon"][:].astype(np.float64)
        tm = ds["time"]
        dts_m = pd.to_datetime([str(x)[:10] for x in nc.num2date(tm[:], tm.units, getattr(tm, "calendar", "standard"))])
        # Clip MSWEP to NorthMor bbox
        iy_m = np.where((lat_m >= lat_lsm.min() - 0.15) & (lat_m <= lat_lsm.max() + 0.15))[0]
        ix_m = np.where((lon_m >= lon_lsm.min() - 0.15) & (lon_m <= lon_lsm.max() + 0.15))[0]
        lat_mc, lon_mc = lat_m[iy_m], lon_m[ix_m]
        idx_16_20 = np.where((dts_m >= "2016-01-01") & (dts_m <= "2020-12-31"))[0]
        p_mswep_5y = np.asarray(ds["precipitation"][idx_16_20, iy_m[0]:iy_m[-1]+1, ix_m[0]:ix_m[-1]+1], dtype=np.float64)
        p_mswep_5y = np.where(p_mswep_5y < 0, np.nan, p_mswep_5y)
        # 1981-2020 MSWEP climatology for objective wet/dry classification!
        idx_clim = np.where((dts_m >= "1981-01-01") & (dts_m <= "2020-12-31"))[0]
        dts_clim = dts_m[idx_clim]
        mswep_clim_ann = {}
        for yr in range(1981, 2021):
            ii = idx_clim[dts_clim.year == yr]
            arr_y = np.asarray(ds["precipitation"][ii, iy_m[0]:iy_m[-1]+1, ix_m[0]:ix_m[-1]+1], dtype=np.float64)
            arr_y = np.where(arr_y < 0, 0.0, arr_y)
            mswep_clim_ann[yr] = np.sum(arr_y, axis=0)

    with nc.Dataset(ERA5_PATH) as ds:
        lat_e = ds["latitude"][:].astype(np.float64)
        lon_e = ds["longitude"][:].astype(np.float64)
        te = ds["valid_time"]
        dts_e = pd.to_datetime([str(x)[:10] for x in nc.num2date(te[:], te.units, getattr(te, "calendar", "standard"))])
        iy_e = np.where((lat_e >= lat_lsm.min() - 0.30) & (lat_e <= lat_lsm.max() + 0.30))[0]
        ix_e = np.where((lon_e >= lon_lsm.min() - 0.30) & (lon_e <= lon_lsm.max() + 0.30))[0]
        lat_ec, lon_ec = lat_e[iy_e], lon_e[ix_e]
        idx_e = np.where((dts_e >= "2016-01-01") & (dts_e <= "2020-12-31"))[0]
        # Confirmed from ERA5 daily conversion: ERA5 daily_reduce(mean)*24000 = mm/day
        p_era5_5y = np.asarray(ds["tp"][idx_e, iy_e[0]:iy_e[-1]+1, ix_e[0]:ix_e[-1]+1], dtype=np.float64) * 24000.0
        p_era5_5y = np.where(p_era5_5y < 0, 0.0, p_era5_5y)

    # Strict common 0.10 deg mask (IMERG ∩ MSWEP) & 0.25 deg mask (IMERG ∩ MSWEP ∩ ERA5)
    _, cov_m = conservative_regrid_2d(p_ann_imerg[2018], lat_lsm, lon_lsm, lat_mc, lon_mc, land_lsm)
    mask_010 = (cov_m >= 0.5) & np.isfinite(p_mswep_5y[0])
    _, cov_e = conservative_regrid_2d(p_ann_imerg[2018], lat_lsm, lon_lsm, lat_ec, lon_ec, land_lsm)
    mask_025 = (cov_e >= 0.5) & np.isfinite(p_era5_5y[0])
    w_010 = np.cos(np.deg2rad(lat_mc))[:, None] * np.ones((1, len(lon_mc)))
    w_025 = np.cos(np.deg2rad(lat_ec))[:, None] * np.ones((1, len(lon_ec)))

    # MSWEP 1981-2020 annual domain series on mask_010
    clim_vals = np.array([float(np.sum(mswep_clim_ann[yr][mask_010] * w_010[mask_010]) / np.sum(w_010[mask_010]))
                          for yr in range(1981, 2021)])
    clim_mean = float(np.mean(clim_vals))
    clim_std = float(np.std(clim_vals, ddof=1))
    clim_p33, clim_p67 = float(np.percentile(clim_vals, 33.3)), float(np.percentile(clim_vals, 66.7))

    # Annual 2016-2020 domain comparison on common 0.10 and 0.25 grids
    precip_dom_rows = []
    for yr in range(2016, 2021):
        my = (years == yr)
        im_010, _ = conservative_regrid_2d(p_ann_imerg[yr], lat_lsm, lon_lsm, lat_mc, lon_mc, land_lsm)
        ms_ann = np.nansum(p_mswep_5y[my], axis=0)
        im_025, _ = conservative_regrid_2d(p_ann_imerg[yr], lat_lsm, lon_lsm, lat_ec, lon_ec, land_lsm)
        ms_025, _ = conservative_regrid_2d(ms_ann, lat_mc, lon_mc, lat_ec, lon_ec, np.isfinite(ms_ann))
        er_ann = np.nansum(p_era5_5y[my], axis=0)

        p_im_010 = float(np.sum(im_010[mask_010] * w_010[mask_010]) / np.sum(w_010[mask_010]))
        p_ms_010 = float(np.sum(ms_ann[mask_010] * w_010[mask_010]) / np.sum(w_010[mask_010]))
        p_im_025 = float(np.sum(im_025[mask_025] * w_025[mask_025]) / np.sum(w_025[mask_025]))
        p_ms_025 = float(np.sum(ms_025[mask_025] * w_025[mask_025]) / np.sum(w_025[mask_025]))
        p_er_025 = float(np.sum(er_ann[mask_025] * w_025[mask_025]) / np.sum(w_025[mask_025]))

        z_clim = (p_ms_010 - clim_mean) / clim_std
        pct_clim = float(np.mean(clim_vals <= p_ms_010) * 100.0)
        cls = "Humide (T3)" if p_ms_010 >= clim_p67 else ("Seche (T1)" if p_ms_010 <= clim_p33 else "Intermediaire (T2)")
        precip_dom_rows.append({
            "year": yr,
            "IMERG_010_mm": round(p_im_010, 1), "MSWEP_010_mm": round(p_ms_010, 1),
            "Diff_IM_MS_010_pct": round((p_im_010 - p_ms_010) / p_ms_010 * 100.0, 1),
            "IMERG_025_mm": round(p_im_025, 1), "MSWEP_025_mm": round(p_ms_025, 1), "ERA5_025_mm": round(p_er_025, 1),
            "Spread_3prod_mm": round(max(p_im_025, p_ms_025, p_er_025) - min(p_im_025, p_ms_025, p_er_025), 1),
            "MSWEP_1981_2020_mean_mm": round(clim_mean, 1),
            "MSWEP_z_score": round(z_clim, 2), "MSWEP_clim_percentile": round(pct_clim, 1),
            "Hydroclimatic_class": cls,
            "Rainy_days_IMERG_gt1mm": int(np.sum(p_day_dom[my] > 1.0)),
            "Heavy_days_IMERG_gt10mm": int(np.sum(p_day_dom[my] > 10.0)),
        })
    df_precip_dom = pd.DataFrame(precip_dom_rows)
    df_precip_dom.to_csv(os.path.join(TAB_DIR, "precip_domain_common_support_2016_2020.csv"), index=False)

    # Basin-level annual precip (IMERG, MSWEP, ERA5) for core basins
    precip_bas_rows = []
    for st in STATIONS:
        sid = st["id"]
        bm = basin_masks[sid]
        rs, cs = np.where(bm)
        lats_b, lons_b = lat_lsm[rs], lon_lsm[cs]
        # Nearest pixel weights on MSWEP & ERA5
        wm = {}
        we = {}
        for la, lo in zip(lats_b, lons_b):
            im_i = (int(np.argmin(np.abs(lat_mc - la))), int(np.argmin(np.abs(lon_mc - lo))))
            ie_i = (int(np.argmin(np.abs(lat_ec - la))), int(np.argmin(np.abs(lon_ec - lo))))
            wm[im_i] = wm.get(im_i, 0.0) + 1.0
            we[ie_i] = we.get(ie_i, 0.0) + 1.0
        n_c = float(len(lats_b))
        p_ms_ts = sum((w / n_c) * p_mswep_5y[:, r, c] for (r, c), w in wm.items())
        p_er_ts = sum((w / n_c) * p_era5_5y[:, r, c] for (r, c), w in we.items())
        for yr in range(2016, 2021):
            my = (years == yr)
            pi = float(np.sum(p_day_bas[sid][my]))
            pm = float(np.nansum(p_ms_ts[my]))
            pe = float(np.nansum(p_er_ts[my]))
            precip_bas_rows.append({
                "station_id": sid, "station_name": st["nom"], "bassin": st["bassin"], "year": yr,
                "IMERG_mm": round(pi, 1), "MSWEP_mm": round(pm, 1), "ERA5_mm": round(pe, 1),
                "Diff_IM_MS_pct": round((pi - pm) / pm * 100.0, 1) if pm > 0 else np.nan,
                "Diff_IM_ER_pct": round((pi - pe) / pe * 100.0, 1) if pe > 0 else np.nan,
                "Spread_mm": round(max(pi, pm, pe) - min(pi, pm, pe), 1),
                "Rain_days_gt1mm": int(np.sum(p_day_bas[sid][my] > 1.0)),
                "Heavy_days_gt10mm": int(np.sum(p_day_bas[sid][my] > 10.0)),
            })
    df_precip_bas = pd.DataFrame(precip_bas_rows)
    df_precip_bas.to_csv(os.path.join(TAB_DIR, "precip_basins_2016_2020.csv"), index=False)

    # -----------------------------------------------------------------------
    # 3. Multi-year Multivariable Evaluation (2016-2020, OPL_noirr SIMGM)
    # -----------------------------------------------------------------------
    print("\n[3/4] Evaluation multivariable 2016-2020 (GLEAM, WaPOR, SMAP, GRACE)...", flush=True)
    # 3A: GLEAM v4.3a (2016-2020, conservative 0.05 -> 0.10 deg common support, wet vs dry!)
    gleam_rows = []
    for yr in range(2016, 2021):
        gfp = os.path.join(GLEAM_DIR, f"E_{yr}_GLEAM_v4.3a.nc")
        if not os.path.exists(gfp):
            continue
        with nc.Dataset(gfp) as ds:
            glat = ds["lat"][:].astype(np.float64)
            glon = ds["lon"][:].astype(np.float64)
            iy_g = np.where((glat >= lat_lsm.min() - 0.15) & (glat <= lat_lsm.max() + 0.15))[0]
            ix_g = np.where((glon >= lon_lsm.min() - 0.15) & (glon <= lon_lsm.max() + 0.15))[0]
            glat_c, glon_c = glat[iy_g], glon[ix_g]
            e_day = np.asarray(ds["E"][:, iy_g[0]:iy_g[-1]+1, ix_g[0]:ix_g[-1]+1].filled(np.nan), dtype=np.float64)
        # Days in yr
        dts_y = pd.date_range(f"{yr}-01-01", f"{yr}-12-31", freq="D")
        wet_y = np.isin(dts_y.month.values, [10, 11, 12, 1, 2, 3, 4, 5])
        g_ann = np.nansum(e_day, axis=0)
        g_wet = np.nansum(e_day[wet_y], axis=0)
        g_dry = np.nansum(e_day[~wet_y], axis=0)
        g_valid = np.sum(np.isfinite(e_day), axis=0) > 300

        s_ann, cov_g = conservative_regrid_2d(et_ann_opl[yr], lat_lsm, lon_lsm, glat_c, glon_c, land_lsm)
        s_wet, _ = conservative_regrid_2d(et_wet_opl[yr], lat_lsm, lon_lsm, glat_c, glon_c, land_lsm)
        s_dry, _ = conservative_regrid_2d(et_dry_opl[yr], lat_lsm, lon_lsm, glat_c, glon_c, land_lsm)
        cm = (cov_g >= 0.5) & g_valid & np.isfinite(s_ann)
        wg = np.cos(np.deg2rad(glat_c))[:, None] * np.ones((1, len(glon_c)))
        for tag, sim_a, obs_a in [("Annual", s_ann, g_ann), ("Wet_OctMay", s_wet, g_wet), ("Dry_JJAS", s_dry, g_dry)]:
            ms = float(np.sum(sim_a[cm] * wg[cm]) / np.sum(wg[cm]))
            mo = float(np.sum(obs_a[cm] * wg[cm]) / np.sum(wg[cm]))
            r_sp = float(np.corrcoef(sim_a[cm], obs_a[cm])[0, 1])
            rmse_sp = float(np.sqrt(np.mean((sim_a[cm] - obs_a[cm])**2)))
            gleam_rows.append({
                "year": yr, "season": tag, "n_cells_010": int(np.sum(cm)),
                "OPL_SIMGM_ET_mm": round(ms, 1), "GLEAM_ET_mm": round(mo, 1),
                "Bias_mm": round(ms - mo, 1), "Bias_pct": round((ms - mo) / mo * 100.0, 1),
                "r_spatial": round(r_sp, 3), "RMSE_spatial_mm": round(rmse_sp, 1),
            })
    df_gleam = pd.DataFrame(gleam_rows)
    df_gleam.to_csv(os.path.join(TAB_DIR, "et_gleam_simgm_2016_2020.csv"), index=False)

    # 3B: WaPOR v3 (2018-2020, scale/nodata strictly from GDAL metadata!)
    wapor_rows = []
    for yr in [2018, 2019, 2020]:
        wfp = os.path.join(WAPOR_DIR, f"WaPOR_v3_AETI_{yr}.tif")
        if not os.path.exists(wfp):
            continue
        with rasterio.open(wfp) as src:
            raw = src.read(1).astype(np.float64)
            scale = src.scales[0] if src.scales and src.scales[0] is not None else 1.0
            offset = src.offsets[0] if src.offsets and src.offsets[0] is not None else 0.0
            nd = src.nodata
            tf = src.transform
            H_w, W_w = raw.shape
        valid_w = np.isfinite(raw)
        if nd is not None:
            valid_w &= (raw != nd)
        val_w = np.where(valid_w, raw * scale + offset, np.nan)
        val_w = np.where(val_w > 0, val_w, np.nan)
        # Aggregate WaPOR to 0.05 deg LSM grid
        rows_idx = np.floor((lat_lsm.max() + 0.025 - (tf.f + (np.arange(H_w) + 0.5) * tf.e)) / 0.05).astype(int)
        # Simpler exact coordinate mapping via nearest 0.05 deg cell
        ys_w = tf.f + (np.arange(H_w) + 0.5) * tf.e
        xs_w = tf.c + (np.arange(W_w) + 0.5) * tf.a
        iy_map = np.round((ys_w - lat_lsm[0]) / 0.05).astype(int)
        ix_map = np.round((xs_w - lon_lsm[0]) / 0.05).astype(int)
        # Vectorized block sum per 0.05 deg cell
        w_sum = np.zeros((ny, nx), dtype=np.float64)
        w_cnt = np.zeros((ny, nx), dtype=np.int32)
        ok_y = (iy_map >= 0) & (iy_map < ny)
        ok_x = (ix_map >= 0) & (ix_map < nx)
        sub_v = val_w[np.ix_(ok_y, ok_x)]
        sub_iy = iy_map[ok_y]
        sub_ix = ix_map[ok_x]
        # Fast grouping via 2D index
        for jy in np.unique(sub_iy):
            ry_mask = (sub_iy == jy)
            slab = sub_v[ry_mask, :]
            for jx in np.unique(sub_ix):
                cx_mask = (sub_ix == jx)
                blk = slab[:, cx_mask]
                fin = np.isfinite(blk)
                if np.any(fin):
                    w_sum[jy, jx] = float(np.sum(blk[fin]))
                    w_cnt[jy, jx] = int(np.sum(fin))
        w_005 = np.where(w_cnt > 0, w_sum / np.maximum(w_cnt, 1), np.nan)
        cm_w = land_lsm & np.isfinite(w_005)
        for zname, zm in [("NorthMor_Domain", cm_w),
                          ("Bouregreg_LallaChafia", basin_masks["b_l_chafia"] & cm_w),
                          ("Bouregreg_SidiJabeur", basin_masks["b_s_jabeur"] & cm_w),
                          ("Sebou_Azzaba", basin_masks["azzaba"] & cm_w)]:
            if np.sum(zm) == 0:
                continue
            ms = float(np.mean(et_ann_opl[yr][zm]))
            mw = float(np.mean(w_005[zm]))
            wapor_rows.append({
                "year": yr, "zone": zname, "n_cells_005": int(np.sum(zm)),
                "wapor_scale_meta": scale, "OPL_SIMGM_ET_mm": round(ms, 1), "WaPOR_AETI_mm": round(mw, 1),
                "Bias_mm": round(ms - mw, 1), "Bias_pct": round((ms - mw) / mw * 100.0, 1),
            })
    df_wapor = pd.DataFrame(wapor_rows)
    df_wapor.to_csv(os.path.join(TAB_DIR, "et_wapor_simgm_2018_2020.csv"), index=False)

    # 3C: SMAP SPL3SMP_E (2016-2020, exact D8 basin masks on native EASE-2 9 km!)
    # Sample 1 file to get EASE-2 lat/lon grid inside NorthMor
    sample_smap = sorted(glob.glob(os.path.join(SMAP_DIR, SMAP_SAMPLE_GLOB)))[0]
    with h5py.File(sample_smap, "r") as hf:
        g = hf["Soil_Moisture_Retrieval_Data_AM"]
        slat = g["latitude"][:]
        slon = g["longitude"][:]
        lat1d = np.nanmedian(np.where(slat > -90, slat, np.nan), axis=1)
        lon1d = np.nanmedian(np.where(slon > -180, slon, np.nan), axis=0)
    iy_s = np.where((lat1d >= lat_lsm.min() - 0.15) & (lat1d <= lat_lsm.max() + 0.15))[0]
    ix_s = np.where((lon1d >= lon_lsm.min() - 0.15) & (lon1d <= lon_lsm.max() + 0.15))[0]
    s_lat_c, s_lon_c = lat1d[iy_s], lon1d[ix_s]
    # Map each 0.05 deg LSM cell to nearest EASE-2 9 km pixel
    n_sy, n_sx = len(s_lat_c), len(s_lon_c)
    cell_to_smap = {}
    for r in range(ny):
        if not np.any(land_lsm[r]):
            continue
        js = int(np.argmin(np.abs(s_lat_c - lat_lsm[r])))
        for c in range(nx):
            if land_lsm[r, c]:
                ks = int(np.argmin(np.abs(s_lon_c - lon_lsm[c])))
                cell_to_smap.setdefault((js, ks), []).append((r, c))
    # Build exact D8 pixel sets on native EASE-2 9 km grid
    smap_basin_pix = {}
    for zname, zm in [("NorthMor_Domain", land_lsm), ("b_l_chafia", basin_masks["b_l_chafia"]),
                      ("b_s_jabeur", basin_masks["b_s_jabeur"]), ("azzaba", basin_masks["azzaba"])]:
        pix_w = {}
        for (js, ks), rcs in cell_to_smap.items():
            cnt = sum(1 for (r, c) in rcs if zm[r, c])
            if cnt > 0:
                pix_w[(js, ks)] = cnt
        smap_basin_pix[zname] = pix_w

    # Read SMAP AM+PM retrievals across 2016-2020 (QC bit0 == 0, 0.02 <= sm <= 0.50)
    smap_obs_arr = np.full((n_days, n_sy, n_sx), np.nan, dtype=np.float32)
    for i, dt in enumerate(dates_5y):
        fl = glob.glob(os.path.join(SMAP_DIR, dt.strftime("%Y.%m.%d"), SMAP_DAILY_PAT))
        if not fl:
            continue
        try:
            with h5py.File(fl[0], "r") as hf:
                vals = []
                for grp, suf in [("Soil_Moisture_Retrieval_Data_AM", ""), ("Soil_Moisture_Retrieval_Data_PM", "_pm")]:
                    if grp not in hf:
                        continue
                    g = hf[grp]
                    sm = g[f"soil_moisture{suf}"][iy_s[0]:iy_s[-1]+1, ix_s[0]:ix_s[-1]+1].astype(np.float64)
                    qc = g[f"retrieval_qual_flag{suf}"][iy_s[0]:iy_s[-1]+1, ix_s[0]:ix_s[-1]+1]
                    ok = (sm >= 0.02) & (sm <= 0.50) & ((qc & 1) == 0)
                    vals.append(np.where(ok, sm, np.nan))
                if vals:
                    smap_obs_arr[i] = np.nanmean(np.stack(vals, axis=0), axis=0).astype(np.float32)
        except Exception:
            pass

    # Aggregate Noah-MP SM1 to native EASE-2 9 km grid
    smap_sim_arr = np.full((n_days, n_sy, n_sx), np.nan, dtype=np.float32)
    for (js, ks), rcs in cell_to_smap.items():
        rr = np.array([rc[0] for rc in rcs])
        cc = np.array([rc[1] for rc in rcs])
        smap_sim_arr[:, js, ks] = np.nanmean(sm1_all[:, rr, cc], axis=1)

    smap_rows = []
    for zname, pix_w in smap_basin_pix.items():
        pix_list = list(pix_w.keys())
        w_arr = np.array([pix_w[p] for p in pix_list], dtype=np.float64)
        tot_w = float(np.sum(w_arr))
        js_a = np.array([p[0] for p in pix_list])
        ks_a = np.array([p[1] for p in pix_list])
        o_mat = smap_obs_arr[:, js_a, ks_a]  # (T, P)
        s_mat = smap_sim_arr[:, js_a, ks_a]
        both = np.isfinite(o_mat) & np.isfinite(s_mat)

        for ytag, ymask in [("2016-2020", np.ones(n_days, bool))] + [(str(yr), years == yr) for yr in range(2016, 2021)]:
            # Basin-mean on common valid pixels per date (>=50% basin weight covered)
            cov_t = np.sum(both[ymask] * w_arr[None, :], axis=1) / tot_w
            ok_d = cov_t >= 0.50
            if np.sum(ok_d) >= 15:
                bm_o = np.sum(np.where(both[ymask][ok_d], o_mat[ymask][ok_d], 0.0) * w_arr[None, :], axis=1) / np.sum(both[ymask][ok_d] * w_arr[None, :], axis=1)
                bm_s = np.sum(np.where(both[ymask][ok_d], s_mat[ymask][ok_d], 0.0) * w_arr[None, :], axis=1) / np.sum(both[ymask][ok_d] * w_arr[None, :], axis=1)
                r_bm = float(np.corrcoef(bm_s, bm_o)[0, 1])
                bias_bm = float(np.mean(bm_s - bm_o))
                ubrmse_bm = float(np.sqrt(np.mean(((bm_s - np.mean(bm_s)) - (bm_o - np.mean(bm_o)))**2)))
            else:
                r_bm = bias_bm = ubrmse_bm = np.nan
            # Pixel-by-pixel median metrics across EASE-2 pixels with >= 30 valid days
            r_px, ub_px, b_px = [], [], []
            for p_i in range(len(pix_list)):
                m_p = both[ymask, p_i]
                if np.sum(m_p) >= 30:
                    sp, op = s_mat[ymask, p_i][m_p], o_mat[ymask, p_i][m_p]
                    if np.std(sp) > 1e-6 and np.std(op) > 1e-6:
                        r_px.append(float(np.corrcoef(sp, op)[0, 1]))
                        b_px.append(float(np.mean(sp - op)))
                        ub_px.append(float(np.sqrt(np.mean(((sp - np.mean(sp)) - (op - np.mean(op)))**2))))
            smap_rows.append({
                "zone": zname, "period": ytag, "n_ease2_pixels": len(pix_list),
                "n_valid_days_basin": int(np.sum(ok_d)),
                "r_basin_mean": round(r_bm, 3) if np.isfinite(r_bm) else np.nan,
                "bias_basin_m3m3": round(bias_bm, 4) if np.isfinite(bias_bm) else np.nan,
                "ubRMSE_basin_m3m3": round(ubrmse_bm, 4) if np.isfinite(ubrmse_bm) else np.nan,
                "n_valid_pixels": len(r_px),
                "r_pixel_median": round(float(np.median(r_px)), 3) if r_px else np.nan,
                "bias_pixel_median": round(float(np.median(b_px)), 4) if b_px else np.nan,
                "ubRMSE_pixel_median": round(float(np.median(ub_px)), 4) if ub_px else np.nan,
            })
    df_smap = pd.DataFrame(smap_rows)
    df_smap.to_csv(os.path.join(TAB_DIR, "sm_smap_simgm_d8_2016_2020.csv"), index=False)

    # 3D: GRACE JPL RL06.3M (2016-2020, preserving exact missing months!)
    grace_rows = []
    with nc.Dataset(GRACE_PATH) as ds:
        glat = ds["lat"][:].astype(np.float64)
        glon = ds["lon"][:].astype(np.float64)
        glon_w = np.where(glon > 180, glon - 360.0, glon)
        gt = ds["time"]
        gdts = pd.to_datetime([str(x)[:10] for x in nc.num2date(gt[:], gt.units, getattr(gt, "calendar", "standard"))])
        sf = ds["scale_factor"][:].filled(1.0)
        lwe = ds["lwe_thickness"][:].filled(np.nan) * 10.0  # cm -> mm
        iy_gr = np.where((glat >= lat_lsm.min()) & (glat <= lat_lsm.max()))[0]
        ix_gr = np.where((glon_w >= lon_lsm.min()) & (glon_w <= lon_lsm.max()))[0]
        g_reg = {}
        for ti, d in enumerate(gdts):
            if 2016 <= d.year <= 2020:
                slab = lwe[ti][np.ix_(iy_gr, ix_gr)] * sf[np.ix_(iy_gr, ix_gr)]
                val = float(np.nanmean(slab))
                if np.isfinite(val):
                    g_reg[(d.year, d.month)] = val
    # Monthly table 2016-2020 (all 60 months, NaN where GRACE missing!)
    sim_tws_s = pd.Series({(y, m): float(np.mean(v)) for (y, m), v in tws_mo_dom.items()})
    gr_s = pd.Series({(y, m): g_reg.get((y, m), np.nan) for y in range(2016, 2021) for m in range(1, 13)})
    ok_g = gr_s.notna() & sim_tws_s.notna()
    sim_anom = sim_tws_s - sim_tws_s[ok_g].mean()
    gr_anom = gr_s - gr_s[ok_g].mean()
    for y in range(2016, 2021):
        for m in range(1, 13):
            grace_rows.append({
                "year": y, "month": m, "date": f"{y}-{m:02d}-15",
                "GRACE_TWSA_mm": round(float(gr_anom.loc[(y, m)]), 1) if np.isfinite(gr_anom.loc[(y, m)]) else np.nan,
                "OPL_SIMGM_TWSA_mm": round(float(sim_anom.loc[(y, m)]), 1),
            })
    df_grace = pd.DataFrame(grace_rows)
    df_grace.to_csv(os.path.join(TAB_DIR, "twsa_grace_simgm_2016_2020.csv"), index=False)
    r_grace = float(np.corrcoef(sim_anom[ok_g], gr_anom[ok_g])[0, 1])
    rmse_grace = float(np.sqrt(np.mean((sim_anom[ok_g] - gr_anom[ok_g])**2)))
    print(f"  GRACE 2016-2020 (N={int(ok_g.sum())}/60 months valid): r={r_grace:.3f}, RMSE={rmse_grace:.1f} mm", flush=True)

    # Annual water balance of OPL_noirr_2016_2020 (SIMGM)
    wb_rows = []
    for yr in range(2016, 2021):
        my = (years == yr)
        P_y = float(np.sum(p_day_dom[my]))
        ET_y = float(np.sum(et_day_dom[my]))
        Qs_y = float(np.sum(qs_day_dom[my]))
        Qsb_y = float(np.sum(qsb_day_dom[my]))
        wb_rows.append({
            "year": yr, "P_IMERG_mm": round(P_y, 1), "ET_SIMGM_mm": round(ET_y, 1),
            "Qs_mm": round(Qs_y, 1), "Qsb_mm": round(Qsb_y, 1), "Qtot_mm": round(Qs_y + Qsb_y, 1),
            "Qsb_share_pct": round(Qsb_y / (Qs_y + Qsb_y) * 100.0, 1) if (Qs_y + Qsb_y) > 0 else np.nan,
            "ET_over_P_pct": round(ET_y / P_y * 100.0, 1), "Q_over_P_pct": round((Qs_y + Qsb_y) / P_y * 100.0, 1),
        })
    df_wb = pd.DataFrame(wb_rows)
    df_wb.to_csv(os.path.join(TAB_DIR, "water_balance_simgm_2016_2020.csv"), index=False)

    # -----------------------------------------------------------------------
    # 4. Multi-year Hydrometry (2016-2020, 10 ABH stations)
    # -----------------------------------------------------------------------
    print("\n[4/4] Hydrometrie 2016-2020 & robustesse temporelle (10 stations ABH)...", flush=True)
    rout_runs_5y = []
    for rtag, rdir in REF_ROUTING_RUNS:
        end_fp = os.path.join(ROUT_OUT, rdir, "ROUTING/202101/LIS_HIST_202101010000.d01.nc")
        if os.path.exists(end_fp):
            rout_runs_5y.append((rtag, rdir))
            print(f"  [OK 5y] {rtag}: {rdir}", flush=True)

    q_5y = {rtag: {st["id"]: np.full(n_days, np.nan) for st in STATIONS} for rtag, _ in rout_runs_5y}
    for rtag, rdir in rout_runs_5y:
        for i, dt in enumerate(dates_5y):
            nd = dt + pd.Timedelta(days=1)
            fp = os.path.join(ROUT_OUT, rdir, "ROUTING", nd.strftime("%Y%m"), f"LIS_HIST_{nd.strftime('%Y%m%d0000')}.d01.nc")
            if os.path.exists(fp):
                with nc.Dataset(fp) as ds:
                    sf = np.squeeze(ds["Streamflow_tavg"][:].filled(np.nan))
                    for st in STATIONS:
                        q_5y[rtag][st["id"]][i] = sf[st["r"], st["c"]]

    df_obs_d = pd.read_csv(OBS_DAILY_CSV)
    df_obs_d["date"] = pd.to_datetime(df_obs_d["date"])
    df_obs_d = df_obs_d[(df_obs_d["date"] >= "2016-01-01") & (df_obs_d["date"] <= "2020-12-31") & (df_obs_d["q_m3s"] >= 0)]
    obs_d5 = {st["id"]: df_obs_d[df_obs_d["station_id"] == st["id"]].set_index("date")["q_m3s"].reindex(dates_5y).values.astype(np.float64)
              for st in STATIONS if st["freq"] == "daily"}

    df_obs_m = pd.read_csv(OBS_MONTHLY_CSV)
    df_obs_m = df_obs_m[(df_obs_m["annee"] >= 2016) & (df_obs_m["annee"] <= 2020) & df_obs_m["q_m3s"].notna() & (df_obs_m["q_m3s"] >= 0)]
    ym_idx = [(y, m) for y in range(2016, 2021) for m in range(1, 13)]
    days_ym = np.array([pd.Period(f"{y}-{m:02d}").days_in_month for y, m in ym_idx], dtype=np.float64)
    yr_ym = np.array([y for y, _ in ym_idx])
    mo_ym = np.array([m for _, m in ym_idx])

    obs_m5 = {}
    for st in STATIONS:
        if st["freq"] == "monthly":
            sub = df_obs_m[df_obs_m["station_id"] == st["id"]].set_index(["annee", "mois"])["q_m3s"]
            obs_m5[st["id"]] = np.array([float(sub.loc[k]) if k in sub.index else np.nan for k in ym_idx], dtype=np.float64)

    # Evaluate across ALL sub-periods: 2016-2020, 2016-2017, 2018 (exploratory), 2019-2020, and each individual year
    periods_d = [
        ("2016-2020_All", np.ones(n_days, bool)),
        ("2016-2017", np.isin(years, [2016, 2017])),
        ("2018_Explo", years == 2018),
        ("2019-2020", np.isin(years, [2019, 2020])),
        ("2016-2020_No2018", years != 2018),
    ] + [(str(y), years == y) for y in range(2016, 2021)]

    periods_m = [
        ("2016-2020_All", np.ones(len(ym_idx), bool)),
        ("2016-2017", np.isin(yr_ym, [2016, 2017])),
        ("2018_Explo", yr_ym == 2018),
        ("2019-2020", np.isin(yr_ym, [2019, 2020])),
        ("2016-2020_No2018", yr_ym != 2018),
    ] + [(str(y), yr_ym == y) for y in range(2016, 2021)]

    hyd_rows = []
    for st in STATIONS:
        sid = st["id"]
        for rtag, _ in rout_runs_5y:
            if st["freq"] == "daily":
                obs = obs_d5[sid]
                sim = q_5y[rtag][sid]
                for ptag, pm in periods_d:
                    m_all = calc_metrics(sim[pm], obs[pm])
                    wet_m = pm & np.isin(months, [10, 11, 12, 1, 2, 3, 4, 5])
                    dry_m = pm & np.isin(months, [6, 7, 8, 9])
                    m_wet = calc_metrics(sim[wet_m], obs[wet_m])
                    m_dry = calc_metrics(sim[dry_m], obs[dry_m])
                    v_ok = pm & np.isfinite(obs) & np.isfinite(sim)
                    qmax_o = float(np.nanmax(obs[v_ok])) if np.any(v_ok) else np.nan
                    qmax_s = float(np.nanmax(sim[v_ok])) if np.any(v_ok) else np.nan
                    hyd_rows.append({
                        "station_id": sid, "station_name": st["nom"], "bassin": st["bassin"],
                        "freq": "daily", "tier": st["tier"], "router_run": rtag, "period": ptag,
                        "N": m_all["N"], "Qobs_mean": round(m_all["Qobs_mean"], 3), "Qsim_mean": round(m_all["Qsim_mean"], 3),
                        "KGE": round(m_all["KGE"], 3) if np.isfinite(m_all["KGE"]) else np.nan,
                        "r": round(m_all["r"], 3) if np.isfinite(m_all["r"]) else np.nan,
                        "alpha": round(m_all["alpha"], 3) if np.isfinite(m_all["alpha"]) else np.nan,
                        "beta": round(m_all["beta"], 3) if np.isfinite(m_all["beta"]) else np.nan,
                        "NSE": round(m_all["NSE"], 3) if np.isfinite(m_all["NSE"]) else np.nan,
                        "PBIAS_pct": round(m_all["PBIAS"], 1) if np.isfinite(m_all["PBIAS"]) else np.nan,
                        "KGE_wet": round(m_wet["KGE"], 3) if np.isfinite(m_wet["KGE"]) else np.nan,
                        "PBIAS_wet_pct": round(m_wet["PBIAS"], 1) if np.isfinite(m_wet["PBIAS"]) else np.nan,
                        "Qobs_JJAS": round(m_dry["Qobs_mean"], 3) if np.isfinite(m_dry["Qobs_mean"]) else np.nan,
                        "Qsim_JJAS": round(m_dry["Qsim_mean"], 3) if np.isfinite(m_dry["Qsim_mean"]) else np.nan,
                        "PBIAS_JJAS_pct": round(m_dry["PBIAS"], 1) if np.isfinite(m_dry["PBIAS"]) else np.nan,
                        "Qmax_obs": round(qmax_o, 2), "Qmax_sim": round(qmax_s, 2),
                        "days_le010_obs": int(np.sum(obs[v_ok] <= 0.10)),
                        "days_le010_sim": int(np.sum(sim[v_ok] <= 0.10)),
                    })
            else:
                obs = obs_m5[sid]
                sim_d = q_5y[rtag][sid]
                sim = np.array([float(np.nanmean(sim_d[(years == y) & (months == m)])) for y, m in ym_idx], dtype=np.float64)
                for ptag, pm in periods_m:
                    m_all = calc_metrics(sim[pm], obs[pm], weights=days_ym[pm])
                    wet_m = pm & np.isin(mo_ym, [10, 11, 12, 1, 2, 3, 4, 5])
                    dry_m = pm & np.isin(mo_ym, [6, 7, 8, 9])
                    m_wet = calc_metrics(sim[wet_m], obs[wet_m], weights=days_ym[wet_m])
                    m_dry = calc_metrics(sim[dry_m], obs[dry_m], weights=days_ym[dry_m])
                    v_ok = pm & np.isfinite(obs) & np.isfinite(sim)
                    hyd_rows.append({
                        "station_id": sid, "station_name": st["nom"], "bassin": st["bassin"],
                        "freq": "monthly", "tier": st["tier"], "router_run": rtag, "period": ptag,
                        "N": m_all["N"],
                        "Qobs_mean": round(m_all["Qobs_mean"], 3) if np.isfinite(m_all["Qobs_mean"]) else np.nan,
                        "Qsim_mean": round(m_all["Qsim_mean"], 3) if np.isfinite(m_all["Qsim_mean"]) else np.nan,
                        "KGE": round(m_all["KGE"], 3) if np.isfinite(m_all["KGE"]) else np.nan,
                        "r": round(m_all["r"], 3) if np.isfinite(m_all["r"]) else np.nan,
                        "alpha": round(m_all["alpha"], 3) if np.isfinite(m_all["alpha"]) else np.nan,
                        "beta": round(m_all["beta"], 3) if np.isfinite(m_all["beta"]) else np.nan,
                        "NSE": round(m_all["NSE"], 3) if np.isfinite(m_all["NSE"]) else np.nan,
                        "PBIAS_pct": round(m_all["PBIAS"], 1) if np.isfinite(m_all["PBIAS"]) else np.nan,
                        "KGE_wet": round(m_wet["KGE"], 3) if np.isfinite(m_wet["KGE"]) else np.nan,
                        "PBIAS_wet_pct": round(m_wet["PBIAS"], 1) if np.isfinite(m_wet["PBIAS"]) else np.nan,
                        "Qobs_JJAS": round(m_dry["Qobs_mean"], 3) if np.isfinite(m_dry["Qobs_mean"]) else np.nan,
                        "Qsim_JJAS": round(m_dry["Qsim_mean"], 3) if np.isfinite(m_dry["Qsim_mean"]) else np.nan,
                        "PBIAS_JJAS_pct": round(m_dry["PBIAS"], 1) if np.isfinite(m_dry["PBIAS"]) else np.nan,
                        "Qmax_obs": round(float(np.nanmax(obs[v_ok])), 2) if np.any(v_ok) else np.nan,
                        "Qmax_sim": round(float(np.nanmax(sim[v_ok])), 2) if np.any(v_ok) else np.nan,
                        "days_le010_obs": np.nan, "days_le010_sim": np.nan,
                    })

    df_hyd = pd.DataFrame(hyd_rows)
    df_hyd.to_csv(os.path.join(TAB_DIR, "streamflow_ten_stations_simgm_2016_2020.csv"), index=False)

    # -----------------------------------------------------------------------
    # 5. Reference run figures
    # -----------------------------------------------------------------------
    print("\nGeneration des reference run figures (PNG + PDF)...", flush=True)
    # Fig 1: Precipitation 2016-2020 (Domain + Bouregreg + Sebou + MSWEP 1981-2020 climatology band)
    fig, axes = plt.subplots(1, 3, figsize=(15, 4.8))
    yrs = np.arange(2016, 2021)
    w = 0.25
    ax = axes[0]
    ax.axhspan(clim_p33, clim_p67, color="#dddddd", alpha=0.6, label=f"Tercile médian MSWEP 81-20 ({clim_p33:.0f}-{clim_p67:.0f} mm)")
    ax.axhline(clim_mean, color="#555555", ls="--", lw=1.0, label=f"Moyenne MSWEP 81-20 ({clim_mean:.0f} mm)")
    ax.bar(yrs - w, df_precip_dom["IMERG_025_mm"], width=w, color="#1f77b4", label="IMERG (0.25° commun)")
    ax.bar(yrs,     df_precip_dom["MSWEP_025_mm"], width=w, color="#2ca02c", label="MSWEP (0.25° commun)")
    ax.bar(yrs + w, df_precip_dom["ERA5_025_mm"],  width=w, color="#ff7f0e", label="ERA5 (0.25° commun)")
    ax.set_title("Domaine NorthMor (support commun 0.25°)", fontsize=10, fontweight="bold")
    ax.set_ylabel("Précipitations annuelles (mm/an)")
    ax.set_xticks(yrs)
    ax.grid(axis="y", alpha=0.25)
    ax.legend(fontsize=7.2, loc="upper right")

    for ax, sid, title in [(axes[1], "b_l_chafia", "Bouregreg — Lalla Chafia"),
                           (axes[2], "azzaba", "Haut-Sebou — Azzaba")]:
        sub = df_precip_bas[df_precip_bas["station_id"] == sid].sort_values("year")
        ax.bar(yrs - w, sub["IMERG_mm"], width=w, color="#1f77b4", label="IMERG")
        ax.bar(yrs,     sub["MSWEP_mm"], width=w, color="#2ca02c", label="MSWEP")
        ax.bar(yrs + w, sub["ERA5_mm"],  width=w, color="#ff7f0e", label="ERA5")
        ax.set_title(title, fontsize=10, fontweight="bold")
        ax.set_ylabel("Précipitations annuelles (mm/an)")
        ax.set_xticks(yrs)
        ax.grid(axis="y", alpha=0.25)
        ax.legend(fontsize=8)
    fig.suptitle("Variabilité interannuelle et divergence des produits de précipitation (2016–2020)", fontsize=12, fontweight="bold")
    fig.tight_layout(rect=[0, 0, 1, 0.94])
    save_fig(fig, "precip_interannual_2016_2020")

    # Fig 2: Multivariable (GLEAM Wet vs Dry bias 2016-2020 + SMAP basin r/ubRMSE + GRACE TWSA)
    fig, axes = plt.subplots(1, 3, figsize=(15.5, 4.8))
    ax = axes[0]
    g_w = df_gleam[df_gleam["season"] == "Wet_OctMay"].sort_values("year")
    g_d = df_gleam[df_gleam["season"] == "Dry_JJAS"].sort_values("year")
    ax.bar(yrs - 0.18, g_w["Bias_mm"], width=0.35, color="#1f77b4", label="Biais saison humide (Oct–Mai)")
    ax.bar(yrs + 0.18, g_d["Bias_mm"], width=0.35, color="#d62728", label="Biais saison sèche (JJAS)")
    ax.axhline(0, color="#222222", lw=0.9)
    ax.set_title("Biais ET OPL_SIMGM vs GLEAM v4.3a (0.10°)", fontsize=10, fontweight="bold")
    ax.set_ylabel("Biais ET (mm/saison)")
    ax.set_xticks(yrs)
    ax.grid(axis="y", alpha=0.25)
    ax.legend(fontsize=8)

    ax = axes[1]
    for zname, col, lbl in [("NorthMor_Domain", "#111111", "NorthMor"),
                            ("b_l_chafia", "#1f77b4", "Lalla Chafia"),
                            ("azzaba", "#2ca02c", "Azzaba")]:
        sub = df_smap[(df_smap["zone"] == zname) & (df_smap["period"].isin([str(y) for y in yrs]))].sort_values("period")
        ax.plot(yrs, sub["r_basin_mean"], "o-", color=col, lw=1.8, label=f"{lbl} (r bassin)")
        ax.plot(yrs, sub["r_pixel_median"], "s--", color=col, lw=1.1, alpha=0.7, label=f"{lbl} (r méd. pixel)")
    ax.set_title("Corrélation SM1 OPL_SIMGM vs SMAP (D8, 9 km)", fontsize=10, fontweight="bold")
    ax.set_ylabel("Corrélation temporelle r")
    ax.set_ylim(0.3, 1.0)
    ax.set_xticks(yrs)
    ax.grid(alpha=0.25)
    ax.legend(fontsize=7.2, ncol=2)

    ax = axes[2]
    gd = pd.to_datetime(df_grace["date"])
    ax.plot(gd, df_grace["GRACE_TWSA_mm"], "o-", color="#111111", ms=3.5, lw=1.4, label="GRACE/FO JPL (lacunes préservées)")
    ax.plot(gd, df_grace["OPL_SIMGM_TWSA_mm"], "-", color="#1f77b4", lw=1.6, label=f"OPL_SIMGM TWSA (r={r_grace:.2f})")
    ax.axhline(0, color="#666666", lw=0.7, ls="--")
    ax.set_title("Anomalie de stock total (TWSA) — NorthMor", fontsize=10, fontweight="bold")
    ax.set_ylabel("TWSA (mm)")
    ax.xaxis.set_major_formatter(mdates.DateFormatter("%Y"))
    ax.grid(alpha=0.25)
    ax.legend(fontsize=8)
    fig.suptitle("Validation multivariable 2016–2020 de la référence historique OPL_noirr (SIMGM)", fontsize=12, fontweight="bold")
    fig.tight_layout(rect=[0, 0, 1, 0.94])
    save_fig(fig, "multivariable_simgm_2016_2020")

    # Fig 3: Multi-year hydrographs 2016-2020 (Bouregreg LC, SJ + Sebou Azzaba, Ain Timedrine)
    fig, axes = plt.subplots(2, 2, figsize=(15.5, 8.2))
    for ax, sid, title in [(axes[0, 0], "b_l_chafia", "Lalla Chafia (journalier, Bouregreg)"),
                           (axes[0, 1], "b_s_jabeur", "Sidi Jabeur (journalier, Bouregreg/Grou)")]:
        ax.plot(dates_5y, obs_d5[sid], color="#111111", lw=1.3, label="Obs ABH")
        for rtag, col in [("HyMAP2_L0_SIMGM_5y", "#1b9e77"), ("HyMAP2_L1_SIMGM_5y", "#d95f02"), ("HyMAP3_FP1_SIMGM_5y", "#7570b3")]:
            if rtag in q_5y:
                ax.plot(dates_5y, q_5y[rtag][sid], color=col, lw=1.0, alpha=0.85, label=rtag)
        ax.axvspan(pd.Timestamp("2018-01-01"), pd.Timestamp("2018-12-31"), color="#fff3cd", alpha=0.45, label="Année 2018 (explo.)")
        ax.set_title(title, fontsize=10, fontweight="bold")
        ax.set_ylabel("Débit (m³/s)")
        ax.grid(alpha=0.25)
        ax.xaxis.set_major_formatter(mdates.DateFormatter("%Y"))
    axes[0, 0].legend(fontsize=8, loc="upper right")

    dts_mo = pd.to_datetime([f"{y}-{m:02d}-15" for y, m in ym_idx])
    for ax, sid, title in [(axes[1, 0], "azzaba", "Azzaba (mensuel, Haut-Sebou)"),
                           (axes[1, 1], "dar_el_hamra", "Dar El Hamra (mensuel, Zloul/Sebou)")]:
        ax.plot(dts_mo, obs_m5[sid], "o-", color="#111111", ms=3, lw=1.4, label="Obs ABH")
        for rtag, col in [("HyMAP2_L0_SIMGM_5y", "#1b9e77"), ("HyMAP2_L1_SIMGM_5y", "#d95f02"), ("HyMAP3_FP1_SIMGM_5y", "#7570b3")]:
            if rtag in q_5y:
                sim_d = q_5y[rtag][sid]
                sm = np.array([float(np.nanmean(sim_d[(years == y) & (months == m)])) for y, m in ym_idx])
                ax.plot(dts_mo, sm, "-", color=col, lw=1.3, label=rtag)
        ax.axvspan(pd.Timestamp("2018-01-01"), pd.Timestamp("2018-12-31"), color="#fff3cd", alpha=0.45)
        ax.set_title(title, fontsize=10, fontweight="bold")
        ax.set_ylabel("Débit mensuel (m³/s)")
        ax.grid(alpha=0.25)
        ax.xaxis.set_major_formatter(mdates.DateFormatter("%Y"))
    fig.suptitle("Hydrogrammes multi-annuels 2016–2020 (référence SIMGM, HyMAP-2 L0/L1)", fontsize=12, fontweight="bold")
    fig.tight_layout(rect=[0, 0, 1, 0.96])
    save_fig(fig, "hydrographs_simgm_2016_2020")

    # Fig 4: Temporal robustness (2016-2017 vs 2018 vs 2019-2020 KGE & PBIAS across core stations)
    fig, axes = plt.subplots(1, 2, figsize=(14.5, 5.2))
    core_ids = [s["id"] for s in STATIONS if s["tier"] == "core"]
    core_noms = [s["nom"] for s in STATIONS if s["tier"] == "core"]
    sub_hymap2 = df_hyd[df_hyd["router_run"] == "HyMAP2_L0_SIMGM_5y"]
    x = np.arange(len(core_ids))
    w = 0.25
    for ax, metric, title, refy in [(axes[0], "KGE", "KGE par sous-période (HyMAP-2 L0 SIMGM)", 0.0),
                                    (axes[1], "PBIAS_pct", "PBIAS (%) par sous-période (HyMAP-2 L0 SIMGM)", 0.0)]:
        for pi, (ptag, col, lbl) in enumerate([("2016-2017", "#4e79a7", "2016–2017"),
                                               ("2018_Explo", "#f28e2b", "2018 (humide / explo.)"),
                                               ("2019-2020", "#e15759", "2019–2020 (sec)")]):
            vals = []
            for sid in core_ids:
                r0 = sub_hymap2[(sub_hymap2["station_id"] == sid) & (sub_hymap2["period"] == ptag)]
                vals.append(float(r0[metric].iloc[0]) if len(r0) > 0 and np.isfinite(r0[metric].iloc[0]) else np.nan)
            ax.bar(x + (pi - 1) * w, vals, width=w, color=col, label=lbl)
        ax.axhline(refy, color="#222222", lw=0.9, ls="--")
        ax.set_xticks(x)
        ax.set_xticklabels(core_noms, fontsize=8.5, rotation=25, ha="right")
        ax.set_title(title, fontsize=10.5, fontweight="bold")
        ax.grid(axis="y", alpha=0.25)
    axes[0].legend(fontsize=8.5)
    fig.suptitle("Robustesse temporelle : contraste 2016–2017 vs 2018 (humide) vs 2019–2020 (sec)", fontsize=12, fontweight="bold")
    fig.tight_layout(rect=[0, 0, 1, 0.94])
    save_fig(fig, "temporal_robustness_simgm_2016_2020")

    print("\n=== DOMAIN PRECIPITATION & HYDROCLIMATIC CLASSIFICATION ===", flush=True)
    print(df_precip_dom.to_string(index=False), flush=True)
    print("\n=== WATER BALANCE SIMGM 2016-2020 ===", flush=True)
    print(df_wb.to_string(index=False), flush=True)
    print("\n=== GLEAM WET vs DRY BIAS ===", flush=True)
    print(df_gleam.to_string(index=False), flush=True)
    print("\n=== SMAP D8 SUMMARY (2016-2020) ===", flush=True)
    print(df_smap[df_smap["period"] == "2016-2020"].to_string(index=False), flush=True)
    print("\n=== HYDROMETRY SUB-PERIODS (HyMAP-2 L0 SIMGM) ===", flush=True)
    print(sub_hymap2[sub_hymap2["period"].isin(["2016-2020_All", "2016-2017", "2018_Explo", "2019-2020"])][
        ["station_id", "period", "N", "Qobs_mean", "Qsim_mean", "KGE", "PBIAS_pct", "PBIAS_JJAS_pct"]
    ].to_string(index=False), flush=True)
    print("\nDONE REFERENCE RUN MULTI-YEAR ANALYSIS!", flush=True)


if __name__ == "__main__":
    main()
