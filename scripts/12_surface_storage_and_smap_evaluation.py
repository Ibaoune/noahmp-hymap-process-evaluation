#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Common-support GRACE, WaPOR, SMAP, ESA CCI/ASCAT, and 2D SIMGM water-balance audits.

Description:
    Computes exact spherical conservative regridding against GRACE (with and
    without HyMAP river/floodplain storage), WaPOR strict common-mask ET,
    period-matched SMAP metrics, quality-flag audits, and 2D SIMGM closure tests.
Inputs:
    Configs keys: ldt_hymap, lis_input, wapor_dir, smap_dir, grace_nc, esacci_dir,
    ascat_dir; upstream caches smap_2016_2020.npz and routing_sws_monthly_mm_2016_2020.npz.
Outputs:
    results/process_metrics/tables/*.csv (7 tables) and
    results/process_metrics/cache/{noahmp_aggregates_2016_2020,simgm_2020_wb_tiles}.npz.
Usage:
    python scripts/12_surface_storage_and_smap_evaluation.py
Dependencies:
    NumPy, pandas, netCDF4, h5py, rasterio; noahmp_hymap_eval.{paths,grid}.
Provenance:
    Adapted from the NoahMP_Morocco simulation repository
    (tag hydro-eval-sims-v1). See docs/NAMING_MAP.md.
Author:
    M. El Aabaribaoune (@um6p)
Created: 2026-12-08    Last modified: 2026-12-10
"""

import glob
import os
import re
import sys
import tempfile
import warnings
import zipfile
warnings.filterwarnings("ignore")

import h5py
import netCDF4 as nc
import numpy as np
import pandas as pd
import rasterio

import sys as _sys
from pathlib import Path as _Path
_sys.path.insert(0, str(_Path(__file__).resolve().parents[1] / 'src'))
from noahmp_hymap_eval.paths import load_paths as _load_eval_paths  # noqa: E402
_PATHS = _load_eval_paths()
BASE = str(_PATHS.noahmp_root)
from noahmp_hymap_eval.grid import index_files, rst_state, DZ, build_d8_mask  # noqa: E402
LDT = str(_PATHS.input_key("ldt_hymap"))
LIS_INPUT = str(_PATHS.input_key("lis_input"))
WAPOR_DIR = str(_PATHS.input_key("wapor_dir"))
SMAP_DIR = str(_PATHS.input_key("smap_dir"))
SMAP_SAMPLE_GLOB = _PATHS.input_val("smap_sample_glob")
GRACE = str(_PATHS.input_key("grace_nc"))
ESACCI_DIR = str(_PATHS.input_key("esacci_dir"))
ASCAT_DIR = str(_PATHS.input_key("ascat_dir"))
SMAP_CACHE = str(_PATHS.out_key("four_schemes", "cache") / "smap_2016_2020.npz")

REV_DIR = str(_PATHS.out_key("process_metrics", mkdir=True))
TAB_DIR = f"{REV_DIR}/tables"
CACHE_DIR = f"{REV_DIR}/cache"
os.makedirs(TAB_DIR, exist_ok=True)
os.makedirs(CACHE_DIR, exist_ok=True)

SCHEMES = ["SIMGM", "SIMTOP", "SCHAAKE96", "BATS"]
STATIONS_3 = [("b_l_chafia", 75, 71), ("b_s_jabeur", 71, 71), ("azzaba", 75, 108)]


def build_exact_spherical_weights(f_lat, f_lon, f_dlat, f_dlon, c_lat_bnds, c_lon_bnds):
    """
    Matrice exacte de recouvrement surfacique spherique d(sin phi) * d(lambda) entre
    mailles fines regulieres et mailles grossieres [lat_bnds, lon_bnds].
    Retourne une liste de tuples (jc, ic, f_rows, f_cols, area_weights, coarse_cell_area).
    Zero double-comptage sur les frontieres.
    """
    f_lat0 = np.deg2rad(f_lat - 0.5 * f_dlat)
    f_lat1 = np.deg2rad(f_lat + 0.5 * f_dlat)
    f_lon0 = np.deg2rad(f_lon - 0.5 * f_dlon)
    f_lon1 = np.deg2rad(f_lon + 0.5 * f_dlon)
    s0_f, s1_f = np.sin(f_lat0), np.sin(f_lat1)

    Yc, Xc = len(c_lat_bnds), len(c_lon_bnds)
    mapping = []
    for jc in range(Yc):
        cla0, cla1 = np.sort(np.deg2rad(c_lat_bnds[jc]))
        cs0, cs1 = np.sin(cla0), np.sin(cla1)
        ov_y = np.maximum(0.0, np.minimum(s1_f, cs1) - np.maximum(s0_f, cs0))
        ry = np.where(ov_y > 0)[0]
        if len(ry) == 0:
            continue
        for ic in range(Xc):
            clo0, clo1 = np.sort(np.deg2rad(c_lon_bnds[ic]))
            ov_x = np.maximum(0.0, np.minimum(f_lon1, clo1) - np.maximum(f_lon0, clo0))
            cx = np.where(ov_x > 0)[0]
            if len(cx) == 0:
                continue
            w2d = ov_y[ry][:, None] * ov_x[cx][None, :]
            rr, cc = np.meshgrid(ry, cx, indexing="ij")
            c_area = float((cs1 - cs0) * (clo1 - clo0))
            mapping.append((jc, ic, rr.ravel(), cc.ravel(), w2d.ravel(), c_area))
    return mapping, (Yc, Xc)


def apply_spherical_regrid_2d(field_yx, mapping, shape_c, valid_mask, min_cov=0.5):
    out = np.full(shape_c, np.nan, dtype=np.float64)
    cov = np.zeros(shape_c, dtype=np.float64)
    c_areas = np.zeros(shape_c, dtype=np.float64)
    for jc, ic, rr, cc, ww, ca in mapping:
        ok = valid_mask[rr, cc] & np.isfinite(field_yx[rr, cc])
        w_ok = float(np.sum(ww[ok]))
        cov[jc, ic] = w_ok / ca if ca > 0 else 0.0
        c_areas[jc, ic] = ca
        if cov[jc, ic] >= min_cov and w_ok > 0:
            out[jc, ic] = float(np.sum(field_yx[rr[ok], cc[ok]] * ww[ok]) / w_ok)
    return out, cov, c_areas


def read_noahmp_once(dates, land, lat, lon):
    cache_fp = f"{CACHE_DIR}/noahmp_aggregates_2016_2020.npz"
    ny, nx = land.shape
    T = len(dates)
    ym_idx = (dates.year.values - 2016) * 12 + (dates.month.values - 1)
    days_m = np.bincount(ym_idx, minlength=60).astype(np.float64)

    if os.path.exists(cache_fp):
        print("[CACHE] Chargement noahmp_aggregates...", flush=True)
        d = np.load(cache_fp)
        return d

    pack = {}
    for sch in SCHEMES:
        hist, rst = index_files(sch, False)
        tws_mo = np.zeros((60, ny, nx), dtype=np.float64)
        et_yr = {y: np.zeros((ny, nx), dtype=np.float64) for y in range(2016, 2021)}
        sm1_all = np.full((T, ny, nx), np.nan, dtype=np.float32)
        # Keep annual 2D P, ET, Qs, Qsb for SIMGM & SIMTOP 2D pixel water-balance audit
        do_wb2d = sch in ("SIMGM", "SIMTOP")
        if do_wb2d:
            p_yr = {y: np.zeros((ny, nx), dtype=np.float64) for y in range(2016, 2021)}
            qs_yr = {y: np.zeros((ny, nx), dtype=np.float64) for y in range(2016, 2021)}
            qsb_yr = {y: np.zeros((ny, nx), dtype=np.float64) for y in range(2016, 2021)}
        for i, d in enumerate(dates):
            key = (d + pd.Timedelta(days=1)).strftime("%Y%m%d")
            with nc.Dataset(hist[key]) as ds:
                ev = np.squeeze(ds["Evap_tavg"][:].filled(np.nan)).astype(np.float64) * 86400.0
                sm = np.squeeze(ds["SoilMoist_tavg"][:].filled(np.nan)).astype(np.float64)
                swe = np.squeeze(ds["SWE_tavg"][:].filled(0.0)).astype(np.float64)
                can = np.squeeze(ds["CanopInt_tavg"][:].filled(0.0)).astype(np.float64)
                gws = np.squeeze(ds["GWS_tavg"][:].filled(0.0)).astype(np.float64) if sch == "SIMGM" else 0.0
                if do_wb2d:
                    pr = (np.squeeze(ds["Rainf_tavg"][:].filled(0.0)) + np.squeeze(ds["Snowf_tavg"][:].filled(0.0))).astype(np.float64) * 86400.0
                    qs = np.squeeze(ds["Qs_tavg"][:].filled(0.0)).astype(np.float64) * 86400.0
                    qsb = np.squeeze(ds["Qsb_tavg"][:].filled(0.0)).astype(np.float64) * 86400.0
            soil_mm = np.sum(sm * DZ[:, None, None] * 1000.0, axis=0)
            act_tws = soil_mm + swe + can + gws
            tws_mo[ym_idx[i]] += np.where(land, act_tws, 0.0)
            y = d.year
            et_yr[y] += np.where(land, ev, 0.0)
            sm1_all[i] = sm[0].astype(np.float32)
            if do_wb2d:
                p_yr[y] += pr
                qs_yr[y] += qs
                qsb_yr[y] += qsb
        tws_mo = np.where(land[None, :, :], tws_mo / days_m[:, None, None], np.nan)
        pack[f"{sch}_tws_mo"] = tws_mo.astype(np.float32)
        pack[f"{sch}_sm1"] = sm1_all
        for y in range(2016, 2021):
            pack[f"{sch}_et_{y}"] = np.where(land, et_yr[y], np.nan).astype(np.float32)
            if do_wb2d:
                pack[f"{sch}_p_{y}"] = np.where(land, p_yr[y], np.nan).astype(np.float32)
                pack[f"{sch}_qs_{y}"] = np.where(land, qs_yr[y], np.nan).astype(np.float32)
                pack[f"{sch}_qsb_{y}"] = np.where(land, qsb_yr[y], np.nan).astype(np.float32)
        print(f"  [PASS] Noah-MP 2D read for {sch} (1827 j)", flush=True)
    np.savez_compressed(cache_fp, **pack)
    return np.load(cache_fp)


def audit_grace_2d(pack, land, lat, lon):
    print("\n[1/5] GRACE : remapping conservatif spherique exact 2D (avec & sans stockage fluvial HyMAP)...", flush=True)
    with nc.Dataset(GRACE) as ds:
        glat = ds["lat"][:].astype(np.float64)
        glon = ds["lon"][:].astype(np.float64)
        glon_w = np.where(glon > 180.0, glon - 360.0, glon)
        lat_b = ds["lat_bounds"][:].astype(np.float64)
        lon_b = ds["lon_bounds"][:].astype(np.float64)
        lon_bw = np.where(lon_b > 180.0, lon_b - 360.0, lon_b)
        gt = ds["time"]
        gd = pd.to_datetime([str(x)[:10] for x in nc.num2date(gt[:], gt.units, getattr(gt, "calendar", "standard"))])
        sf = ds["scale_factor"][:].filled(np.nan).astype(np.float64)
        lmask = ds["land_mask"][:].filled(0.0).astype(np.float64)
        mid = ds["mascon_ID"][:].filled(-1).astype(np.int64)
        lwe = ds["lwe_thickness"][:].filled(np.nan).astype(np.float64) * 10.0  # cm -> mm

    iy = np.where((glat >= lat.min() - 0.25) & (glat <= lat.max() + 0.25))[0]
    ix = np.where((glon_w >= lon.min() - 0.25) & (glon_w <= lon.max() + 0.25))[0]
    iy = iy[np.argsort(glat[iy])]
    ix = ix[np.argsort(glon_w[ix])]
    c_lat_b = lat_b[iy]
    c_lon_b = lon_bw[ix]
    # Handle antimeridian wrap safety for lon_bounds if any (none in [-10, -1])
    sf_sub = sf[np.ix_(iy, ix)]
    lm_sub = lmask[np.ix_(iy, ix)]
    mid_sub = mid[np.ix_(iy, ix)]

    mapping_lsm, shape_c = build_exact_spherical_weights(lat, lon, 0.05, 0.05, c_lat_b, c_lon_b)
    _, cov_lsm, c_areas = apply_spherical_regrid_2d(np.ones_like(land, float), mapping_lsm, shape_c, land, min_cov=0.5)

    # Check GRACE months in 2016-2020 (preserve gaps; if 2 entries in same month average)
    g_slabs = {}
    g_slabs_noscale = {}
    for ti, d in enumerate(gd):
        if 2016 <= d.year <= 2020:
            raw = lwe[ti][np.ix_(iy, ix)]
            sc = np.where(np.isfinite(sf_sub), raw * sf_sub, np.nan)
            g_slabs.setdefault((d.year, d.month), []).append(sc)
            g_slabs_noscale.setdefault((d.year, d.month), []).append(raw)
    g_mo = {k: np.nanmean(np.stack(v), axis=0) for k, v in g_slabs.items()}
    g_mo_ns = {k: np.nanmean(np.stack(v), axis=0) for k, v in g_slabs_noscale.items()}

    # Load optional HyMAP monthly surface water storage if Stage 1 cache exists
    sws_fp = f"{CACHE_DIR}/routing_sws_monthly_mm_2016_2020.npz"
    has_sws = os.path.exists(sws_fp)
    sws_d = np.load(sws_fp) if has_sws else None
    if has_sws:
        mapping_h, _ = build_exact_spherical_weights(sws_d["lat_h"], sws_d["lon_h"], 0.05, 0.05, c_lat_b, c_lon_b)
        hmask = sws_d["hmask"]

    # Common spatial mask (cov_lsm >= 0.5 & GRACE land_mask > 0 & scale_factor finite & finite in all valid GRACE months)
    common_m_keys = sorted([k for k in g_mo if np.any(np.isfinite(g_mo[k]))])
    cm_strict = (cov_lsm >= 0.5) & (lm_sub > 0.0) & np.isfinite(sf_sub)
    for k in common_m_keys:
        cm_strict &= np.isfinite(g_mo[k])
    n_mascons = len(set(mid_sub[cm_strict].tolist()) - {-1})
    print(f"  GRACE support commun strict 0.5 deg: {int(cm_strict.sum())} cellules | mascons JPL 3x3 deg distincts: {n_mascons} | mois valides: {len(common_m_keys)}/60", flush=True)
    # Effective weighting: spherical cell area * LSM land fraction covered in that 0.5 deg cell
    w_area = c_areas * cov_lsm

    # Regrid monthly 2D model TWS (60, Yc, Xc)
    variants = ["land_only_scaled", "land_only_unscaled"]
    if has_sws:
        variants += ["land_plus_HYMAP2L0_scaled", "land_plus_HYMAP3FP1_scaled"]

    mod_regrid = {}
    for sch in SCHEMES:
        tws_arr = pack[f"{sch}_tws_mo"]
        rg_land = np.full((60,) + shape_c, np.nan, dtype=np.float64)
        for m_i in range(60):
            rg_land[m_i], _, _ = apply_spherical_regrid_2d(tws_arr[m_i], mapping_lsm, shape_c, land, min_cov=0.5)
        mod_regrid[("land", sch)] = rg_land
        if has_sws:
            for rtr in ["HYMAP2L0", "HYMAP3FP1"]:
                sws_arr = sws_d[f"{rtr}_{sch}_riv_mm"] + sws_d[f"{rtr}_{sch}_fld_mm"]
                rg_sws = np.full((60,) + shape_c, np.nan, dtype=np.float64)
                for m_i in range(60):
                    rg_sws[m_i], _, _ = apply_spherical_regrid_2d(sws_arr[m_i], mapping_h, shape_c, hmask, min_cov=0.5)
                mod_regrid[(rtr, sch)] = rg_land + np.nan_to_num(rg_sws, nan=0.0)
                print(f"  [SWS] {rtr} {sch}: mean={float(np.nanmean(rg_sws[:, cm_strict])):.2f} mm, std_mo={float(np.nanstd(np.sum(np.nan_to_num(rg_sws[:, cm_strict])*w_area[cm_strict],1)/w_area[cm_strict].sum())):.2f} mm", flush=True)

    # Confirm spatial mask finite across all 4 schemes
    for sch in SCHEMES:
        for (yy, mm) in common_m_keys:
            cm_strict &= np.isfinite(mod_regrid[("land", sch)][(yy - 2016) * 12 + (mm - 1)])
    wt = w_area[cm_strict]
    wt = wt / wt.sum()

    per_defs = {
        "ALL_2016_2020": [2016, 2017, 2018, 2019, 2020],
        "No2018_4yrs": [2016, 2017, 2019, 2020],
        "WetYr_2018": [2018],
        "DryYrs_17_19_20": [2017, 2019, 2020],
    }

    rows, srows = [], []
    for var in variants:
        use_scaled = "unscaled" not in var
        gdict = g_mo if use_scaled else g_mo_ns
        src_key = "HYMAP2L0" if "HYMAP2L0" in var else ("HYMAP3FP1" if "HYMAP3FP1" in var else "land")
        for pname, ylist in per_defs.items():
            mk = [k for k in common_m_keys if k[0] in ylist]
            gv = np.array([float(np.sum(gdict[k][cm_strict] * wt)) for k in mk])
            ga = gv - gv.mean()
            for sch in SCHEMES:
                mv = np.array([float(np.sum(mod_regrid[(src_key, sch)][(y - 2016) * 12 + (m - 1)][cm_strict] * wt)) for (y, m) in mk])
                ma = mv - mv.mean()
                r_t = float(np.corrcoef(ga, ma)[0, 1]) if len(mk) >= 4 else np.nan
                rmse = float(np.sqrt(np.mean((ga - ma) ** 2)))
                stdr = float(ma.std() / ga.std()) if ga.std() > 0 else np.nan
                # Also compute median cell-wise temporal correlation on the common 0.5 deg cells (ALL only)
                r_cells = []
                if pname == "ALL_2016_2020":
                    idx_c = np.where(cm_strict)
                    g_st = np.stack([gdict[k][idx_c] for k in mk])
                    m_st = np.stack([mod_regrid[(src_key, sch)][(y - 2016) * 12 + (m - 1)][idx_c] for (y, m) in mk])
                    for q in range(g_st.shape[1]):
                        if g_st[:, q].std() > 1e-6 and m_st[:, q].std() > 1e-6:
                            r_cells.append(np.corrcoef(g_st[:, q], m_st[:, q])[0, 1])
                rows.append({
                    "variant": var, "period": pname, "scheme": sch,
                    "n_months_common": len(mk), "n_months_period": len(ylist) * 12,
                    "n_cells_0p5deg": int(cm_strict.sum()), "n_mascons_3deg": n_mascons,
                    "r_TWSA": round(r_t, 3), "RMSE_mm": round(rmse, 2),
                    "std_ratio": round(stdr, 3),
                    "r_cell_median": round(float(np.median(r_cells)), 3) if r_cells else np.nan,
                    "small_sample_flag": bool(len(mk) < 10),
                })
                if pname == "ALL_2016_2020" and var in ("land_only_scaled", "land_plus_HYMAP2L0_scaled", "land_plus_HYMAP3FP1_scaled"):
                    for (yy, mm), a_, m_ in zip(mk, ga, ma):
                        srows.append({"variant": var, "scheme": sch, "year": yy, "month": mm,
                                      "GRACE_TWSA_mm": round(a_, 2), "model_TWSA_mm": round(m_, 2)})
    df_g = pd.DataFrame(rows)
    df_g.to_csv(f"{TAB_DIR}/grace_common_support_2d_2016_2020.csv", index=False)
    pd.DataFrame(srows).to_csv(f"{TAB_DIR}/grace_monthly_series_2d_2016_2020.csv", index=False)
    print(df_g[df_g["period"] == "ALL_2016_2020"][["variant", "scheme", "n_cells_0p5deg", "n_mascons_3deg", "r_TWSA", "RMSE_mm", "std_ratio", "r_cell_median"]].to_string(index=False), flush=True)


def audit_wapor(pack, land, lat, lon, masks):
    print("\n[2/5] WaPOR v3 (2018-2020) : stabilite des masques, zéros & support strict commun...", flush=True)
    ny, nx = land.shape
    wcos = np.cos(np.deg2rad(lat))[:, None] * np.ones((1, nx))
    raw_by_y = {}
    audit_rows = []
    for yr in [2018, 2019, 2020]:
        with rasterio.open(f"{WAPOR_DIR}/WaPOR_v3_AETI_{yr}.tif") as src:
            raw = src.read(1).astype(np.float64)
            tf = src.transform
            H, W = raw.shape
            nd = src.nodata
            scale = src.scales[0] if src.scales and src.scales[0] is not None else 1.0
            offset = src.offsets[0] if src.offsets and src.offsets[0] is not None else 0.0
        val = raw * scale + offset
        raw_by_y[yr] = val
        audit_rows.append({
            "year": yr, "H": H, "W": W, "gdal_nodata": str(nd), "scale": scale, "offset": offset,
            "n_total": int(val.size), "n_nan": int(np.isnan(val).sum()),
            "n_zero": int((val == 0.0).sum()), "n_neg": int((val < 0.0).sum()),
            "n_pos": int((val > 0.0).sum()),
            "min_pos_mm": round(float(val[val > 0].min()), 2),
            "max_mm": round(float(val.max()), 2),
        })
    # Exact stability of zero mask across 2018, 2019, 2020
    z18, z19, z20 = raw_by_y[2018] == 0, raw_by_y[2019] == 0, raw_by_y[2020] == 0
    for r in audit_rows:
        r["diff_zero_pixels_vs_2018"] = int(((raw_by_y[r["year"]] == 0) != z18).sum())

    # Aggregate to 0.05 deg using exact grid-box binning (sub-pixels inside [lat-0.025, lat+0.025])
    ys = tf.f + (np.arange(H) + 0.5) * tf.e
    xs = tf.c + (np.arange(W) + 0.5) * tf.a
    iy = np.floor((ys - (lat[0] - 0.025)) / 0.05).astype(int)
    ix = np.floor((xs - (lon[0] - 0.025)) / 0.05).astype(int)
    oky = (iy >= 0) & (iy < ny)
    okx = (ix >= 0) & (ix < nx)
    sub_iy, sub_ix = iy[oky], ix[okx]
    uy, ux = np.unique(sub_iy), np.unique(sub_ix)

    # Check how many 0.0 sub-pixels fall in LANDMASK==1 vs LANDMASK==0 (ocean)
    lm_sub = land[np.ix_(sub_iy, sub_ix)]
    z_sub = z18[np.ix_(oky, okx)]
    for r in audit_rows:
        r["zero_in_ocean_landmask0"] = int((z_sub & ~lm_sub).sum())
        r["zero_in_coastal_landmask1"] = int((z_sub & lm_sub).sum())
        r["pos_in_landmask1"] = int((~z_sub & lm_sub).sum())
    pd.DataFrame(audit_rows).to_csv(f"{TAB_DIR}/wapor_mask_audit_2018_2020.csv", index=False)

    w_excl0, w_incl0, cov_pos = {}, {}, {}
    for yr in [2018, 2019, 2020]:
        sv = raw_by_y[yr][np.ix_(oky, okx)]
        ae = np.full((ny, nx), np.nan)
        ai = np.full((ny, nx), np.nan)
        cp = np.zeros((ny, nx))
        for jy in uy:
            sl = sv[sub_iy == jy, :]
            for jx in ux:
                blk = sl[:, sub_ix == jx]
                ntot = blk.size
                if ntot == 0:
                    continue
                pos = np.isfinite(blk) & (blk > 0.0)
                fin = np.isfinite(blk)
                cp[jy, jx] = float(pos.sum()) / ntot
                if pos.any():
                    ae[jy, jx] = float(blk[pos].mean())
                if fin.any():
                    ai[jy, jx] = float(blk[fin].mean())
        w_excl0[yr], w_incl0[yr], cov_pos[yr] = ae, ai, cp

    # Common 3-year masks (2018 ∩ 2019 ∩ 2020)
    cm_excl0_cov50 = land & (cov_pos[2018] >= 0.5) & (cov_pos[2019] >= 0.5) & (cov_pos[2020] >= 0.5)
    cm_excl0_cov90 = land & (cov_pos[2018] >= 0.9) & (cov_pos[2019] >= 0.9) & (cov_pos[2020] >= 0.9)
    cm_incl0_all = land & np.isfinite(w_incl0[2018]) & np.isfinite(w_incl0[2019]) & np.isfinite(w_incl0[2020])
    print(f"  Common 3-yr cells: excl0_cov50={int(cm_excl0_cov50.sum())}, excl0_cov90={int(cm_excl0_cov90.sum())}, incl0_all={int(cm_incl0_all.sum())} (of {int(land.sum())} NorthMor land cells)", flush=True)

    rows = []
    for mode, wdict, cmask in [
        ("common3yr_excl0_cov50", w_excl0, cm_excl0_cov50),
        ("common3yr_excl0_cov90", w_excl0, cm_excl0_cov90),
        ("common3yr_incl0_coastal", w_incl0, cm_incl0_all),
    ]:
        for yr in [2018, 2019, 2020]:
            for z in ["DOMAIN", "b_l_chafia", "b_s_jabeur", "azzaba"]:
                zm = masks[z] & cmask
                if zm.sum() < 5:
                    continue
                ww = wcos[zm]
                mw = float(np.sum(wdict[yr][zm] * ww) / np.sum(ww))
                for sch in SCHEMES:
                    et2 = pack[f"{sch}_et_{yr}"]
                    ms = float(np.sum(et2[zm] * ww) / np.sum(ww))
                    rsp = float(np.corrcoef(et2[zm], wdict[yr][zm])[0, 1])
                    rows.append({
                        "mask_mode": mode, "year": yr, "zone": z, "scheme": sch,
                        "n_cells_005": int(zm.sum()),
                        "frac_northmor_pct": round(int(zm.sum()) / int(land.sum()) * 100.0, 1) if z == "DOMAIN" else 100.0,
                        "ET_sim_mm_cosw": round(ms, 1), "WaPOR_AETI_mm_cosw": round(mw, 1),
                        "bias_mm": round(ms - mw, 1), "bias_pct": round((ms - mw) / mw * 100.0, 1),
                        "r_spatial": round(rsp, 3),
                    })
    df_w = pd.DataFrame(rows)
    df_w.to_csv(f"{TAB_DIR}/wapor_common_support_2018_2020.csv", index=False)
    print(df_w[(df_w["zone"] == "DOMAIN") & (df_w["scheme"].isin(["SIMGM", "BATS"]))][["mask_mode", "year", "scheme", "n_cells_005", "bias_pct"]].to_string(index=False), flush=True)


def audit_smap(pack, dates, land, lat, lon, masks):
    print("\n[3/5] SMAP : periodes appariees + test centres de mailles vs conservatif spherique...", flush=True)
    sample = sorted(glob.glob(os.path.join(SMAP_DIR, SMAP_SAMPLE_GLOB)))[0]
    with h5py.File(sample, "r") as hf:
        g = hf["Soil_Moisture_Retrieval_Data_AM"]
        sl = np.where(g["latitude"][:] > -90, g["latitude"][:], np.nan)
        so = np.where(g["longitude"][:] > -180, g["longitude"][:], np.nan)
        lat1 = np.nanmedian(sl, axis=1)
        lon1 = np.nanmedian(so, axis=0)
    iy = np.where((lat1 >= lat.min() - 0.15) & (lat1 <= lat.max() + 0.15))[0]
    ix = np.where((lon1 >= lon.min() - 0.15) & (lon1 <= lon.max() + 0.15))[0]
    slat, slon = lat1[iy], lon1[ix]
    obs = np.load(SMAP_CACHE)["obs"]  # (1827, nslat, nslon)
    ny, nx = land.shape
    T = len(dates)
    yrs = dates.year.values

    # Cell-center binning (exact method from script 07)
    c2s = {}
    for r in range(ny):
        js = int(np.argmin(np.abs(slat - lat[r])))
        for c in range(nx):
            if land[r, c]:
                c2s.setdefault((js, int(np.argmin(np.abs(slon - lon[c])))), []).append((r, c))

    # Strict spherical fractional-area bounds for EASE-2 1D lat/lon midpoints
    def mid_bounds(arr):
        m = 0.5 * (arr[:-1] + arr[1:])
        b0 = np.concatenate([[arr[0] - (m[0] - arr[0])], m])
        b1 = np.concatenate([m, [arr[-1] + (arr[-1] - m[-1])]])
        return np.stack([b0, b1], axis=1)
    map_cons, shape_s = build_exact_spherical_weights(lat, lon, 0.05, 0.05, mid_bounds(slat), mid_bounds(slon))

    sim_cc, sim_cons = {}, {}
    for sch in SCHEMES:
        sm1 = pack[f"{sch}_sm1"]
        a_cc = np.full((T, len(slat), len(slon)), np.nan, np.float32)
        for (js, ks), rc in c2s.items():
            rr = np.array([x[0] for x in rc]); cc = np.array([x[1] for x in rc])
            a_cc[:, js, ks] = np.nanmean(sm1[:, rr, cc], axis=1)
        sim_cc[sch] = a_cc
        a_co = np.full((T,) + shape_s, np.nan, np.float32)
        for jc, ic, rr, cc, ww, ca in map_cons:
            ok = land[rr, cc]
            w_ok = ww[ok]
            if w_ok.sum() / ca >= 0.5:
                wn = (w_ok / w_ok.sum()).astype(np.float32)
                a_co[:, jc, ic] = sm1[:, rr[ok], cc[ok]] @ wn
        sim_cons[sch] = a_co

    # Compute zone pixel weights for both methods
    per_defs = [
        ("ALL_2016_2020", np.ones(T, bool)),
        ("No2018_4yrs", yrs != 2018),
        ("WetYr_2018", yrs == 2018),
        ("DryYrs_17_19_20", np.isin(yrs, [2017, 2019, 2020])),
    ]
    rows = []
    for agg_name, sdict in [("cell_center", sim_cc), ("exact_spherical_conservative", sim_cons)]:
        vall = np.isfinite(obs)
        for sch in SCHEMES:
            vall &= np.isfinite(sdict[sch])
        for z in ["DOMAIN", "b_l_chafia", "b_s_jabeur", "azzaba"]:
            if agg_name == "cell_center":
                pw = {k: float(sum(masks[z][r, c] for r, c in v)) for k, v in c2s.items() if any(masks[z][r, c] for r, c in v)}
            else:
                pw = {}
                for jc, ic, rr, cc, ww, ca in map_cons:
                    okz = masks[z][rr, cc]
                    if np.any(okz) and float(ww[land[rr, cc]].sum()) / ca >= 0.5:
                        pw[(jc, ic)] = float(ww[okz].sum())
            pl = list(pw); w = np.array([pw[p] for p in pl], float)
            js = np.array([p[0] for p in pl]); ks = np.array([p[1] for p in pl])
            vm = vall[:, js, ks]; om = obs[:, js, ks]
            for pn, pm in per_defs:
                cov = (vm[pm] * w).sum(1) / w.sum()
                okd = cov >= 0.5
                for sch in SCHEMES:
                    sm_ = sdict[sch][:, js, ks]
                    ww = vm[pm][okd] * w
                    bo = (np.where(vm[pm][okd], om[pm][okd], 0) * w).sum(1) / ww.sum(1)
                    bs = (np.where(vm[pm][okd], sm_[pm][okd], 0) * w).sum(1) / ww.sum(1)
                    r_b = float(np.corrcoef(bs, bo)[0, 1]) if okd.sum() >= 15 else np.nan
                    bias_b = float(np.mean(bs - bo)) if okd.sum() >= 15 else np.nan
                    ub_b = float(np.sqrt(np.mean(((bs - bs.mean()) - (bo - bo.mean())) ** 2))) if okd.sum() >= 15 else np.nan
                    rows.append({
                        "aggregation": agg_name, "zone": z, "period": pn, "scheme": sch,
                        "n_ease2_pixels": len(pl), "n_days_cov50": int(okd.sum()),
                        "r_basin_mean": round(r_b, 4), "bias_basin_m3m3": round(bias_b, 4),
                        "ubRMSE_basin_m3m3": round(ub_b, 4),
                    })
    df_sm = pd.DataFrame(rows)
    df_sm.to_csv(f"{TAB_DIR}/smap_period_matched_and_regrid_2016_2020.csv", index=False)
    print(df_sm[(df_sm["period"] == "ALL_2016_2020") & (df_sm["scheme"] == "BATS")][["aggregation", "zone", "n_ease2_pixels", "r_basin_mean", "bias_basin_m3m3", "ubRMSE_basin_m3m3"]].to_string(index=False), flush=True)


def audit_esacci_ascat_flags(pack, dates, land, lat, lon, masks):
    print("\n[4/5] ESA CCI (flag==0) & ASCAT (SSF==1 & QFLAG>=50) : audit cible 2018-2019...", flush=True)
    # Sample every 3 days across 2018-2019 (244 dates, wet 2018 + dry 2019) -> fast & representative!
    idx_1819 = [i for i, d in enumerate(dates) if d.year in (2018, 2019)][::3]
    sm_bats = pack["BATS_sm1"][idx_1819]
    sm_gm = pack["SIMGM_sm1"][idx_1819]
    rows = []

    # ESA CCI v08.1
    fp0 = f"{ESACCI_DIR}/ESACCI-SOILMOISTURE-L3S-SSMV-COMBINED-20180315000000-fv08.1.nc"
    with nc.Dataset(fp0) as d:
        cl, co = d["lat"][:].astype(float), d["lon"][:].astype(float)
    iyc = np.where((cl >= lat.min() - 0.15) & (cl <= lat.max() + 0.15))[0]
    ixc = np.where((co >= lon.min() - 0.15) & (co <= lon.max() + 0.15))[0]
    cl_c, co_c = cl[iyc], co[ixc]
    o_raw = np.full((len(idx_1819), len(cl_c), len(co_c)), np.nan, np.float32)
    o_qc = np.full_like(o_raw, np.nan)
    n_fl_nonzero = n_fl_tot = 0
    for si, ti in enumerate(idx_1819):
        fp = f"{ESACCI_DIR}/ESACCI-SOILMOISTURE-L3S-SSMV-COMBINED-{dates[ti]:%Y%m%d}000000-fv08.1.nc"
        if os.path.exists(fp):
            with nc.Dataset(fp) as d:
                v = np.squeeze(d["sm"][0, iyc[0]:iyc[-1]+1, ixc[0]:ixc[-1]+1].filled(np.nan)).astype(np.float32)
                fl = np.squeeze(d["flag"][0, iyc[0]:iyc[-1]+1, ixc[0]:ixc[-1]+1].filled(-1))
            ok = (v >= 0.01) & (v <= 0.60)
            o_raw[si] = np.where(ok, v, np.nan)
            o_qc[si] = np.where(ok & (fl == 0), v, np.nan)
            n_fl_tot += int(ok.sum())
            n_fl_nonzero += int((ok & (fl != 0)).sum())
    c2c = {}
    for r in range(len(lat)):
        jc = int(np.argmin(np.abs(cl_c - lat[r])))
        for c in range(len(lon)):
            if land[r, c]:
                c2c.setdefault((jc, int(np.argmin(np.abs(co_c - lon[c])))), []).append((r, c))
    for fl_mode, oarr in [("unfiltered_bounds_only", o_raw), ("strict_flag_eq_0", o_qc)]:
        for sc, sm_s in [("SIMGM", sm_gm), ("BATS", sm_bats)]:
            sarr = np.full_like(oarr, np.nan)
            for (jc, kc), rcs in c2c.items():
                rr = np.array([x[0] for x in rcs]); cc = np.array([x[1] for x in rcs])
                sarr[:, jc, kc] = np.nanmean(sm_s[:, rr, cc], axis=1)
            for z in ["DOMAIN", "b_l_chafia", "b_s_jabeur", "azzaba"]:
                pw = {k: sum(masks[z][r, c] for r, c in rcs) for k, rcs in c2c.items() if any(masks[z][r, c] for r, c in rcs)}
                pl = list(pw); w = np.array([pw[p] for p in pl], float)
                js = np.array([p[0] for p in pl]); ks = np.array([p[1] for p in pl])
                vm = np.isfinite(oarr[:, js, ks]) & np.isfinite(sarr[:, js, ks])
                okd = (vm * w).sum(1) / w.sum() >= 0.5
                ww = vm[okd] * w
                bo = (np.where(vm[okd], oarr[:, js, ks][okd], 0) * w).sum(1) / ww.sum(1)
                bs = (np.where(vm[okd], sarr[:, js, ks][okd], 0) * w).sum(1) / ww.sum(1)
                rows.append({
                    "product": "ESA_CCI_v08.1_2018_2019_3d", "qc_mode": fl_mode, "zone": z, "scheme": sc,
                    "n_days_cov50": int(okd.sum()), "pct_obs_flagged": round(n_fl_nonzero / max(1, n_fl_tot) * 100.0, 2),
                    "r_basin": round(float(np.corrcoef(bs, bo)[0, 1]), 3) if okd.sum() > 15 else np.nan,
                    "bias_basin": round(float(np.mean(bs - bo)), 4) if okd.sum() > 15 else np.nan,
                })

    # ASCAT SWI_005 (sample every 9 days across 2018-2019 -> 82 dates, ~10 s)
    idx_asc = [i for i, d in enumerate(dates) if d.year in (2018, 2019)][::9]
    asc_files = {re.search(r"SWI_(\d{8})", os.path.basename(fp)).group(1): fp
                 for fp in sorted(glob.glob(f"{ASCAT_DIR}/c_gls_SWI_201[89]*_nc"))}
    if asc_files:
        k0 = next(iter(asc_files))
        with zipfile.ZipFile(asc_files[k0]) as zf:
            nm = [n for n in zf.namelist() if n.endswith(".nc")][0]
            with tempfile.NamedTemporaryFile(suffix=".nc") as tf:
                tf.write(zf.read(nm)); tf.flush()
                with nc.Dataset(tf.name) as d:
                    al, ao = d["lat"][:].astype(float), d["lon"][:].astype(float)
        iya = np.where((al >= lat.min() - 0.12) & (al <= lat.max() + 0.12))[0]
        ixa = np.where((ao >= lon.min() - 0.12) & (ao <= lon.max() + 0.12))[0]
        al_c, ao_c = al[iya], ao[ixa]
        araw = np.full((len(idx_asc), len(al_c), len(ao_c)), np.nan, np.float32)
        aqc = np.full_like(araw, np.nan)
        nt_a = nf_a = 0
        for si, ti in enumerate(idx_asc):
            k = dates[ti].strftime("%Y%m%d")
            if k in asc_files:
                with zipfile.ZipFile(asc_files[k]) as zf:
                    nm = [n for n in zf.namelist() if n.endswith(".nc")][0]
                    with tempfile.NamedTemporaryFile(suffix=".nc") as tf:
                        tf.write(zf.read(nm)); tf.flush()
                        with nc.Dataset(tf.name) as d:
                            def _sl(var, fill):
                                arr = d[var]
                                if arr.ndim == 3:
                                    return np.squeeze(arr[0, iya[0]:iya[-1]+1, ixa[0]:ixa[-1]+1].filled(fill))
                                return np.squeeze(arr[iya[0]:iya[-1]+1, ixa[0]:ixa[-1]+1].filled(fill))
                            v = _sl("SWI_005", np.nan).astype(np.float32)
                            qf = _sl("QFLAG_005", 0.0).astype(np.float32)
                            ssf = _sl("SSF", 255)
                ok = (v >= 0.0) & (v <= 100.0)
                ok_qc = ok & (ssf == 1) & (qf >= 50.0)
                araw[si] = np.where(ok, v, np.nan)
                aqc[si] = np.where(ok_qc, v, np.nan)
                nt_a += int(ok.sum()); nf_a += int((ok & ~ok_qc).sum())
        c2a = {}
        for r in range(len(lat)):
            ja = int(np.argmin(np.abs(al_c - lat[r])))
            for c in range(len(lon)):
                if land[r, c]:
                    c2a.setdefault((ja, int(np.argmin(np.abs(ao_c - lon[c])))), []).append((r, c))
        sm_a_b = pack["BATS_sm1"][idx_asc]
        for fl_mode, oarr in [("unfiltered_bounds_only", araw), ("strict_SSF1_QFLAG50", aqc)]:
            sarr = np.full_like(oarr, np.nan)
            for (ja, ka), rcs in c2a.items():
                rr = np.array([x[0] for x in rcs]); cc = np.array([x[1] for x in rcs])
                sarr[:, ja, ka] = np.nanmean(sm_a_b[:, rr, cc], axis=1)
            for z in ["DOMAIN", "b_l_chafia", "b_s_jabeur", "azzaba"]:
                pw = {k: sum(masks[z][r, c] for r, c in rcs) for k, rcs in c2a.items() if any(masks[z][r, c] for r, c in rcs)}
                pl = list(pw); w = np.array([pw[p] for p in pl], float)
                js = np.array([p[0] for p in pl]); ks = np.array([p[1] for p in pl])
                vm = np.isfinite(oarr[:, js, ks]) & np.isfinite(sarr[:, js, ks])
                okd = (vm * w).sum(1) / w.sum() >= 0.5
                ww = vm[okd] * w
                bo = (np.where(vm[okd], oarr[:, js, ks][okd], 0) * w).sum(1) / ww.sum(1) if okd.sum() > 10 else np.array([])
                bs = (np.where(vm[okd], sarr[:, js, ks][okd], 0) * w).sum(1) / ww.sum(1) if okd.sum() > 10 else np.array([])
                rows.append({
                    "product": "ASCAT_SWI005_2018_2019_9d", "qc_mode": fl_mode, "zone": z, "scheme": "BATS",
                    "n_days_cov50": int(okd.sum()), "pct_obs_flagged": round(nf_a / max(1, nt_a) * 100.0, 2),
                    "r_basin": round(float(np.corrcoef(bs, bo)[0, 1]), 3) if okd.sum() > 10 else np.nan,
                    "bias_basin": np.nan,
                })
    df_fl = pd.DataFrame(rows)
    df_fl.to_csv(f"{TAB_DIR}/esacci_ascat_flag_audit_2016_2020.csv", index=False)
    print(df_fl.to_string(index=False), flush=True)


def audit_simgm_wb_2d(pack, land):
    print("\n[5/5] Audit 2D pixel par pixel du bilan hydrique SIMGM vs SIMTOP (16 030 tuiles)...", flush=True)
    # Note: LIS restart vector order (16 030 tiles) == row-major land mask pixels (verify via L1 SM!)
    lr, lc = np.where(land)
    n_tiles = len(lr)
    _, rst_gm = index_files("SIMGM", False)
    _, rst_tp = index_files("SIMTOP", False)

    rows = []
    for sch, rmap in [("SIMGM", rst_gm), ("SIMTOP", rst_tp)]:
        for y in range(2016, 2021):
            s0 = rst_state(rmap[f"{y}0101"])
            s1 = rst_state(rmap[f"{y+1}0101"])
            assert s0["WA"].shape[0] == n_tiles
            if y == 2016:
                r_chk = float(np.corrcoef(s0["SMC"][0], pack[f"{sch}_sm1"][0][lr, lc])[0, 1])
                mad_chk = float(np.nanmean(np.abs(s0["SMC"][0] - pack[f"{sch}_sm1"][0][lr, lc])))
                print(f"  [TILE ORDER CHECK] {sch} rst_20160101 SMC[0] vs 2D SM1 day0 (row-major): r={r_chk:.6f}, MAD={mad_chk:.5f} m3/m3", flush=True)
                if r_chk < 0.90:
                    # Fallback check Fortran column-major ordering
                    fc, fr = np.where(land.T)
                    r_col = float(np.corrcoef(s0["SMC"][0], pack[f"{sch}_sm1"][0][fr, fc])[0, 1])
                    print(f"  [TILE ORDER FALLBACK] column-major r={r_col:.6f}", flush=True)
                    if r_col > r_chk:
                        lr, lc = fr, fc
            soil0 = np.sum(s0["SMC"] * DZ[:, None] * 1000.0, axis=0)
            soil1 = np.sum(s1["SMC"] * DZ[:, None] * 1000.0, axis=0)
            dS_soil = (soil1 - soil0) + (s1["SNEQV"] - s0["SNEQV"]) + (s1["CANWAT"] - s0["CANWAT"])
            dWA = (s1["WA"] - s0["WA"]) if sch == "SIMGM" else np.zeros(n_tiles)
            p = pack[f"{sch}_p_{y}"][lr, lc].astype(np.float64)
            et = pack[f"{sch}_et_{y}"][lr, lc].astype(np.float64)
            qs = pack[f"{sch}_qs_{y}"][lr, lc].astype(np.float64)
            qsb = pack[f"{sch}_qsb_{y}"][lr, lc].astype(np.float64)
            res = p - et - qs - qsb - dS_soil - dWA

            m_zero = (dWA == 0.0) if sch == "SIMGM" else np.ones(n_tiles, bool)
            m_nz = ~m_zero
            # Contribution of each tile group to the DOMAIN-MEAN residual (in mm/yr)
            contrib_zero = float(np.sum(res[m_zero]) / n_tiles)
            contrib_nz = float(np.sum(res[m_nz]) / n_tiles) if m_nz.any() else 0.0
            mean_res = float(np.mean(res))
            qsb_on_zero_contrib = float(np.sum(qsb[m_zero]) / n_tiles)
            # Threshold half-ULP at WA=4800 mm: 0.00024414 mm / 900 s * (365/366 * 96) = 8.55 mm/yr
            ndays = 366 if y in (2016, 2020) else 365
            hulp_yr = (2.0 ** -12) * ndays * 96.0
            m_sub = qsb < hulp_yr
            r_res_mqsb_zero = float(np.corrcoef(res[m_zero], -qsb[m_zero])[0, 1]) if (sch == "SIMGM" and m_zero.sum() > 10) else np.nan
            rows.append({
                "scheme": sch, "year": y, "n_tiles": n_tiles,
                "half_ulp_yr_mm": round(hulp_yr, 2),
                "mean_WB_res_mm": round(mean_res, 3),
                "p05_res_mm": round(float(np.percentile(res, 5)), 3),
                "p50_res_mm": round(float(np.percentile(res, 50)), 3),
                "p95_res_mm": round(float(np.percentile(res, 95)), 3),
                "n_tiles_dWA_eq_0": int(m_zero.sum()) if sch == "SIMGM" else 0,
                "pct_tiles_dWA_eq_0": round(float(m_zero.mean() * 100.0), 1) if sch == "SIMGM" else 0.0,
                "mean_res_on_dWA0_mm": round(float(np.mean(res[m_zero])), 3),
                "mean_qsb_on_dWA0_mm": round(float(np.mean(qsb[m_zero])), 3),
                "r_res_vs_negQsb_on_dWA0": round(r_res_mqsb_zero, 4) if np.isfinite(r_res_mqsb_zero) else np.nan,
                "mean_res_on_dWAnz_mm": round(float(np.mean(res[m_nz])), 3) if m_nz.any() else np.nan,
                "mean_qsb_on_dWAnz_mm": round(float(np.mean(qsb[m_nz])), 3) if m_nz.any() else np.nan,
                "contrib_dWA0_to_dom_res_mm": round(contrib_zero, 3),
                "contrib_dWAnz_to_dom_res_mm": round(contrib_nz, 3),
                "pct_res_from_dWA0": round(contrib_zero / mean_res * 100.0, 1) if (sch == "SIMGM" and abs(mean_res) > 1e-6) else np.nan,
                "qsb_on_dWA0_dom_equiv_mm": round(qsb_on_zero_contrib, 3),
                "pct_tiles_qsb_lt_halfULP": round(float(m_sub.mean() * 100.0), 1),
                "pct_dWA0_given_qsb_lt_halfULP": round(float(m_zero[m_sub].mean() * 100.0), 1) if (sch == "SIMGM" and m_sub.any()) else np.nan,
                "n_tiles_res_gt_1mm": int((res > 1.0).sum()),
                "n_tiles_res_lt_m5mm": int((res < -5.0).sum()),
                "n_tiles_res_lt_m8p6mm": int((res < -hulp_yr).sum()),
            })
            # Verify tile ordering by comparing 2020 pixel-level residual distribution sanity!
            if sch == "SIMGM" and y == 2020:
                np.savez_compressed(f"{CACHE_DIR}/simgm_2020_wb_tiles.npz", res=res.astype(np.float32),
                                    qsb=qsb.astype(np.float32), dWA=dWA.astype(np.float32), wa0=s0["WA"].astype(np.float32))
    df_wb = pd.DataFrame(rows)
    df_wb.to_csv(f"{TAB_DIR}/simgm_2d_water_balance_audit_2016_2020.csv", index=False)
    print(df_wb[["scheme", "year", "mean_WB_res_mm", "pct_tiles_dWA_eq_0", "mean_res_on_dWA0_mm", "mean_qsb_on_dWA0_mm",
                 "r_res_vs_negQsb_on_dWA0", "mean_res_on_dWAnz_mm", "pct_res_from_dWA0", "n_tiles_res_lt_m8p6mm"]].to_string(index=False), flush=True)


def main():
    dates = pd.date_range("2016-01-01", "2020-12-31", freq="D")
    with nc.Dataset(LDT) as ds:
        fdx = ds["HYMAP_flow_direction_x"][:].filled(-9999).astype(np.int32)
        fdy = ds["HYMAP_flow_direction_y"][:].filled(-9999).astype(np.int32)
        act = ds["HYMAP_basin_mask"][:].filled(0) > 0
        lat_h = ds["lat"][:].astype(np.float64); lon_h = ds["lon"][:].astype(np.float64)
    with nc.Dataset(LIS_INPUT) as ds:
        land = ds["LANDMASK"][:].astype(float) > 0.5
        lat = ds["lat"][:, 0].astype(np.float64); lon = ds["lon"][0, :].astype(np.float64)
    masks = {"DOMAIN": land}
    for sid, r, c in STATIONS_3:
        bm_h = build_d8_mask(fdx, fdy, act, r, c)
        bm = np.zeros(land.shape, bool)
        for rh, ch in zip(*np.where(bm_h)):
            rl = int(np.argmin(np.abs(lat - lat_h[rh, ch])))
            cl = int(np.argmin(np.abs(lon - lon_h[rh, ch])))
            if land[rl, cl]:
                bm[rl, cl] = True
        masks[sid] = bm

    pack = read_noahmp_once(dates, land, lat, lon)
    if "--grace-only" in sys.argv:
        audit_grace_2d(pack, land, lat, lon)
        return
    if "--finish-remaining" in sys.argv:
        audit_grace_2d(pack, land, lat, lon)
        audit_esacci_ascat_flags(pack, dates, land, lat, lon, masks)
        audit_simgm_wb_2d(pack, land)
        print("\n[STAGE 2 DONE] GRACE 2D, ESA CCI/ASCAT flags & SIMGM 2D WB termines !", flush=True)
        return
    if "--skip-grace" not in sys.argv:
        audit_grace_2d(pack, land, lat, lon)
    audit_wapor(pack, land, lat, lon, masks)
    audit_smap(pack, dates, land, lat, lon, masks)
    audit_esacci_ascat_flags(pack, dates, land, lat, lon, masks)
    audit_simgm_wb_2d(pack, land)
    print("\n[STAGE 2 DONE] GRACE 2D, WaPOR, SMAP, ESA CCI/ASCAT flags & SIMGM 2D WB termines !", flush=True)


if __name__ == "__main__":
    main()
