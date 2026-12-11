"""
Shared grid, D8 catchment masking, conservative regridding, metric, and restart helpers.

Description:
    Provides pure spatial and hydrological helpers shared across the surface
    water budget, storage evaluation, and seasonal basin flux extraction
    scripts without altering numerical calculations.
Inputs:
    Noah-MP LIS_HIST and LIS_RST NetCDF files resolved via configs/paths.yaml
    (keys: multiyear_schemes_root, simgm_spinup, simgm_2016_2020,
    pilot_2018_schemes_root).
Outputs:
    None (returns NumPy arrays, file indices, and metric dictionaries).
Usage:
    from noahmp_hymap_eval.grid import build_d8_mask, conservative_regrid_2d, index_files, rst_state
Dependencies:
    NumPy, netCDF4; internal module noahmp_hymap_eval.paths.
Provenance:
    Adapted from the NoahMP_Morocco simulation repository
    (tag hydro-eval-sims-v1). See docs/NAMING_MAP.md.
Author:
    M. El Aabaribaoune (@um6p)
Created: 2026-12-08    Last modified: 2026-12-10
"""

from __future__ import annotations

import glob
import os
import re

import netCDF4 as nc
import numpy as np

from .paths import EvalPaths, load_paths

DZ = np.array([0.1, 0.3, 0.6, 1.0])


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
        return (
            np.nan,
            np.nan,
            (sd_s / sd_o if sd_o > 1e-12 else np.nan),
            (mu_s / mu_o if abs(mu_o) > 1e-12 else np.nan),
        )
    r = float(np.corrcoef(s, o)[0, 1])
    alpha = float(sd_s / sd_o)
    beta = float(mu_s / mu_o)
    return float(1.0 - np.sqrt((r - 1.0) ** 2 + (alpha - 1.0) ** 2 + (beta - 1.0) ** 2)), r, alpha, beta


def calc_metrics(sim, obs, weights=None):
    ok = np.isfinite(sim) & np.isfinite(obs)
    n = int(np.sum(ok))
    if n < 3:
        return {
            "N": n, "KGE": np.nan, "r": np.nan, "alpha": np.nan, "beta": np.nan,
            "NSE": np.nan, "RMSE": np.nan, "PBIAS": np.nan, "Qobs_mean": np.nan, "Qsim_mean": np.nan,
        }
    s, o = sim[ok], obs[ok]
    kge, r, alpha, beta = kge_2009(s, o)
    denom = float(np.sum((o - np.mean(o)) ** 2))
    nse = float(1.0 - np.sum((s - o) ** 2) / denom) if denom > 1e-12 else np.nan
    rmse = float(np.sqrt(np.mean((s - o) ** 2)))
    if weights is not None:
        w = weights[ok]
        vo, vs = float(np.sum(o * w)), float(np.sum(s * w))
        pb = (vs - vo) / vo * 100.0 if vo > 1e-12 else np.nan
        qo, qs = vo / float(np.sum(w)), vs / float(np.sum(w))
    else:
        pb = float((np.sum(s) - np.sum(o)) / np.sum(o) * 100.0) if np.sum(o) > 1e-12 else np.nan
        qo, qs = float(np.mean(o)), float(np.mean(s))
    return {
        "N": n, "KGE": kge, "r": r, "alpha": alpha, "beta": beta,
        "NSE": nse, "RMSE": rmse, "PBIAS": pb, "Qobs_mean": qo, "Qsim_mean": qs,
    }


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


def scheme_roots(scheme: str, pilot_2018: bool = False, paths: EvalPaths | None = None) -> list[str]:
    p = paths or load_paths()
    if pilot_2018:
        exp = {
            "SIMGM": "OL_R1_SIMGM",
            "SIMTOP": "OL_R2_SIMTOP",
            "SCHAAKE96": "OL_R3_SCHAAKE96",
            "BATS": "OL_R4_BATS",
        }[scheme]
        r = str(p.input_key("pilot_2018_schemes_root") / exp)
        return [f"{r}/output", f"{r}/restarts"]
    if scheme == "SIMGM":
        sp = str(p.input_key("simgm_spinup"))
        pr = str(p.input_key("simgm_2016_2020"))
        return [f"{sp}/output/2015", f"{sp}/restarts", f"{pr}/output", f"{pr}/restarts"]
    ref_root = str(p.input_key("multiyear_schemes_root"))
    s = {"SIMTOP": "R2_SIMTOP", "SCHAAKE96": "R3_SCHAAKE96", "BATS": "R4_BATS"}[scheme]
    return [
        f"{ref_root}/SPINUP_{s}_2005_2015/output/2015",
        f"{ref_root}/SPINUP_{s}_2005_2015/restarts",
        f"{ref_root}/OPL_{s}_2016_2020/output",
        f"{ref_root}/OPL_{s}_2016_2020/restarts",
    ]


def index_files(scheme: str, pilot_2018: bool = False, paths: EvalPaths | None = None):
    hist, rst = {}, {}
    for r in scheme_roots(scheme, pilot_2018=pilot_2018, paths=paths):
        for f in glob.glob(os.path.join(r, "**", "LIS_HIST_*.d01.nc"), recursive=True):
            m = re.search(r"LIS_HIST_(\d{8})", f)
            if m:
                hist.setdefault(m.group(1), f)
        for f in glob.glob(os.path.join(r, "**", "LIS_RST_NOAHMP401_*0000.d01.nc"), recursive=True):
            m = re.search(r"RST_NOAHMP401_(\d{8})", f)
            if m:
                rst.setdefault(m.group(1), f)
    return hist, rst


def rst_state(fp: str) -> dict[str, np.ndarray]:
    with nc.Dataset(fp) as ds:
        smc = np.asarray(ds["SMC"][:], dtype=np.float64)
        d = {
            "SMC": smc,
            "SNEQV": np.asarray(ds["SNEQV"][:], dtype=np.float64),
            "CANWAT": np.asarray(ds["CANWAT"][:], dtype=np.float64),
            "WA": np.asarray(ds["WA"][:], dtype=np.float64),
            "WT": np.asarray(ds["WT"][:], dtype=np.float64),
            "ZWT": np.asarray(ds["ZWT"][:], dtype=np.float64),
            "LAI": np.asarray(ds["LAI"][:], dtype=np.float64),
        }
    return d
