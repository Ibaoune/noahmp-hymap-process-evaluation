#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Seasonal and basin-aggregated surface fluxes for sensitivity configurations.

Description:
    Extracts cos(lat)-weighted seasonal (DJF/MAM/JJA/SON), annual (2016-2020),
    dry-year (2017/2019/2020), and precipitation-intensity indicators over D8
    catchment masks and the NorthMor domain for five sensitivity configurations.
Inputs:
    Configs keys: lis_input, ldt_hymap, multiyear_schemes_root,
    sensitivity_era5_root, sensitivity_slope_root (via configs/paths.yaml).
Outputs:
    results/sensitivity/summary/tables/sensitivity_seasonal_and_basin_fluxes.csv.
Usage:
    python scripts/16_sensitivity_seasonal_basin_fluxes.py [--out-csv PATH]
Dependencies:
    NumPy, pandas, netCDF4; internal modules noahmp_hymap_eval.{paths,grid}.
Provenance:
    Adapted from the NoahMP_Morocco simulation repository
    (tag hydro-eval-sims-v1). See docs/NAMING_MAP.md.
Author:
    M. El Aabaribaoune (@um6p)
Created: 2026-12-08    Last modified: 2026-12-10
"""

import argparse
import os
import sys
import numpy as np
import pandas as pd
import netCDF4 as nc

import sys as _sys
from pathlib import Path as _Path
_sys.path.insert(0, str(_Path(__file__).resolve().parents[1] / 'src'))
from noahmp_hymap_eval.paths import load_paths as _load_eval_paths  # noqa: E402
_PATHS = _load_eval_paths()
BASE = str(_PATHS.noahmp_root)
LIS_INPUT = str(_PATHS.input_key("lis_input"))
LDT_H = str(_PATHS.input_key("ldt_hymap"))
MULTIYEAR_ROOT = str(_PATHS.input_key("multiyear_schemes_root"))
SENS_ERA5_ROOT = str(_PATHS.input_key("sensitivity_era5_root"))
SENS_SLOPE_ROOT = str(_PATHS.input_key("sensitivity_slope_root"))
DEFAULT_OUT = str(_PATHS.out_key("sensitivity", "summary/tables", mkdir=True) / "sensitivity_seasonal_and_basin_fluxes.csv")

from noahmp_hymap_eval.grid import build_d8_mask  # noqa: E402


def main():
    ap = argparse.ArgumentParser(description="Extrait sensitivity_seasonal_and_basin_fluxes.csv (flux pondérés cos(lat)).")
    ap.add_argument("--out-csv", default=DEFAULT_OUT, help="Chemin CSV de sortie.")
    args = ap.parse_args()

    with nc.Dataset(LDT_H) as dh:
        fv = [v for v in dh.variables if "dir" in v.lower() or "next" in v.lower()]
        print("dir vars:", fv)
        vx = [v for v in fv if v.endswith("_x") or v.endswith("x")][0]
        vy = [v for v in fv if v.endswith("_y") or v.endswith("y")][0]
        fdx = np.asarray(dh[vx][:].filled(-9999), dtype=int)
        fdy = np.asarray(dh[vy][:].filled(-9999), dtype=int)
        hmask = np.asarray(dh["HYMAP_basin_mask"][:].filled(0), dtype=int) > 0

    with nc.Dataset(LIS_INPUT) as dl:
        land = dl["LANDMASK"][:].astype(float) > 0.5
        lat_l = dl["lat"][:, 0].astype(np.float64)
    w2d = np.cos(np.deg2rad(lat_l))[:, None] * np.ones((1, land.shape[1]))

    def to_lsm(r_out, c_out):
        mh = build_d8_mask(fdx, fdy, hmask, r_out, c_out)
        m = np.zeros(land.shape, dtype=bool)
        m[:-1, :-1] |= mh
        return m & land

    m_lc = to_lsm(75, 71)
    m_sj = to_lsm(71, 71)
    m_az = to_lsm(75, 108)
    m_at = to_lsm(74, 108)
    m_pm = to_lsm(72, 109)
    m_dh = to_lsm(75, 112)
    masks = {
        "NorthMor_all": land,
        "Lalla_Chafia": m_lc,
        "Sidi_Jabeur": m_sj,
        "Bouregreg_LC_SJ": m_lc | m_sj,
        "Azzaba": m_az,
        "Ain_Timedrine": m_at,
        "Pont_de_Mdez": m_pm,
        "Dar_El_Hamra": m_dh,
        "Haut_Sebou_union": m_az | m_at | m_pm | m_dh,
    }
    print("Mask pixels:", {k: int(v.sum()) for k, v in masks.items()}, flush=True)

    configs = [
        ("R4_BATS_IMERG_ref",      f"{MULTIYEAR_ROOT}/OPL_R4_BATS_2016_2020/output"),
        ("R4_BATS_ERA5",           f"{SENS_ERA5_ROOT}/R4_BATS_ERA5/output"),
        ("R3_SCHAAKE96_IMERG_ref", f"{MULTIYEAR_ROOT}/OPL_R3_SCHAAKE96_2016_2020/output"),
        ("R3_SCHAAKE96_ERA5",      f"{SENS_ERA5_ROOT}/R3_SCHAAKE96_ERA5/output"),
        ("R3_SCHAAKE96_SLOPE035",  f"{SENS_SLOPE_ROOT}/R3_SCHAAKE96_SLOPE035/output"),
    ]
    seasons = {
        12: "DJF", 1: "DJF", 2: "DJF",
        3: "MAM", 4: "MAM", 5: "MAM",
        6: "JJA", 7: "JJA", 8: "JJA",
        9: "SON", 10: "SON", 11: "SON",
    }
    dates = pd.date_range("2016-01-01", "2020-12-31", freq="D")
    rows = []
    for cfg, root in configs:
        acc = {
            (z, s): {
                k: 0.0 for k in [
                    "n", "P", "Rain", "Snow", "ET", "TVeg", "ESoil", "ECanop",
                    "Qs", "Qsb", "SM1", "SM4", "LAI",
                    "wd_0p1", "wd_1", "wd_10", "wd_20", "p_ge10",
                ]
            }
            for z in masks
            for s in ["ANNUAL", "DJF", "MAM", "JJA", "SON", "2016", "2017", "2018", "2019", "2020", "DryYrs_17_19_20"]
        }
        for d in dates:
            nd = d + pd.Timedelta(days=1)
            fp = f"{root}/{d.year}/SURFACEMODEL/{nd:%Y%m}/LIS_HIST_{nd:%Y%m%d}0000.d01.nc"
            kt_list = ["ANNUAL", seasons[d.month], str(d.year)] + (
                ["DryYrs_17_19_20"] if d.year in (2017, 2019, 2020) else []
            )
            with nc.Dataset(fp) as ds:
                rn = np.squeeze(ds["Rainf_tavg"][:].filled(0.0)) * 86400.0
                sn = np.squeeze(ds["Snowf_tavg"][:].filled(0.0)) * 86400.0
                pr = rn + sn
                ev = np.squeeze(ds["Evap_tavg"][:].filled(0.0)) * 86400.0
                tv = np.squeeze(ds["TVeg_tavg"][:].filled(0.0)) * 86400.0
                es = np.squeeze(ds["ESoil_tavg"][:].filled(0.0)) * 86400.0
                ec = np.squeeze(ds["ECanop_tavg"][:].filled(0.0)) * 86400.0
                qs = np.squeeze(ds["Qs_tavg"][:].filled(0.0)) * 86400.0
                qb = np.squeeze(ds["Qsb_tavg"][:].filled(0.0)) * 86400.0
                sm = ds["SoilMoist_tavg"][:].filled(np.nan)
                sm1 = np.squeeze(sm[0])
                sm4 = np.squeeze(sm[3])
                lai = np.squeeze(ds["LAI_tavg"][:].filled(np.nan))
            for z, mk in masks.items():
                wz = w2d[mk]
                ws = float(wz.sum())
                pz = pr[mk]
                vals = (
                    float((pz * wz).sum() / ws), float((rn[mk] * wz).sum() / ws), float((sn[mk] * wz).sum() / ws),
                    float((ev[mk] * wz).sum() / ws), float((tv[mk] * wz).sum() / ws), float((es[mk] * wz).sum() / ws),
                    float((ec[mk] * wz).sum() / ws), float((qs[mk] * wz).sum() / ws), float((qb[mk] * wz).sum() / ws),
                    float((sm1[mk] * wz).sum() / ws), float((sm4[mk] * wz).sum() / ws), float((lai[mk] * wz).sum() / ws),
                    float(((pz >= 0.1) * wz).sum() / ws), float(((pz >= 1.0) * wz).sum() / ws),
                    float(((pz >= 10.0) * wz).sum() / ws), float(((pz >= 20.0) * wz).sum() / ws),
                    float((np.where(pz >= 10.0, pz, 0.0) * wz).sum() / ws),
                )
                for kt in kt_list:
                    a = acc[(z, kt)]
                    a["n"] += 1
                    a["P"] += vals[0]; a["Rain"] += vals[1]; a["Snow"] += vals[2]
                    a["ET"] += vals[3]; a["TVeg"] += vals[4]; a["ESoil"] += vals[5]; a["ECanop"] += vals[6]
                    a["Qs"] += vals[7]; a["Qsb"] += vals[8]
                    a["SM1"] += vals[9]; a["SM4"] += vals[10]; a["LAI"] += vals[11]
                    a["wd_0p1"] += vals[12]; a["wd_1"] += vals[13]; a["wd_10"] += vals[14]; a["wd_20"] += vals[15]
                    a["p_ge10"] += vals[16]
        for (z, kt), a in acc.items():
            ny = 5.0 if kt in ("ANNUAL", "DJF", "MAM", "JJA", "SON") else (3.0 if kt == "DryYrs_17_19_20" else 1.0)
            n = a["n"]
            qt = (a["Qs"] + a["Qsb"]) / ny
            rows.append(dict(
                config=cfg, zone=z, period=kt, n_days=int(n),
                P_mm=round(a["P"] / ny, 2), Rain_mm=round(a["Rain"] / ny, 2), Snow_mm=round(a["Snow"] / ny, 2),
                ET_mm=round(a["ET"] / ny, 2), TVeg_mm=round(a["TVeg"] / ny, 2), ESoil_mm=round(a["ESoil"] / ny, 2),
                ECanop_mm=round(a["ECanop"] / ny, 2), Qs_mm=round(a["Qs"] / ny, 2), Qsb_mm=round(a["Qsb"] / ny, 2),
                Qtot_mm=round(qt, 2), Qsb_frac=round((a["Qsb"] / ny) / max(qt, 1e-9), 4),
                SM1=round(a["SM1"] / n, 5), SM4=round(a["SM4"] / n, 5), LAI=round(a["LAI"] / n, 4),
                wd_ge0p1_yr=round(a["wd_0p1"] / ny, 1), wd_ge1_yr=round(a["wd_1"] / ny, 1),
                wd_ge10_yr=round(a["wd_10"] / ny, 1), wd_ge20_yr=round(a["wd_20"] / ny, 1),
                share_P_ge10_pct=round(a["p_ge10"] / max(a["P"], 1e-9) * 100.0, 1),
            ))
        print(f"[OK] {cfg}", flush=True)

    os.makedirs(os.path.dirname(args.out_csv), exist_ok=True)
    df = pd.DataFrame(rows)
    df.to_csv(args.out_csv, index=False)
    print(f"SAVED {len(df)} rows -> {args.out_csv}")


if __name__ == "__main__":
    main()
