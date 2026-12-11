#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Seasonal Upper Sebou streamflow PBIAS (Oct-May vs. JJAS) for sensitivity runs.

Description:
    Computes wet-season (Oct-May) and dry-season (JJAS) streamflow PBIAS across
    the four core Upper Sebou stations (2016-2020, HyMAP-2 L0) for ERA5 forcing
    and Schaake96 SLOPE=0.35 sensitivity configurations.
Inputs:
    Configs keys: obs_monthly_csv, sensitivity_routing (via configs/paths.yaml).
Outputs:
    results/sensitivity/summary/tables/sensitivity_sebou_seasonal_pbias.csv
    (via --out-pbias-csv; aggregate PBIAS only, no observed discharge columns).
Usage:
    python scripts/17_sensitivity_sebou_seasonal_streamflow.py --out-pbias-csv PATH
Dependencies:
    NumPy, pandas, netCDF4; internal module noahmp_hymap_eval.paths.
Provenance:
    Adapted from the NoahMP_Morocco simulation repository
    (tag hydro-eval-sims-v1). See docs/NAMING_MAP.md.
Author:
    M. El Aabaribaoune (@um6p)
Created: 2026-12-08    Last modified: 2026-12-10
"""

import argparse
import os
import numpy as np
import pandas as pd
import netCDF4 as nc

import sys as _sys
from pathlib import Path as _Path
_sys.path.insert(0, str(_Path(__file__).resolve().parents[1] / 'src'))
from noahmp_hymap_eval.paths import load_paths as _load_eval_paths  # noqa: E402
_PATHS = _load_eval_paths()
BASE = str(_PATHS.noahmp_root)
OBS_M_CSV = str(_PATHS.obs("obs_monthly.csv"))

STATIONS_SEBOU_CORE = [
    ("azzaba", 75, 108),
    ("ain_timedrine", 74, 108),
    ("dar_el_hamra", 75, 112),
    ("pont_de_mdez", 72, 109),
]

ROUTING_ROOTS = {k: str(_PATHS.inp(v) / "ROUTING") for k, v in _PATHS.sim_run("sensitivity_routing").items()}


def main():
    ap = argparse.ArgumentParser(description="Statistiques saisonnières Oct–Mai vs JJAS du Haut-Sebou (2016–2020).")
    ap.add_argument("--out-pbias-csv", default="", help="Chemin CSV optionnel (PBIAS agrégés uniquement, sans Qobs).")
    ap.add_argument("--out-internal-csv", default="", help="Chemin CSV optionnel interne (inclut Qobs_mean saisonnier).")
    args = ap.parse_args()

    obs_m = pd.read_csv(OBS_M_CSV)
    obs_m = obs_m[(obs_m["annee"] >= 2016) & (obs_m["annee"] <= 2020)].copy()

    dates = pd.date_range("2016-01-01", "2020-12-31", freq="D")
    sim_d = {k: {s[0]: np.empty(len(dates)) for s in STATIONS_SEBOU_CORE} for k in ROUTING_ROOTS}
    for k, rdir in ROUTING_ROOTS.items():
        for i, d in enumerate(dates):
            nd = d + pd.Timedelta(days=1)
            fp = f"{rdir}/{nd:%Y%m}/LIS_HIST_{nd:%Y%m%d}0000.d01.nc"
            with nc.Dataset(fp) as ds:
                sf = np.squeeze(ds["Streamflow_tavg"][:].filled(np.nan))
                for sid, r, c in STATIONS_SEBOU_CORE:
                    sim_d[k][sid][i] = float(sf[r, c])

    print("=== HAUT-SEBOU SEASONAL PBIAS (%) & MEAN Q (m3/s) : Oct-May (Wet) vs JJAS (Summer Low-Flow) ===")
    rows_pub, rows_int = [], []
    for sid, _, _ in STATIONS_SEBOU_CORE:
        om = obs_m[obs_m["station_id"] == sid].dropna(subset=["q_m3s"])
        df = pd.DataFrame({"annee": dates.year, "mois": dates.month, **{k: sim_d[k][sid] for k in ROUTING_ROOTS}})
        sm = df.groupby(["annee", "mois"], as_index=False).mean()
        m = om.merge(sm, on=["annee", "mois"])
        for tag, cond in [("Oct-May", ~m["mois"].isin([6, 7, 8, 9])), ("JJAS", m["mois"].isin([6, 7, 8, 9]))]:
            s = m[cond]
            qo = float(s["q_m3s"].mean())
            parts = []
            for k in ROUTING_ROOTS:
                qs = float(s[k].mean())
                pb = (qs / qo - 1.0) * 100.0
                parts.append(f"{k}={qs:.2f} ({pb:+.1f}%)")
                rows_pub.append(dict(station_id=sid, season=tag, n_months=int(len(s)), config=k,
                                     PBIAS_pct=round(pb, 2)))
                rows_int.append(dict(station_id=sid, season=tag, n_months=int(len(s)), config=k,
                                     Qobs_mean_m3s=round(qo, 4), Qsim_mean_m3s=round(qs, 4), PBIAS_pct=round(pb, 2)))
            print(f"  {sid:14s} {tag:7s} (n={len(s):2d}) Qobs={qo:5.2f} | " + " | ".join(parts))

    if args.out_pbias_csv:
        os.makedirs(os.path.dirname(args.out_pbias_csv), exist_ok=True)
        pd.DataFrame(rows_pub).to_csv(args.out_pbias_csv, index=False)
        print(f"[SAVED shareable] {args.out_pbias_csv}")
    if args.out_internal_csv:
        os.makedirs(os.path.dirname(args.out_internal_csv), exist_ok=True)
        pd.DataFrame(rows_int).to_csv(args.out_internal_csv, index=False)
        print(f"[SAVED internal]  {args.out_internal_csv}")


if __name__ == "__main__":
    main()
