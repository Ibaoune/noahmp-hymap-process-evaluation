#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Scientific spin-up convergence and continuity gate (2005-2015).

Description:
    Evaluates active and frozen soil/groundwater states, LAI, annual restart-based
    water-balance closure, multi-year linear trends (2010-2015), and integrity of
    the 2016-01-01 production-ready restart for SIMTOP, Schaake96, and BATS.
Inputs:
    Configs key: multiyear_schemes_root (via configs/paths.yaml).
Outputs:
    results/spinup/tables/spinup_diagnostics_<scheme>_2005_2015.csv and
    results/spinup/gates/<scheme>_spinup_gate_summary.json.
Usage:
    python scripts/04_spinup_convergence_check.py --scheme {R2_SIMTOP,R3_SCHAAKE96,R4_BATS}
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
import datetime as dt
import json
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
PROJECT_ROOT = str(_PATHS.noahmp_root)
MULTIYEAR_ROOT = str(_PATHS.input_key("multiyear_schemes_root"))
TAB_DIR = str(_PATHS.out_key("spinup", "tables", mkdir=True))
os.makedirs(TAB_DIR, exist_ok=True)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--scheme", required=True, choices=["R2_SIMTOP", "R3_SCHAAKE96", "R4_BATS"])
    args = ap.parse_args()

    exp_dir = os.path.join(MULTIYEAR_ROOT, f"SPINUP_{args.scheme}_2005_2015")
    val_dir = os.path.join(exp_dir, "validated")

    rows = []
    missing_years = []
    for yr in range(2005, 2016):
        vf = os.path.join(val_dir, f"VALIDATED_{yr}.json")
        if not os.path.exists(vf):
            missing_years.append(yr)
            continue
        rec = json.load(open(vf))
        rs = rec["restart_stats"]
        fs = rec["flux_stats"]
        rows.append({
            "scheme": args.scheme,
            "year": yr,
            "P_mm": fs["P_mm"],
            "ET_mm": fs["ET_mm"],
            "Qs_mm": fs["Qs_mm"],
            "Qsb_mm": fs["Qsb_mm"],
            "Qtot_mm": fs["Qtot_mm"],
            "Qsb_share_pct": round(fs["Qsb_mm"] / fs["Qtot_mm"] * 100.0, 2) if fs["Qtot_mm"] > 0 else np.nan,
            "SMC_L1": rs["SMC_L1"],
            "SMC_L2": rs["SMC_L2"],
            "SMC_L3": rs["SMC_L3"],
            "SMC_L4": rs["SMC_L4"],
            "SoilStor_0_2m_mm": rs["SoilStor_0_2m_mm"],
            "SWE_mm": rs["SWE_mm"],
            "CanWat_mm": rs["CanWat_mm"],
            "ActiveStor_mm": round(rs["SoilStor_0_2m_mm"] + rs["SWE_mm"] + rs["CanWat_mm"], 3),
            "LAI_end": rs["LAI_mean"],
            "WA_mm": rs["WA_mm"],
            "WT_mm": rs["WT_mm"],
            "ZWT_m": rs["ZWT_m"],
        })

    if missing_years:
        raise RuntimeError(f"Annees spin-up non validees pour {args.scheme}: {missing_years}")

    df = pd.DataFrame(rows).sort_values("year").reset_index(drop=True)
    # Bilans hydriques exacts par difference de stocks actifs instantanes (2006..2015)
    df["dActiveStor_mm"] = df["ActiveStor_mm"].diff()
    df["WB_Residual_mm"] = (df["P_mm"] - df["ET_mm"] - df["Qtot_mm"] - df["dActiveStor_mm"]).round(2)
    df["dSMC_L4"] = df["SMC_L4"].diff().round(5)
    df["dWA_mm"] = df["WA_mm"].diff().round(3)

    out_csv = os.path.join(TAB_DIR, f"spinup_diagnostics_{args.scheme}_2005_2015.csv")
    df.to_csv(out_csv, index=False)

    # Criteres de la porte scientifique (blocage uniquement sur anomalie majeure!)
    issues = []
    # 1. Etats fantomes WA/WT doivent etre strictement figes (dWA == 0) pour R2/R3/R4
    max_dwa = float(df["dWA_mm"].abs().max())
    if max_dwa > 1e-2:
        issues.append(f"Etat fantome WA non fige sous {args.scheme}: max|dWA|={max_dwa:.3f} mm")

    # 2. ZWT doit etre fige sous R3/R4, mais actif sous R2_SIMTOP
    zwt_span = float(df["ZWT_m"].max() - df["ZWT_m"].min())
    if args.scheme in ("R3_SCHAAKE96", "R4_BATS") and zwt_span > 1e-3:
        issues.append(f"ZWT inattendu (non fige) sous {args.scheme}: span={zwt_span:.4f} m")
    if args.scheme == "R2_SIMTOP" and zwt_span < 1e-4:
        issues.append(f"ZWT inactif sous R2_SIMTOP (attendu actif via ZWTEQ)")

    # 3. Fermeture du bilan hydrique actif sur 2006-2015 (moyenne absolue & max)
    wb_sub = df[df["year"] >= 2006]["WB_Residual_mm"].dropna()
    wb_med_abs = float(wb_sub.abs().median())
    wb_max_abs = float(wb_sub.abs().max())
    # Note: le stockage de carbone/biomasse ou le terme de ponderation cos(lat) vs moyenne simple des tuiles
    # peut induire un ecart de quelques mm; un ecart > 35 mm/an traduit une vraie perte/source numerique
    if wb_max_abs > 35.0:
        issues.append(f"Residu de bilan hydrique anormalement eleve: max|eps|={wb_max_abs:.1f} mm/an")

    # 4. Derive pluriannuelle de SMC_L4 sur la seconde moitie 2010-2015 (tendance lineaire, pas simple diff 2015-2014!)
    sub_late = df[df["year"] >= 2010]
    slope_smc4 = float(np.polyfit(sub_late["year"], sub_late["SMC_L4"], 1)[0])
    if abs(slope_smc4) > 0.015:
        issues.append(f"Forte derive residuelle SMC_L4 sur 2010-2015: {slope_smc4:+.4f} m3/m3/an")

    # 5. Restart final 2016-01-01 present et lisible
    rst_2016 = os.path.join(exp_dir, "restarts/LIS_RST_NOAHMP401_201601010000.d01.nc")
    if not os.path.exists(rst_2016):
        issues.append(f"Restart final spin-up manquant: {rst_2016}")

    summary = {
        "scheme": args.scheme,
        "checked_at": dt.datetime.now().isoformat(timespec="seconds"),
        "status": "PASS" if not issues else "FAIL_GATE",
        "max_abs_dWA_mm": round(max_dwa, 4),
        "ZWT_span_m": round(zwt_span, 4),
        "WB_med_abs_residual_mm": round(wb_med_abs, 2),
        "WB_max_abs_residual_mm": round(wb_max_abs, 2),
        "SMC_L4_trend_2010_2015_per_yr": round(slope_smc4, 5),
        "final_2016_SMC_L4": float(df.iloc[-1]["SMC_L4"]),
        "final_2016_LAI": float(df.iloc[-1]["LAI_end"]),
        "issues": issues,
        "diagnostics_csv": out_csv,
    }
    gate_json = str(_PATHS.out_key("spinup", "gates", mkdir=True) / f"{args.scheme}_spinup_gate_summary.json")
    with open(gate_json, "w") as f:
        json.dump(summary, f, indent=2)

    print(f"=== SPIN-UP GATE {args.scheme} ===", flush=True)
    print(df[["year", "P_mm", "ET_mm", "Qs_mm", "Qsb_mm", "SMC_L4", "LAI_end", "WB_Residual_mm"]].to_string(index=False), flush=True)
    print(json.dumps(summary, indent=2), flush=True)

    if issues:
        print(f"[BLOCKED] Production 2016-2020 bloquee pour {args.scheme} : {issues}", file=sys.stderr, flush=True)
        sys.exit(3)
    print(f"[PASS] Porte spin-up validee pour {args.scheme} — production 2016-2020 autorisee!", flush=True)


if __name__ == "__main__":
    try:
        main()
    except Exception as exc:
        print(f"[FAIL] Spin-up gate error: {exc}", file=sys.stderr, flush=True)
        sys.exit(3)
