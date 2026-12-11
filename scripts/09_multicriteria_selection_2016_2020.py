#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Multi-year strict Pareto selection across four schemes and two routers (2016-2020).

Description:
    Assembles the 2016-2020 multi-criteria performance matrix (streamflow, JJAS
    low-flow MAE, recessions, GLEAM ET, SMAP soil moisture, water-balance closure)
    and evaluates strict Pareto dominance without arbitrary weighting.
Inputs:
    Upstream tables in results/four_schemes/tables/ produced by scripts 07 and 08.
Outputs:
    results/multicriteria/tables/{multicriteria_matrix_2016_2020,
    pareto_dominance_2016_2020}.csv.
Usage:
    python scripts/09_multicriteria_selection_2016_2020.py [--pilot-2018]
Dependencies:
    NumPy, pandas; internal module noahmp_hymap_eval.paths.
Provenance:
    Adapted from the NoahMP_Morocco simulation repository
    (tag hydro-eval-sims-v1). See docs/NAMING_MAP.md.
Author:
    M. El Aabaribaoune (@um6p)
Created: 2026-12-08    Last modified: 2026-12-10
"""

import argparse
import os
import warnings
warnings.filterwarnings("ignore")

import numpy as np
import pandas as pd

import sys as _sys
from pathlib import Path as _Path
_sys.path.insert(0, str(_Path(__file__).resolve().parents[1] / 'src'))
from noahmp_hymap_eval.paths import load_paths as _load_eval_paths  # noqa: E402
_PATHS = _load_eval_paths()
BASE = str(_PATHS.noahmp_root)
FOUR_SCHEMES_OUT = str(_PATHS.out_key("four_schemes"))
MC_OUT = str(_PATHS.out_key("multicriteria", "tables", mkdir=True))
os.makedirs(MC_OUT, exist_ok=True)

SCHEMES = ["SIMGM", "SIMTOP", "SCHAAKE96", "BATS"]
SEBOU_CORE = ["ain_timedrine", "azzaba", "pont_de_mdez", "dar_el_hamra"]


def pareto_strict(df_sub, crits):
    res = {}
    schs = list(df_sub.index)
    for sa in schs:
        dom_by, doms = [], []
        for sb in schs:
            if sa == sb:
                continue
            ge_all, gt_any = True, False
            le_all, lt_any = True, False
            for col, hib in crits:
                va, vb = df_sub.loc[sa, col], df_sub.loc[sb, col]
                if not (np.isfinite(va) and np.isfinite(vb)):
                    if np.isfinite(va) and not np.isfinite(vb):
                        gt_any, le_all = True, False
                    elif not np.isfinite(va) and np.isfinite(vb):
                        ge_all, lt_any = False, True
                    continue
                diff = (va - vb) if hib else (vb - va)
                if diff < -1e-9:
                    ge_all = False
                if diff > 1e-9:
                    gt_any = True
                if diff > 1e-9:
                    le_all = False
                if diff < -1e-9:
                    lt_any = True
            if ge_all and gt_any:
                doms.append(sb)
            if le_all and lt_any:
                dom_by.append(sb)
        res[sa] = (len(dom_by) == 0, ";".join(dom_by) if dom_by else "NONE", ";".join(doms) if doms else "NONE")
    return res


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--pilot-2018", action="store_true")
    args = ap.parse_args()
    tag = "pilot2018" if args.pilot_2018 else "2016_2020"
    src = os.path.join(FOUR_SCHEMES_OUT, "tables" if not args.pilot_2018 else f"tables_{tag}")

    df_hyd = pd.read_csv(os.path.join(src, f"streamflow_metrics_ten_stations_{tag}.csv"))
    df_low = pd.read_csv(os.path.join(src, f"lowflows_daily_{tag}.csv"))
    df_rec = pd.read_csv(os.path.join(src, f"recessions_paired_daily_{tag}.csv"))
    df_et = pd.read_csv(os.path.join(src, f"et_vs_gleam_common_support_{tag}.csv"))
    df_sm = pd.read_csv(os.path.join(src, f"sm_surface_vs_smap_d8_{tag}.csv"))
    df_wb = pd.read_csv(os.path.join(src, f"water_budget_four_schemes_{tag}.csv"))

    routers = sorted(df_hyd["router"].unique())
    rows = []
    for rtr in routers:
        for sch in SCHEMES:
            sub_h = df_hyd[(df_hyd["router"] == rtr) & (df_hyd["scheme"] == sch)]
            if len(sub_h) == 0:
                continue
            brg_all = sub_h[(sub_h["station_id"].isin(["b_l_chafia", "b_s_jabeur"])) & (sub_h["period"] == "ALL")]
            brg_wet = sub_h[(sub_h["station_id"].isin(["b_l_chafia", "b_s_jabeur"])) & (sub_h["period"] == "Wet_OctMay")]
            brg_dry_yrs = sub_h[(sub_h["station_id"].isin(["b_l_chafia", "b_s_jabeur"])) & (sub_h["period"] == "DryYrs_17_19_20")]
            seb_all = sub_h[(sub_h["station_id"].isin(SEBOU_CORE)) & (sub_h["period"] == "ALL")]
            low_jjas = df_low[(df_low["router"] == rtr) & (df_low["scheme"] == sch) & (df_low["period"] == "Dry_JJAS")]
            rec_s = df_rec[(df_rec["router"] == rtr) & (df_rec["scheme"] == sch)]

            et_brg = df_et[(df_et["scheme"] == sch) & (df_et["zone"].isin(["b_l_chafia", "b_s_jabeur"])) & (df_et["season"] == "Annual")]
            sm_brg = df_sm[(df_sm["scheme"] == sch) & (df_sm["zone"].isin(["b_l_chafia", "b_s_jabeur"])) & (df_sm["period"] == "ALL")]
            wb_s = df_wb[df_wb["scheme"] == sch]

            tau_ok = rec_s[rec_s["status"] == "reproduit"]["tau_ratio_med"].dropna()
            tau_err = float(np.mean(np.abs(np.log10(tau_ok)))) if len(tau_ok) > 0 else np.nan

            rows.append({
                "router": rtr, "scheme": sch, "period_tag": tag,
                "KGE_all_Bouregreg": round(float(brg_all["KGE"].mean()), 3),
                "KGE_wet_Bouregreg": round(float(brg_wet["KGE"].mean()), 3),
                "KGE_dryYrs_Bouregreg": round(float(brg_dry_yrs["KGE"].mean()), 3) if len(brg_dry_yrs) > 0 else np.nan,
                "AbsPBIAS_all_Bouregreg_pct": round(float(brg_all["PBIAS"].abs().mean()), 1),
                "AbsPBIAS_dryYrs_Bouregreg_pct": round(float(brg_dry_yrs["PBIAS"].abs().mean()), 1) if len(brg_dry_yrs) > 0 else np.nan,
                "MAE_daily_JJAS_Bouregreg_m3s": round(float(low_jjas["MAE_daily_m3s"].mean()), 3),
                "Rec_repro_rate_pct": round(float(rec_s["repro_rate_pct"].mean()), 1),
                "Rec_log10_tau_err": round(tau_err, 3) if np.isfinite(tau_err) else np.nan,
                "KGE_all_SebouCore": round(float(seb_all["KGE"].mean()), 3),
                "AbsET_bias_Bouregreg_pct": round(float(et_brg["bias_pct"].abs().mean()), 1) if len(et_brg) > 0 else np.nan,
                "SMAP_r_basin_Bouregreg": round(float(sm_brg["r_basin_mean"].mean()), 3) if len(sm_brg) > 0 else np.nan,
                "WB_max_abs_res_mm": round(float(wb_s["WB_residual_mm"].abs().max()), 2) if wb_s["WB_residual_mm"].notna().any() else np.nan,
                "Qsb_share_ann_dom_pct": round(float(wb_s["Qsb_share_annual_pct"].mean()), 1),
            })

    df_m = pd.DataFrame(rows)
    df_m.to_csv(os.path.join(MC_OUT, f"multicriteria_matrix_{tag}.csv"), index=False)

    crits = [
        ("KGE_wet_Bouregreg", True),
        ("AbsPBIAS_all_Bouregreg_pct", False),
        ("MAE_daily_JJAS_Bouregreg_m3s", False),
        ("KGE_all_SebouCore", True),
        ("AbsET_bias_Bouregreg_pct", False),
    ]
    if not args.pilot_2018:
        crits.append(("KGE_dryYrs_Bouregreg", True))

    dom_rows = []
    for rtr in routers:
        sub = df_m[df_m["router"] == rtr].set_index("scheme")
        p_all = pareto_strict(sub, crits)
        p_rec = pareto_strict(sub, crits + [("Rec_log10_tau_err", False)])
        for sch in sub.index:
            dom_rows.append({
                "router": rtr, "scheme": sch, "period_tag": tag,
                "pareto_common": p_all[sch][0], "dom_by_common": p_all[sch][1], "dominates_common": p_all[sch][2],
                "pareto_with_rec": p_rec[sch][0], "dom_by_with_rec": p_rec[sch][1],
            })
    df_d = pd.DataFrame(dom_rows)
    df_d.to_csv(os.path.join(MC_OUT, f"pareto_dominance_{tag}.csv"), index=False)
    print(df_m.to_string(index=False))
    print("\n" + df_d.to_string(index=False))
    print(f"DONE multi-criteria Pareto selection ({tag})!")


if __name__ == "__main__":
    main()
