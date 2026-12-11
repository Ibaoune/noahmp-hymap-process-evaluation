#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Targeted subsurface drainage sensitivity evaluation: Schaake96 SLOPE=0.35 vs. 0.10.

Description:
    Evaluates the causal drainage-slope sensitivity run (SLOPE=0.35) against the
    default Schaake96 (SLOPE=0.10) and secondary BATS comparator under HyMAP-2 L0
    routing across deep-soil relaxation, fluxes, streamflow, and recessions.
Inputs:
    Configs keys: multiyear_schemes_root, sensitivity_slope_root, routing_output,
    four_schemes_routing_2016_2020, sensitivity_slope_routing_prefix, and
    reference windows from scripts/11_streamflow_process_metrics.py.
Outputs:
    results/sensitivity/drainage_slope/*.csv (8 tables).
Usage:
    python scripts/15_sensitivity_drainage_slope_schaake96.py [--start-year 2013] [--end-year 2020]
Dependencies:
    pandas; internal modules noahmp_hymap_eval.{paths,sensitivity_common}.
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
import pandas as pd

import sys as _sys
from pathlib import Path as _Path
_sys.path.insert(0, str(_Path(__file__).resolve().parents[1] / 'src'))
from noahmp_hymap_eval.paths import load_paths as _load_eval_paths  # noqa: E402
_PATHS = _load_eval_paths()
from noahmp_hymap_eval.sensitivity_common import (  # noqa: E402
    BASE, MULTIYEAR_ROOT, ROUTING_ROOT, SEBOU_CORE_IDS,
    extract_surface_annual, extract_restart_trajectory,
    extract_routing_10st, load_obs,
    eval_hydrometry_10st, eval_lowflows, eval_floods_ext, eval_recessions,
)

SENS_SLOPE_ROOT = str(_PATHS.input_key("sensitivity_slope_root"))
ROUTING_MAP = _PATHS.sim_run("four_schemes_routing_2016_2020")
SLOPE_ROUT_PREFIX = _PATHS.sim_run("sensitivity_slope_routing_prefix")
TAG = "R3_SCHAAKE96_SLOPE035"


def ref_scheme_dirs(scheme):
    return (
        [f"{MULTIYEAR_ROOT}/SPINUP_{scheme}_2005_2015/output", f"{MULTIYEAR_ROOT}/OPL_{scheme}_2016_2020/output"],
        [f"{MULTIYEAR_ROOT}/SPINUP_{scheme}_2005_2015/restarts", f"{MULTIYEAR_ROOT}/OPL_{scheme}_2016_2020/restarts"],
    )


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--start-year", type=int, default=2013)
    ap.add_argument("--end-year", type=int, default=2020)
    ap.add_argument("--out-dir", default=str(_PATHS.out_key("sensitivity", "drainage_slope", mkdir=True)))
    args = ap.parse_args()

    os.makedirs(args.out_dir, exist_ok=True)
    years_all = list(range(args.start_year, args.end_year + 1))
    jan1_years = list(range(args.start_year, args.end_year + 2))
    obs_d, obs_m = load_obs()

    o_r3, r_r3 = ref_scheme_dirs("R3_SCHAAKE96")
    o_r4, r_r4 = ref_scheme_dirs("R4_BATS")
    exp = f"{SENS_SLOPE_ROOT}/{TAG}"

    configs = [
        dict(label="R3_SLOPE010_ref", out_roots=o_r3, rst_dirs=r_r3, rout_dir=f"{ROUTING_ROOT}/{ROUTING_MAP['HYMAP2L0']['SCHAAKE96']}"),
        dict(label="R3_SLOPE035", out_roots=[f"{exp}/output"],
             rst_dirs=[f"{exp}/restarts"],
             init_year=2013,
             init_rst_dir=f"{MULTIYEAR_ROOT}/SPINUP_R3_SCHAAKE96_2005_2015/restarts",
             rout_dir=f"{SENS_SLOPE_ROOT}/routing/output/{SLOPE_ROUT_PREFIX}_{TAG}"),
        dict(label="R4_BATS_ref", out_roots=o_r4, rst_dirs=r_r4, rout_dir=f"{ROUTING_ROOT}/{ROUTING_MAP['HYMAP2L0']['BATS']}"),
    ]

    surf_list, rst_list, hyd_list, lf_list, fl_list, rd_list, rs_list = [], [], [], [], [], [], []
    for cfg in configs:
        lb = cfg["label"]
        print(f"[SLOPE SENSITIVITY EVAL] Traitement {lb}...", flush=True)
        surf_list.append(extract_surface_annual(
            lb, cfg["out_roots"], cfg["rst_dirs"], years_all,
            init_year=cfg.get("init_year"), init_rst_dir=cfg.get("init_rst_dir"),
        ))
        rst_list.append(extract_restart_trajectory(
            lb, cfg["rst_dirs"], jan1_years,
            init_year=cfg.get("init_year"), init_rst_dir=cfg.get("init_rst_dir"),
        ))
        dates, qsim = extract_routing_10st(cfg["rout_dir"])
        hyd_list.append(eval_hydrometry_10st(lb, dates, qsim, obs_d, obs_m))
        lf_list.append(eval_lowflows(lb, dates, qsim, obs_d))
        fl_list.append(eval_floods_ext(lb, dates, qsim, obs_d))
        rd, rs = eval_recessions(lb, dates, qsim)
        rd_list.append(rd)
        rs_list.append(rs)

    df_surf = pd.concat(surf_list, ignore_index=True)
    df_rst = pd.concat(rst_list, ignore_index=True)
    df_hyd = pd.concat(hyd_list, ignore_index=True)
    df_lf = pd.concat(lf_list, ignore_index=True)
    df_fl = pd.concat(fl_list, ignore_index=True)
    df_rd = pd.concat(rd_list, ignore_index=True)
    df_rs = pd.concat(rs_list, ignore_index=True)

    df_surf.to_csv(f"{args.out_dir}/slope035_surface_annual.csv", index=False)
    df_rst.to_csv(f"{args.out_dir}/slope035_restarts_relaxation_2013_2021.csv", index=False)
    df_hyd.to_csv(f"{args.out_dir}/slope035_streamflow_ten_stations.csv", index=False)
    df_lf.to_csv(f"{args.out_dir}/slope035_lowflows_daily.csv", index=False)
    df_fl.to_csv(f"{args.out_dir}/slope035_floods_extended_nonoverlap.csv", index=False)
    df_rd.to_csv(f"{args.out_dir}/slope035_recessions_detail.csv", index=False)
    df_rs.to_csv(f"{args.out_dir}/slope035_recessions_summary.csv", index=False)

    # Synthese compromis Sebou / Bouregreg / annees seches / recessions
    sum_rows = []
    for p in ["ALL_2016_2020", "No2018_4yrs", "WetYr_2018", "DryYrs_17_19_20"]:
        for grp, ids in [
            ("Lalla_Chafia", {"b_l_chafia"}),
            ("Sidi_Jabeur", {"b_s_jabeur"}),
            ("Haut_Sebou_4core", SEBOU_CORE_IDS),
        ]:
            row = {"period": p, "zone": grp}
            for lb in ["R3_SLOPE010_ref", "R3_SLOPE035", "R4_BATS_ref"]:
                sub = df_hyd[(df_hyd["config"] == lb) & (df_hyd["period"] == p) & (df_hyd["station_id"].isin(ids))]
                row[f"KGE_{lb}"] = round(float(sub["KGE"].mean()), 4)
                row[f"PBIAS_{lb}"] = round(float(sub["PBIAS_pct"].mean()), 2)
            row["dKGE_035_minus_010"] = round(row["KGE_R3_SLOPE035"] - row["KGE_R3_SLOPE010_ref"], 4)
            row["dPBIAS_035_minus_010_pp"] = round(row["PBIAS_R3_SLOPE035"] - row["PBIAS_R3_SLOPE010_ref"], 2)
            sum_rows.append(row)
    pd.DataFrame(sum_rows).to_csv(f"{args.out_dir}/slope035_vs_default_summary.csv", index=False)
    print(f"[SLOPE SENSITIVITY EVAL OK] 8 tables ecrites dans {args.out_dir}", flush=True)


if __name__ == "__main__":
    main()
