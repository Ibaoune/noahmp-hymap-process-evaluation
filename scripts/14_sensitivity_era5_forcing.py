#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Targeted precipitation-forcing sensitivity evaluation: ERA5 hourly vs. IMERG.

Description:
    Evaluates paired ERA5 vs. IMERG simulations for BATS and Schaake96 under
    identical Noah-MP parameters and HyMAP-2 L0 routing across annual water
    budgets, restarts, 10-station streamflow, low flows, floods, and recessions.
Inputs:
    Configs keys: multiyear_schemes_root, sensitivity_era5_root, routing_output,
    four_schemes_routing_2016_2020, sensitivity_era5_routing_prefix, and
    reference windows from scripts/11_streamflow_process_metrics.py.
Outputs:
    results/sensitivity/era5_forcing/*.csv (8 tables).
Usage:
    python scripts/14_sensitivity_era5_forcing.py [--start-year 2014] [--end-year 2020]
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

SENS_ERA5_ROOT = str(_PATHS.input_key("sensitivity_era5_root"))
ROUTING_MAP = _PATHS.sim_run("four_schemes_routing_2016_2020")
ERA5_ROUT_PREFIX = _PATHS.sim_run("sensitivity_era5_routing_prefix")


def ref_scheme_dirs(scheme):
    return (
        [f"{MULTIYEAR_ROOT}/SPINUP_{scheme}_2005_2015/output", f"{MULTIYEAR_ROOT}/OPL_{scheme}_2016_2020/output"],
        [f"{MULTIYEAR_ROOT}/SPINUP_{scheme}_2005_2015/restarts", f"{MULTIYEAR_ROOT}/OPL_{scheme}_2016_2020/restarts"],
    )


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--start-year", type=int, default=2014)
    ap.add_argument("--end-year", type=int, default=2020)
    ap.add_argument("--out-dir", default=str(_PATHS.out_key("sensitivity", "era5_forcing", mkdir=True)))
    args = ap.parse_args()

    os.makedirs(args.out_dir, exist_ok=True)
    years_all = list(range(args.start_year, args.end_year + 1))
    jan1_years = list(range(args.start_year, args.end_year + 2))
    obs_d, obs_m = load_obs()

    configs = []
    for sch, short in [("R4_BATS", "BATS"), ("R3_SCHAAKE96", "SCHAAKE96")]:
        o_ref, r_ref = ref_scheme_dirs(sch)
        configs.append(dict(
            label=f"{sch}_IMERG_ref", scheme=sch, forcing="IMERG",
            out_roots=o_ref, rst_dirs=r_ref,
            rout_dir=f"{ROUTING_ROOT}/{ROUTING_MAP['HYMAP2L0'][short]}",
        ))
        exp = f"{SENS_ERA5_ROOT}/{sch}_ERA5"
        configs.append(dict(
            label=f"{sch}_ERA5", scheme=sch, forcing="ERA5_hourly",
            out_roots=[f"{exp}/output"],
            rst_dirs=[f"{exp}/restarts"],
            init_year=2014,
            init_rst_dir=f"{MULTIYEAR_ROOT}/SPINUP_{sch}_2005_2015/restarts",
            rout_dir=f"{SENS_ERA5_ROOT}/routing/output/{ERA5_ROUT_PREFIX}_{sch}_ERA5",
        ))

    surf_list, rst_list, hyd_list, lf_list, fl_list, rd_list, rs_list = [], [], [], [], [], [], []
    for cfg in configs:
        lb = cfg["label"]
        print(f"[ERA5 SENSITIVITY EVAL] Traitement {lb}...", flush=True)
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

    df_surf.to_csv(f"{args.out_dir}/era5_surface_annual.csv", index=False)
    df_rst.to_csv(f"{args.out_dir}/era5_restarts_relaxation.csv", index=False)
    df_hyd.to_csv(f"{args.out_dir}/era5_streamflow_ten_stations.csv", index=False)
    df_lf.to_csv(f"{args.out_dir}/era5_lowflows_daily.csv", index=False)
    df_fl.to_csv(f"{args.out_dir}/era5_floods_extended_nonoverlap.csv", index=False)
    df_rd.to_csv(f"{args.out_dir}/era5_recessions_detail.csv", index=False)
    df_rs.to_csv(f"{args.out_dir}/era5_recessions_summary.csv", index=False)

    # Table synthese deltas ERA5 - IMERG (2016-2020, No2018, DryYrs)
    sum_rows = []
    for sch in ["R4_BATS", "R3_SCHAAKE96"]:
        l_ref, l_era = f"{sch}_IMERG_ref", f"{sch}_ERA5"
        for p in ["ALL_2016_2020", "No2018_4yrs", "WetYr_2018", "DryYrs_17_19_20"]:
            hr = df_hyd[(df_hyd["config"] == l_ref) & (df_hyd["period"] == p)]
            he = df_hyd[(df_hyd["config"] == l_era) & (df_hyd["period"] == p)]
            for grp, ids in [
                ("Lalla_Chafia", {"b_l_chafia"}),
                ("Sidi_Jabeur", {"b_s_jabeur"}),
                ("Haut_Sebou_4core", SEBOU_CORE_IDS),
            ]:
                kr = hr[hr["station_id"].isin(ids)]["KGE"].mean()
                ke = he[he["station_id"].isin(ids)]["KGE"].mean()
                pr = hr[hr["station_id"].isin(ids)]["PBIAS_pct"].mean()
                pe = he[he["station_id"].isin(ids)]["PBIAS_pct"].mean()
                sum_rows.append(dict(
                    scheme=sch, period=p, zone=grp,
                    KGE_IMERG=round(float(kr), 4), KGE_ERA5=round(float(ke), 4), dKGE=round(float(ke - kr), 4),
                    PBIAS_IMERG_pct=round(float(pr), 2), PBIAS_ERA5_pct=round(float(pe), 2),
                    dPBIAS_pp=round(float(pe - pr), 2),
                ))
    pd.DataFrame(sum_rows).to_csv(f"{args.out_dir}/era5_vs_imerg_summary.csv", index=False)
    print(f"[ERA5 SENSITIVITY EVAL OK] 8 tables ecrites dans {args.out_dir}", flush=True)


if __name__ == "__main__":
    main()
