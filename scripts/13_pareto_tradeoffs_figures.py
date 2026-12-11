#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Period-matched Pareto trade-offs, before/after refinement metrics, and updated figures.

Description:
    Computes strictly period-matched multi-criteria Pareto dominance across seven
    criterion sets, summarizes initial vs. refined diagnostic metrics, and renders
    updated process-metric figures (fig05, fig06, fig08, fig11, fig12, figS05).
Inputs:
    Upstream tables and caches in results/{four_schemes,multicriteria,main_figures,
    process_metrics}/ resolved via configs/paths.yaml.
Outputs:
    results/process_metrics/tables/*.csv (3 tables) and
    results/process_metrics/figures/{fig05,fig06,fig08,fig11,fig12,figS05}_*.{png,pdf}.
Usage:
    python scripts/13_pareto_tradeoffs_figures.py
Dependencies:
    NumPy, pandas, Matplotlib; internal module noahmp_hymap_eval.paths.
Provenance:
    Adapted from the NoahMP_Morocco simulation repository
    (tag hydro-eval-sims-v1). See docs/NAMING_MAP.md.
Author:
    M. El Aabaribaoune (@um6p)
Created: 2026-12-08    Last modified: 2026-12-10
"""

import os
import warnings
warnings.filterwarnings("ignore")

import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.dates as mdates
from matplotlib.lines import Line2D
from matplotlib.patches import FancyBboxPatch

import sys as _sys
from pathlib import Path as _Path
_sys.path.insert(0, str(_Path(__file__).resolve().parents[1] / 'src'))
from noahmp_hymap_eval.paths import load_paths as _load_eval_paths  # noqa: E402
_PATHS = _load_eval_paths()
BASE = str(_PATHS.noahmp_root)
FOUR_SCHEMES_T = str(_PATHS.out_key("four_schemes", "tables"))
MC_T = str(_PATHS.out_key("multicriteria", "tables"))
MAIN_T = str(_PATHS.out_key("main_figures", "tables"))
REV_DIR = str(_PATHS.out_key("process_metrics", mkdir=True))
TAB_DIR = f"{REV_DIR}/tables"
FIG_DIR = f"{REV_DIR}/figures"
CACHE_DIR = f"{REV_DIR}/cache"
os.makedirs(TAB_DIR, exist_ok=True)
os.makedirs(FIG_DIR, exist_ok=True)

SCHEMES = ["SIMGM", "SIMTOP", "SCHAAKE96", "BATS"]
DISP = {"SIMGM": "SIMGM", "SIMTOP": "SIMTOP", "SCHAAKE96": "Schaake96", "BATS": "BATS"}
COL = {"SIMGM": "#1f77b4", "SIMTOP": "#2ca02c", "SCHAAKE96": "#ff7f0e", "BATS": "#9467bd"}
ROUTERS = ["HYMAP2L0", "HYMAP3FP1"]
SEBOU_CORE = ["ain_timedrine", "azzaba", "pont_de_mdez", "dar_el_hamra"]


def save_fig(fig, stem):
    fig.savefig(f"{FIG_DIR}/{stem}.png", dpi=300, bbox_inches="tight")
    fig.savefig(f"{FIG_DIR}/{stem}.pdf", bbox_inches="tight")
    plt.close(fig)
    print(f"  [FIG REV] {stem}.png/.pdf", flush=True)


def pareto_check(sub, crits, fail_is_worse=True):
    """
    Pareto dominance check with explicit handling of:
    - numeric finite value vs failure ('non_reproduit' -> np.nan when fail_is_worse=True)
    - genuine NA (excluded from dominance comparison if BOTH/ALL lack observations)
    """
    out = {}
    for sa in SCHEMES:
        db, dm = [], []
        for sb in SCHEMES:
            if sa == sb:
                continue
            ge, gt, le, lt = True, False, True, False
            for col, hib in crits:
                va, vb = sub.loc[sa, col], sub.loc[sb, col]
                fa, fb = np.isfinite(va), np.isfinite(vb)
                if not (fa and fb):
                    if fail_is_worse:
                        if fa and not fb:
                            gt, le = True, False
                        elif not fa and fb:
                            ge, lt = False, True
                    continue
                d = (va - vb) if hib else (vb - va)
                if d < -1e-9:
                    ge = False
                if d > 1e-9:
                    gt = True
                if d > 1e-9:
                    le = False
                if d < -1e-9:
                    lt = True
            if ge and gt:
                dm.append(sb)
            if le and lt:
                db.append(sb)
        out[sa] = (len(db) == 0, ";".join(db) if db else "NONE", ";".join(dm) if dm else "NONE")
    return out


def build_matched_pareto():
    print("\n[1/3] Matrice et robustesse Pareto STRICTEMENT APPARIEES par periode...", flush=True)
    df_hyd = pd.read_csv(f"{FOUR_SCHEMES_T}/streamflow_metrics_ten_stations_2016_2020.csv")
    df_et = pd.read_csv(f"{FOUR_SCHEMES_T}/et_vs_gleam_common_support_2016_2020.csv")
    df_low = pd.read_csv(f"{TAB_DIR}/lowflows_process_daily_2016_2020.csv")
    df_rec = pd.read_csv(f"{TAB_DIR}/recessions_summary_by_period_2016_2020.csv")
    df_sm = pd.read_csv(f"{TAB_DIR}/smap_period_matched_and_regrid_2016_2020.csv")
    df_gr = pd.read_csv(f"{TAB_DIR}/grace_common_support_2d_2016_2020.csv")

    per_specs = [
        ("ALL_2016_2020", "ALL", "ALL_2016_2020_JJAS", [2016, 2017, 2018, 2019, 2020]),
        ("No2018_4yrs", "No2018", "No2018_4yrs_JJAS", [2016, 2017, 2019, 2020]),
        ("DryYrs_17_19_20", "DryYrs_17_19_20", "DryYrs_17_19_20_JJAS", [2017, 2019, 2020]),
        ("WetYr_2018", "2018_Explo", "WetYr_2018_JJAS", [2018]),
    ]

    mat_rows = []
    rob_rows = []
    for rtr in ROUTERS:
        for pname, hyd_p, low_p, ylist in per_specs:
            gr_var = f"land_plus_{rtr}_scaled"
            if gr_var not in df_gr["variant"].values:
                gr_var = "land_only_scaled"
            p_rows = []
            for sch in SCHEMES:
                sh = df_hyd[(df_hyd["router"] == rtr) & (df_hyd["scheme"] == sch) & (df_hyd["period"] == hyd_p)]
                brg = sh[sh["station_id"].isin(["b_l_chafia", "b_s_jabeur"])]
                seb = sh[sh["station_id"].isin(SEBOU_CORE) & sh["KGE"].notna()]
                lw = df_low[(df_low["router"] == rtr) & (df_low["scheme"] == sch) & (df_low["period"] == low_p)]
                rc = df_rec[(df_rec["period"] == pname) & (df_rec["router"] == rtr) & (df_rec["scheme"] == sch)]
                # ET GLEAM strictly matched to ylist (cumul over ylist per station, then mean |bias_pct| over LC & SJ)
                et_s = df_et[(df_et["scheme"] == sch) & (df_et["zone"].isin(["b_l_chafia", "b_s_jabeur"]))
                             & (df_et["season"] == "Annual") & (df_et["year"].isin(ylist))]
                et_cum_abs = []
                for z in ["b_l_chafia", "b_s_jabeur"]:
                    ez = et_s[et_s["zone"] == z]
                    et_cum_abs.append(abs(ez["ET_sim_mm"].sum() - ez["ET_GLEAM_mm"].sum()) / ez["ET_GLEAM_mm"].sum() * 100.0)
                et_dom = df_et[(df_et["scheme"] == sch) & (df_et["zone"] == "DOMAIN")
                               & (df_et["season"] == "Annual") & (df_et["year"].isin(ylist))]
                et_dom_abs = abs(et_dom["ET_sim_mm"].sum() - et_dom["ET_GLEAM_mm"].sum()) / et_dom["ET_GLEAM_mm"].sum() * 100.0
                # SMAP strictly matched to pname (exact_spherical_conservative)
                sm_b = df_sm[(df_sm["aggregation"] == "exact_spherical_conservative") & (df_sm["period"] == pname)
                             & (df_sm["scheme"] == sch) & (df_sm["zone"].isin(["b_l_chafia", "b_s_jabeur"]))]
                # GRACE strictly matched to pname
                gr_r = df_gr[(df_gr["variant"] == "land_only_scaled") & (df_gr["period"] == pname) & (df_gr["scheme"] == sch)]
                gr_sws = df_gr[(df_gr["variant"] == gr_var) & (df_gr["period"] == pname) & (df_gr["scheme"] == sch)]

                # Separate recession rate (%) vs tau error ONLY on stations classified 'reproduit' (>=50%)
                rec_rate = float(rc["repro_rate_strict_pct"].mean())
                n_st_rep = int((rc["status_50pct"] == "reproduit").sum())
                n_obs_segs_tot = int(rc["n_obs_segs"].sum())
                tau_rep = rc[rc["status_50pct"] == "reproduit"]["abs_log10_tau_med_strict"].dropna()
                rec_tau_status = "NA_no_obs" if n_obs_segs_tot == 0 else (
                    "reproduit_2of2" if n_st_rep == 2 else ("reproduit_1of2" if n_st_rep == 1 else "non_reproduit_0of2")
                )
                row = {
                    "router": rtr, "period": pname, "scheme": sch,
                    "years_matched": ",".join(map(str, ylist)),
                    "KGE_brg": round(float(brg["KGE"].mean()), 3),
                    "AbsPBIAS_brg_pct": round(float(brg["PBIAS"].abs().mean()), 1),
                    "MAE_JJAS_m3s": round(float(lw["MAE_daily_m3s"].mean()), 3),
                    "KGE_seb_core": round(float(seb["KGE"].mean()), 3),
                    "n_seb_stations": len(seb),
                    "AbsET_brg_cum_pct": round(float(np.mean(et_cum_abs)), 2),
                    "AbsET_dom_cum_pct": round(float(et_dom_abs), 2),
                    "SMAP_r_brg_cons": round(float(sm_b["r_basin_mean"].mean()), 4),
                    "GRACE_r_land": round(float(gr_r["r_TWSA"].iloc[0]), 3),
                    "GRACE_r_with_sws": round(float(gr_sws["r_TWSA"].iloc[0]), 3),
                    "GRACE_n_months": int(gr_r["n_months_common"].iloc[0]),
                    "Rec_n_obs_segs": n_obs_segs_tot,
                    "Rec_repro_rate_pct": round(rec_rate, 1),
                    "Rec_status": rec_tau_status,
                    "Rec_abs_log10_tau_if_rep": round(float(tau_rep.mean()), 3) if n_st_rep == 2 else np.nan,
                    "Rec_abs_log10_tau_any_rep": round(float(tau_rep.mean()), 3) if n_st_rep >= 1 else np.nan,
                }
                p_rows.append(row)
                mat_rows.append(row)

            sdf = pd.DataFrame(p_rows).set_index("scheme")
            csets = [
                ("Core_3crit_noJJAS", [("KGE_brg", True), ("AbsPBIAS_brg_pct", False), ("KGE_seb_core", True)], True),
                ("Core_Hydro_4crit", [("KGE_brg", True), ("AbsPBIAS_brg_pct", False), ("MAE_JJAS_m3s", False), ("KGE_seb_core", True)], True),
                ("Core_Plus_ET_SMAP", [("KGE_brg", True), ("AbsPBIAS_brg_pct", False), ("MAE_JJAS_m3s", False), ("KGE_seb_core", True),
                                       ("AbsET_brg_cum_pct", False), ("SMAP_r_brg_cons", True)], True),
                ("Core_Plus_GRACE", [("KGE_brg", True), ("AbsPBIAS_brg_pct", False), ("MAE_JJAS_m3s", False), ("KGE_seb_core", True),
                                     ("GRACE_r_land", True)], True),
                ("Bouregreg_Only_3crit", [("KGE_brg", True), ("AbsPBIAS_brg_pct", False), ("MAE_JJAS_m3s", False)], True),
                ("With_Rec_Rate", [("KGE_brg", True), ("AbsPBIAS_brg_pct", False), ("MAE_JJAS_m3s", False), ("KGE_seb_core", True),
                                   ("Rec_repro_rate_pct", True)], True),
                ("With_Rec_Tau_2of2", [("KGE_brg", True), ("AbsPBIAS_brg_pct", False), ("MAE_JJAS_m3s", False), ("KGE_seb_core", True),
                                       ("Rec_abs_log10_tau_if_rep", False)], True),
            ]
            for cname, crits, fiw in csets:
                pr = pareto_check(sdf, crits, fail_is_worse=fiw)
                front = [s for s in SCHEMES if pr[s][0]]
                rob_rows.append({
                    "router": rtr, "period": pname, "criterion_set": cname,
                    "n_criteria": len(crits),
                    "pareto_front": ";".join(front),
                    "n_nondominated": len(front),
                    "SIMGM_dom_by": pr["SIMGM"][1],
                    "SIMTOP_dom_by": pr["SIMTOP"][1],
                    "SCHAAKE96_dom_by": pr["SCHAAKE96"][1],
                    "BATS_dom_by": pr["BATS"][1],
                    "SIMGM_opt": pr["SIMGM"][0], "SIMTOP_opt": pr["SIMTOP"][0],
                    "SCHAAKE96_opt": pr["SCHAAKE96"][0], "BATS_opt": pr["BATS"][0],
                    "note": f"GRACE n={int(sdf['GRACE_n_months'].iloc[0])} mo (small sample)" if (cname == "Core_Plus_GRACE" and pname == "WetYr_2018") else (
                        "all non_reproduit -> tau=fail" if (cname == "With_Rec_Tau_2of2" and sdf["Rec_abs_log10_tau_if_rep"].isna().all()) else ""
                    ),
                })

    df_mat = pd.DataFrame(mat_rows)
    df_rob = pd.DataFrame(rob_rows)
    df_mat.to_csv(f"{TAB_DIR}/multicriteria_matrix_period_matched_2016_2020.csv", index=False)
    df_rob.to_csv(f"{TAB_DIR}/pareto_robustness_period_matched_2016_2020.csv", index=False)

    # Also summarize sensitivity counts (NOT probabilities!) on the exact 32-case analogue (4 core sets) AND full 56-case set
    core4 = ["Core_Hydro_4crit", "Core_Plus_ET_SMAP", "Bouregreg_Only_3crit", "With_Rec_Rate"]
    r32 = df_rob[df_rob["criterion_set"].isin(core4)]
    print("  --- Non-dominance counts (32 matched combos = 2 rtr x 4 per x 4 csets; NOT probabilities!) ---")
    for s in SCHEMES:
        print(f"    {s:10s}: {int(r32[f'{s}_opt'].sum())}/32 | full 56 combos: {int(df_rob[f'{s}_opt'].sum())}/56")
    print("\n  --- Check BATS vs SIMTOP on No2018_4yrs (STRICTLY MATCHED!) ---")
    print(df_mat[df_mat["period"] == "No2018_4yrs"][["router", "scheme", "KGE_brg", "AbsPBIAS_brg_pct", "MAE_JJAS_m3s", "KGE_seb_core", "AbsET_brg_cum_pct", "SMAP_r_brg_cons", "GRACE_r_land", "Rec_repro_rate_pct", "Rec_abs_log10_tau_if_rep"]].to_string(index=False))
    print("\n  --- Dominance details on Core_Hydro_4crit ---")
    print(df_rob[df_rob["criterion_set"] == "Core_Hydro_4crit"][["router", "period", "pareto_front", "SIMGM_dom_by", "SIMTOP_dom_by"]].to_string(index=False))
    return df_mat, df_rob


def build_before_after_csv(df_mat, df_rob):
    print("\n[2/3] Construction de refinement_before_after_metrics.csv...", flush=True)
    # Load initial tables for exact comparison
    gr_old = pd.read_csv(f"{FOUR_SCHEMES_T}/twsa_vs_grace_common_months_2016_2020.csv").set_index("scheme")
    gr_new = pd.read_csv(f"{TAB_DIR}/grace_common_support_2d_2016_2020.csv")
    wp_old = pd.read_csv(f"{MAIN_T}/et_vs_wapor_four_schemes_2018_2020.csv")
    wp_new = pd.read_csv(f"{TAB_DIR}/wapor_common_support_2018_2020.csv")
    sm_old = pd.read_csv(f"{FOUR_SCHEMES_T}/sm_surface_vs_smap_d8_2016_2020.csv")
    sm_new = pd.read_csv(f"{TAB_DIR}/smap_period_matched_and_regrid_2016_2020.csv")
    rc_old = pd.read_csv(f"{FOUR_SCHEMES_T}/recessions_paired_daily_2016_2020.csv")
    rc_new = pd.read_csv(f"{TAB_DIR}/recessions_summary_by_period_2016_2020.csv")
    fl_sum = pd.read_csv(f"{TAB_DIR}/flood_events_extended_summary_2016_2020.csv")
    lw_old = pd.read_csv(f"{FOUR_SCHEMES_T}/lowflows_daily_2016_2020.csv")
    lw_new = pd.read_csv(f"{TAB_DIR}/lowflows_process_daily_2016_2020.csv")
    pr_old = pd.read_csv(f"{MAIN_T}/pareto_robustness_full_2016_2020.csv")

    rows = []
    def add(cat, item, before, after, unit, status, comment):
        d = round(after - before, 4) if (isinstance(before, (int, float)) and isinstance(after, (int, float)) and np.isfinite(before) and np.isfinite(after)) else ""
        rows.append({"category": cat, "metric_or_item": item, "before_initial": before, "after_revised": after,
                     "delta": d, "unit": unit, "conclusion_status": status, "comment": comment})

    # 1. GRACE 2D common support + SWS
    for sc in SCHEMES:
        b = float(gr_old.loc[sc, "r_TWSA"])
        a_l = float(gr_new[(gr_new.variant == "land_only_scaled") & (gr_new.period == "ALL_2016_2020") & (gr_new.scheme == sc)]["r_TWSA"].iloc[0])
        add("GRACE_TWSA", f"r_TWSA_land_only_{sc}", b, a_l, "-", "confirmee" if abs(a_l - b) < 0.05 else "modifiee",
            "Regridding conservatif spherique exact 2D (d sin phi * d lon) + GRACE land_mask & scale_factor")
        bs = float(gr_old.loc[sc, "std_ratio_sim_over_GRACE"])
        as_ = float(gr_new[(gr_new.variant == "land_only_scaled") & (gr_new.period == "ALL_2016_2020") & (gr_new.scheme == sc)]["std_ratio"].iloc[0])
        add("GRACE_TWSA", f"std_ratio_land_only_{sc}", bs, as_, "-", "confirmee" if abs(as_ - bs) < 0.1 else "modifiee",
            "Amplitude TWS actif vs GRACE RL06.3Mv04 CRI (mascons 3x3 deg)")
        for rtr in ROUTERS:
            sub = gr_new[(gr_new.variant == f"land_plus_{rtr}_scaled") & (gr_new.period == "ALL_2016_2020") & (gr_new.scheme == sc)]
            if len(sub):
                add("GRACE_TWSA", f"r_TWSA_plus_{rtr}_{sc}", a_l, float(sub["r_TWSA"].iloc[0]), "-", "confirmee",
                    f"Ajout stockage fluvial + plaine ({rtr} RiverStor+FloodStor)")

    # 2. WaPOR common 3-year mask + zeros
    for yr in [2018, 2019, 2020]:
        for sc in ["SIMGM", "BATS"]:
            bo = float(wp_old[(wp_old.year == yr) & (wp_old.zone == "DOMAIN") & (wp_old.scheme == sc)]["bias_pct"].iloc[0])
            an = float(wp_new[(wp_new.mask_mode == "common3yr_excl0_cov50") & (wp_new.year == yr) & (wp_new.zone == "DOMAIN") & (wp_new.scheme == sc)]["bias_pct"].iloc[0])
            ai = float(wp_new[(wp_new.mask_mode == "common3yr_incl0_coastal") & (wp_new.year == yr) & (wp_new.zone == "DOMAIN") & (wp_new.scheme == sc)]["bias_pct"].iloc[0])
            add("WaPOR_v3_ET", f"bias_pct_DOMAIN_{yr}_{sc}_excl0_cov50", bo, an, "%", "confirmee", "Support strict commun 2018∩2019∩2020 + ponderation cos(lat)")
            add("WaPOR_v3_ET", f"bias_pct_DOMAIN_{yr}_{sc}_incl0_coastal", bo, ai, "%", "confirmee", "Inclusion des 7074 zeros cotiers (LANDMASK=1)")

    # 3. SMAP cell-center vs exact spherical conservative
    for z in ["DOMAIN", "b_l_chafia", "b_s_jabeur", "azzaba"]:
        bo = float(sm_old[(sm_old.zone == z) & (sm_old.period == "ALL") & (sm_old.scheme == "BATS")]["r_basin_mean"].iloc[0])
        an = float(sm_new[(sm_new.aggregation == "exact_spherical_conservative") & (sm_new.zone == z) & (sm_new.period == "ALL_2016_2020") & (sm_new.scheme == "BATS")]["r_basin_mean"].iloc[0])
        add("SMAP_SM1", f"r_basin_BATS_{z}", bo, an, "-", "confirmee", "Centres de mailles vs remapping conservatif spherique exact")

    # 4. Flood events init [-5,+10] vs extended non-overlapping
    for rtr in ROUTERS:
        for sc in SCHEMES:
            s0 = fl_sum[(fl_sum.window_type == "init_m5_p10") & (fl_sum.router == rtr) & (fl_sum.scheme == sc)].iloc[0]
            s1 = fl_sum[(fl_sum.window_type == "ext_nonoverlap") & (fl_sum.router == rtr) & (fl_sum.scheme == sc)].iloc[0]
            add("Flood_Events", f"n_cens_right_{rtr}_{sc}", int(s0["n_cens_right"]), int(s1["n_cens_right"]), "events/20",
                "modifiee" if s0["n_cens_right"] != s1["n_cens_right"] else "confirmee", "Fenetre fixe [-5,+10j] vs etendue non chevauchante (max +25j)")
            add("Flood_Events", f"med_peak_ratio_{rtr}_{sc}", float(s0["med_peak_ratio_all"]), float(s1["med_peak_ratio_all"]), "-",
                "confirmee", f"Episodes meteo indep.={s1['n_meteo_episodes']} : ratio={s1['med_peak_ratio_meteo_ep']}")
            add("Flood_Events", f"med_lag_d_{rtr}_{sc}", float(s0["med_lag_all_d"]), float(s1["med_lag_all_d"]), "days",
                "modifiee" if abs(s1["med_lag_all_d"] - s0["med_lag_all_d"]) >= 1 else "confirmee", "Decalage median pic sim vs obs")

    # 5. Recessions strict rain check & tau <= 200 d
    for rtr in ROUTERS:
        for sc in SCHEMES:
            for sid in ["b_l_chafia", "b_s_jabeur"]:
                bo = float(rc_old[(rc_old.router == rtr) & (rc_old.scheme == sc) & (rc_old.station_id == sid)]["repro_rate_pct"].iloc[0])
                rn = rc_new[(rc_new.period == "ALL_2016_2020") & (rc_new.router == rtr) & (rc_new.scheme == sc) & (rc_new.station_id == sid)].iloc[0]
                an = float(rn["repro_rate_strict_pct"])
                st = "LC" if sid == "b_l_chafia" else "SJ"
                add("Recessions", f"repro_rate_{rtr}_{sc}_{st}", bo, an, "%",
                    "confirmee" if (bo >= 50) == (an >= 50) else "modifiee",
                    f"Pluie P[i0]<1 & finie + tau<=200j (n_obs={int(rn['n_obs_segs'])}, status={rn['status_50pct']})")

    # 6. Low flows: strict zeros vs <= 0.10 m3/s + period-matched No2018 JJAS MAE
    for sid in ["b_l_chafia", "b_s_jabeur"]:
        st = "LC" if sid == "b_l_chafia" else "SJ"
        rn = lw_new[(lw_new.router == "HYMAP2L0") & (lw_new.scheme == "SIMGM") & (lw_new.station_id == sid) & (lw_new.period == "ALL_2016_2020_full")].iloc[0]
        add("Low_Flows_Obs", f"strict_zero_days_vs_le010_{st}", int(rn["days_le010_obs"]), int(rn["days_strict_zero_obs"]), "days",
            "modifiee", f"Terminologie corrigee: Q==0 strict ({int(rn['days_strict_zero_obs'])} j) vs 0<Q<=0.10 ({int(rn['days_0_to_010_obs'])} j)")
    for sc in SCHEMES:
        bo = float(lw_old[(lw_old.router == "HYMAP2L0") & (lw_old.scheme == sc) & (lw_old.period == "Dry_JJAS")]["MAE_daily_m3s"].mean())
        an_no18 = float(lw_new[(lw_new.router == "HYMAP2L0") & (lw_new.scheme == sc) & (lw_new.period == "No2018_4yrs_JJAS")]["MAE_daily_m3s"].mean())
        an_18 = float(lw_new[(lw_new.router == "HYMAP2L0") & (lw_new.scheme == sc) & (lw_new.period == "WetYr_2018_JJAS")]["MAE_daily_m3s"].mean())
        add("Pareto_Matched", f"MAE_JJAS_No2018_H2L0_{sc}", round(bo, 3), round(an_no18, 3), "m3/s",
            "modifiee", "Avant: utilisait Dry_JJAS 5 ans ; Apres: JJAS strictement hors 2018 (4 etes)")
        add("Pareto_Matched", f"MAE_JJAS_2018_H2L0_{sc}", round(bo, 3), round(an_18, 3), "m3/s",
            "modifiee", "Avant: utilisait Dry_JJAS 5 ans ; Apres: JJAS 2018 seul")

    # 7. Pareto non-dominance counts (32-case matched analogue vs initial 32)
    core4 = ["Core_Hydro_4crit", "Core_Plus_ET_SMAP", "Bouregreg_Only_3crit", "With_Rec_Rate"]
    r32 = df_rob[df_rob["criterion_set"].isin(core4)]
    for sc in SCHEMES:
        col_o = f"{sc}_opt" if sc != "SIMGM" else None
        bo = int(pr_old[col_o].sum()) if col_o else int((pr_old["SIMGM_dom_by"] == "NONE").sum())
        an = int(r32[f"{sc}_opt"].sum())
        add("Pareto_Counts", f"nondom_count_of_32_{sc}", bo, an, "combos/32",
            "confirmee" if abs(an - bo) <= 2 else "modifiee",
            "Comptage de sensibilite sur periodes strictement appariees (PAS une probabilite)")

    df_ba = pd.DataFrame(rows)
    df_ba.to_csv(f"{TAB_DIR}/refinement_before_after_metrics.csv", index=False)
    print(f"  -> Saved refinement_before_after_metrics.csv ({len(df_ba)} rows)", flush=True)


def build_revised_figures(df_mat, df_rob):
    print("\n[3/3] Regeneration des figures affectees (F05, F06, F08, F11, F12 + FS05)...", flush=True)
    df_et = pd.read_csv(f"{FOUR_SCHEMES_T}/et_vs_gleam_common_support_2016_2020.csv")
    df_wap = pd.read_csv(f"{TAB_DIR}/wapor_common_support_2018_2020.csv")
    df_wap_c = df_wap[df_wap["mask_mode"] == "common3yr_excl0_cov50"]
    df_sm = pd.read_csv(f"{TAB_DIR}/smap_period_matched_and_regrid_2016_2020.csv")
    df_sm_o = pd.read_csv(f"{FOUR_SCHEMES_T}/sm_surface_vs_smap_d8_2016_2020.csv")
    df_gr = pd.read_csv(f"{TAB_DIR}/grace_common_support_2d_2016_2020.csv")
    df_gr_ts = pd.read_csv(f"{TAB_DIR}/grace_monthly_series_2d_2016_2020.csv")
    df_wb = pd.read_csv(f"{FOUR_SCHEMES_T}/water_budget_four_schemes_2016_2020.csv")
    df_comp = pd.read_csv(f"{MAIN_T}/et_components_and_runoff_partition_basins_2016_2020.csv")
    df_fl = pd.read_csv(f"{TAB_DIR}/flood_events_extended_summary_2016_2020.csv")
    df_low = pd.read_csv(f"{TAB_DIR}/lowflows_process_daily_2016_2020.csv")
    df_rec = pd.read_csv(f"{TAB_DIR}/recessions_summary_by_period_2016_2020.csv")
    df_rcom = pd.read_csv(f"{TAB_DIR}/recessions_common_valid_2016_2020.csv")
    df_simgm = pd.read_csv(f"{TAB_DIR}/simgm_2d_water_balance_audit_2016_2020.csv")

    # --- F05 Revised (GLEAM + WaPOR strict common 3-yr + SMAP conservative + GRACE 2D conservative) ---
    fig, axes = plt.subplots(2, 2, figsize=(14.5, 8.6))
    ax = axes[0, 0]
    g_dom = df_et[df_et["zone"] == "DOMAIN"].groupby(["scheme", "season"])["bias_basin_mean_mm"].mean().unstack()
    x = np.arange(4); ww = 0.32
    ax.bar(x - ww/2, [g_dom.loc[s, "Wet_OctMay"] for s in SCHEMES], ww, color="#2b6cb0", label="Saison humide (Oct–Mai)")
    ax.bar(x + ww/2, [g_dom.loc[s, "Dry_JJAS"] for s in SCHEMES], ww, color="#c53030", label="Saison sèche (JJAS)")
    ax.axhline(0, color="#222", lw=0.8)
    ax.set_xticks(x); ax.set_xticklabels([DISP[s] for s in SCHEMES])
    ax.set_ylabel("Biais moyen 2016–2020 vs GLEAM (mm)")
    ax.set_title("ET vs GLEAM v4.3a — Domaine (0,10° commun)", fontweight="bold", fontsize=10)
    ax.grid(axis="y", alpha=0.25); ax.legend(fontsize=8)

    ax = axes[0, 1]
    for si, sch in enumerate(SCHEMES):
        sub = df_wap_c[(df_wap_c["zone"] == "b_l_chafia") & (df_wap_c["scheme"] == sch)].sort_values("year")
        ax.bar(np.arange(3) + (si - 1.5)*0.19, sub["bias_pct"], 0.19, color=COL[sch], label=DISP[sch])
    ax.axhline(0, color="#222", lw=0.8)
    ax.set_xticks([0, 1, 2]); ax.set_xticklabels(["2018 (Humide)", "2019 (Sec)", "2020 (Sec)"])
    ax.set_ylabel("Biais ET vs WaPOR v3 (%, pondéré cos φ)")
    ax.set_title("ET vs WaPOR v3 (masque commun 2018∩2019∩2020) — LC", fontweight="bold", fontsize=10)
    ax.grid(axis="y", alpha=0.25); ax.legend(fontsize=8, ncol=2)

    ax = axes[1, 0]
    zs = ["DOMAIN", "b_l_chafia", "b_s_jabeur", "azzaba"]
    zlbl = ["NorthMor", "Lalla Chafia", "Sidi Jabeur", "Azzaba"]
    sm_c = df_sm[(df_sm["aggregation"] == "exact_spherical_conservative") & (df_sm["period"] == "ALL_2016_2020")]
    sm_px = df_sm_o[df_sm_o["period"] == "ALL"]
    for si, sch in enumerate(SCHEMES):
        sc_ = sm_c[sm_c["scheme"] == sch].set_index("zone")
        sp_ = sm_px[sm_px["scheme"] == sch].set_index("zone")
        ax.bar(np.arange(4) + (si - 1.5)*0.19, [sc_.loc[z, "r_basin_mean"] for z in zs], 0.19, color=COL[sch], label=DISP[sch])
        ax.scatter(np.arange(4) + (si - 1.5)*0.19, [sp_.loc[z, "r_pixel_median"] for z in zs], color="#111", s=22, zorder=6)
    ax.set_xticks(np.arange(4)); ax.set_xticklabels(zlbl)
    ax.set_ylim(0.35, 0.96); ax.set_ylabel("Corrélation r vs SMAP AM/PM (D8, 9 km)")
    ax.set_title("SM1 vs SMAP (remapping conservatif exact ; pts = méd. pixel)", fontweight="bold", fontsize=10)
    ax.grid(axis="y", alpha=0.25); ax.legend(fontsize=8, ncol=2)

    ax = axes[1, 1]
    all_mo = pd.date_range("2016-01-01", "2020-12-01", freq="MS") + pd.Timedelta(days=14)
    ts_l = df_gr_ts[df_gr_ts["variant"] == "land_only_scaled"].copy()
    ts_l["dt"] = pd.to_datetime(ts_l["year"].astype(str) + "-" + ts_l["month"].astype(str).str.zfill(2) + "-15")
    g_ref = ts_l[ts_l["scheme"] == "SIMGM"].set_index("dt")["GRACE_TWSA_mm"].reindex(all_mo)
    ncells = int(df_gr[(df_gr.variant == "land_only_scaled") & (df_gr.period == "ALL_2016_2020")]["n_cells_0p5deg"].iloc[0])
    nmasc = int(df_gr[(df_gr.variant == "land_only_scaled") & (df_gr.period == "ALL_2016_2020")]["n_mascons_3deg"].iloc[0])
    ax.plot(all_mo, g_ref, "o-", color="#111", ms=3.5, lw=1.6, label=f"GRACE/FO JPL ({ncells} cl., {nmasc} mascons)")
    for sch in SCHEMES:
        sub = ts_l[ts_l["scheme"] == sch].set_index("dt")["model_TWSA_mm"].reindex(all_mo)
        r_g = df_gr[(df_gr.variant == "land_only_scaled") & (df_gr.period == "ALL_2016_2020") & (df_gr.scheme == sch)]["r_TWSA"].iloc[0]
        ax.plot(all_mo, sub, "-", color=COL[sch], lw=1.4, label=f"{DISP[sch]} (r={r_g:.2f})")
    ax.axhline(0, color="#666", ls="--", lw=0.7)
    ax.set_ylabel("Anomalie TWSA (mm, pondérée surface)")
    ax.set_title("TWS actif 2D vs GRACE/FO (support commun 0,5°, lacunes préservées)", fontweight="bold", fontsize=10)
    ax.xaxis.set_major_formatter(mdates.DateFormatter("%Y")); ax.grid(alpha=0.25); ax.legend(fontsize=7.3, ncol=2)
    fig.suptitle("F05 (révisée) — Évaluation multivariable indépendante sur supports spatiaux communs stricts (2016–2020)", fontsize=11.8, fontweight="bold")
    fig.tight_layout(rect=[0, 0, 1, 0.95])
    save_fig(fig, "fig05_multivariable_et_sm_grace_2016_2020")

    # --- F06 Revised (cautious title on SIMGM WB residual) ---
    yrs = np.arange(2016, 2021)
    fig, axes = plt.subplots(2, 2, figsize=(14.5, 8.2))
    ax = axes[0, 0]
    lc_ann = df_comp[(df_comp["zone"] == "b_l_chafia") & (df_comp["season"] == "Annual")].groupby("scheme")[["Qs_mm", "Qsb_mm"]].mean()
    ax.bar(x, [lc_ann.loc[s, "Qs_mm"] for s in SCHEMES], 0.55, color="#4e79a7", label="Ruissellement surface Qs")
    ax.bar(x, [lc_ann.loc[s, "Qsb_mm"] for s in SCHEMES], 0.55, bottom=[lc_ann.loc[s, "Qs_mm"] for s in SCHEMES], color="#f28e2b", label="Drainage souterrain Qsb")
    for xi, s in enumerate(SCHEMES):
        tot = lc_ann.loc[s, "Qs_mm"] + lc_ann.loc[s, "Qsb_mm"]
        ax.text(xi, tot + 2, f"{tot:.0f} mm\n({lc_ann.loc[s, 'Qsb_mm']/tot*100:.0f}% Qsb)", ha="center", fontsize=8, fontweight="bold")
    ax.set_xticks(x); ax.set_xticklabels([DISP[s] for s in SCHEMES]); ax.set_ylabel("Écoulement moyen 2016–2020 (mm/an)")
    ax.set_ylim(0, 66)
    ax.set_title("Partition Qs / Qsb — Bouregreg (Lalla Chafia, moy. 5 ans)", fontweight="bold", fontsize=10); ax.grid(axis="y", alpha=0.25); ax.legend(fontsize=8.5)
    for sch in SCHEMES:
        sub = df_wb[df_wb["scheme"] == sch].sort_values("year")
        axes[0, 1].plot(sub["year"], sub["Qsb_share_annual_pct"], "o-", color=COL[sch], lw=1.9, label=DISP[sch])
        axes[1, 0].plot(sub["year"], sub["Q_over_P"] * 100.0, "o-", color=COL[sch], lw=1.9, label=DISP[sch])
    axes[0, 1].set_xticks(yrs); axes[0, 1].set_ylabel("Part annuelle Qsb / (Qs+Qsb) (%)"); axes[0, 1].set_title("Évolution interannuelle de la part souterraine (Domaine)", fontweight="bold", fontsize=10); axes[0, 1].grid(alpha=0.25); axes[0, 1].legend(fontsize=8.5, ncol=2)
    axes[1, 0].set_xticks(yrs); axes[1, 0].set_ylabel("Coefficient d'écoulement Q / P (%)"); axes[1, 0].set_title("Rendement hydrologique annuel Q/P (Domaine)", fontweight="bold", fontsize=10); axes[1, 0].grid(alpha=0.25); axes[1, 0].legend(fontsize=8.5, ncol=2)
    ax = axes[1, 1]
    for si, sch in enumerate(SCHEMES):
        sub = df_wb[df_wb["scheme"] == sch].sort_values("year")
        ax.bar(yrs + (si - 1.5)*0.19, sub["WB_residual_mm"], 0.19, color=COL[sch], label=DISP[sch])
    ax.axhline(0, color="#222", lw=0.8)
    ax.set_xticks(yrs); ax.set_ylabel("Résidu P − ET − Qs − Qsb − ΔS_inst (mm/an)")
    ax.set_title("Fermeture bilan hydrique (tuiles ΔWA=0 sous SIMGM : voir FS05)", fontweight="bold", fontsize=10)
    ax.grid(axis="y", alpha=0.25); ax.legend(fontsize=8, ncol=2)
    fig.suptitle("F06 (révisée) — Partition Qs/Qsb, rendement hydrologique et fermeture du bilan hydrique (2016–2020)", fontsize=11.8, fontweight="bold")
    fig.tight_layout(rect=[0, 0, 1, 0.95])
    save_fig(fig, "fig06_runoff_partition_water_balance_2016_2020")

    # --- F08 Revised (extended non-overlapping flood windows, JJAS MAE, strict recession rate + tau separated) ---
    fig, axes = plt.subplots(1, 3, figsize=(15.5, 4.9))
    w = 0.34
    fe = df_fl[df_fl["window_type"] == "ext_nonoverlap"].set_index(["router", "scheme"])
    axes[0].bar(x - w/2, [fe.loc[("HYMAP2L0", s), "med_peak_ratio_all"] for s in SCHEMES], w, color=[COL[s] for s in SCHEMES], edgecolor="#111")
    axes[0].bar(x + w/2, [fe.loc[("HYMAP3FP1", s), "med_peak_ratio_all"] for s in SCHEMES], w, color=[COL[s] for s in SCHEMES], alpha=0.45, hatch="//", edgecolor="#111")
    axes[0].axhline(1.0, color="#111", ls="--", lw=0.9)
    axes[0].set_xticks(x); axes[0].set_xticklabels([DISP[s] for s in SCHEMES]); axes[0].set_ylabel("Ratio pic médian Qsim/Qobs")
    axes[0].set_title("Crues (fenêtres étendues non chevauchantes)", fontweight="bold", fontsize=9.8); axes[0].grid(axis="y", alpha=0.25)

    lw_j = df_low[df_low["period"] == "ALL_2016_2020_JJAS"].groupby(["router", "scheme"])["MAE_daily_m3s"].mean().unstack()
    axes[1].bar(x - w/2, [lw_j.loc["HYMAP2L0", s] for s in SCHEMES], w, color=[COL[s] for s in SCHEMES], edgecolor="#111")
    axes[1].bar(x + w/2, [lw_j.loc["HYMAP3FP1", s] for s in SCHEMES], w, color=[COL[s] for s in SCHEMES], alpha=0.45, hatch="//", edgecolor="#111")
    axes[1].set_xticks(x); axes[1].set_xticklabels([DISP[s] for s in SCHEMES]); axes[1].set_ylabel("MAE journalière JJAS (m³/s, ↓ mieux)")
    axes[1].set_title("Étiages JJAS 2016–2020 (Bouregreg)", fontweight="bold", fontsize=9.8); axes[1].grid(axis="y", alpha=0.25)

    rc_a = df_rec[df_rec["period"] == "ALL_2016_2020"].groupby(["router", "scheme"])["repro_rate_strict_pct"].mean().unstack()
    axes[2].bar(x - w/2, [rc_a.loc["HYMAP2L0", s] for s in SCHEMES], w, color=[COL[s] for s in SCHEMES], edgecolor="#111")
    axes[2].bar(x + w/2, [rc_a.loc["HYMAP3FP1", s] for s in SCHEMES], w, color=[COL[s] for s in SCHEMES], alpha=0.45, hatch="//", edgecolor="#111")
    axes[2].axhline(50.0, color="#c0392b", ls="--", lw=1.1, label="Seuil majoritaire (50 %)")
    axes[2].set_xticks(x); axes[2].set_xticklabels([DISP[s] for s in SCHEMES]); axes[2].set_ylabel("Taux reproduction strict (%, τ ≤ 200 j)")
    axes[2].set_title("Récessions appariées strictes (P[i0]<1)", fontweight="bold", fontsize=9.8); axes[2].grid(axis="y", alpha=0.25); axes[2].legend(fontsize=8)
    handles = [Line2D([0], [0], color="#444", lw=6, label="Barre pleine = HyMAP-2 L0"),
               Line2D([0], [0], color="#aaa", lw=6, label="Barre hachurée = HyMAP-3 FP1")]
    axes[0].legend(handles=handles, fontsize=7.8, loc="upper left")
    fig.suptitle("F08 (révisée) — Signatures hydrologiques 2016–2020 (fenêtres étendues, étiages JJAS, récessions strictes)", fontsize=11.8, fontweight="bold")
    fig.tight_layout(rect=[0, 0, 1, 0.94])
    save_fig(fig, "fig08_floods_lowflows_recessions_2016_2020")

    # --- F11 Revised (strictly period-matched Pareto: ALL 2016-2020 vs No2018_4yrs vs DryYrs + non-margin clipped labels) ---
    fig, axes = plt.subplots(2, 2, figsize=(14.2, 9.2))
    rmk = {"HYMAP2L0": "o", "HYMAP3FP1": "s"}
    panels = [
        ("ALL_2016_2020", "KGE_brg", "MAE_JJAS_m3s", "KGE Bouregreg 2016–2020 (↑)", "MAE JJAS 2016–2020 (m³/s, ↓)", "A. Période complète 2016–2020 : KGE vs Étiages"),
        ("No2018_4yrs", "KGE_brg", "MAE_JJAS_m3s", "KGE Bouregreg hors 2018 (↑)", "MAE JJAS hors 2018 (m³/s, ↓)", "B. Hors 2018 (apparié) : BATS vs SIMTOP"),
        ("No2018_4yrs", "KGE_seb_core", "AbsPBIAS_brg_pct", "KGE Haut-Sebou hors 2018 (↑)", "|PBIAS| Bouregreg hors 2018 (%, ↓)", "C. Hors 2018 (apparié) : Sebou vs Bilan"),
        ("ALL_2016_2020", "Rec_repro_rate_pct", "KGE_brg", "Taux reproduction récessions strict (%, ↑)", "KGE Bouregreg 2016–2020 (↑)", "D. Récessions strictes (τ≤200 j) vs KGE"),
    ]
    for ax, (per, xc, yc, xl, yl, ttl) in zip(axes.flat, panels):
        sp = df_mat[df_mat["period"] == per]
        for rtr in ROUTERS:
            sub = sp[sp["router"] == rtr]
            for _, row in sub.iterrows():
                ax.scatter(row[xc], row[yc], s=110, color=COL[row["scheme"]], marker=rmk[rtr], edgecolor="#111", lw=0.9, zorder=6)
                if rtr == "HYMAP2L0":
                    off = (5, 4)
                    if ttl.startswith("C."):
                        off = {"SIMGM": (-4, 8), "SCHAAKE96": (-16, -14), "SIMTOP": (-46, -4), "BATS": (6, 4)}[row["scheme"]]
                    elif ttl.startswith("D."):
                        off = {"SIMGM": (6, 4), "SCHAAKE96": (-12, -14), "SIMTOP": (6, 4), "BATS": (-36, 4)}[row["scheme"]]
                    ax.annotate(DISP[row["scheme"]], (row[xc], row[yc]), xytext=off, textcoords="offset points",
                                fontsize=8.3, fontweight="bold", color=COL[row["scheme"]])
        ax.margins(x=0.16, y=0.14)
        ax.set_xlabel(xl, fontsize=9); ax.set_ylabel(yl, fontsize=9)
        ax.set_title(ttl, fontweight="bold", fontsize=10); ax.grid(alpha=0.25)
    handles = [Line2D([0], [0], marker="o", color="w", markerfacecolor=COL[s], markeredgecolor="#111", ms=8, label=DISP[s]) for s in SCHEMES]
    handles += [Line2D([0], [0], marker="o", color="w", markerfacecolor="#777", markeredgecolor="#111", ms=8, label="HyMAP-2 L0"),
                Line2D([0], [0], marker="s", color="w", markerfacecolor="#777", markeredgecolor="#111", ms=8, label="HyMAP-3 FP1")]
    fig.legend(handles=handles, loc="lower center", ncol=6, fontsize=8.5, frameon=True, bbox_to_anchor=(0.5, 0.01))
    fig.suptitle("F11 (révisée) — Compromis de Pareto sur périodes strictement appariées (2016–2020 et hors 2018)", fontsize=12, fontweight="bold")
    fig.tight_layout(rect=[0, 0.06, 1, 0.95])
    save_fig(fig, "fig11_multicriteria_pareto_2016_2020")

    # --- F12 Revised (4 distinct scientific roles preserved, NO forced universal winner, careful hypothesis wording) ---
    fig, ax = plt.subplots(figsize=(14.8, 6.2))
    ax.axis("off"); ax.set_xlim(0, 100); ax.set_ylim(0, 56)
    ax.text(50, 53.5, "F12 (révisée) — Synthèse conceptuelle : faits démontrés, hypothèses prudentes et 4 rôles scientifiques",
            ha="center", va="center", fontsize=11.6, fontweight="bold")
    _lf_z = df_low[(df_low["period"] == "ALL_2016_2020_full") & (df_low["router"] == "HYMAP2L0") & (df_low["scheme"] == "SIMGM")].set_index("station_id")
    _z_obs_lc = int(_lf_z.loc["b_l_chafia", "days_strict_zero_obs"])
    _z_obs_sj = int(_lf_z.loc["b_s_jabeur", "days_strict_zero_obs"])
    _z_sim_max = int(df_low[df_low["period"] == "ALL_2016_2020_full"]["days_strict_zero_sim"].max())
    blocks = [
        (2, 26, 30, 24, "#1f77b4", "1. Forçages & Hypothèses externes",
         "• 2018 = 92,5e centile ; 2017/19/20 = secs\n"
         "• Écart IMERG vs ERA5 : −146 à −198 mm/an\n"
         "  dans le Moyen Atlas (pluviomètres absents)\n"
         "• Déficit permanent Haut-Sebou (−35 à −76 %)\n"
         "  sur les 4 schémas : contribution exacte\n"
         "  précipitations vs karst non isolée (P0)\n"
         "• WaPOR 2018∩19∩20 : inversion +22/+34 %\n"
         "  → −14/−21 % confirmée (irrigation absente)"),
        (35, 26, 30, 24, "#2ca02c", "2. Production Noah-MP & Bilan 2D",
         "• Front Pareto 5 ans : {SIMTOP, Schaake, BATS}\n"
         "• Hors 2018 apparié : BATS domine SIMTOP\n"
         "  en hydrométrie (pas si ET/SMAP/GRACE)\n"
         "• SIMGM : 26–57 % tuiles à ΔWA=0 exact ;\n"
         "  0 tuile < −10 mm/an (enveloppe ±½ ULP)\n"
         "  → hypothèse float32 WA très étayée\n"
         f"• Assecs stricts Q=0 : {_z_obs_lc} j obs LC vs {_z_obs_sj} j\n"
         f"  obs SJ ({_z_sim_max} j simulé par tous les schémas)"),
        (68, 26, 30, 24, "#d95f02", "3. Routage HyMAP & Compensations",
         "• HyMAP-3 FP1 (LDT global : rivhgt=0,50 m,\n"
         "  rivman=0,104) : 1/8 récessions ≥ 50 %\n"
         "  (0/8 ≥ 60 %), crues laminées & retardées\n"
         "  (même avec fenêtres étendues ≤ +25 j)\n"
         "• HyMAP-2 L0 : lag ≈ 0 j, récessions\n"
         "  préservées (réf. hydrométrique provisoire)\n"
         "• Compensation : HyMAP-3 masque l'excès\n"
         "  de BATS à LC tout en dégradant r et τ"),
    ]
    for x0, y0, bw, bh, c, ttl, txt in blocks:
        ax.add_patch(FancyBboxPatch((x0, y0), bw, bh, boxstyle="round,pad=0.5", fc="#fafafa", ec=c, lw=1.8))
        ax.text(x0 + bw/2, y0 + bh - 2.0, ttl, ha="center", va="center", fontsize=8.9, fontweight="bold", color=c)
        ax.text(x0 + 0.8, y0 + bh - 4.4, txt, ha="left", va="top", fontsize=7.45, linespacing=1.35)
    ax.add_patch(FancyBboxPatch((2, 2.5), 96, 20.5, boxstyle="round,pad=0.6", fc="#f4eef8", ec="#6c3483", lw=1.6))
    ax.text(50, 20.6, "4. Quatre rôles scientifiques conservés (aucun vainqueur universel) & Transition DA SMAP",
            ha="center", va="center", fontsize=9.6, fontweight="bold", color="#5b2c6f")
    ax.text(4, 17.8,
            "• BATS (opt_run=4) : candidat crues, ET GLEAM & Haut-Sebou (meilleur SJ 5/5 ans, domine SIMTOP hors 2018 en hydrométrie ; biais +66 % LC).\n"
            "• Schaake96 (opt_run=3) : candidat étiages JJAS (0,92 m³/s), récessions & stabilité sèche LC (−18 % ; biais −53 % SJ / −76 % Sebou).\n"
            "• SIMTOP (opt_run=2) : compromis volumique 5 ans (|PBIAS| = 19,2 % ; avantage concentré sur 2018, +84 % LC sec).\n"
            "• SIMGM (opt_run=1) : référence historique DA SMAP conservée intacte (meilleur r GRACE ; drainage estival excessif).\n"
            "• DA SMAP : SM1 quasi identique ≠ réponse hydrologique identique ; lien entre r_OL(SM1,SM4) et covariances EnKF d'ensemble à tester.",
            ha="left", va="top", fontsize=7.8, linespacing=1.42)
    save_fig(fig, "fig12_conceptual_mechanisms_and_tradeoffs")

    # --- FS05 New Revision Diagnostic Figure (3 panels: flood censoring, recession taxonomy, SIMGM 2D WB) ---
    fig, axes = plt.subplots(1, 3, figsize=(16.0, 4.9))
    # Panel A: Flood right-edge censoring init vs extended (HYMAP3FP1)
    ax = axes[0]
    f0 = df_fl[(df_fl.window_type == "init_m5_p10") & (df_fl.router == "HYMAP3FP1")].set_index("scheme")
    f1 = df_fl[(df_fl.window_type == "ext_nonoverlap") & (df_fl.router == "HYMAP3FP1")].set_index("scheme")
    ax.bar(x - w/2, [f0.loc[s, "n_cens_right"] for s in SCHEMES], w, color="#c0392b", alpha=0.8, label="Fenêtre initiale [−5, +10 j]")
    ax.bar(x + w/2, [f1.loc[s, "n_cens_right"] for s in SCHEMES], w, color="#2b6cb0", alpha=0.85, label="Fenêtre étendue (≤ +25 j)")
    ax.set_xticks(x); ax.set_xticklabels([DISP[s] for s in SCHEMES]); ax.set_ylabel("Pics censurés en bord droit (/20)")
    ax.set_title("A. Censure des crues sous HyMAP-3 FP1", fontweight="bold", fontsize=10); ax.grid(axis="y", alpha=0.25); ax.legend(fontsize=8)

    # Panel B: Recession exhaustive taxonomy (ALL 2016-2020, LC+SJ summed)
    ax = axes[1]
    ra = df_rec[df_rec["period"] == "ALL_2016_2020"].groupby(["router", "scheme"])[
        ["n_valid_strict_le200d", "n_ultralong_gt200d", "n_nonmono_poor_fit", "n_mono_poor_fit", "n_positive_slope", "n_flat_slope"]
    ].sum()
    labels_b = [f"{'HM2' if r=='HYMAP2L0' else 'HM3'}\n{DISP[s][:4]}" for r in ROUTERS for s in SCHEMES]
    keys_b = [(r, s) for r in ROUTERS for s in SCHEMES]
    xb = np.arange(8)
    cats = [
        ("n_valid_strict_le200d", "#2ca02c", "Valide (τ ≤ 200 j)"),
        ("n_ultralong_gt200d", "#f1c40f", "τ > 200 j"),
        ("n_mono_poor_fit", "#3498db", "Monotone R²<0,8"),
        ("n_nonmono_poor_fit", "#e67e22", "Non-monot. R²<0,8"),
        ("n_positive_slope", "#c0392b", "Pente positive"),
        ("n_flat_slope", "#7f8c8d", "Pente plate"),
    ]
    bot = np.zeros(8)
    for col, cc, lb in cats:
        vals = np.array([ra.loc[k, col] for k in keys_b], float)
        ax.bar(xb, vals, 0.72, bottom=bot, color=cc, label=lb)
        bot += vals
    ax.set_xticks(xb); ax.set_xticklabels(labels_b, fontsize=7.5); ax.set_ylabel("Nombre de segments (LC + SJ)")
    ax.set_title("B. Taxonomie complète des récessions", fontweight="bold", fontsize=10); ax.legend(fontsize=6.8, ncol=2)

    # Panel C: SIMGM 2020 2D tile WB residual vs -Qsb (dWA==0 vs dWA!=0)
    ax = axes[2]
    sd = np.load(f"{CACHE_DIR}/simgm_2020_wb_tiles.npz")
    res, qsb, dwa = sd["res"], sd["qsb"], sd["dWA"]
    m0 = (dwa == 0.0)
    rng = np.random.default_rng(42)
    i0 = rng.choice(np.where(m0)[0], size=min(1500, m0.sum()), replace=False)
    i1 = rng.choice(np.where(~m0)[0], size=min(1500, (~m0).sum()), replace=False)
    ax.scatter(qsb[i1], res[i1], s=5, alpha=0.25, color="#7f8c8d", label=f"ΔWA ≠ 0 ({(~m0).sum()} tuiles)")
    ax.scatter(qsb[i0], res[i0], s=6, alpha=0.4, color="#1f77b4", label=f"ΔWA = 0 ({m0.sum()} tuiles)")
    ax.axhline(-8.58, color="#c0392b", ls="--", lw=1.2, label="±½ ULP×N (±8,58 mm/an)")
    ax.axhline(8.58, color="#c0392b", ls="--", lw=1.0)
    ax.axhline(0.0, color="#333", ls=":", lw=0.7)
    qv = np.linspace(0, 12, 50)
    ax.plot(qv, -qv, color="#e67e22", ls="-.", lw=1.0, label="res = −Qsb (si QIN=0)")
    ax.set_xlim(0, 25); ax.set_ylim(-11.5, 10.5)
    ax.set_xlabel("Qsb annuel 2020 (mm/an)"); ax.set_ylabel("Résidu bilan hydrique tuile (mm/an)")
    ax.set_title("C. Audit 2D bilan SIMGM 2020 (0 tuile < −10 mm)", fontweight="bold", fontsize=9.8)
    ax.grid(alpha=0.25); ax.legend(fontsize=6.6, loc="upper right")

    fig.suptitle("FS05 — Diagnostics méthodologiques de la révision finale : crues, récessions et bilan 2D SIMGM", fontsize=11.8, fontweight="bold")
    fig.tight_layout(rect=[0, 0, 1, 0.94])
    save_fig(fig, "figS05_process_diagnostics_floods_recessions_simgm_wb")


def main():
    df_mat, df_rob = build_matched_pareto()
    build_before_after_csv(df_mat, df_rob)
    build_revised_figures(df_mat, df_rob)
    print("\n[STAGE 3 DONE] Pareto apparie, refinement_before_after_metrics.csv et figures revisees termines !", flush=True)


if __name__ == "__main__":
    main()
