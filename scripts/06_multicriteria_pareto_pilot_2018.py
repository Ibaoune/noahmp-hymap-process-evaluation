#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Exploratory 2018 multi-router Pareto trade-off evaluation across four schemes.

Description:
    Combines 2018 surface flux, daily JJAS low-flow MAE, per-event flood peak
    error, paired recession diagnostics, and runoff partitioning to test strict
    Pareto dominance across three 4-scheme routing configurations.
Inputs:
    Upstream tables in results/hydraulics/tables/ plus configs keys: obs_daily_csv,
    pilot_2018_hymap2_csv, pilot_2018_hymap3_csv, pilot_2018_multicriteria_csv,
    pilot_2018_qs_qsb_csv, routing_output, pilot_2018_routing_hymap3_rivhgt.
Outputs:
    results/multicriteria/tables/{multicriteria_matrix_pilot_2018,
    pareto_dominance_pilot_2018}.csv and results/multicriteria/figures/pareto_tradeoffs_pilot_2018.{png,pdf}.
Usage:
    python scripts/06_multicriteria_pareto_pilot_2018.py
Dependencies:
    NumPy, pandas, netCDF4, Matplotlib; internal module noahmp_hymap_eval.paths.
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
from matplotlib.lines import Line2D

import sys as _sys
from pathlib import Path as _Path
_sys.path.insert(0, str(_Path(__file__).resolve().parents[1] / 'src'))
from noahmp_hymap_eval.paths import load_paths as _load_eval_paths  # noqa: E402
_PATHS = _load_eval_paths()
BASE_DIR = str(_PATHS.noahmp_root)
HYD_TAB = str(_PATHS.out_key("hydraulics", "tables"))
PILOT_MC_CSV = str(_PATHS.input_key("pilot_2018_multicriteria_csv"))
PILOT_QSQ_CSV = str(_PATHS.input_key("pilot_2018_qs_qsb_csv"))
OBS_DAILY = str(_PATHS.obs("obs_daily.csv"))
PILOT_HYMAP2_DAILY = str(_PATHS.input_key("pilot_2018_hymap2_csv"))
PILOT_HYMAP3_DAILY = str(_PATHS.input_key("pilot_2018_hymap3_csv"))
ROUT_OUT = str(_PATHS.input_key("routing_output"))
RIVHGT_DIRS = _PATHS.sim_run("pilot_2018_routing_hymap3_rivhgt")

MC_ROOT = str(_PATHS.out_key("multicriteria", mkdir=True))
TAB_DIR = os.path.join(MC_ROOT, "tables")
FIG_DIR = os.path.join(MC_ROOT, "figures")
for d in [TAB_DIR, FIG_DIR]:
    os.makedirs(d, exist_ok=True)

SCHEMES = ["SIMGM", "SIMTOP", "Schaake96", "BATS"]
COLORS = {"SIMGM": "#1f77b4", "SIMTOP": "#2ca02c", "Schaake96": "#ff7f0e", "BATS": "#9467bd"}
ROUTERS = ["HyMAP2_L0", "HyMAP3_KINE_FP1", "HyMAP3_KINE_HGT"]
SEBOU_CORE = ["ain_timedrine", "azzaba", "pont_de_mdez", "dar_el_hamra"]

plt.rcParams.update({
    "font.family": "sans-serif",
    "font.sans-serif": ["DejaVu Sans"],
    "axes.edgecolor": "#333333",
    "axes.linewidth": 0.8,
})


def load_daily_jjas_mae():
    """Calcule la VRAIE MAE journaliere JJAS (mean(|Qsim(t) - Qobs(t)|)) pour chaque (router, scheme, station)."""
    import netCDF4 as nc
    dates = pd.date_range("2018-01-01", "2018-12-31", freq="D")
    jjas = np.isin(dates.month, [6, 7, 8, 9])
    obs_df = pd.read_csv(OBS_DAILY)
    obs_df["date"] = pd.to_datetime(obs_df["date"])
    obs = {
        sid: obs_df[(obs_df["station_id"] == sid) & (obs_df["q_m3s"] >= 0)].set_index("date")["q_m3s"].reindex(dates).values.astype(float)
        for sid in ["b_l_chafia", "b_s_jabeur"]
    }
    hymap2_df = pd.read_csv(PILOT_HYMAP2_DAILY)
    hymap2_df["date"] = pd.to_datetime(hymap2_df["date"])
    hymap2_col = {"SIMGM": "q_sim_OL_R1_SIMGM", "SIMTOP": "q_sim_OL_R2_SIMTOP", "Schaake96": "q_sim_OL_R3_SCHAAKE96", "BATS": "q_sim_OL_R4_BATS"}
    hymap3_df = pd.read_csv(PILOT_HYMAP3_DAILY)
    hymap3_df["date"] = pd.to_datetime(hymap3_df["date"])

    hgt_dirs = RIVHGT_DIRS
    rc_map = {"b_l_chafia": (75, 71), "b_s_jabeur": (71, 71)}

    out = {}
    for sid in ["b_l_chafia", "b_s_jabeur"]:
        o = obs[sid]
        m = jjas & np.isfinite(o)
        for sch in SCHEMES:
            # HyMAP-2 L0
            s2 = hymap2_df[hymap2_df["station_id"] == sid].set_index("date").reindex(dates)[hymap2_col[sch]].values.astype(float)
            out[("HyMAP2_L0", sch, sid)] = float(np.mean(np.abs(s2[m] - o[m])))
            # HyMAP-3 kinematic FP1
            s3 = hymap3_df[hymap3_df["station_id"] == sid].set_index("date").reindex(dates)[f"Q_{sch}_m3s"].values.astype(float)
            out[("HyMAP3_KINE_FP1", sch, sid)] = float(np.mean(np.abs(s3[m] - o[m])))
            # HyMAP-3 kinematic FP1 +RivHgt (read only JJAS days = 122 files!)
            r, c = rc_map[sid]
            vals = []
            for dt_j in dates[m]:
                nd = dt_j + pd.Timedelta(days=1)
                fp = os.path.join(ROUT_OUT, hgt_dirs[sch], "ROUTING", nd.strftime("%Y%m"), f"LIS_HIST_{nd.strftime('%Y%m%d0000')}.d01.nc")
                with nc.Dataset(fp) as ds:
                    vals.append(float(np.squeeze(ds["Streamflow_tavg"][:])[r, c]))
            out[("HyMAP3_KINE_HGT", sch, sid)] = float(np.mean(np.abs(np.array(vals) - o[m])))
    return out


def pareto_check(sub_df, criteria_list):
    """Dominance de Pareto stricte sur criteria_list = [(col, higher_is_better), ...]."""
    res = {}
    for sa in SCHEMES:
        dom_by, doms = [], []
        for sb in SCHEMES:
            if sa == sb:
                continue
            ge_all, gt_any = True, False
            le_all, lt_any = True, False
            for col, hib in criteria_list:
                va, vb = sub_df.loc[sa, col], sub_df.loc[sb, col]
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
    df_gen = pd.read_csv(os.path.join(HYD_TAB, "streamflow_and_flood_metrics_eight_stations_2018.csv"))
    df_ev = pd.read_csv(os.path.join(HYD_TAB, "flood_events_detail_2018.csv"))
    df_low = pd.read_csv(os.path.join(HYD_TAB, "lowflow_metrics_eight_stations_2018.csv"))
    df_rec = pd.read_csv(os.path.join(HYD_TAB, "recessions_paired_and_common_2018.csv"))
    df_rev = pd.read_csv(PILOT_MC_CSV)
    df_qsq = pd.read_csv(PILOT_QSQ_CSV)

    print("Computing exact daily JJAS MAE from daily hydrographs...", flush=True)
    mae_jjas = load_daily_jjas_mae()

    avail_routers = [r for r in ROUTERS if set(df_gen[df_gen["config"] == r]["scheme"]) == set(SCHEMES)]
    rows = []
    for rtr in avail_routers:
        for sch in SCHEMES:
            g_lc = df_gen[(df_gen["config"] == rtr) & (df_gen["scheme"] == sch) & (df_gen["station_id"] == "b_l_chafia")].iloc[0]
            g_sj = df_gen[(df_gen["config"] == rtr) & (df_gen["scheme"] == sch) & (df_gen["station_id"] == "b_s_jabeur")].iloc[0]
            g_sb = df_gen[(df_gen["config"] == rtr) & (df_gen["scheme"] == sch) & (df_gen["station_id"].isin(SEBOU_CORE))]

            # Explicit per-event median peak error vs error of median peak ratio
            ev_lc = df_ev[(df_ev["config"] == rtr) & (df_ev["scheme"] == sch) & (df_ev["station_id"] == "b_l_chafia")]
            ev_sj = df_ev[(df_ev["config"] == rtr) & (df_ev["scheme"] == sch) & (df_ev["station_id"] == "b_s_jabeur")]
            med_abs_ev_pk_lc = float(ev_lc["Err_peak_pct"].abs().median())
            med_abs_ev_pk_sj = float(ev_sj["Err_peak_pct"].abs().median())
            med_abs_ev_pk_brg = 0.5 * (med_abs_ev_pk_lc + med_abs_ev_pk_sj)
            err_of_med_ratio_brg = 0.5 * (abs(1.0 - g_lc["med_Peak_ratio"]) + abs(1.0 - g_sj["med_Peak_ratio"])) * 100.0

            # Explicit daily JJAS MAE vs absolute error of JJAS seasonal mean
            l_lc = df_low[(df_low["config"] == rtr) & (df_low["scheme"] == sch) & (df_low["station_id"] == "b_l_chafia")].iloc[0]
            l_sj = df_low[(df_low["config"] == rtr) & (df_low["scheme"] == sch) & (df_low["station_id"] == "b_s_jabeur")].iloc[0]
            mae_daily_jjas_brg = 0.5 * (mae_jjas[(rtr, sch, "b_l_chafia")] + mae_jjas[(rtr, sch, "b_s_jabeur")])
            abserr_mean_jjas_brg = 0.5 * (abs(l_lc["Qsim_mean"] - l_lc["Qobs_mean"]) + abs(l_sj["Qsim_mean"] - l_sj["Qobs_mean"]))
            dq95_brg = 0.5 * (abs(l_lc["Q95exc_ann_sim"] - l_lc["Q95exc_ann_obs"]) + abs(l_sj["Q95exc_ann_sim"] - l_sj["Q95exc_ann_obs"]))

            # Recessions: all-valid paired vs common-valid paired + explicit non_reproduit flag
            rc_lc = df_rec[(df_rec["config"] == rtr) & (df_rec["scheme"] == sch) & (df_rec["station_id"] == "b_l_chafia")].iloc[0]
            rc_sj = df_rec[(df_rec["config"] == rtr) & (df_rec["scheme"] == sch) & (df_rec["station_id"] == "b_s_jabeur")].iloc[0]
            rec_rate_lc = rc_lc["n_valid"] / rc_lc["n_obs_segs"] * 100.0 if rc_lc["n_obs_segs"] > 0 else 0.0
            rec_rate_sj = rc_sj["n_valid"] / rc_sj["n_obs_segs"] * 100.0 if rc_sj["n_obs_segs"] > 0 else 0.0
            rec_status_lc = "reproduit" if rec_rate_lc >= 50.0 else "non_reproduit"
            rec_status_sj = "reproduit" if rec_rate_sj >= 50.0 else "non_reproduit"
            tau_logerr_lc = abs(np.log10(rc_lc["tau_ratio_med_valid"])) if (np.isfinite(rc_lc["tau_ratio_med_valid"]) and rc_lc["tau_ratio_med_valid"] > 0 and rec_rate_lc >= 50.0) else np.nan

            # Explicit cumulative Qsb / (Qs + Qsb) annual, wet (Oct-May), dry (JJAS) from exact flux summary columns!
            q_lc = df_qsq[(df_qsq["station_id"] == "b_l_chafia") & (df_qsq["scheme"] == sch)].iloc[0]
            qsb_share_ann_lc = float(q_lc["Qsb_ann_mm"] / (q_lc["Qs_ann_mm"] + q_lc["Qsb_ann_mm"]) * 100.0)
            qsb_share_wet_lc = float(q_lc["Qsb_wet_mm"] / (q_lc["Qs_wet_mm"] + q_lc["Qsb_wet_mm"]) * 100.0)
            qsb_share_jjas_lc = float(q_lc["Qsb_dry_JJAS_mm"] / (q_lc["Qs_dry_JJAS_mm"] + q_lc["Qsb_dry_JJAS_mm"]) * 100.0)
            qsb_share_jja_lc = float(q_lc["Qsb_frac_JJA_pct"])

            rv_lc = df_rev[(df_rev["station_id"] == "b_l_chafia") & (df_rev["scheme"] == sch)].iloc[0]
            rv_sj = df_rev[(df_rev["station_id"] == "b_s_jabeur") & (df_rev["scheme"] == sch)].iloc[0]
            rv_sb = df_rev[(df_rev["station_id"].isin(SEBOU_CORE)) & (df_rev["scheme"] == sch)]

            rows.append({
                "router": rtr, "scheme": sch, "scope": "EXPLORATORY_2018_ONLY",
                "C1_KGE_ann_Bouregreg": round(0.5 * (g_lc["KGE_ann"] + g_sj["KGE_ann"]), 3),
                "C1_KGE_wet_Bouregreg": round(0.5 * (g_lc["KGE_wet"] + g_sj["KGE_wet"]), 3),
                "C1_Med_AbsEventPeakErr_pct": round(med_abs_ev_pk_brg, 1),
                "C1_Err_of_MedPeakRatio_pct": round(err_of_med_ratio_brg, 1),
                "C1_Lag_abs_d_Bouregreg": round(0.5 * (abs(g_lc["med_Lag_days"]) + abs(g_sj["med_Lag_days"])), 2),
                "C2_MAE_daily_JJAS_m3s": round(mae_daily_jjas_brg, 3),
                "C2_AbsErr_mean_JJAS_m3s": round(abserr_mean_jjas_brg, 3),
                "C2_dQ95exc_abs_m3s": round(dq95_brg, 3),
                "C3_Rec_valid_rate_LC_pct": round(rec_rate_lc, 1),
                "C3_Rec_status_LC": rec_status_lc,
                "C3_Rec_status_SJ": rec_status_sj,
                "C3_Tau_log10_err_LC_valid": round(tau_logerr_lc, 3) if np.isfinite(tau_logerr_lc) else np.nan,
                "C3_n_common_valid_LC": int(rc_lc["n_common_valid"]),
                "C3_dtau_med_common_LC_d": round(float(rc_lc["dtau_med_common_d"]), 2) if np.isfinite(rc_lc["dtau_med_common_d"]) else np.nan,
                "C4_AbsPBIAS_Bouregreg_pct": round(0.5 * (abs(g_lc["PBIAS_ann_pct"]) + abs(g_sj["PBIAS_ann_pct"])), 1),
                "C4_KGE_ann_SebouCore": round(float(g_sb["KGE_ann"].mean()), 3),
                "C4_AbsPBIAS_SebouCore_pct": round(float(g_sb["PBIAS_ann_pct"].abs().mean()), 1),
                "C5_AbsET_bias_Bouregreg_pct": round(0.5 * (abs(rv_lc["ET_bias_ann_gleam_pct"]) + abs(rv_sj["ET_bias_ann_gleam_pct"])), 1),
                "C6_SMAP_r_mean": round(float(np.mean([rv_lc["SMAP_ts_r"], rv_sj["SMAP_ts_r"], rv_sb["SMAP_ts_r"].mean()])), 3),
                "C7_Qsb_share_ann_LC_pct": round(qsb_share_ann_lc, 1),
                "C7_Qsb_share_wet_LC_pct": round(qsb_share_wet_lc, 1),
                "C7_Qsb_share_JJAS_LC_pct": round(qsb_share_jjas_lc, 1),
                "C7_Qsb_share_JJA_LC_pct": round(qsb_share_jja_lc, 1),
            })

    df_mat = pd.DataFrame(rows)
    df_mat.to_csv(os.path.join(TAB_DIR, "multicriteria_matrix_pilot_2018.csv"), index=False)

    # Pareto robustness across 3 criterion sets (Section 3 requirement!)
    cset_full = [
        ("C1_KGE_wet_Bouregreg", True),
        ("C1_Med_AbsEventPeakErr_pct", False),
        ("C2_MAE_daily_JJAS_m3s", False),
        ("C3_Tau_log10_err_LC_valid", False),
        ("C4_KGE_ann_SebouCore", True),
        ("C5_AbsET_bias_Bouregreg_pct", False),
    ]
    cset_norec = [c for c in cset_full if c[0] != "C3_Tau_log10_err_LC_valid"]
    cset_with_vol = cset_norec + [("C4_AbsPBIAS_Bouregreg_pct", False)]

    dom_rows = []
    for rtr in avail_routers:
        sub = df_mat[df_mat["router"] == rtr].set_index("scheme")
        p_full = pareto_check(sub, cset_full)
        p_norec = pareto_check(sub, cset_norec)
        p_vol = pareto_check(sub, cset_with_vol)
        for sch in SCHEMES:
            dom_rows.append({
                "router": rtr, "scheme": sch, "scope": "EXPLORATORY_2018_ONLY",
                "pareto_full6": p_full[sch][0], "dom_by_full6": p_full[sch][1], "dominates_full6": p_full[sch][2],
                "pareto_no_rec5": p_norec[sch][0], "dom_by_no_rec5": p_norec[sch][1],
                "pareto_no_rec_plus_pbias6": p_vol[sch][0], "dom_by_plus_pbias6": p_vol[sch][1],
            })
    df_dom = pd.DataFrame(dom_rows)
    df_dom.to_csv(os.path.join(TAB_DIR, "pareto_dominance_pilot_2018.csv"), index=False)

    # Pilot 2018 Pareto figure using exact corrected daily MAE JJAS & median per-event peak error!
    fig, axes = plt.subplots(2, 2, figsize=(13.5, 9.5))
    markers = {"HyMAP2_L0": "o", "HyMAP3_KINE_FP1": "s", "HyMAP3_KINE_HGT": "^"}
    planes = [
        ("C1_KGE_wet_Bouregreg", "C2_MAE_daily_JJAS_m3s", "KGE humide Bouregreg (↑ mieux)", "MAE journalière JJAS (m³/s, ↓ mieux)", "Compromis Crues vs Étiages (MAE journalière JJAS)"),
        ("C1_Med_AbsEventPeakErr_pct", "C4_KGE_ann_SebouCore", "Médiane |Err. pic événement| (%, ↓ mieux)", "KGE annuel Haut-Sebou (↑ mieux)", "Compromis Pics Bouregreg vs Bilan Haut-Sebou"),
        ("C5_AbsET_bias_Bouregreg_pct", "C4_AbsPBIAS_Bouregreg_pct", "|Biais ET GLEAM| (%, ↓ mieux)", "|PBIAS annuel| Bouregreg (%, ↓ mieux)", "Compromis Cohérence ET vs Bilan Volumique"),
        ("C3_Tau_log10_err_LC_valid", "C2_dQ95exc_abs_m3s", "|log10(τ_sim/τ_obs)| LC valides (↓ mieux)", "|ΔQ95 annuel| (m³/s, ↓ mieux)", "Compromis Récessions vs Basses Eaux (2018 explo.)"),
    ]
    for ax, (xc, yc, xl, yl, title) in zip(axes.flat, planes):
        for rtr in avail_routers:
            sub = df_mat[df_mat["router"] == rtr]
            for _, row in sub.iterrows():
                xv, yv = row[xc], row[yc]
                if np.isfinite(xv) and np.isfinite(yv):
                    ax.scatter(xv, yv, s=95, color=COLORS[row["scheme"]], marker=markers.get(rtr, "o"),
                               edgecolors="#222222", lw=0.8, zorder=5)
                    if rtr == avail_routers[0]:
                        ax.annotate(row["scheme"], (xv, yv), xytext=(5, 4), textcoords="offset points",
                                    fontsize=8.5, fontweight="bold", color=COLORS[row["scheme"]])
        ax.set_xlabel(xl, fontsize=9)
        ax.set_ylabel(yl, fontsize=9)
        ax.set_title(title, fontsize=10, fontweight="bold")
        ax.grid(alpha=0.25)

    handles = [Line2D([0], [0], marker="o", color="w", markerfacecolor=COLORS[s], markeredgecolor="#222", ms=8, label=s) for s in SCHEMES]
    handles += [Line2D([0], [0], marker=markers[r], color="w", markerfacecolor="#777", markeredgecolor="#222", ms=8, label=f"Routeur: {r}") for r in avail_routers]
    fig.legend(handles=handles, loc="lower center", ncol=7, fontsize=8.5, frameon=True, bbox_to_anchor=(0.5, 0.01))
    fig.suptitle("Pilote 2018 — Fronts de Pareto multicritères selon le routeur HyMAP", fontsize=12, fontweight="bold")
    fig.tight_layout(rect=[0, 0.06, 1, 0.96])
    for ext in ["png", "pdf"]:
        fig.savefig(os.path.join(FIG_DIR, f"pareto_tradeoffs_pilot_2018.{ext}"), dpi=300 if ext == "png" else None, bbox_inches="tight")
    plt.close(fig)

    print("\n=== PILOT 2018 MULTICRITERIA MATRIX (2018) ===", flush=True)
    print(df_mat[["router", "scheme", "C1_KGE_wet_Bouregreg", "C1_Med_AbsEventPeakErr_pct", "C1_Err_of_MedPeakRatio_pct",
                  "C2_MAE_daily_JJAS_m3s", "C2_AbsErr_mean_JJAS_m3s", "C4_AbsPBIAS_Bouregreg_pct",
                  "C7_Qsb_share_ann_LC_pct", "C7_Qsb_share_wet_LC_pct", "C7_Qsb_share_JJAS_LC_pct"]].to_string(index=False), flush=True)
    print("\n=== PILOT 2018 PARETO ROBUSTNESS (3 CRITERION SETS x 3 ROUTERS) ===", flush=True)
    print(df_dom.to_string(index=False), flush=True)
    print("DONE PILOT 2018 MULTICRITERIA!", flush=True)


if __name__ == "__main__":
    main()
