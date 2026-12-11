#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Unified sensitivity synthesis tables and six publication summary figures.

Description:
    Aggregates ERA5-forcing and Schaake96 SLOPE=0.35 sensitivity evaluation
    tables into unified spin-up/water-balance and before/after delta tables,
    copies the ERA5 forcing audit table, and renders six summary figures.
Inputs:
    Upstream tables in results/sensitivity/{era5_forcing,drainage_slope}/ plus
    configs key era5_forcing_audit_glob (via configs/paths.yaml).
Outputs:
    results/sensitivity/summary/tables/*.csv (3 tables) and
    results/sensitivity/summary/figures/fig_sens01..fig_sens06.{png,pdf}.
Usage:
    python scripts/18_sensitivity_summary_figures.py
Dependencies:
    NumPy, pandas, Matplotlib; internal module noahmp_hymap_eval.paths.
Provenance:
    Adapted from the NoahMP_Morocco simulation repository
    (tag hydro-eval-sims-v1). See docs/NAMING_MAP.md.
Author:
    M. El Aabaribaoune (@um6p)
Created: 2026-12-08    Last modified: 2026-12-10
"""

import glob
import os
import shutil
import sys as _sys
import warnings
from pathlib import Path as _Path

warnings.filterwarnings("ignore")

import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

_sys.path.insert(0, str(_Path(__file__).resolve().parents[1] / "src"))
from noahmp_hymap_eval.paths import load_paths as _load_eval_paths  # noqa: E402

_PATHS = _load_eval_paths()
ERA5_TAB = str(_PATHS.out_key("sensitivity", "era5_forcing"))
SLOPE_TAB = str(_PATHS.out_key("sensitivity", "drainage_slope"))
OUT_ROOT = str(_PATHS.out_key("sensitivity", "summary", mkdir=True))
OUT_TAB = f"{OUT_ROOT}/tables"
OUT_FIG = f"{OUT_ROOT}/figures"
ERA5_AUDIT_GLOB = str(_PATHS.input_key("era5_forcing_audit_glob"))

SEBOU_CORE = {"azzaba", "ain_timedrine", "pont_de_mdez", "dar_el_hamra"}

plt.rcParams.update({
    "font.size": 9, "axes.titlesize": 10, "axes.labelsize": 9,
    "legend.fontsize": 8, "figure.dpi": 150, "savefig.dpi": 300,
    "axes.grid": True, "grid.alpha": 0.28,
})


def save_fig(fig, stem):
    fig.tight_layout()
    fig.savefig(f"{OUT_FIG}/{stem}.png", dpi=300, bbox_inches="tight")
    fig.savefig(f"{OUT_FIG}/{stem}.pdf", bbox_inches="tight")
    plt.close(fig)
    print(f"  [FIG] {stem}.png & .pdf", flush=True)


def build_synthesis_tables(d1, d2):
    os.makedirs(OUT_TAB, exist_ok=True)

    # 1. Spin-up & WB closure summary
    wb_rows = []
    for exp_id, df_s in [("ERA5_forcing", d1["surf"]), ("SLOPE035", d2["surf"])]:
        for cfg, grp in df_s.groupby("config"):
            for tag, yrs in [
                ("spinup", sorted(grp[grp["year"] < 2016]["year"].tolist())),
                ("eval_2016_2020", [2016, 2017, 2018, 2019, 2020]),
                ("wet_2018", [2018]),
                ("dry_2017_19_20", [2017, 2019, 2020]),
            ]:
                sub = grp[grp["year"].isin(yrs)]
                if sub.empty:
                    continue
                wb_rows.append(dict(
                    experiment=exp_id, config=cfg, phase=tag, n_years=len(sub),
                    years=f"{min(yrs)}-{max(yrs)}",
                    P_mm_yr=round(sub["P_mm"].mean(), 2),
                    ET_mm_yr=round(sub["ET_mm"].mean(), 2),
                    TVeg_mm_yr=round(sub["TVeg_mm"].mean(), 2),
                    ESoil_mm_yr=round(sub["ESoil_mm"].mean(), 2),
                    ECanop_mm_yr=round(sub["ECanop_mm"].mean(), 2),
                    Qs_mm_yr=round(sub["Qs_mm"].mean(), 2),
                    Qsb_mm_yr=round(sub["Qsb_mm"].mean(), 2),
                    Qtot_mm_yr=round(sub["Qtot_mm"].mean(), 2),
                    Qsb_frac_mean=round(sub["Qsb_frac"].mean(), 4),
                    SM1_mean=round(sub["SM1"].mean(), 5),
                    SM4_mean=round(sub["SM4"].mean(), 5),
                    LAI_mean=round(sub["LAI_mean"].mean(), 4),
                    dS_active_mm_yr=round(sub["dS_active_mm"].mean(), 3),
                    WB_res_mm_yr=round(sub["WB_res_mm"].mean(), 3),
                    WB_res_max_abs_mm=round(sub["WB_res_mm"].abs().max(), 3),
                ))
    df_wb = pd.DataFrame(wb_rows)
    df_wb.to_csv(f"{OUT_TAB}/sensitivity_spinup_and_water_budget_summary.csv", index=False)

    # 2. Unified before/after performance synthesis
    ba_rows = []

    def add_pair(exp_id, role, pair_name, ref_lbl, new_lbl, dx):
        hyd, lf, fl, rs = dx["hyd"], dx["lf"], dx["fl"], dx["rs"]
        for p in ["ALL_2016_2020", "No2018_4yrs", "WetYr_2018", "DryYrs_17_19_20"]:
            for zname, sids in [
                ("Lalla_Chafia", {"b_l_chafia"}),
                ("Sidi_Jabeur", {"b_s_jabeur"}),
                ("Haut_Sebou_4core", SEBOU_CORE),
            ]:
                hr = hyd[(hyd["config"] == ref_lbl) & (hyd["period"] == p) & (hyd["station_id"].isin(sids))]
                hn = hyd[(hyd["config"] == new_lbl) & (hyd["period"] == p) & (hyd["station_id"].isin(sids))]
                row = dict(
                    experiment=exp_id, comparison_role=role, pair=pair_name,
                    ref_config=ref_lbl, new_config=new_lbl, period=p, zone=zname,
                    KGE_ref=round(float(hr["KGE"].mean()), 4),
                    KGE_new=round(float(hn["KGE"].mean()), 4),
                    dKGE=round(float(hn["KGE"].mean() - hr["KGE"].mean()), 4),
                    PBIAS_ref_pct=round(float(hr["PBIAS_pct"].mean()), 2),
                    PBIAS_new_pct=round(float(hn["PBIAS_pct"].mean()), 2),
                    dPBIAS_pp=round(float(hn["PBIAS_pct"].mean() - hr["PBIAS_pct"].mean()), 2),
                    r_ref=round(float(hr["r"].mean()), 4),
                    r_new=round(float(hn["r"].mean()), 4),
                )
                if len(sids) == 1:
                    sid = next(iter(sids))
                    lfr = lf[(lf["config"] == ref_lbl) & (lf["period"] == p) & (lf["station_id"] == sid)]
                    lfn = lf[(lf["config"] == new_lbl) & (lf["period"] == p) & (lf["station_id"] == sid)]
                    if not lfr.empty and not lfn.empty:
                        row["MAE_JJAS_ref"] = round(float(lfr["MAE_JJAS"].iloc[0]), 4)
                        row["MAE_JJAS_new"] = round(float(lfn["MAE_JJAS"].iloc[0]), 4)
                        row["dMAE_JJAS"] = round(row["MAE_JJAS_new"] - row["MAE_JJAS_ref"], 4)
                        row["Q95_sim_ref"] = round(float(lfr["Q95_sim"].iloc[0]), 4)
                        row["Q95_sim_new"] = round(float(lfn["Q95_sim"].iloc[0]), 4)
                        row["sim_days_le010_ref"] = int(lfr["sim_days_le010"].iloc[0])
                        row["sim_days_le010_new"] = int(lfn["sim_days_le010"].iloc[0])
                    rsr = rs[(rs["config"] == ref_lbl) & (rs["period"] == p) & (rs["station_id"] == sid)]
                    rsn = rs[(rs["config"] == new_lbl) & (rs["period"] == p) & (rs["station_id"] == sid)]
                    if not rsr.empty and not rsn.empty:
                        row["rec_adm_pct_ref"] = float(rsr["pct_admissible_exp"].iloc[0])
                        row["rec_adm_pct_new"] = float(rsn["pct_admissible_exp"].iloc[0])
                        row["rec_mono_pct_ref"] = float(rsr["pct_strict_monotone_exp"].iloc[0])
                        row["rec_mono_pct_new"] = float(rsn["pct_strict_monotone_exp"].iloc[0])
                    if p == "ALL_2016_2020":
                        flr = fl[(fl["config"] == ref_lbl) & (fl["station_id"] == sid)]
                        fln = fl[(fl["config"] == new_lbl) & (fl["station_id"] == sid)]
                        row["flood_med_err_peak_ref"] = round(float(flr["Err_peak_pct"].median()), 1)
                        row["flood_med_err_peak_new"] = round(float(fln["Err_peak_pct"].median()), 1)
                        row["flood_med_err_vol_ref"] = round(float(flr.loc[flr["obs_complete"], "Err_vol_pct"].median()), 1)
                        row["flood_med_err_vol_new"] = round(float(fln.loc[fln["obs_complete"], "Err_vol_pct"].median()), 1)
                        row["flood_cens_right_ref"] = int(flr["censored_right"].sum())
                        row["flood_cens_right_new"] = int(fln["censored_right"].sum())
                ba_rows.append(row)

    add_pair("ERA5_forcing", "primary_causal_precip", "BATS_ERA5_vs_IMERG", "R4_BATS_IMERG_ref", "R4_BATS_ERA5", d1)
    add_pair("ERA5_forcing", "primary_causal_precip", "SCHAAKE96_ERA5_vs_IMERG", "R3_SCHAAKE96_IMERG_ref", "R3_SCHAAKE96_ERA5", d1)
    add_pair("SLOPE035", "primary_causal_slope", "SCHAAKE96_SLOPE035_vs_010", "R3_SLOPE010_ref", "R3_SLOPE035", d2)
    add_pair("SLOPE035", "secondary_comparator_only", "SCHAAKE96_SLOPE035_vs_BATS", "R4_BATS_ref", "R3_SLOPE035", d2)

    df_ba = pd.DataFrame(ba_rows)
    df_ba.to_csv(f"{OUT_TAB}/sensitivity_before_after_synthesis.csv", index=False)

    # Copy ERA5 forcing audit table if present
    aud = glob.glob(ERA5_AUDIT_GLOB)
    if aud:
        shutil.copy2(aud[0], f"{OUT_TAB}/era5_ldt_forcing_audit.csv")
    return df_wb, df_ba


def make_figures(d1, d2, df_ba):
    os.makedirs(OUT_FIG, exist_ok=True)
    c_bats_i, c_bats_e = "#1f77b4", "#0b3c6d"
    c_sch_i, c_sch_e = "#2ca02c", "#0f5e24"
    c_s35 = "#d95f02"

    # Fig sens01: ERA5 vs IMERG surface fluxes 2014-2020
    s1 = d1["surf"]
    fig, axes = plt.subplots(2, 3, figsize=(12.5, 6.8), sharex=True)
    panels = [("P_mm", "Précipitations P (mm/an)"), ("ET_mm", "Évapotranspiration ET (mm/an)"),
              ("Qs_mm", "Ruissellement surface Qs (mm/an)"), ("Qsb_mm", "Drainage souterrain Qsb (mm/an)"),
              ("SM4", "Humidité sol L4 (m³/m³)"), ("WB_res_mm", "Résidu bilan hydrique (mm/an)")]
    styles = [
        ("R4_BATS_IMERG_ref", "BATS IMERG (réf.)", c_bats_i, "--", "o"),
        ("R4_BATS_ERA5", "BATS ERA5", c_bats_e, "-", "s"),
        ("R3_SCHAAKE96_IMERG_ref", "Schaake96 IMERG (réf.)", c_sch_i, "--", "^"),
        ("R3_SCHAAKE96_ERA5", "Schaake96 ERA5", c_sch_e, "-", "D"),
    ]
    for ax, (col, title) in zip(axes.ravel(), panels):
        for cfg, lbl, colr, ls, mk in styles:
            sub = s1[s1["config"] == cfg].sort_values("year")
            ax.plot(sub["year"], sub[col], label=lbl, color=colr, ls=ls, marker=mk, lw=1.6, ms=4.5)
        ax.axvspan(2013.8, 2015.5, color="#e0e0e0", alpha=0.45, label="Spin-up" if col == "P_mm" else None)
        ax.set_title(title)
        if col == "WB_res_mm":
            ax.axhline(0, color="k", lw=0.7, ls=":")
    axes[0, 0].legend(loc="lower left", frameon=True, framealpha=0.88, fontsize=7.2)
    fig.suptitle("Forçage ERA5 — Flux de surface, humidité profonde et bilan hydrique : ERA5 horaire vs IMERG (2014–2020)", fontweight="bold")
    save_fig(fig, "fig_sens01_era5_vs_imerg_surface_wb")

    # Fig sens02: Hydrometry KGE & PBIAS across periods (BATS & Schaake96 separately)
    hyd1 = d1["hyd"]
    fig, axes = plt.subplots(2, 2, figsize=(11.5, 7.2))
    periods = ["ALL_2016_2020", "No2018_4yrs", "WetYr_2018", "DryYrs_17_19_20"]
    plabs = ["2016–2020", "Hors 2018", "2018 (hum.)", "Sèches\n(17/19/20)"]
    zones = [("Lalla Chafia", {"b_l_chafia"}), ("Sidi Jabeur", {"b_s_jabeur"}), ("Haut-Sebou (4 cœur)", SEBOU_CORE)]
    x = np.arange(len(periods))
    w = 0.25
    for ri, (sch, cr, ce, sname) in enumerate([
        ("R4_BATS", c_bats_i, c_bats_e, "R4_BATS"),
        ("R3_SCHAAKE96", c_sch_i, c_sch_e, "R3_SCHAAKE96"),
    ]):
        for ci, (met, ylab, tmet) in enumerate([("KGE", "KGE (−)", "KGE"), ("PBIAS_pct", "PBIAS (%)", "PBIAS (%)")]):
            ax = axes[ri, ci]
            for zi, (zlab, zids) in enumerate(zones):
                vr = [hyd1[(hyd1["config"] == f"{sch}_IMERG_ref") & (hyd1["period"] == p) & (hyd1["station_id"].isin(zids))][met].mean() for p in periods]
                ve = [hyd1[(hyd1["config"] == f"{sch}_ERA5") & (hyd1["period"] == p) & (hyd1["station_id"].isin(zids))][met].mean() for p in periods]
                off = (zi - 1) * w
                ax.bar(x + off - w * 0.22, vr, width=w * 0.42, alpha=0.55, edgecolor="k", lw=0.4,
                       label=f"{zlab} IMERG" if ri == 0 and ci == 0 else None, color=["#66c2a5", "#fc8d62", "#8da0cb"][zi])
                ax.bar(x + off + w * 0.22, ve, width=w * 0.42, hatch="//", edgecolor="k", lw=0.5,
                       label=f"{zlab} ERA5" if ri == 0 and ci == 0 else None, color=["#1b9e77", "#d95f02", "#7570b3"][zi])
            ax.axhline(0, color="k", lw=0.7)
            ax.set_xticks(x); ax.set_xticklabels(plabs)
            ax.set_ylabel(ylab)
            ax.set_title(f"{sname} — {tmet} (HyMAP-2 linres=0)")
    axes[0, 0].set_ylim(0, 0.74)
    axes[0, 0].legend(ncol=2, fontsize=6.8, loc="upper right", framealpha=0.92)
    fig.suptitle("Forçage ERA5 — Sensibilité hydrométrique ERA5 vs IMERG par régime hydrologique (2016–2020)", fontweight="bold")
    save_fig(fig, "fig_sens02_era5_vs_imerg_streamflow")

    # Fig sens03: Floods, low flows & recessions (ERA5 sensitivity)
    fig, axes = plt.subplots(1, 3, figsize=(12.2, 4.1))
    cfgs1 = ["R4_BATS_IMERG_ref", "R4_BATS_ERA5", "R3_SCHAAKE96_IMERG_ref", "R3_SCHAAKE96_ERA5"]
    clabs1 = ["BATS\nIMERG", "BATS\nERA5", "SCH96\nIMERG", "SCH96\nERA5"]
    x4 = np.arange(4)
    lf1 = d1["lf"][d1["lf"]["period"] == "ALL_2016_2020"]
    for i, sid in enumerate(["b_l_chafia", "b_s_jabeur"]):
        vals = [lf1[(lf1["config"] == c) & (lf1["station_id"] == sid)]["MAE_JJAS"].mean() for c in cfgs1]
        axes[0].bar(x4 + (i - 0.5) * 0.36, vals, 0.34, label="Lalla Chafia" if i == 0 else "Sidi Jabeur",
                    color="#4c72b0" if i == 0 else "#dd8452")
    axes[0].set_xticks(x4); axes[0].set_xticklabels(clabs1); axes[0].set_ylabel("MAE JJAS (m³/s)")
    axes[0].set_title("Étiages JJAS (2016–2020)"); axes[0].legend()
    fl1 = d1["fl"]
    pk = [fl1[fl1["config"] == c]["Err_peak_pct"].median() for c in cfgs1]
    vl = [fl1[(fl1["config"] == c) & (fl1["obs_complete"])]["Err_vol_pct"].median() for c in cfgs1]
    axes[1].bar(x4 - 0.18, pk, 0.34, label="Err. pic méd. (%)", color="#55a868")
    axes[1].bar(x4 + 0.18, vl, 0.34, label="Err. vol. méd. (%)", color="#c44e52")
    axes[1].axhline(0, color="k", lw=0.7); axes[1].set_xticks(x4); axes[1].set_xticklabels(clabs1)
    axes[1].set_ylabel("Erreur médiane (%)"); axes[1].set_title("Crues (fenêtres étendues)"); axes[1].legend()
    rs1 = d1["rs"][d1["rs"]["period"] == "ALL_2016_2020"]
    adm = [rs1[rs1["config"] == c]["pct_admissible_exp"].mean() for c in cfgs1]
    mon = [rs1[rs1["config"] == c]["pct_strict_monotone_exp"].mean() for c in cfgs1]
    axes[2].bar(x4 - 0.18, adm, 0.34, label="Exp. admissibles (R²≥0,80)", color="#8172b3")
    axes[2].bar(x4 + 0.18, mon, 0.34, label="Monotonie stricte", color="#ccb974")
    axes[2].axhline(50, color="r", lw=0.8, ls="--", label="Seuil 50 %")
    axes[2].set_xticks(x4); axes[2].set_xticklabels(clabs1); axes[2].set_ylim(0, 100)
    axes[2].set_ylabel("Segments (%)"); axes[2].set_title("Tarissements (moy. LC & SJ)"); axes[2].legend(fontsize=7)
    fig.suptitle("Forçage ERA5 — Étiages JJAS, crues et tarissements : ERA5 vs IMERG (HyMAP-2 L0)", fontweight="bold")
    save_fig(fig, "fig_sens03_era5_vs_imerg_extremes_recessions")

    # Fig sens04: SLOPE=0.35 relaxation 2013-2021 + surface fluxes
    r2, s2 = d2["rst"], d2["surf"]
    fig, axes = plt.subplots(2, 3, figsize=(12.5, 6.8))
    st2 = [
        ("R3_SLOPE010_ref", "Schaake96 SLOPE=0,10 (réf.)", c_sch_i, "-", "o"),
        ("R3_SLOPE035", "Schaake96 SLOPE=0,35", c_s35, "-", "s"),
        ("R4_BATS_ref", "BATS (comp. secondaire)", c_bats_i, ":", "^"),
    ]
    for ax, (col, title) in zip(axes[0], [
        ("SMC_L4", "Relaxation SMC_L4 au 1er janv. (m³/m³)"),
        ("SoilStor_0_2m_mm", "Stock sol actif 0–2 m au 1er janv. (mm)"),
        ("SMC_L3", "Humidité sol L3 au 1er janv. (m³/m³)"),
    ]):
        for cfg, lbl, cr, ls, mk in st2:
            sub = r2[r2["config"] == cfg].sort_values("year_jan1")
            ax.plot(sub["year_jan1"], sub[col], label=lbl, color=cr, ls=ls, marker=mk, lw=1.6, ms=4.5)
        ax.axvspan(2012.9, 2016.0, color="#e0e0e0", alpha=0.45, label="Spin-up 2013–15" if col == "SMC_L4" else None)
        ax.set_title(title)
    axes[0, 0].legend(fontsize=7.3, loc="best")
    for ax, (col, title) in zip(axes[1], [
        ("Qsb_mm", "Drainage souterrain Qsb (mm/an)"),
        ("Qs_mm", "Ruissellement surface Qs (mm/an)"),
        ("ET_mm", "Évapotranspiration ET (mm/an)"),
    ]):
        for cfg, lbl, cr, ls, mk in st2:
            sub = s2[s2["config"] == cfg].sort_values("year")
            ax.plot(sub["year"], sub[col], label=lbl, color=cr, ls=ls, marker=mk, lw=1.6, ms=4.5)
        ax.axvspan(2012.8, 2015.5, color="#e0e0e0", alpha=0.45)
        ax.set_title(title)
    fig.suptitle("Sensibilité drainage — Relaxation profonde (2013–2015) et flux annuels : Schaake96 SLOPE 0,35 vs 0,10", fontweight="bold")
    save_fig(fig, "fig_sens04_slope035_relaxation_and_surface")

    # Fig sens05: SLOPE=0.35 hydrometry & low-flow/recession tradeoff
    hyd2, rs2 = d2["hyd"], d2["rs"]
    fig, axes = plt.subplots(1, 3, figsize=(12.5, 4.3))
    cfgs2 = ["R3_SLOPE010_ref", "R3_SLOPE035", "R4_BATS_ref"]
    clabs2 = ["SLOPE=0,10", "SLOPE=0,35", "BATS (sec.)"]
    cols2 = [c_sch_i, c_s35, c_bats_i]
    zx = np.arange(3)
    for ci, (met, title) in enumerate([("KGE", "KGE 2016–2020"), ("PBIAS_pct", "PBIAS 2016–2020 (%)")]):
        ax = axes[ci]
        for i, (c, lb, cr) in enumerate(zip(cfgs2, clabs2, cols2)):
            vals = [hyd2[(hyd2["config"] == c) & (hyd2["period"] == "ALL_2016_2020") & (hyd2["station_id"].isin(zids))][met].mean()
                    for _, zids in zones]
            ax.bar(zx + (i - 1) * 0.26, vals, 0.24, label=lb, color=cr, alpha=0.9 if i < 2 else 0.55,
                   hatch="" if i < 2 else "..", edgecolor="k", lw=0.4)
        ax.axhline(0, color="k", lw=0.7); ax.set_xticks(zx)
        ax.set_xticklabels(["Lalla Chafia", "Sidi Jabeur", "Haut-Sebou\n(4 cœur)"]); ax.set_title(title)
        if ci == 0:
            ax.legend(fontsize=7.5)
    rs2a = rs2[rs2["period"] == "ALL_2016_2020"]
    x3 = np.arange(3)
    adm2 = [rs2a[rs2a["config"] == c]["pct_admissible_exp"].mean() for c in cfgs2]
    mon2 = [rs2a[rs2a["config"] == c]["pct_strict_monotone_exp"].mean() for c in cfgs2]
    axes[2].bar(x3 - 0.18, adm2, 0.34, label="Exp. admissibles (%)", color="#8172b3")
    axes[2].bar(x3 + 0.18, mon2, 0.34, label="Monotonie stricte (%)", color="#ccb974")
    axes[2].axhline(50, color="r", lw=0.8, ls="--", label="Seuil 50 %")
    axes[2].set_xticks(x3); axes[2].set_xticklabels(clabs2); axes[2].set_ylim(0, 100)
    axes[2].set_title("Tarissements moy. LC & SJ (%)"); axes[2].legend(fontsize=7)
    fig.suptitle("Sensibilité drainage — Compromis débits Haut-Sebou / Sidi Jabeur vs tarissements (test de sensibilité ≠ calibration)", fontweight="bold")
    save_fig(fig, "fig_sens05_slope035_streamflow_tradeoff")

    # Fig sens06: Compact before/after delta summary
    prim = df_ba[df_ba["comparison_role"].str.startswith("primary_")]
    fig, axes = plt.subplots(1, 2, figsize=(11.5, 4.3))
    pairs = ["BATS_ERA5_vs_IMERG", "SCHAAKE96_ERA5_vs_IMERG", "SCHAAKE96_SLOPE035_vs_010"]
    plb = ["BATS\n(ERA5−IMERG)", "SCH96\n(ERA5−IMERG)", "SCH96\n(SLOPE 0,35−0,10)"]
    xp = np.arange(3)
    for ci, (col, ylab, title) in enumerate([
        ("dKGE", "ΔKGE (−)", "Variation ΔKGE (2016–2020)"),
        ("dPBIAS_pp", "ΔPBIAS (points de %)", "Variation ΔPBIAS (2016–2020)"),
    ]):
        ax = axes[ci]
        for zi, (zkey, zlab, cr) in enumerate([
            ("Lalla_Chafia", "Lalla Chafia", "#1b9e77"),
            ("Sidi_Jabeur", "Sidi Jabeur", "#d95f02"),
            ("Haut_Sebou_4core", "Haut-Sebou (4 cœur)", "#7570b3"),
        ]):
            vals = [prim[(prim["pair"] == pr) & (prim["period"] == "ALL_2016_2020") & (prim["zone"] == zkey)][col].mean() for pr in pairs]
            ax.bar(xp + (zi - 1) * 0.25, vals, 0.23, label=zlab, color=cr, edgecolor="k", lw=0.4)
        ax.axhline(0, color="k", lw=0.8); ax.set_xticks(xp); ax.set_xticklabels(plb)
        ax.set_ylabel(ylab); ax.set_title(title)
        if ci == 0:
            ax.legend()
    fig.suptitle("Synthèse sensibilités — Effets directs ΔKGE et ΔPBIAS (sensibilités ciblées, HyMAP-2 linres=0)", fontweight="bold")
    save_fig(fig, "fig_sens06_sensitivity_before_after_summary")


def main():
    d1 = dict(
        surf=pd.read_csv(f"{ERA5_TAB}/era5_surface_annual.csv"),
        rst=pd.read_csv(f"{ERA5_TAB}/era5_restarts_relaxation.csv"),
        hyd=pd.read_csv(f"{ERA5_TAB}/era5_streamflow_ten_stations.csv"),
        lf=pd.read_csv(f"{ERA5_TAB}/era5_lowflows_daily.csv"),
        fl=pd.read_csv(f"{ERA5_TAB}/era5_floods_extended_nonoverlap.csv"),
        rs=pd.read_csv(f"{ERA5_TAB}/era5_recessions_summary.csv"),
    )
    d2 = dict(
        surf=pd.read_csv(f"{SLOPE_TAB}/slope035_surface_annual.csv"),
        rst=pd.read_csv(f"{SLOPE_TAB}/slope035_restarts_relaxation_2013_2021.csv"),
        hyd=pd.read_csv(f"{SLOPE_TAB}/slope035_streamflow_ten_stations.csv"),
        lf=pd.read_csv(f"{SLOPE_TAB}/slope035_lowflows_daily.csv"),
        fl=pd.read_csv(f"{SLOPE_TAB}/slope035_floods_extended_nonoverlap.csv"),
        rs=pd.read_csv(f"{SLOPE_TAB}/slope035_recessions_summary.csv"),
    )
    df_wb, df_ba = build_synthesis_tables(d1, d2)
    make_figures(d1, d2, df_ba)
    print("[SENSITIVITY SUMMARY TABLES & FIGURES COMPLETE]", flush=True)


if __name__ == "__main__":
    main()
