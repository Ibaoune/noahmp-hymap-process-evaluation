#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Figures and summary tables for the HyMAP expert review dossier (Augusto Getirana).

Description:
    Generates the six shareable (strictly ABH-free, Class C) figures and seven
    shareable summary tables under results/review_augusto/shareable/, plus two
    internal-only observed-hydrograph figures and complete 10-station tables
    under results/review_augusto/internal/ (watermarked INTERNAL and strictly
    git-ignored):
      Shareable figures:
        1. fig01_hydraulic_parameters_maps_and_hist.png
        2. fig02_remap_volume_by_basin.png
        3. fig03_process_evaluation_synthesis.png
        4. fig04_sebou_bias_and_sensitivity.png
        5. fig05_hymap2_vs_hymap3_2018_floods.png
        6. fig06_floodplain_storage_and_variants.png
      Internal figures (observed gauge comparisons, never shared externally):
        A1. figA1_internal_observed_hydrographs_2018.png
        A2. figA2_internal_sebou_monthly_hydrographs.png
Inputs:
    Validated result tables under results/{four_schemes,hydraulics,
    process_metrics,sensitivity}/, LDT NetCDF files, native HyMAP binaries,
    2018 routing outputs, remapped 2018 runoff files, configs/experiments.yaml,
    and (for internal outputs only) local hydrometric observations — all
    resolved via configs/paths.yaml.
Outputs:
    results/review_augusto/shareable/figures/*.png
    results/review_augusto/shareable/tables/*.csv
    results/review_augusto/internal/figures/*.png
    results/review_augusto/internal/tables/*.csv
Usage:
    PYTHONPATH=src python scripts/19_augusto_review_figures.py
Dependencies:
    NumPy, pandas, netCDF4, PyYAML, Matplotlib; internal module
    noahmp_hymap_eval.paths.
Provenance:
    Standalone post-processing in noahmp-hymap-process-evaluation reading
    NoahMP_Morocco (tag hydro-eval-sims-v1) in read-only mode.
Author:
    M. El Aabaribaoune (@um6p)
Created: 2026-12-15    Last modified: 2026-12-16
"""

from __future__ import annotations

import glob
import os
import sys
import warnings
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

warnings.filterwarnings("ignore")

import matplotlib
matplotlib.use("Agg")
import matplotlib.dates as mdates
import matplotlib.pyplot as plt
from matplotlib.colors import LogNorm, TwoSlopeNorm
import netCDF4 as nc
import numpy as np
import pandas as pd
import yaml

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))
from noahmp_hymap_eval.paths import load_paths  # noqa: E402

PATHS = load_paths()
REPO_ROOT = PATHS.repo_root
RES = PATHS.output_root
OUT_ROOT = PATHS.out_dir("review_augusto")

SHARE_DIR = OUT_ROOT / "shareable"
INT_DIR = OUT_ROOT / "internal"
FIG_SHARE = SHARE_DIR / "figures"
TAB_SHARE = SHARE_DIR / "tables"
FIG_INT = INT_DIR / "figures"
TAB_INT = INT_DIR / "tables"

for _d in (FIG_SHARE, TAB_SHARE, FIG_INT, TAB_INT):
    _d.mkdir(parents=True, exist_ok=True)

plt.rcParams.update({
    "font.family": "sans-serif",
    "font.sans-serif": ["DejaVu Sans"],
    "font.size": 8.5,
    "axes.titlesize": 9.2,
    "axes.labelsize": 8.5,
    "xtick.labelsize": 7.8,
    "ytick.labelsize": 7.8,
    "legend.fontsize": 7.5,
    "axes.edgecolor": "#333333",
    "axes.linewidth": 0.7,
    "figure.facecolor": "white",
})

SCHEMES_ORDER = ["SIMGM", "SIMTOP", "SCHAAKE96", "BATS"]
SCHEME_DISPLAY = {
    "SIMGM": "SIMGM",
    "SIMTOP": "SIMTOP",
    "SCHAAKE96": "Schaake96",
    "Schaake96": "Schaake96",
    "BATS": "BATS",
}
ROUTERS_ORDER = ["HYMAP2L0", "HYMAP3FP1"]
ROUTER_DISPLAY = {"HYMAP2L0": "HyMAP-2 L0", "HYMAP3FP1": "HyMAP-3 FP1"}
CORE_SEBOU_4 = ["ain_timedrine", "azzaba", "dar_el_hamra", "pont_de_mdez"]
SEBOU_LABELS = {
    "azzaba": "Azzaba",
    "ain_timedrine": "Ain Timedrine",
    "pont_de_mdez": "Pont de Mdez",
    "dar_el_hamra": "Dar El Hamra",
}

GAUGE_CELLS = {
    "b_l_chafia": (75, 71, "Lalla Chafia"),
    "b_s_jabeur": (71, 71, "Sidi Jabeur"),
}
MAP_GAUGES = [
    ("LC", 75, 71, "^"),
    ("SJ", 71, 71, "^"),
    ("AZ", 75, 108, "o"),
    ("AT", 74, 108, "o"),
    ("PM", 72, 109, "o"),
    ("DH", 75, 112, "o"),
]


def _read_one_2018_run(args: tuple[str, str, str, np.ndarray]) -> tuple[str, np.ndarray, dict[str, np.ndarray]]:
    """Read 365 daily domain FloodStor (Mm3) and daily gauge Streamflow (m3/s) for 2018."""
    key, rout_dir_str, subdir, active_mask = args
    rout_dir = Path(rout_dir_str) / subdir / "ROUTING"
    dates = pd.date_range("2018-01-01", "2018-12-31", freq="D")
    n = len(dates)
    fldsto = np.full(n, np.nan, dtype=np.float64)
    q_st = {sid: np.full(n, np.nan, dtype=np.float64) for sid in GAUGE_CELLS}
    for i, dt in enumerate(dates):
        nd = dt + pd.Timedelta(days=1)
        fp = rout_dir / nd.strftime("%Y%m") / f"LIS_HIST_{nd.strftime('%Y%m%d0000')}.d01.nc"
        if not fp.exists():
            continue
        with nc.Dataset(fp) as ds:
            fs = np.squeeze(ds["FloodStor_tavg"][:].filled(0.0)).astype(np.float64)
            sf = np.squeeze(ds["Streamflow_tavg"][:].filled(np.nan)).astype(np.float64)
            fldsto[i] = float(np.sum(fs[active_mask]) / 1e6)
            for sid, (r, c, _) in GAUGE_CELLS.items():
                q_st[sid][i] = float(sf[r, c])
    return key, fldsto, q_st


def build_fig01_hydraulic_params() -> None:
    """Fig 1 (shareable): Maps + histograms of rivman, rivhgt, fldman, rivwth, and grarea/geom_area."""
    print("[Fig 1] Hydraulic parameters maps & histograms (5 fields)...", flush=True)
    ldt_corr = PATHS.input_key("ldt_hymap")
    pdir = PATHS.input_key("hymap_native_params")
    ldt_hgt = PATHS.nm_in("routing_sensitivity_hydraulics_2018/ldt_exp/lis_input_hydraulics_rivhgt.d01.nc")

    with nc.Dataset(ldt_corr) as d, nc.Dataset(ldt_hgt) as dh:
        lat = d["lat"][:].astype(np.float64)
        lon = d["lon"][:].astype(np.float64)
        mask = d["HYMAP_basin_mask"][:].filled(0) == 1
        rivman = d["HYMAP_river_roughness"][:].filled(np.nan).astype(np.float64)
        rivhgt = d["HYMAP_river_height"][:].filled(np.nan).astype(np.float64)
        fldman = d["HYMAP_floodplain_roughness"][:].filled(np.nan).astype(np.float64)
        rivwth = d["HYMAP_river_width"][:].filled(np.nan).astype(np.float64)
        grarea = d["HYMAP_grid_area"][:].filled(np.nan).astype(np.float64)
        rivhgt_exp = dh["HYMAP_river_height"][:].filled(np.nan).astype(np.float64)

    rivwth_pure = np.fromfile(pdir / "lis_rivwth_005.bin", dtype=">f4").reshape(120, 180).astype(np.float64)
    r_earth = 6371000.0
    geom_area = (r_earth**2) * (np.sin(np.radians(lat + 0.025)) - np.sin(np.radians(lat - 0.025))) * np.radians(0.05)
    area_ratio = grarea / geom_area

    stat_rows = []
    for nm, arr, unit in [
        ("rivman", rivman, "s m-1/3"),
        ("rivhgt", rivhgt, "m"),
        ("rivhgt_sensitivity", rivhgt_exp, "m"),
        ("fldman", fldman, "s m-1/3"),
        ("rivwth_merged", rivwth, "m"),
        ("rivwth_pure", rivwth_pure, "m"),
        ("grarea_km2", grarea / 1e6, "km2"),
        ("geom_area_km2", geom_area / 1e6, "km2"),
        ("grarea_over_geom_area", area_ratio, "ratio"),
    ]:
        v = arr[mask]
        qs = np.nanpercentile(v, [0, 5, 25, 50, 75, 95, 100])
        stat_rows.append({
            "parameter": nm, "units": unit, "n_active": int(mask.sum()),
            "min": qs[0], "p05": qs[1], "p25": qs[2], "median": qs[3],
            "mean": float(np.nanmean(v)), "p75": qs[4], "p95": qs[5], "max": qs[6],
        })
    pd.DataFrame(stat_rows).to_csv(TAB_SHARE / "summary_hydraulic_params.csv", index=False)

    fig, axes = plt.subplots(5, 2, figsize=(10.6, 11.4), gridspec_kw={"width_ratios": [1.18, 1.0], "hspace": 0.42, "wspace": 0.24})

    specs = [
        ("rivman", rivman, "s m⁻¹/³", "(a) River Manning n (rivman) — 99.94% pinned at 0.10416",
         "YlOrRd", None, 0.100, 0.105, "hist_rivman"),
        ("rivhgt", rivhgt, "m", "(b) River bankfull height (rivhgt) — 99.94% at 0.50 m floor",
         "viridis", None, 0.495, 0.555, "hist_rivhgt"),
        ("fldman", fldman, "s m⁻¹/³", "(c) Floodplain Manning n (fldman) — everywhere < rivman",
         "PuBuGn", None, 0.035, 0.078, "hist_fldman"),
        ("rivwth", np.maximum(rivwth, 1.0), "m (log)", "(d) River width merged (rivwth_merged) vs pure allometric",
         "plasma", LogNorm(vmin=5, vmax=1200), None, None, "hist_rivwth"),
        ("area_ratio", area_ratio, "grarea / geom", "(e) MERIT unit-catchment ratio (grarea / 0.05° geom. area)",
         "RdBu_r", TwoSlopeNorm(vmin=0.1, vcenter=1.0, vmax=3.0), None, None, "hist_ratio"),
    ]

    for r_i, (key, arr, clbl, title, cmap, norm, vmin, vmax, hmode) in enumerate(specs):
        axm, axh = axes[r_i, 0], axes[r_i, 1]
        data = np.where(mask, arr, np.nan)
        im = axm.pcolormesh(lon, lat, data, cmap=cmap, norm=norm, vmin=vmin, vmax=vmax, shading="auto")
        for _, rr, cc, mk in MAP_GAUGES:
            axm.scatter(lon[rr, cc], lat[rr, cc], s=22, color="#111111", edgecolor="white", lw=0.6, marker=mk, zorder=6)
        axm.set_title(title, loc="left", fontsize=8.5, fontweight="bold")
        axm.set_ylabel("Lat (°N)", fontsize=7.6)
        if r_i == 4:
            axm.set_xlabel("Longitude (°E)", fontsize=7.6)
        cb = fig.colorbar(im, ax=axm, shrink=0.92, pad=0.02)
        cb.set_label(clbl, fontsize=7.4)
        cb.ax.tick_params(labelsize=7.0)

        v = arr[mask]
        if hmode == "hist_rivman":
            axh.hist(v, bins=np.linspace(0.03, 0.11, 45), color="#d7301f", alpha=0.85, label="rivman (LDT)")
            axh.hist(fldman[mask], bins=np.linspace(0.03, 0.11, 45), color="#2b8cbe", alpha=0.60, label="fldman (LDT)")
            axh.axvline(0.035, color="#e7298a", ls="--", lw=1.2, label="RivMan test (0.035)")
            axh.set_xlabel("Manning n (s m⁻¹/³)", fontsize=7.6)
            axh.legend(fontsize=6.8, loc="upper center")
            s_txt = "rivman: 99.94% = 0.10416\nrivman > fldman: 100.0%"
        elif hmode == "hist_rivhgt":
            bins = np.linspace(0.45, 3.0, 45)
            axh.hist(v, bins=bins, color="#31688e", alpha=0.85, label="rivhgt (orig LDT)")
            axh.hist(rivhgt_exp[mask], bins=bins, color="#d95f02", alpha=0.55, label="RivHgt test (0.80 Qref^0.39)")
            axh.set_yscale("log")
            axh.set_xlabel("River bankfull height (m)", fontsize=7.6)
            axh.legend(fontsize=6.8, loc="upper right")
            s_txt = "orig: 99.94% = 0.50 m\nmax = 0.554 m (test: 5.35 m)"
        elif hmode == "hist_fldman":
            axh.hist(v, bins=32, color="#1c9099", alpha=0.85, edgecolor="white", lw=0.4)
            axh.axvline(np.median(v), color="#111111", ls="--", lw=1.1, label=f"median = {np.median(v):.4f}")
            axh.set_xlabel("Floodplain Manning n (s m⁻¹/³)", fontsize=7.6)
            axh.legend(fontsize=6.8, loc="upper right")
            s_txt = f"min={np.min(v):.3f}, med={np.median(v):.4f}\nmean={np.mean(v):.4f}, max={np.max(v):.3f}"
        elif hmode == "hist_rivwth":
            bins = np.logspace(np.log10(4.5), np.log10(2000), 40)
            axh.hist(v, bins=bins, color="#7a0177", alpha=0.75, label="rivwth_merged (LDT)")
            axh.hist(rivwth_pure[mask], bins=bins, color="#1b9e77", alpha=0.50, label="rivwth_pure (allometric)")
            axh.set_xscale("log")
            axh.set_yscale("log")
            axh.set_xlabel("River width (m, log scale)", fontsize=7.6)
            axh.legend(fontsize=6.8, loc="upper right")
            s_txt = f"merged: med={np.median(v):.1f}, mean={np.mean(v):.1f} m\nLC: 13.2 vs 37.4 m | DH: 884.5 m"
        else:
            bins = np.linspace(0.0, 3.5, 48)
            axh.hist(np.clip(v, 0, 3.5), bins=bins, color="#386cb0", alpha=0.85, edgecolor="white", lw=0.4)
            axh.axvline(1.0, color="#111111", ls="--", lw=1.2, label="1.0 (equal area)")
            axh.set_xlabel("grarea / spherical 0.05° cell area (clipped at 3.5)", fontsize=7.6)
            axh.legend(fontsize=6.8, loc="upper right")
            s_txt = f"med={np.median(v):.2f}, mean={np.mean(v):.3f}, max={np.max(v):.2f}\n<0.5: 31.5% | >1.5: 19.8%"

        axh.set_ylabel("Cells", fontsize=7.6)
        axh.grid(True, alpha=0.25, ls=":")
        axh.text(0.02, 0.94, s_txt, transform=axh.transAxes, va="top", fontsize=6.9,
                 bbox=dict(boxstyle="round,pad=0.22", fc="#fafafa", ec="#cccccc", lw=0.6))

    fig.subplots_adjust(left=0.065, right=0.985, top=0.965, bottom=0.045)
    fig.savefig(FIG_SHARE / "fig01_hydraulic_parameters_maps_and_hist.png", dpi=300)
    plt.close(fig)


def build_fig02_remap_volume_by_basin() -> None:
    """Fig 2 (shareable): Per-basin remap/grarea area & 2018 runoff volume effect + elevation-band weighting."""
    print("[Fig 2] Runoff remapping & grarea volume effect by basin (shareable)...", flush=True)
    ldt_corr = PATHS.input_key("ldt_hymap")
    cfg = yaml.safe_load((REPO_ROOT / "configs/experiments.yaml").read_text(encoding="utf-8"))

    with nc.Dataset(ldt_corr) as d:
        lat = d["lat"][:].astype(np.float64)
        grarea = d["HYMAP_grid_area"][:].filled(np.nan).astype(np.float64) / 1e6
        elev = d["HYMAP_grid_elevation"][:].filled(np.nan).astype(np.float64)
        nextx = d["HYMAP_flow_direction_x"][:].filled(-9999)
        nexty = d["HYMAP_flow_direction_y"][:].filled(-9999)
        mask = np.isfinite(grarea) & (grarea > 0)

    r_earth = 6371.0088
    geom = (r_earth**2) * np.deg2rad(0.05) * (np.sin(np.deg2rad(lat + 0.025)) - np.sin(np.deg2rad(lat - 0.025)))

    ny, nx = grarea.shape
    parents: dict[tuple[int, int], list[tuple[int, int]]] = {}
    for j in range(ny):
        for i in range(nx):
            if not mask[j, i]:
                continue
            nx_i = int(nextx[j, i]) - 1
            ny_j = int(nexty[j, i]) - 1
            if 0 <= nx_i < nx and 0 <= ny_j < ny and not (nx_i == i and ny_j == j):
                parents.setdefault((ny_j, nx_i), []).append((j, i))

    def upstream_mask(j0: int, i0: int) -> np.ndarray:
        seen = {(j0, i0)}
        stack = [(j0, i0)]
        while stack:
            cur = stack.pop()
            for p in parents.get(cur, []):
                if p not in seen:
                    seen.add(p)
                    stack.append(p)
        bm = np.zeros((ny, nx), dtype=bool)
        for jj, ii in seen:
            bm[jj, ii] = True
        return bm

    # Read 2018 remapped runoff for BATS and SIMGM (annual sum of Qs + Qsb)
    remap_root = PATHS.nm_in("routing/runoff_remap_180x120")
    scheme_sums: dict[str, np.ndarray] = {}
    for sch, folder in [("BATS", "runoff_schemes_BATS"), ("SIMGM", "runoff_schemes_SIMGM")]:
        files = sorted(glob.glob(str(remap_root / folder / "**" / "LIS_HIST_2018*.d01.nc"), recursive=True))
        acc = np.zeros((ny, nx), dtype=np.float64)
        for fp in files:
            with nc.Dataset(fp) as ds:
                qs = np.squeeze(ds["Qs_tavg"][:].filled(0.0)).astype(np.float64)
                qsb = np.squeeze(ds["Qsb_tavg"][:].filled(0.0)).astype(np.float64)
                q = np.where((qs > -1e10) & np.isfinite(qs), qs, 0.0) + np.where((qsb > -1e10) & np.isfinite(qsb), qsb, 0.0)
                acc += q
        scheme_sums[sch] = acc

    rows = []
    # Domain active total
    sg_dom = float(grarea[mask].sum())
    sm_dom = float(geom[mask].sum())
    vb_dom = (float(np.sum(scheme_sums["BATS"][mask] * grarea[mask])) / float(np.sum(scheme_sums["BATS"][mask] * geom[mask])) - 1.0) * 100.0
    vs_dom = (float(np.sum(scheme_sums["SIMGM"][mask] * grarea[mask])) / float(np.sum(scheme_sums["SIMGM"][mask] * geom[mask])) - 1.0) * 100.0
    rows.append({
        "station_id": "DOMAIN_ACTIVE", "station_name": "Active domain (15,937 cells)", "basin": "NorthMor",
        "n_cells": int(mask.sum()), "grarea_km2": round(sg_dom, 1), "geom_km2": round(sm_dom, 1),
        "area_diff_pct": round((sg_dom / sm_dom - 1.0) * 100.0, 2),
        "vol_S4_vs_S3_BATS_2018_pct": round(vb_dom, 2),
        "vol_S4_vs_S3_SIMGM_2018_pct": round(vs_dom, 2),
        "mean_elev_m": round(float(np.nanmean(elev[mask])), 0),
    })

    for info in cfg["stations_grid_metadata"]:
        bm = upstream_mask(int(info["row"]), int(info["col"]))
        sg = float(grarea[bm].sum())
        sm = float(geom[bm].sum())
        vb = (float(np.sum(scheme_sums["BATS"][bm] * grarea[bm])) / max(float(np.sum(scheme_sums["BATS"][bm] * geom[bm])), 1e-12) - 1.0) * 100.0
        vs = (float(np.sum(scheme_sums["SIMGM"][bm] * grarea[bm])) / max(float(np.sum(scheme_sums["SIMGM"][bm] * geom[bm])), 1e-12) - 1.0) * 100.0
        rows.append({
            "station_id": info["id"], "station_name": info["name"], "basin": info["basin"],
            "n_cells": int(bm.sum()), "grarea_km2": round(sg, 1), "geom_km2": round(sm, 1),
            "area_diff_pct": round((sg / sm - 1.0) * 100.0, 2),
            "vol_S4_vs_S3_BATS_2018_pct": round(vb, 2),
            "vol_S4_vs_S3_SIMGM_2018_pct": round(vs, 2),
            "mean_elev_m": round(float(np.nanmean(elev[bm])), 0),
        })

    df_rm = pd.DataFrame(rows)
    df_rm.to_csv(TAB_SHARE / "summary_remap_volume_by_basin.csv", index=False)

    # Elevation-band grarea/geom and 2018 BATS/SIMGM S4/S3 volume shift
    bands = [
        ("Plains\n(< 200 m)", mask & (elev < 200)),
        ("Hills\n(200–500 m)", mask & (elev >= 200) & (elev < 500)),
        ("Mid-mountain\n(500–1000 m)", mask & (elev >= 500) & (elev < 1000)),
        ("High mountain\n(≥ 1000 m)", mask & (elev >= 1000)),
    ]
    b_labels, b_area, b_bats, b_simgm = [], [], [], []
    for blbl, bm in bands:
        b_labels.append(blbl)
        b_area.append((float(grarea[bm].sum()) / float(geom[bm].sum()) - 1.0) * 100.0)
        b_bats.append((float(np.sum(scheme_sums["BATS"][bm] * grarea[bm])) / float(np.sum(scheme_sums["BATS"][bm] * geom[bm])) - 1.0) * 100.0)
        b_simgm.append((float(np.sum(scheme_sums["SIMGM"][bm] * grarea[bm])) / float(np.sum(scheme_sums["SIMGM"][bm] * geom[bm])) - 1.0) * 100.0)

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(12.8, 4.6), gridspec_kw={"width_ratios": [1.55, 1.0], "wspace": 0.26})

    df_plot = df_rm.sort_values("vol_S4_vs_S3_SIMGM_2018_pct").reset_index(drop=True)
    y = np.arange(len(df_plot))
    h = 0.27
    ax1.barh(y - h, df_plot["area_diff_pct"], height=h, color="#737373", alpha=0.85, label="Area diff (grarea vs geom)")
    ax1.barh(y, df_plot["vol_S4_vs_S3_BATS_2018_pct"], height=h, color="#7b3294", alpha=0.88, label="2018 BATS runoff vol (S4 vs S3)")
    ax1.barh(y + h, df_plot["vol_S4_vs_S3_SIMGM_2018_pct"], height=h, color="#d95f02", alpha=0.88, label="2018 SIMGM runoff vol (S4 vs S3)")
    ax1.axvline(0.0, color="#111111", lw=0.9)
    ax1.set_yticks(y)
    ax1.set_yticklabels([f"{r['station_name']} ({r['basin']})" if r["station_id"] != "DOMAIN_ACTIVE" else "Active domain (all)"
                         for _, r in df_plot.iterrows()], fontsize=7.6)
    ax1.set_xlabel("Relative difference: HyMAP grarea vs spherical 0.05° area (%)")
    ax1.set_title("(a) Per-basin area and 2018 runoff volume shift (S4 vs S3)", loc="left", fontweight="bold")
    ax1.grid(True, axis="x", alpha=0.28, ls=":")
    ax1.legend(loc="lower left", fontsize=7.2, frameon=True, framealpha=0.92)
    for idx, row in df_plot.iterrows():
        v = row["vol_S4_vs_S3_SIMGM_2018_pct"]
        ax1.text(v - 0.35 if v < 0 else v + 0.35, idx + h, f"{v:+.1f}%", va="center",
                 ha="right" if v < 0 else "left", fontsize=6.9, color="#8c3b00", fontweight="bold")

    xb = np.arange(len(b_labels))
    wb = 0.26
    ax2.bar(xb - wb, b_area, width=wb, color="#737373", alpha=0.85, label="Area (grarea/geom)")
    ax2.bar(xb, b_bats, width=wb, color="#7b3294", alpha=0.88, label="2018 BATS vol")
    ax2.bar(xb + wb, b_simgm, width=wb, color="#d95f02", alpha=0.88, label="2018 SIMGM vol")
    ax2.axhline(0.0, color="#111111", lw=0.9)
    ax2.set_xticks(xb)
    ax2.set_xticklabels(b_labels, fontsize=7.6)
    ax2.set_ylabel("Relative difference S4 vs S3 (%)")
    ax2.set_title("(b) Elevation-dependent grarea weighting across NorthMor", loc="left", fontweight="bold")
    ax2.grid(True, axis="y", alpha=0.28, ls=":")
    ax2.legend(loc="upper right", fontsize=7.2, frameon=True, framealpha=0.92)
    for ii, v in enumerate(b_simgm):
        ax2.text(ii + wb, v + (0.6 if v >= 0 else -1.5), f"{v:+.1f}%", ha="center", fontsize=7.1, fontweight="bold", color="#8c3b00")

    fig.subplots_adjust(left=0.21, right=0.985, top=0.91, bottom=0.14)
    fig.savefig(FIG_SHARE / "fig02_remap_volume_by_basin.png", dpi=300)
    plt.close(fig)


def build_fig03_process_heatmap() -> None:
    """Fig 3 (shareable): 2016-2020 process-based evaluation heatmap, daily vs monthly."""
    print("[Fig 3] Process-based evaluation heatmap (shareable, dimensionless only)...", flush=True)
    df_sf = pd.read_csv(RES / "four_schemes/tables/streamflow_metrics_ten_stations_2016_2020.csv")
    df_ft = pd.read_csv(RES / "four_schemes/tables/flood_thresholds_daily_2016_2020.csv")
    df_rec = pd.read_csv(RES / "process_metrics/tables/recessions_summary_by_period_2016_2020.csv")
    df_rec_all = df_rec[df_rec["period"] == "ALL_2016_2020"]

    row_keys = [(rtr, sch) for rtr in ROUTERS_ORDER for sch in SCHEMES_ORDER]
    row_labels = [f"{ROUTER_DISPLAY[r]} | {SCHEME_DISPLAY[s]}" for r, s in row_keys]

    cols_d = [
        "Wet\nKGE", "Wet\nr", "Wet\nα", "Wet\nβ",
        "P75\nKGE", "P75\nPBIAS%", "P90\nKGE", "P90\nPBIAS%",
        "Dry\nKGE", "Dry\nβ", "Rec.\nstrict%", "|log10 τ|"
    ]
    mat_d = np.full((len(row_keys), len(cols_d)), np.nan)
    txt_d = [["" for _ in cols_d] for _ in row_keys]

    for i, (rtr, sch) in enumerate(row_keys):
        sub_wet = df_sf[(df_sf["router"] == rtr) & (df_sf["scheme"] == sch) &
                        (df_sf["freq"] == "daily") & (df_sf["period"] == "Wet_OctMay")]
        sub_dry = df_sf[(df_sf["router"] == rtr) & (df_sf["scheme"] == sch) &
                        (df_sf["freq"] == "daily") & (df_sf["period"] == "Dry_JJAS")]
        sub_p75 = df_ft[(df_ft["router"] == rtr) & (df_ft["scheme"] == sch) & (df_ft["threshold"] == "P75")]
        sub_p90 = df_ft[(df_ft["router"] == rtr) & (df_ft["scheme"] == sch) & (df_ft["threshold"] == "P90")]
        sub_rc = df_rec_all[(df_rec_all["router"] == rtr) & (df_rec_all["scheme"] == sch)]

        vals = [
            sub_wet["KGE"].mean(), sub_wet["r"].mean(), sub_wet["alpha"].mean(), sub_wet["beta"].mean(),
            sub_p75["KGE"].mean(), sub_p75["PBIAS_pct"].mean(), sub_p90["KGE"].mean(), sub_p90["PBIAS_pct"].mean(),
            sub_dry["KGE"].mean(), sub_dry["beta"].mean(), sub_rc["repro_rate_strict_pct"].mean(),
            sub_rc["abs_log10_tau_med_strict"].mean() if (sub_rc["status_50pct"] == "reproduit").all() else np.nan,
        ]
        mat_d[i, :] = vals
        for j, v in enumerate(vals):
            if np.isnan(v):
                txt_d[i][j] = "fail"
            elif j in (5, 7):
                txt_d[i][j] = f"{v:+.0f}%"
            elif j == 10:
                txt_d[i][j] = f"{v:.0f}%"
            else:
                txt_d[i][j] = f"{v:.2f}"

    cols_m = ["All\nKGE", "Wet\nKGE", "Wet\nr", "Wet\nα", "Wet\nβ", "Dry\nKGE", "Dry\nβ", "All\nPBIAS%"]
    mat_m = np.full((len(row_keys), len(cols_m)), np.nan)
    txt_m = [["" for _ in cols_m] for _ in row_keys]
    for i, (rtr, sch) in enumerate(row_keys):
        s_all = df_sf[(df_sf["router"] == rtr) & (df_sf["scheme"] == sch) &
                      (df_sf["station_id"].isin(CORE_SEBOU_4)) & (df_sf["period"] == "ALL")]
        s_wet = df_sf[(df_sf["router"] == rtr) & (df_sf["scheme"] == sch) &
                      (df_sf["station_id"].isin(CORE_SEBOU_4)) & (df_sf["period"] == "Wet_OctMay")]
        s_dry = df_sf[(df_sf["router"] == rtr) & (df_sf["scheme"] == sch) &
                      (df_sf["station_id"].isin(CORE_SEBOU_4)) & (df_sf["period"] == "Dry_JJAS")]
        vals = [
            s_all["KGE"].mean(), s_wet["KGE"].mean(), s_wet["r"].mean(),
            s_wet["alpha"].mean(), s_wet["beta"].mean(),
            s_dry["KGE"].mean(), s_dry["beta"].mean(), s_all["PBIAS"].mean(),
        ]
        mat_m[i, :] = vals
        for j, v in enumerate(vals):
            txt_m[i][j] = f"{v:+.0f}%" if j == 7 else f"{v:.2f}"

    def score_matrix(mat, specs):
        sc = np.full_like(mat, np.nan)
        for j, kind in enumerate(specs):
            col = mat[:, j]
            if kind == "kge":
                sc[:, j] = np.clip((col + 0.6) / 1.15, 0.0, 1.0)
            elif kind == "dry_kge":
                sc[:, j] = np.clip((col + 2.5) / 2.6, 0.0, 1.0)
            elif kind == "r":
                sc[:, j] = np.clip(col / 0.80, 0.0, 1.0)
            elif kind == "ratio1":
                sc[:, j] = np.clip(1.0 - np.abs(col - 1.0) / 1.2, 0.0, 1.0)
            elif kind == "beta_dry":
                sc[:, j] = np.clip(1.0 - np.abs(col - 1.0) / 3.0, 0.0, 1.0)
            elif kind == "pbias":
                sc[:, j] = np.clip(1.0 - np.abs(col) / 85.0, 0.0, 1.0)
            elif kind == "pct":
                sc[:, j] = np.clip(col / 80.0, 0.0, 1.0)
            elif kind == "tau":
                sc[:, j] = np.where(np.isnan(col), 0.0, np.clip(1.0 - col / 0.70, 0.0, 1.0))
        return sc

    sc_d = score_matrix(mat_d, ["kge", "r", "ratio1", "ratio1", "kge", "pbias", "kge", "pbias", "dry_kge", "beta_dry", "pct", "tau"])
    sc_m = score_matrix(mat_m, ["kge", "kge", "r", "ratio1", "ratio1", "kge", "ratio1", "pbias"])

    fig, (ax1, ax2) = plt.subplots(
        1, 2, figsize=(13.2, 4.35),
        gridspec_kw={"width_ratios": [12.2, 8.0], "wspace": 0.08}
    )
    cmap = plt.cm.RdYlGn

    for ax, sc, txt, cols, title, show_y in [
        (ax1, sc_d, txt_d, cols_d, "(a) Daily gauges — Bouregreg (Lalla Chafia & Sidi Jabeur, 2016–2020)", True),
        (ax2, sc_m, txt_m, cols_m, "(b) Monthly gauges — Upper Sebou (4 core gauges, 2016–2020)", False),
    ]:
        ax.imshow(sc, cmap=cmap, vmin=0.05, vmax=0.95, aspect="auto")
        ax.set_xticks(np.arange(len(cols)))
        ax.set_xticklabels(cols, fontsize=7.6, fontweight="bold")
        ax.xaxis.tick_top()
        ax.set_yticks(np.arange(len(row_labels)))
        ax.set_yticklabels(row_labels if show_y else [], fontsize=8.0, fontweight="bold")
        ax.axhline(3.5, color="#111111", lw=2.0)
        for r in range(len(row_labels)):
            for c in range(len(cols)):
                vsc = sc[r, c]
                fc = "white" if (not np.isnan(vsc) and (vsc < 0.22 or vsc > 0.85)) else "#111111"
                ax.text(c, r, txt[r][c], ha="center", va="center", fontsize=7.5,
                        color=fc, fontweight="bold" if txt[r][c] == "fail" else "normal")
        ax.set_xticks(np.arange(-0.5, len(cols), 1), minor=True)
        ax.set_yticks(np.arange(-0.5, len(row_labels), 1), minor=True)
        ax.grid(which="minor", color="white", linestyle="-", linewidth=0.9)
        ax.tick_params(which="minor", bottom=False, left=False, top=False)
        ax.set_title(title, fontsize=9.0, fontweight="bold", pad=26, loc="left")

    fig.text(
        0.5, 0.01,
        "All metrics strictly dimensionless (zero observed discharge values shown). 'fail' = recession reproduction < 50% at >= 1 gauge.",
        ha="center", fontsize=7.4, color="#444444", style="italic"
    )
    fig.subplots_adjust(left=0.145, right=0.985, top=0.80, bottom=0.09)
    fig.savefig(FIG_SHARE / "fig03_process_evaluation_synthesis.png", dpi=300)
    plt.close(fig)

    df_out_d = pd.DataFrame(mat_d, columns=[c.replace("\n", "_") for c in cols_d])
    df_out_d.insert(0, "router", [r for r, _ in row_keys])
    df_out_d.insert(1, "scheme", [s for _, s in row_keys])
    df_out_d.to_csv(TAB_SHARE / "summary_process_daily_dimensionless.csv", index=False)

    df_out_m = pd.DataFrame(mat_m, columns=[c.replace("\n", "_") for c in cols_m])
    df_out_m.insert(0, "router", [r for r, _ in row_keys])
    df_out_m.insert(1, "scheme", [s for _, s in row_keys])
    df_out_m.to_csv(TAB_SHARE / "summary_process_monthly_dimensionless.csv", index=False)


def build_fig04_sebou_bias_and_sensitivity() -> None:
    """Fig 4 (shareable): Upper Sebou PBIAS across 4 schemes and ERA5 / SLOPE=0.35 seasonal sensitivity."""
    print("[Fig 4] Upper Sebou bias & ERA5/SLOPE=0.35 seasonal sensitivity (shareable)...", flush=True)
    df_sf = pd.read_csv(RES / "four_schemes/tables/streamflow_metrics_ten_stations_2016_2020.csv")
    df_sb = pd.read_csv(RES / "sensitivity/summary/tables/sensitivity_sebou_seasonal_pbias.csv")
    df_sb.to_csv(TAB_SHARE / "summary_sebou_sensitivity_pbias.csv", index=False)

    st_order = ["azzaba", "ain_timedrine", "dar_el_hamra", "pont_de_mdez"]
    st_names = [SEBOU_LABELS[s] for s in st_order]

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(12.8, 4.4), gridspec_kw={"width_ratios": [1.0, 1.35], "wspace": 0.24})

    # Panel A: 2016-2020 ALL-period PBIAS under IMERG (HyMAP-2 L0) for all 4 schemes
    x = np.arange(len(st_order))
    w = 0.19
    sch_colors = {"SIMGM": "#d95f02", "SIMTOP": "#1b9e77", "SCHAAKE96": "#386cb0", "BATS": "#7b3294"}
    for idx, sch in enumerate(SCHEMES_ORDER):
        vals = []
        for sid in st_order:
            sub = df_sf[(df_sf["router"] == "HYMAP2L0") & (df_sf["scheme"] == sch) &
                        (df_sf["station_id"] == sid) & (df_sf["period"] == "ALL")]
            vals.append(float(sub["PBIAS"].iloc[0]))
        bars = ax1.bar(x + (idx - 1.5) * w, vals, width=w, color=sch_colors[sch], alpha=0.88,
                       edgecolor="#222222", lw=0.5, label=SCHEME_DISPLAY[sch])
        for rect, v in zip(bars, vals):
            ax1.text(rect.get_x() + rect.get_width()/2, v - 3.0 if v < 0 else v + 2.0,
                     f"{v:+.0f}%", ha="center", va="top" if v < 0 else "bottom", fontsize=6.4, rotation=90)
    ax1.axhline(0.0, color="#111111", lw=0.9)
    ax1.set_ylim(-102, 26)
    ax1.set_xticks(x)
    ax1.set_xticklabels(st_names, fontsize=8.0, fontweight="bold")
    ax1.set_ylabel("2016–2020 PBIAS (%) — IMERG / HyMAP-2 L0")
    ax1.set_title("(a) Upper Sebou multi-year bias across four Noah-MP schemes", loc="left", fontweight="bold")
    ax1.grid(True, axis="y", alpha=0.25, ls=":")
    ax1.legend(ncol=2, loc="lower right", fontsize=7.2, frameon=True, framealpha=0.92)

    # Panel B: Seasonal Oct-May vs JJAS sensitivity (BATS & Schaake96: IMERG, ERA5, SLOPE=0.35)
    cfgs = [
        ("BATS_IMERG", "BATS (IMERG)", "#7b3294"),
        ("BATS_ERA5", "BATS (ERA5)", "#c2a5cf"),
        ("SCHAAKE96_IMERG", "Schaake96 (IMERG)", "#2b8cbe"),
        ("SCHAAKE96_ERA5", "Schaake96 (ERA5)", "#74a9cf"),
        ("SCHAAKE96_SLOPE035", "Schaake96 (SLOPE=0.35)", "#e66101"),
    ]
    x2 = np.arange(len(st_order))
    w2 = 0.15
    for idx, (cid, lbl, col) in enumerate(cfgs):
        wet_v = [float(df_sb[(df_sb["station_id"] == s) & (df_sb["season"] == "Oct-May") & (df_sb["config"] == cid)]["PBIAS_pct"].iloc[0]) for s in st_order]
        dry_v = [float(df_sb[(df_sb["station_id"] == s) & (df_sb["season"] == "JJAS") & (df_sb["config"] == cid)]["PBIAS_pct"].iloc[0]) for s in st_order]
        off = (idx - 2.0) * w2
        ax2.bar(x2 + off, wet_v, width=w2, color=col, alpha=0.92, edgecolor="#222222", lw=0.5, label=lbl)
        ax2.scatter(x2 + off, dry_v, marker="D", s=26, facecolor="white", edgecolor="#111111", lw=1.0, zorder=6)

    ax2.scatter([], [], marker="D", s=26, facecolor="white", edgecolor="#111111", lw=1.0, label="JJAS dry-season PBIAS (markers)")
    ax2.axhline(0.0, color="#111111", lw=0.9)
    ax2.set_ylim(-102, 114)
    ax2.set_xticks(x2)
    ax2.set_xticklabels(st_names, fontsize=8.0, fontweight="bold")
    ax2.set_ylabel("Seasonal PBIAS (%) — Bars: Oct–May | Diamonds: JJAS")
    ax2.set_title("(b) Upper Sebou seasonal response to ERA5 forcing & SLOPE=0.35", loc="left", fontweight="bold")
    ax2.grid(True, axis="y", alpha=0.25, ls=":")
    ax2.legend(ncol=2, loc="upper left", fontsize=6.9, frameon=True, framealpha=0.92)

    fig.subplots_adjust(left=0.065, right=0.985, top=0.90, bottom=0.12)
    fig.savefig(FIG_SHARE / "fig04_sebou_bias_and_sensitivity.png", dpi=300)
    plt.close(fig)


def build_fig05_hymap2_vs_hymap3_2018() -> None:
    """Fig 5 (shareable): HyMAP-2 vs HyMAP-3 on identical runoff (normalized 2018 floods + sim-vs-sim ratio/lag)."""
    print("[Fig 5] HyMAP-2 vs HyMAP-3 on identical runoff (2018 floods, shareable)...", flush=True)
    dates = pd.date_range("2018-01-01", "2018-12-31", freq="D")
    npz = np.load(RES / "process_metrics/cache/routing_ten_stations_daily_2016_2020.npz", allow_pickle=True)
    dates_5y = pd.date_range("2016-01-01", "2020-12-31", freq="D")
    idx_18 = (dates_5y >= "2018-01-01") & (dates_5y <= "2018-12-31")

    h2_norm_src = {(sch, sid): npz[f"HYMAP2L0_{sch}_{sid}"][idx_18].astype(np.float64)
                   for sch in ("SIMTOP", "BATS") for sid in ("b_l_chafia", "b_s_jabeur")}
    h3_norm_src = {(sch, sid): npz[f"HYMAP3FP1_{sch}_{sid}"][idx_18].astype(np.float64)
                   for sch in ("SIMTOP", "BATS") for sid in ("b_l_chafia", "b_s_jabeur")}

    df_f18 = pd.read_csv(RES / "hydraulics/tables/flood_events_detail_2018.csv")
    h2_e = df_f18[df_f18["config"] == "HyMAP2_L0"][["station_id", "station_name", "event", "scheme", "Qsim_peak_m3s", "Vsim_Mm3", "Date_sim_peak"]].rename(
        columns={"Qsim_peak_m3s": "Q_H2", "Vsim_Mm3": "V_H2", "Date_sim_peak": "Date_H2"}
    )
    h3_e = df_f18[df_f18["config"] == "HyMAP3_KINE_FP1"][["station_id", "station_name", "event", "scheme", "Qsim_peak_m3s", "Vsim_Mm3", "Date_sim_peak"]].rename(
        columns={"Qsim_peak_m3s": "Q_H3", "Vsim_Mm3": "V_H3", "Date_sim_peak": "Date_H3"}
    )
    df_m = pd.merge(h2_e, h3_e, on=["station_id", "station_name", "event", "scheme"])
    df_m["peak_ratio_H3_H2"] = df_m["Q_H3"] / df_m["Q_H2"]
    df_m["vol_ratio_H3_H2"] = df_m["V_H3"] / df_m["V_H2"]
    df_m["lag_H3_minus_H2_d"] = (pd.to_datetime(df_m["Date_H3"]) - pd.to_datetime(df_m["Date_H2"])).dt.days
    df_m[["station_name", "event", "scheme", "peak_ratio_H3_H2", "vol_ratio_H3_H2", "lag_H3_minus_H2_d"]].to_csv(
        TAB_SHARE / "summary_h3_vs_h2_2018_floods.csv", index=False
    )

    fig = plt.figure(figsize=(12.6, 5.2))
    gs = fig.add_gridspec(2, 2, width_ratios=[1.45, 1.0], hspace=0.35, wspace=0.25)

    wmask = (dates >= "2018-02-20") & (dates <= "2018-05-25")
    wdates = dates[wmask]
    for r_i, (sid, st_lbl) in enumerate([("b_l_chafia", "Lalla Chafia"), ("b_s_jabeur", "Sidi Jabeur")]):
        ax = fig.add_subplot(gs[r_i, 0])
        for sch, col in [("BATS", "#7b3294"), ("SIMTOP", "#1b9e77")]:
            q2 = h2_norm_src[(sch, sid)][wmask]
            q3 = h3_norm_src[(sch, sid)][wmask]
            qref_max = max(float(np.nanmax(q2)), 1e-6)
            ax.plot(wdates, q2 / qref_max, color=col, lw=1.6, ls="-", label=f"{sch} — HyMAP-2 L0")
            ax.plot(wdates, q3 / qref_max, color=col, lw=1.6, ls="--", alpha=0.9, label=f"{sch} — HyMAP-3 FP1")
        ax.set_ylabel("Normalized Q\n(Q / Q_peak HyMAP-2)")
        ax.set_ylim(-0.02, 1.08)
        ax.grid(True, alpha=0.25, ls=":")
        ax.xaxis.set_major_formatter(mdates.DateFormatter("%b %d"))
        ax.xaxis.set_major_locator(mdates.DayLocator(bymonthday=[1, 15]))
        if r_i == 0:
            ax.set_title("(a) Normalized simulated 2018 spring floods (identical Noah-MP runoff)", loc="left", fontweight="bold")
            ax.legend(ncol=2, loc="upper right", frameon=True, framealpha=0.92)
        ax.text(0.015, 0.87, st_lbl, transform=ax.transAxes, fontweight="bold",
                bbox=dict(boxstyle="round,pad=0.22", fc="#f5f5f5", ec="#bbbbbb", lw=0.6))

    sch_plot = ["SIMGM", "SIMTOP", "Schaake96", "BATS"]
    x = np.arange(len(sch_plot))
    w = 0.34
    ax_pr = fig.add_subplot(gs[0, 1])
    ax_lg = fig.add_subplot(gs[1, 1])

    for st_nm, col, off in [("Lalla Chafia", "#2b8cbe", -w/2), ("Sidi Jabeur", "#e66101", +w/2)]:
        med_pr, lo_pr, hi_pr, med_lg, lo_lg, hi_lg = [], [], [], [], [], []
        for sch in sch_plot:
            sub = df_m[(df_m["station_name"] == st_nm) & (df_m["scheme"] == sch)]
            med_pr.append(sub["peak_ratio_H3_H2"].median())
            lo_pr.append(sub["peak_ratio_H3_H2"].median() - sub["peak_ratio_H3_H2"].min())
            hi_pr.append(sub["peak_ratio_H3_H2"].max() - sub["peak_ratio_H3_H2"].median())
            med_lg.append(sub["lag_H3_minus_H2_d"].median())
            lo_lg.append(sub["lag_H3_minus_H2_d"].median() - sub["lag_H3_minus_H2_d"].min())
            hi_lg.append(sub["lag_H3_minus_H2_d"].max() - sub["lag_H3_minus_H2_d"].median())

        b1 = ax_pr.bar(x + off, med_pr, width=w, color=col, alpha=0.88, label=st_nm, edgecolor="#222222", lw=0.6)
        ax_pr.errorbar(x + off, med_pr, yerr=[lo_pr, hi_pr], fmt="none", ecolor="#222222", elinewidth=0.9, capsize=2.5)
        for rect, v in zip(b1, med_pr):
            ax_pr.text(rect.get_x() + rect.get_width()/2, v + 0.02, f"{v:.2f}", ha="center", va="bottom", fontsize=7.0)

        b2 = ax_lg.bar(x + off, med_lg, width=w, color=col, alpha=0.88, label=st_nm, edgecolor="#222222", lw=0.6)
        ax_lg.errorbar(x + off, med_lg, yerr=[lo_lg, hi_lg], fmt="none", ecolor="#222222", elinewidth=0.9, capsize=2.5)
        for rect, v in zip(b2, med_lg):
            ax_lg.text(rect.get_x() + rect.get_width()/2, v + 0.35, f"+{v:.0f}d", ha="center", va="bottom", fontsize=7.0)

    ax_pr.axhline(1.0, color="#666666", ls="--", lw=0.9)
    ax_pr.set_ylim(0.0, 1.08)
    ax_pr.set_xticks(x)
    ax_pr.set_xticklabels(sch_plot)
    ax_pr.set_ylabel("Q_peak(H3) / Q_peak(H2)")
    ax_pr.set_title("(b) 2018 flood peak ratio (5 events, median & range)", loc="left", fontweight="bold")
    ax_pr.legend(loc="upper right", frameon=True, framealpha=0.92)
    ax_pr.grid(True, axis="y", alpha=0.25, ls=":")

    ax_lg.axhline(0.0, color="#666666", ls="--", lw=0.9)
    ax_lg.set_ylim(0.0, 18.5)
    ax_lg.set_xticks(x)
    ax_lg.set_xticklabels(sch_plot)
    ax_lg.set_ylabel("Peak lag H3 − H2 (days)")
    ax_lg.set_title("(c) 2018 flood peak delay (HyMAP-3 minus HyMAP-2)", loc="left", fontweight="bold")
    ax_lg.grid(True, axis="y", alpha=0.25, ls=":")

    fig.subplots_adjust(left=0.075, right=0.985, top=0.92, bottom=0.10)
    fig.savefig(FIG_SHARE / "fig05_hymap2_vs_hymap3_2018_floods.png", dpi=300)
    plt.close(fig)


def build_fig06_storage_and_variants(fldsto_2018: dict[str, np.ndarray]) -> None:
    """Fig 6 (shareable): 2018 domain FloodStor time series (FP1 vs FP0 & variants) + hydraulic scorecard."""
    print("[Fig 6] Floodplain storage (FP1 vs FP0) and hydraulic variants scorecard...", flush=True)
    dates = pd.date_range("2018-01-01", "2018-12-31", freq="D")

    df_fs = pd.DataFrame({"date": dates.strftime("%Y-%m-%d")})
    for k, arr in fldsto_2018.items():
        df_fs[k] = np.round(arr, 3)
    df_fs.to_csv(TAB_SHARE / "summary_domain_floodstor_2018_daily.csv", index=False)

    df_h8 = pd.read_csv(RES / "hydraulics/tables/streamflow_and_flood_metrics_eight_stations_2018.csv")
    df_mb = pd.read_csv(RES / "hydraulics/tables/routing_mass_balance_stability_2018.csv")
    df_mr = pd.read_csv(RES / "hydraulics/tables/routing_mass_balance_restarts_2018.csv")

    fig, (ax1, ax2) = plt.subplots(
        1, 2, figsize=(13.0, 4.7),
        gridspec_kw={"width_ratios": [1.15, 1.25], "wspace": 0.24}
    )

    styles = [
        ("H3_FP0_BATS",    "HyMAP-3 Kine FP0 (BATS — static sink)",   "#d7191c", "-",  1.8),
        ("H3_FP0_SIMTOP",  "HyMAP-3 Kine FP0 (SIMTOP — static sink)", "#fdae61", "--", 1.5),
        ("H3_INER1_BATS",  "HyMAP-3 Local Inertia FP1 (BATS)",        "#e6ab02", "-",  1.5),
        ("H3_FP1_BATS",    "HyMAP-3 Kine FP1 orig LDT (BATS)",        "#7570b3", "-",  1.9),
        ("H3_FP1_SIMTOP",  "HyMAP-3 Kine FP1 orig LDT (SIMTOP)",      "#7570b3", "--", 1.3),
        ("H3_MAN_BATS",    "HyMAP-3 Kine +RivMan=0.035 (BATS)",       "#e7298a", "-",  1.6),
        ("H3_HGT_BATS",    "HyMAP-3 Kine +RivHgt (BATS)",             "#d95f02", "-",  1.7),
        ("H2_L0_SIMGM",    "HyMAP-2 L0 reference (SIMGM)",            "#1b9e77", "-",  1.6),
    ]
    for key, lbl, col, ls, lw in styles:
        if key in fldsto_2018:
            ax1.plot(dates, fldsto_2018[key], color=col, ls=ls, lw=lw, label=lbl)
    ax1.set_yscale("log")
    ax1.set_ylim(100, 15000)
    ax1.set_ylabel("Domain total FloodStor (Mm³, log scale)")
    ax1.set_title("(a) 2018 domain floodplain storage: FP0 sink vs FP1 & parameter tests", loc="left", fontweight="bold")
    ax1.xaxis.set_major_formatter(mdates.DateFormatter("%b"))
    ax1.xaxis.set_major_locator(mdates.MonthLocator(interval=2))
    ax1.grid(True, which="both", alpha=0.25, ls=":")
    ax1.legend(loc="lower right", fontsize=6.9, frameon=True, framealpha=0.92, ncol=1)

    cfgs = [
        ("HyMAP2_L0",       "HyMAP-2 L0 (ref)"),
        ("HyMAP3_KINE_FP1", "H3 Kine FP1 (orig LDT)"),
        ("HyMAP3_KINE_FP0", "H3 Kine FP0 (flddyn=0)"),
        ("HyMAP3_KINE_HGT", "H3 Kine +RivHgt"),
        ("HyMAP3_KINE_MAN", "H3 Kine +RivMan=0.035"),
        ("HyMAP3_INER_FP1", "H3 Local Inertia FP1"),
        ("HyMAP3_INER_FP2", "H3 Local Inertia FP2"),
    ]
    cols_sc = [
        "LC KGE\n(SIMTOP)", "LC r\n(SIMTOP)", "LC PeakR\n(SIMTOP)", "LC Lag\n(SIMTOP)",
        "LC KGE\n(BATS)", "LC r\n(BATS)", "FloodStor\n(BATS Mm³)", "Mass err\n(rst %)"
    ]
    mat = np.full((len(cfgs), len(cols_sc)), np.nan)
    txts = [["" for _ in cols_sc] for _ in cfgs]
    sc_col = np.full_like(mat, 0.5)

    for i, (cid, _) in enumerate(cfgs):
        s_sim = df_h8[(df_h8["config"] == cid) & (df_h8["scheme"] == "SIMTOP") & (df_h8["station_id"] == "b_l_chafia")]
        s_bat = df_h8[(df_h8["config"] == cid) & (df_h8["scheme"] == "BATS") & (df_h8["station_id"] == "b_l_chafia")]
        mb_b = df_mb[(df_mb["config"] == cid) & (df_mb["scheme"] == ("SIMGM" if cid == "HyMAP2_L0" else "BATS"))]
        mr_b = df_mr[(df_mr["config"] == cid) & (df_mr["scheme"] == ("SIMGM" if cid == "HyMAP2_L0" else "BATS"))]

        def _val(df, col):
            return float(df[col].iloc[0]) if len(df) else np.nan

        v = [
            _val(s_sim, "KGE_ann"), _val(s_sim, "r_ann"), _val(s_sim, "med_Peak_ratio"), _val(s_sim, "med_Lag_days"),
            _val(s_bat, "KGE_ann"), _val(s_bat, "r_ann"), _val(mb_b, "FloodStor_mean_Mm3"), _val(mr_b, "Abs_Residual_inst_pct"),
        ]
        mat[i, :] = v
        for j, val in enumerate(v):
            if cid == "HyMAP3_INER_FP2" and j in (0, 1, 2, 3, 4, 5):
                txts[i][j] = "Q=0"
                sc_col[i, j] = 0.0
            elif np.isnan(val):
                txts[i][j] = "—"
                sc_col[i, j] = 0.5
            elif j in (0, 4):
                txts[i][j] = f"{val:+.2f}"
                sc_col[i, j] = np.clip((val + 0.1) / 0.72, 0.0, 1.0)
            elif j in (1, 5):
                txts[i][j] = f"{val:.2f}"
                sc_col[i, j] = np.clip((val - 0.15) / 0.65, 0.0, 1.0)
            elif j == 2:
                txts[i][j] = f"{val:.2f}"
                sc_col[i, j] = np.clip(1.0 - abs(val - 1.0) / 0.85, 0.0, 1.0)
            elif j == 3:
                txts[i][j] = f"+{val:.0f}d" if val > 0 else f"{val:.0f}d"
                sc_col[i, j] = np.clip(1.0 - abs(val) / 10.0, 0.0, 1.0)
            elif j == 6:
                txts[i][j] = f"{val:,.0f}" + ("*" if cid == "HyMAP2_L0" else "")
                sc_col[i, j] = np.clip(1.0 - np.log10(max(val, 200.0) / 200.0) / 2.1, 0.0, 1.0)
            elif j == 7:
                txts[i][j] = f"{val:.3f}%"
                sc_col[i, j] = 0.92 if val < 0.05 else 0.05

    ax2.imshow(sc_col, cmap=plt.cm.RdYlGn, vmin=0.05, vmax=0.95, aspect="auto")
    ax2.set_xticks(np.arange(len(cols_sc)))
    ax2.set_xticklabels(cols_sc, fontsize=7.3, fontweight="bold")
    ax2.xaxis.tick_top()
    ax2.set_yticks(np.arange(len(cfgs)))
    ax2.set_yticklabels([lbl for _, lbl in cfgs], fontsize=7.8, fontweight="bold")
    for r in range(len(cfgs)):
        for c in range(len(cols_sc)):
            fc = "white" if (sc_col[r, c] < 0.22 or sc_col[r, c] > 0.86) else "#111111"
            ax2.text(c, r, txts[r][c], ha="center", va="center", fontsize=7.4, color=fc,
                     fontweight="bold" if txts[r][c] == "Q=0" or r in (0, 3, 4) else "normal")
    ax2.set_xticks(np.arange(-0.5, len(cols_sc), 1), minor=True)
    ax2.set_yticks(np.arange(-0.5, len(cfgs), 1), minor=True)
    ax2.grid(which="minor", color="white", linestyle="-", linewidth=1.0)
    ax2.tick_params(which="minor", bottom=False, left=False, top=False)
    ax2.set_title("(b) 2018 hydraulic variants scorecard (Lalla Chafia & domain)", loc="left", fontweight="bold", pad=26)

    fig.text(
        0.5, 0.01,
        "*HyMAP-2 L0 domain FloodStor & restart mass-balance residual shown for SIMGM benchmark (250 Mm³, 0.000%). Q=0 under Iner FP2 (mass error 2.61–6.95%).",
        ha="center", fontsize=7.3, color="#444444", style="italic"
    )
    fig.subplots_adjust(left=0.065, right=0.985, top=0.81, bottom=0.11)
    fig.savefig(FIG_SHARE / "fig06_floodplain_storage_and_variants.png", dpi=300)
    plt.close(fig)


def build_internal_figures_and_tables(q_2018: dict[str, dict[str, np.ndarray]]) -> None:
    """INTERNAL ONLY (never in git / never in shareable): observed hydrographs & full 10-station tables."""
    print("[Internal A1] Observed vs simulated 2018 daily hydrographs (Bouregreg)...", flush=True)
    dates = pd.date_range("2018-01-01", "2018-12-31", freq="D")
    obs_daily_csv = PATHS.obs("obs_daily.csv")
    df_obs = pd.read_csv(obs_daily_csv)
    df_obs["date"] = pd.to_datetime(df_obs["date"])
    df_obs = df_obs[(df_obs["date"] >= "2018-01-01") & (df_obs["date"] <= "2018-12-31") & (df_obs["q_m3s"] >= 0)]
    obs = {sid: df_obs[df_obs["station_id"] == sid].set_index("date")["q_m3s"].reindex(dates).values.astype(np.float64)
           for sid in ("b_l_chafia", "b_s_jabeur")}

    npz = np.load(RES / "process_metrics/cache/routing_ten_stations_daily_2016_2020.npz", allow_pickle=True)
    dates_5y = pd.date_range("2016-01-01", "2020-12-31", freq="D")
    idx_18 = (dates_5y >= "2018-01-01") & (dates_5y <= "2018-12-31")

    fig, axes = plt.subplots(2, 2, figsize=(12.8, 6.2), sharex=True)
    fig.suptitle(
        "INTERNAL — ABH data, not for distribution  |  2018 Daily Observed vs HyMAP-2 / HyMAP-3 Hydraulic Variants",
        fontsize=10.2, fontweight="bold", color="#b30000", y=0.985
    )

    for r_i, (sid, st_lbl) in enumerate([("b_l_chafia", "Lalla Chafia"), ("b_s_jabeur", "Sidi Jabeur")]):
        for c_i, sch in enumerate(["SIMTOP", "BATS"]):
            ax = axes[r_i, c_i]
            ax.plot(dates, obs[sid], color="#111111", lw=1.4, label="ABH Observed (INTERNAL)", zorder=5)
            ax.plot(dates, npz[f"HYMAP2L0_{sch}_{sid}"][idx_18], color="#1b9e77", lw=1.2, label="HyMAP-2 L0")
            ax.plot(dates, q_2018[f"H3_FP1_{sch}"][sid], color="#7570b3", lw=1.3, ls="--", label="HyMAP-3 Kine FP1 (orig)")
            ax.plot(dates, q_2018[f"H3_HGT_{sch}"][sid], color="#d95f02", lw=1.1, label="HyMAP-3 +RivHgt")
            ax.plot(dates, q_2018[f"H3_MAN_{sch}"][sid], color="#e7298a", lw=1.1, label="HyMAP-3 +RivMan=0.035")
            ax.plot(dates, q_2018[f"H3_FP0_{sch}"][sid], color="#888888", lw=0.9, ls=":", label="HyMAP-3 FP0")
            ax.set_title(f"{st_lbl} — {sch}", loc="left", fontweight="bold")
            if c_i == 0:
                ax.set_ylabel("Discharge (m³/s)")
            ax.grid(True, alpha=0.25, ls=":")
            ax.xaxis.set_major_formatter(mdates.DateFormatter("%b"))
            ax.xaxis.set_major_locator(mdates.MonthLocator(interval=2))
            if r_i == 0 and c_i == 1:
                ax.legend(loc="upper right", fontsize=7.0, frameon=True, framealpha=0.92)
            ax.text(0.5, 0.5, "INTERNAL — ABH DATA", transform=ax.transAxes,
                    ha="center", va="center", fontsize=16, color="#cc0000", alpha=0.14,
                    rotation=20, fontweight="bold")

    fig.subplots_adjust(left=0.065, right=0.985, top=0.90, bottom=0.07, hspace=0.24, wspace=0.16)
    fig.savefig(FIG_INT / "figA1_internal_observed_hydrographs_2018.png", dpi=300)
    plt.close(fig)

    print("[Internal A2] Observed vs simulated 2016-2020 monthly hydrographs (Upper Sebou)...", flush=True)
    obs_mon_csv = PATHS.obs("obs_monthly.csv")
    df_om = pd.read_csv(obs_mon_csv)
    df_om = df_om[(df_om["annee"] >= 2016) & (df_om["annee"] <= 2020) & (df_om["q_m3s"] >= 0)].copy()
    df_om["ym"] = pd.to_datetime(dict(year=df_om["annee"], month=df_om["mois"], day=15))
    months_ym = pd.date_range("2016-01-01", "2020-12-01", freq="MS")
    months_idx = months_ym + pd.Timedelta(days=14)

    fig2, axes2 = plt.subplots(2, 2, figsize=(12.8, 5.8), sharex=True)
    fig2.suptitle(
        "INTERNAL — ABH data, not for distribution  |  2016–2020 Monthly Observed vs Simulated (Upper Sebou, HyMAP-2 L0)",
        fontsize=10.2, fontweight="bold", color="#b30000", y=0.985
    )
    sch_cols = [("SIMGM", "#d95f02"), ("SIMTOP", "#1b9e77"), ("SCHAAKE96", "#386cb0"), ("BATS", "#7b3294")]
    for idx_s, sid in enumerate(["azzaba", "ain_timedrine", "pont_de_mdez", "dar_el_hamra"]):
        ax = axes2[idx_s // 2, idx_s % 2]
        sub_o = df_om[df_om["station_id"] == sid].set_index("ym")["q_m3s"]
        o_vals = [sub_o.get(m + pd.Timedelta(days=14), np.nan) for m in months_ym]
        ax.plot(months_idx, o_vals, color="#111111", lw=1.6, marker="o", ms=2.2, label="ABH Observed (INTERNAL)", zorder=6)
        for sch, col in sch_cols:
            s_daily = pd.Series(npz[f"HYMAP2L0_{sch}_{sid}"].astype(np.float64), index=dates_5y)
            s_mon = s_daily.resample("MS").mean().reindex(months_ym).values
            ax.plot(months_idx, s_mon, color=col, lw=1.2, label=SCHEME_DISPLAY[sch])
        ax.set_title(SEBOU_LABELS[sid], loc="left", fontweight="bold")
        if idx_s % 2 == 0:
            ax.set_ylabel("Monthly Q (m³/s)")
        ax.grid(True, alpha=0.25, ls=":")
        ax.xaxis.set_major_formatter(mdates.DateFormatter("%Y"))
        ax.xaxis.set_major_locator(mdates.YearLocator())
        if idx_s == 1:
            ax.legend(loc="upper right", fontsize=7.0, ncol=2, frameon=True, framealpha=0.92)
        ax.text(0.5, 0.5, "INTERNAL — ABH DATA", transform=ax.transAxes,
                ha="center", va="center", fontsize=15, color="#cc0000", alpha=0.14,
                rotation=18, fontweight="bold")

    fig2.subplots_adjust(left=0.065, right=0.985, top=0.90, bottom=0.08, hspace=0.24, wspace=0.15)
    fig2.savefig(FIG_INT / "figA2_internal_sebou_monthly_hydrographs.png", dpi=300)
    plt.close(fig2)

    print("[Internal Tables] Exporting full 10-station metrics table (INTERNAL ONLY)...", flush=True)
    df_sf = pd.read_csv(RES / "four_schemes/tables/streamflow_metrics_ten_stations_2016_2020.csv")
    df_full = df_sf[df_sf["period"].isin(["ALL", "Wet_OctMay", "Dry_JJAS"])].copy()
    df_full.to_csv(TAB_INT / "internal_full_ten_stations_2016_2020.csv", index=False)


def main() -> None:
    print("=== Generating Augusto Getirana Review Package Figures & Tables ===", flush=True)
    ldt_corr = PATHS.input_key("ldt_hymap")
    with nc.Dataset(ldt_corr) as ds:
        active_mask = ds["HYMAP_basin_mask"][:].filled(0) > 0

    rout_root = str(PATHS.input_key("routing_output"))
    runs_to_read = [
        ("H2_L0_SIMGM",    "benchmark_2018_hymap2_linres0"),
        ("H3_FP1_SIMTOP",  "hymap3_noahmp_r2_simtop"),
        ("H3_FP0_SIMTOP",  "hymap3_noahmp_r2_simtop_fp0"),
        ("H3_HGT_SIMTOP",  "hydraulics_kine_fp1_rivhgt_r2_simtop"),
        ("H3_MAN_SIMTOP",  "hydraulics_kine_fp1_rivman_r2_simtop"),
        ("H3_INER1_SIMTOP","hydraulics_iner_fp1_r2_simtop"),
        ("H3_FP1_BATS",    "hymap3_noahmp_r4_bats"),
        ("H3_FP0_BATS",    "hymap3_noahmp_r4_bats_fp0"),
        ("H3_HGT_BATS",    "hydraulics_kine_fp1_rivhgt_r4_bats"),
        ("H3_MAN_BATS",    "hydraulics_kine_fp1_rivman_r4_bats"),
        ("H3_INER1_BATS",  "hydraulics_iner_fp1_r4_bats"),
    ]
    print(f"Reading 2018 daily FloodStor & gauge Streamflow for {len(runs_to_read)} runs in parallel...", flush=True)
    fldsto_2018: dict[str, np.ndarray] = {}
    q_2018: dict[str, dict[str, np.ndarray]] = {}
    tasks = [(k, rout_root, sub, active_mask) for k, sub in runs_to_read]
    with ProcessPoolExecutor(max_workers=min(8, os.cpu_count() or 4)) as ex:
        for key, fs, qs in ex.map(_read_one_2018_run, tasks):
            fldsto_2018[key] = fs
            q_2018[key] = qs
            print(f"  [READ] {key:16s} FloodStor mean={np.nanmean(fs):8.2f} Mm3  max={np.nanmax(fs):8.2f} Mm3", flush=True)

    build_fig01_hydraulic_params()
    build_fig02_remap_volume_by_basin()
    build_fig03_process_heatmap()
    build_fig04_sebou_bias_and_sensitivity()
    build_fig05_hymap2_vs_hymap3_2018()
    build_fig06_storage_and_variants(fldsto_2018)
    build_internal_figures_and_tables(q_2018)
    print("=== ALL AUGUSTO REVIEW FIGURES & TABLES COMPLETED ===", flush=True)


if __name__ == "__main__":
    main()
