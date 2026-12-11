#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
HyMAP hydraulic parameter provenance and five-cell channel-floodplain diagnostic.

Description:
    Audits LDT HyMAP hydraulic parameters against native MERIT/Augusto binary
    inputs, plots spatial maps and Bouregreg/Sebou longitudinal profiles, and
    compares daily 2018 channel-floodplain dynamics across five representative cells.
Inputs:
    Configs keys: hymap_native_params, ldt_hymap, ldt_hymap_raw, routing_output,
    benchmark_hymap2_l0_2018, benchmark_hymap3_fp1_2018 (via configs/paths.yaml).
Outputs:
    results/hydraulics/tables/{ldt_hydraulic_parameter_provenance,
    channel_floodplain_five_cells_2018}.csv and results/hydraulics/figures/*.{png,pdf}.
Usage:
    python scripts/01_hydraulic_parameters_provenance.py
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
import numpy as np
import pandas as pd
import netCDF4 as nc
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import LogNorm

import sys as _sys
from pathlib import Path as _Path
_sys.path.insert(0, str(_Path(__file__).resolve().parents[1] / 'src'))
from noahmp_hymap_eval.paths import load_paths as _load_eval_paths  # noqa: E402
_PATHS = _load_eval_paths()
BASE = str(_PATHS.noahmp_root)
PDIR = str(_PATHS.input_key("hymap_native_params"))
LDT_CORR = str(_PATHS.input_key("ldt_hymap"))
LDT_RAW = str(_PATHS.input_key("ldt_hymap_raw"))
OUT_HYMAP2 = str(_PATHS.input_key("routing_output") / _PATHS.sim_run("benchmark_hymap2_l0_2018") / "ROUTING")
OUT_HYMAP3 = str(_PATHS.input_key("routing_output") / _PATHS.sim_run("benchmark_hymap3_fp1_2018") / "ROUTING")

HYD_OUT = str(_PATHS.out_key("hydraulics", mkdir=True))
TAB = os.path.join(HYD_OUT, "tables")
FIG = os.path.join(HYD_OUT, "figures")
os.makedirs(TAB, exist_ok=True)
os.makedirs(FIG, exist_ok=True)

plt.rcParams.update({
    "font.family": "sans-serif",
    "font.sans-serif": ["DejaVu Sans"],
    "axes.edgecolor": "#333333",
    "axes.linewidth": 0.8,
})


def save_fig(fig, name):
    for ext in ["png", "pdf"]:
        fig.savefig(os.path.join(FIG, f"{name}.{ext}"), dpi=300 if ext == "png" else None, bbox_inches="tight")
    plt.close(fig)
    print(f"  [FIG] {name}.png/.pdf", flush=True)


def rd_bin(fn, dtype=">f4", shape=(120, 180)):
    return np.fromfile(os.path.join(PDIR, fn), dtype=dtype).reshape(shape)


def trace_downstream(fx, fy, mask, r0, c0, max_steps=120):
    R, C = fx.shape
    path = [(r0, c0)]
    cur = (r0, c0)
    seen = {cur}
    for _ in range(max_steps):
        r, c = cur
        vx, vy = int(round(fx[r, c])), int(round(fy[r, c]))
        if vx <= 0 or vy <= 0 or vx > C or vy > R:
            break
        nxt = (vy - 1, vx - 1)
        if nxt in seen or not mask[nxt]:
            break
        path.append(nxt)
        seen.add(nxt)
        cur = nxt
    return path


def main():
    print("=== HYDRAULIC PROVENANCE & 5-CELL DIAGNOSTIC ===", flush=True)
    with nc.Dataset(LDT_CORR) as dsc, nc.Dataset(LDT_RAW) as dsr:
        lat = dsc["lat"][:].astype(np.float64)
        lon = dsc["lon"][:].astype(np.float64)
        mask = dsc["HYMAP_basin_mask"][:].filled(0) == 1
        fx = dsc["HYMAP_flow_direction_x"][:].filled(-9999.0).astype(np.float64)
        fy = dsc["HYMAP_flow_direction_y"][:].filled(-9999.0).astype(np.float64)
        grarea = dsc["HYMAP_grid_area"][:].filled(np.nan).astype(np.float64)
        uparea = dsc["HYMAP_drain_area"][:].filled(np.nan).astype(np.float64)
        rivwth = dsc["HYMAP_river_width"][:].filled(np.nan).astype(np.float64)
        rivhgt = dsc["HYMAP_river_height"][:].filled(np.nan).astype(np.float64)
        rivlen = dsc["HYMAP_river_length"][:].filled(np.nan).astype(np.float64)
        rivman = dsc["HYMAP_river_roughness"][:].filled(np.nan).astype(np.float64)
        fldman = dsc["HYMAP_floodplain_roughness"][:].filled(np.nan).astype(np.float64)
        fldhgt = dsc["HYMAP_floodplain_height"][:].filled(np.nan).astype(np.float64)
        elev = dsc["HYMAP_grid_elevation"][:].filled(np.nan).astype(np.float64)
        nxtdst = dsc["HYMAP_grid_distance"][:].filled(np.nan).astype(np.float64)
        tbas_raw = dsr["HYMAP_baseflow_time_delay"][:].filled(np.nan).astype(np.float64)
        tbas_corr = dsc["HYMAP_baseflow_time_delay"][:].filled(np.nan).astype(np.float64)

    qref_bin = rd_bin("lis_qrefer_005.bin")
    rivwth_pure = rd_bin("lis_rivwth_005.bin")
    rivwth_mrg = rd_bin("lis_rivwth_merged_005.bin")
    rivhgt_bin = rd_bin("lis_rivhgt_005.bin")
    rivman_bin = rd_bin("lis_rivman_005.bin")
    fldman_bin = rd_bin("lis_fldman_005.bin")
    grarea_bin = rd_bin("lis_grarea_005.bin")
    uparea_bin = rd_bin("lis_uparea_005.bin")
    elev_bin = rd_bin("lis_elevtn_005.bin")
    rivlen_bin = rd_bin("lis_rivlen_005.bin")
    fldhgt_bin = rd_bin("lis_fldhgt_merged_005.bin", ">f4", (10, 120, 180))

    # Bed slope computed as in HYMAP3_calc_rivout_kine
    R, C = fx.shape
    slope = np.full((R, C), np.nan, dtype=np.float64)
    for r in range(R):
        for c in range(C):
            if not mask[r, c]:
                continue
            vx, vy = int(round(fx[r, c])), int(round(fy[r, c]))
            if 1 <= vx <= C and 1 <= vy <= R and mask[vy - 1, vx - 1] and nxtdst[r, c] > 0:
                slope[r, c] = max((elev[r, c] - elev[vy - 1, vx - 1]) / nxtdst[r, c], 1e-5)
            else:
                slope[r, c] = 1e-5

    # 1. Provenance & Compliance table
    prov_rows = [
        ("HYMAP_grid_area", "lis_grarea_005.bin", "m2", float(np.nanmax(np.abs(grarea[mask] - grarea_bin[mask]))),
         round(float(np.nanmin(grarea[mask])/1e6), 4), round(float(np.nanmedian(grarea[mask])/1e6), 2), round(float(np.nanmax(grarea[mask])/1e6), 2),
         "grarea", "MERIT IHU unit-catchment area (conserves uparea to 0.25%); NOT an LDT error"),
        ("HYMAP_drain_area", "lis_uparea_005.bin", "m2", float(np.nanmax(np.abs(uparea[mask] - uparea_bin[mask]))),
         round(float(np.nanmin(uparea[mask])/1e6), 4), round(float(np.nanmedian(uparea[mask])/1e6), 2), round(float(np.nanmax(uparea[mask])/1e6), 1),
         "uparea", "Cumulative upstream drainage area from MERIT FLOW; consistent with sum(grarea)"),
        ("HYMAP_river_width", "lis_rivwth_merged_005.bin (vs lis_rivwth_005.bin)", "m", float(np.nanmax(np.abs(rivwth[mask] - rivwth_mrg[mask]))),
         round(float(np.nanmin(rivwth[mask])), 2), round(float(np.nanmedian(rivwth[mask])), 2), round(float(np.nanmax(rivwth[mask])), 1),
         "rivwth", "Merged satellite/GRWL width replaces pure 13*Qref^0.5 (2.5-6x narrower on Bouregreg/Gharb; 884m waterbody at Dar El Hamra)"),
        ("HYMAP_river_height", "lis_rivhgt_005.bin", "m", float(np.nanmax(np.abs(rivhgt[mask] - rivhgt_bin[mask]))),
         round(float(np.nanmin(rivhgt[mask])), 4), round(float(np.nanmedian(rivhgt[mask])), 4), round(float(np.nanmax(rivhgt[mask])), 4),
         "rivhgt", "Native allometric H=max(0.50, 0.04853*Qref^0.50); hits 0.50m floor on 99.94% (15927/15937) cells in semi-arid NorthMor"),
        ("HYMAP_river_length", "lis_rivlen_005.bin", "m", float(np.nanmax(np.abs(rivlen[mask] - rivlen_bin[mask]))),
         round(float(np.nanmin(rivlen[mask])), 1), round(float(np.nanmedian(rivlen[mask])), 1), round(float(np.nanmax(rivlen[mask])), 1),
         "rivlen", "Native MERIT sub-grid channel length within unit catchment; identical to binary"),
        ("HYMAP_river_roughness", "lis_rivman_005.bin", "s m-1/3", float(np.nanmax(np.abs(rivman[mask] - rivman_bin[mask]))),
         round(float(np.nanmin(rivman[mask])), 5), round(float(np.nanmedian(rivman[mask])), 5), round(float(np.nanmax(rivman[mask])), 5),
         "rivman", "Linearly tied to rivhgt; pinned at ceiling 0.10416 on 99.94% of cells because rivhgt=0.50m"),
        ("HYMAP_floodplain_roughness", "lis_fldman_005.bin", "s m-1/3", float(np.nanmax(np.abs(fldman[mask] - fldman_bin[mask]))),
         round(float(np.nanmin(fldman[mask])), 5), round(float(np.nanmedian(fldman[mask])), 5), round(float(np.nanmax(fldman[mask])), 5),
         "fldman", "Land-cover lookup Manning n (semi-arid bare/shrub/crop); lower than rivman ceiling by construction"),
        ("HYMAP_floodplain_height_L1", "lis_fldhgt_merged_005.bin[0]", "m", float(np.nanmax(np.abs(fldhgt[0][mask] - fldhgt_bin[0][mask]))),
         round(float(np.nanmin(fldhgt[0][mask])), 2), round(float(np.nanmedian(fldhgt[0][mask])), 2), round(float(np.nanmax(fldhgt[0][mask])), 2),
         "fldhgt(:,1)", "First decile elevation above bank (MERIT DEM); 40-67m in incised Bouregreg valleys -> steep bin1"),
        ("HYMAP_grid_elevation", "lis_elevtn_005.bin", "m asl", float(np.nanmax(np.abs(elev[mask] - elev_bin[mask]))),
         round(float(np.nanmin(elev[mask])), 1), round(float(np.nanmedian(elev[mask])), 1), round(float(np.nanmax(elev[mask])), 1),
         "elevtn", "rivelv = elevtn - rivhgt; slope = max((rivelv-rivelv_down)/nxtdst, 1e-5)"),
        ("HYMAP_levee_height", "Not provided (levflag=0)", "m", 0.0, 0.0, 0.0, 0.0,
         "levhgt=0.0", "Triggers case 2 (no levees) in HYMAP3_calc_fldstg_lev"),
        ("HYMAP_baseflow_time_delay", "lis_tbasflw_005.bin / 86400", "days (corr)", float(np.nanmax(np.abs(tbas_corr[mask] - tbas_raw[mask]/86400.0))),
         round(float(np.nanmin(tbas_corr[mask])), 5), round(float(np.nanmedian(tbas_corr[mask])), 5), round(float(np.nanmax(tbas_corr[mask])), 2),
         "tbsflw (INACTIVE)", "Inactive under linres=0; only variable modified between lis_input.d01.nc and lis_input_corrigee.d01.nc"),
        ("HYMAP_ref_discharge", "lis_qrefer_005.bin (not written by LDT)", "m3/s", np.nan,
         round(float(np.nanmin(qref_bin[mask])), 4), round(float(np.nanmedian(qref_bin[mask])), 4), round(float(np.nanmax(qref_bin[mask])), 2),
         "Not read by LIS", "Source of rivhgt & rivwth_pure allometries; low semi-arid Qref explains 0.50m floor"),
    ]
    df_prov = pd.DataFrame(prov_rows, columns=[
        "ldt_variable", "native_binary", "units", "max_abs_diff_bin_vs_ldt",
        "min_val", "median_val", "max_val", "hymap3_internal", "provenance_diagnosis"
    ])
    df_prov.to_csv(os.path.join(TAB, "ldt_hydraulic_parameter_provenance.csv"), index=False)

    # 2. Figure 1: Spatial maps of LDT hydraulic parameters (2x3)
    fig, axes = plt.subplots(2, 3, figsize=(17.0, 9.4), constrained_layout=True)
    st_pts = [("LC", 75, 71, "^"), ("SJ", 71, 71, "^"), ("AT", 74, 108, "o"),
              ("AZ", 75, 108, "o"), ("DH", 75, 112, "o"), ("GH", 89, 74, "s")]
    def pmap(ax, data, title, cmap, norm=None, vmin=None, vmax=None, clbl=""):
        arr = np.where(mask, data, np.nan)
        im = ax.pcolormesh(lon, lat, arr, cmap=cmap, norm=norm, vmin=vmin, vmax=vmax, shading="auto")
        for tag, rr, cc, mk in st_pts:
            ax.scatter(lon[rr, cc], lat[rr, cc], s=36, color="#111", edgecolor="white", lw=0.7, marker=mk, zorder=6)
        ax.set_title(title, fontsize=9.8, fontweight="bold", loc="left")
        ax.set_xlabel("Longitude (°E)"); ax.set_ylabel("Latitude (°N)")
        cb = fig.colorbar(im, ax=ax, shrink=0.88, pad=0.02)
        cb.set_label(clbl, fontsize=8.4)

    pmap(axes[0, 0], rivhgt, "(a) Hauteur plein-bord HYMAP_river_height (99,94% = 0,50 m)", "viridis", vmin=0.49, vmax=0.56, clbl="m")
    pmap(axes[0, 1], np.maximum(rivwth, 1.0), "(b) Largeur chenal HYMAP_river_width (merged)", "plasma", norm=LogNorm(vmin=5, vmax=1500), clbl="m (log)")
    pmap(axes[0, 2], rivwth / np.maximum(rivwth_pure, 1e-3), "(c) Ratio largeur merged / largeur allométrique pure", "RdBu_r", norm=LogNorm(vmin=0.1, vmax=10.0), clbl="W_mrg / W_pure")
    pmap(axes[1, 0], rivman - fldman, "(d) Écart rugosité Manning (rivman − fldman > 0 partout)", "YlOrRd", vmin=0.02, vmax=0.075, clbl="s m⁻¹/³")
    pmap(axes[1, 1], np.maximum(slope, 1e-5), "(e) Pente longitudinale du lit (HYMAP3 cinématique)", "cividis", norm=LogNorm(vmin=1e-5, vmax=0.1), clbl="m/m (log)")
    pmap(axes[1, 2], np.maximum(fldhgt[0], 0.1), "(f) 1er niveau hypsométrique plaine (fldhgt_L1)", "magma_r", norm=LogNorm(vmin=1, vmax=300), clbl="m (log)")
    fig.suptitle("Cartographie des paramètres hydrauliques LDT (provenance directe des binaires MERIT/Augusto Getirana)",
                 fontsize=12.6, fontweight="bold")
    save_fig(fig, "ldt_parameter_maps")

    # 3. Figure 2: Longitudinal profiles along Bouregreg (from headwater -> Lalla Chafia -> mouth) and Sebou (Ait Aissa -> Mdez -> Azzaba -> Gharb -> mouth)
    # Find upstream headwater feeding Lalla Chafia (75,71)
    parents = {}
    for r in range(R):
        for c in range(C):
            if mask[r, c]:
                vx, vy = int(round(fx[r, c])), int(round(fy[r, c]))
                if 1 <= vx <= C and 1 <= vy <= R and mask[vy - 1, vx - 1]:
                    parents.setdefault((vy - 1, vx - 1), []).append((r, c))
    def trace_longest_upstream(r0, c0):
        chain = [(r0, c0)]
        cur = (r0, c0)
        while cur in parents:
            ps = parents[cur]
            # Pick parent with largest drainage area (mainstem)
            nxt = max(ps, key=lambda p: uparea[p] if np.isfinite(uparea[p]) else -1)
            if nxt in chain:
                break
            chain.append(nxt)
            cur = nxt
        return list(reversed(chain))

    br_up = trace_longest_upstream(75, 71)
    br_dn = trace_downstream(fx, fy, mask, 75, 71)[1:]
    br_path = br_up + br_dn

    sb_up = trace_longest_upstream(75, 108)
    sb_dn = trace_downstream(fx, fy, mask, 75, 108)[1:]
    sb_path = sb_up + sb_dn

    fig, axes = plt.subplots(3, 2, figsize=(16.0, 10.6), constrained_layout=True, sharex="col")
    for ci, (pname, path, marks) in enumerate([
        ("Bouregreg (amont → Lalla Chafia → océan)", br_path, [(75, 71, "Lalla Chafia")]),
        ("Sebou (amont → Mdez → Azzaba → Gharb → océan)", sb_path, [(72, 109, "Mdez"), (75, 108, "Azzaba"), (89, 74, "Gharb"), (85, 68, "Embouchure")]),
    ]):
        dist_km = np.cumsum([0.0] + [float(nxtdst[r, c]) / 1000.0 for r, c in path[:-1]])
        elv_p = [elev[r, c] for r, c in path]
        slp_p = [slope[r, c] for r, c in path]
        rwm_p = [rivwth[r, c] for r, c in path]
        rwp_p = [rivwth_pure[r, c] for r, c in path]
        fldhgt_l1_p = [fldhgt[0, r, c] for r, c in path]
        rh_p = [rivhgt[r, c] for r, c in path]
        rm_p = [rivman[r, c] for r, c in path]
        fm_p = [fldman[r, c] for r, c in path]

        ax0 = axes[0, ci]
        ax0.plot(dist_km, elv_p, color="#1f77b4", lw=2.0, label="Altitude lit (m)")
        ax0_t = ax0.twinx()
        ax0_t.semilogy(dist_km, slp_p, color="#d62728", lw=1.2, ls="--", alpha=0.85, label="Pente (m/m)")
        ax0.set_ylabel("Altitude (m)", color="#1f77b4"); ax0_t.set_ylabel("Pente (m/m, log)", color="#d62728")
        ax0.set_title(f"({chr(97+ci)}1) {pname} — Altitude et pente", fontsize=10.0, fontweight="bold", loc="left")
        ax0.grid(True, ls=":", alpha=0.45)

        ax1 = axes[1, ci]
        ax1.semilogy(dist_km, rwp_p, color="#2ca02c", lw=1.6, ls="--", label="Largeur pure 13·Qref⁰·⁵ (m)")
        ax1.semilogy(dist_km, rwm_p, color="#111111", lw=1.8, label="Largeur LDT merged (m)")
        ax1.semilogy(dist_km, fldhgt_l1_p, color="#ff7f0e", lw=1.5, ls=":", label="fldhgt L1 (m)")
        ax1.set_ylabel("Mètres (log)")
        ax1.set_title(f"({chr(97+ci)}2) Largeur chenal (pure vs merged) et hauteur plaine L1", fontsize=9.8, fontweight="bold", loc="left")
        ax1.legend(fontsize=7.8, loc="upper left"); ax1.grid(True, which="both", ls=":", alpha=0.45)

        ax2 = axes[2, ci]
        ax2.plot(dist_km, rh_p, color="#9467bd", lw=2.0, label="rivhgt (m)")
        ax2_t = ax2.twinx()
        ax2_t.plot(dist_km, rm_p, color="#c0392b", lw=1.6, ls="-", label="rivman (Manning)")
        ax2_t.plot(dist_km, fm_p, color="#2980b9", lw=1.6, ls="--", label="fldman (Manning)")
        ax2.set_ylim(0.4, 0.7); ax2_t.set_ylim(0.02, 0.12)
        ax2.set_ylabel("rivhgt (m)", color="#9467bd"); ax2_t.set_ylabel("Manning n", color="#333")
        ax2.set_xlabel("Distance longitudinale depuis la tête de bassin (km)")
        ax2.set_title(f"({chr(97+ci)}3) Plancher rivhgt = 0,50 m et inversion rivman > fldman", fontsize=9.8, fontweight="bold", loc="left")
        ax2_t.legend(fontsize=7.8, loc="center right"); ax2.grid(True, ls=":", alpha=0.45)

        for rr, cc, lbl in marks:
            if (rr, cc) in path:
                idx = path.index((rr, cc))
                for ax in (ax0, ax1, ax2):
                    ax.axvline(dist_km[idx], color="#444", lw=0.9, ls="-.", alpha=0.7)
                ax0.text(dist_km[idx], max(elv_p)*0.93, f" {lbl}", fontsize=7.6, fontweight="bold", color="#222")

    fig.suptitle("Profils longitudinaux des paramètres hydrauliques LDT sur les axes Bouregreg et Sebou",
                 fontsize=12.6, fontweight="bold")
    save_fig(fig, "longitudinal_profiles_and_distributions")

    # 4. Five-cell diagnostic: 5 representative cells comparison (HyMAP-2 linres=0 vs HyMAP-3 FP1 under SIMGM, 2018)
    print("  Extraction journaliere 2018 sur 5 mailles representatives (HyMAP-2 L0 vs HyMAP-3 FP1)...", flush=True)
    cells = [
        ("Lalla_Chafia",    "Lalla Chafia (Bouregreg)",       75, 71),
        ("Sidi_Jabeur",     "Sidi Jabeur (Bouregreg/Grou)",   71, 71),
        ("Azzaba",          "Azzaba (Haut-Sebou)",            75, 108),
        ("Gharb_Retention", "Gharb (forte rétention)",        89, 74),
        ("Dar_El_Hamra",    "Dar El Hamra (montagne/Zloul)",  75, 112),
    ]
    dates_2018 = pd.date_range("2018-01-01", "2018-12-31", freq="D")
    n_days = len(dates_2018)
    ts = {mod: {cid: {v: np.zeros(n_days) for v in ["Q", "FQ", "RS", "FS", "RD", "FD", "FF", "FA"]}
                for cid, _, _, _ in cells} for mod in ["HyMAP2_L0", "HyMAP3_FP1"]}

    for i, dt in enumerate(dates_2018):
        nd = dt + pd.Timedelta(days=1)
        ym, fn = nd.strftime("%Y%m"), f"LIS_HIST_{nd.strftime('%Y%m%d0000')}.d01.nc"
        for mod, root in [("HyMAP2_L0", OUT_HYMAP2), ("HyMAP3_FP1", OUT_HYMAP3)]:
            with nc.Dataset(os.path.join(root, ym, fn)) as ds:
                q = np.squeeze(ds["Streamflow_tavg"][:].filled(0.0))
                fq = np.squeeze(ds["FloodQ_tavg"][:].filled(0.0))
                rs = np.squeeze(ds["RiverStor_tavg"][:].filled(0.0))
                fs = np.squeeze(ds["FloodStor_tavg"][:].filled(0.0))
                rd = np.squeeze(ds["RiverDepth_tavg"][:].filled(0.0))
                fd = np.squeeze(ds["FloodDepth_tavg"][:].filled(0.0))
                ff = np.squeeze(ds["FloodedFrac_tavg"][:].filled(0.0))
                fa = np.squeeze(ds["FloodedArea_tavg"][:].filled(0.0))
                for cid, _, rr, cc in cells:
                    ts[mod][cid]["Q"][i] = float(q[rr, cc])
                    ts[mod][cid]["FQ"][i] = float(fq[rr, cc])
                    ts[mod][cid]["RS"][i] = float(rs[rr, cc])
                    ts[mod][cid]["FS"][i] = float(fs[rr, cc])
                    ts[mod][cid]["RD"][i] = float(rd[rr, cc])
                    ts[mod][cid]["FD"][i] = float(fd[rr, cc])
                    ts[mod][cid]["FF"][i] = float(ff[rr, cc])
                    ts[mod][cid]["FA"][i] = float(fa[rr, cc])

    rows_5c = []
    for cid, cname, rr, cc in cells:
        rw, rh, rl, rm, fm, ga, sl = rivwth[rr, cc], rivhgt[rr, cc], rivlen[rr, cc], rivman[rr, cc], fldman[rr, cc], grarea[rr, cc], slope[rr, cc]
        rstomax = rw * rh * rl  # m3
        rivare = rw * rl
        for mod in ["HyMAP2_L0", "HyMAP3_FP1"]:
            d = ts[mod][cid]
            q_tot = d["Q"]
            q_fld = d["FQ"]
            q_chn = np.maximum(q_tot - q_fld, 0.0)  # Exact because Streamflow = rivout_chn + fldout (HYMAP3_model.F90:L290)
            # Reconstructed channel velocity = Q_chn / (rivwth * rivdph) [explicitly flagged as reconstructed!]
            v_chn = np.where(d["RD"] > 1e-4, q_chn / (rw * d["RD"]), 0.0)
            # Residence/drainage time = (RiverStor + FloodStor) / Q_tot [days]
            tau_cell_d = np.where(q_tot > 1e-3, (d["RS"] + d["FS"]) / (q_tot * 86400.0), np.nan)
            # Floodplain hydraulic width & depth at peak day (exact code formulas!)
            ipk = int(np.argmax(q_tot))
            if mod == "HyMAP2_L0":
                fw_pk = d["FA"][ipk] / rl
                fd1_pk = d["FS"][ipk] / (fw_pk * rl) if fw_pk > 1e-3 else 0.0
            else:
                fw_pk = max(d["FA"][ipk] - rivare, 0.0) / rl
                fd1_pk = d["FD"][ipk]
            rows_5c.append({
                "cell_id": cid, "cell_name": cname, "row": rr, "col": cc, "model": mod,
                "rivwth_m": round(rw, 2), "rivhgt_m": round(rh, 3), "rivlen_m": round(rl, 1),
                "rivstomax_Mm3": round(rstomax / 1e6, 4), "slope_m_m": round(sl, 5),
                "Q_tot_mean_m3s": round(float(np.mean(q_tot)), 3),
                "Q_tot_max_m3s": round(float(np.max(q_tot)), 3),
                "Q_chn_mean_m3s_exact_diff": round(float(np.mean(q_chn)), 3),
                "Q_fld_mean_m3s": round(float(np.mean(q_fld)), 3),
                "Q_fld_max_m3s": round(float(np.max(q_fld)), 3),
                "FloodQ_share_mean_pct": round(float(np.sum(q_fld) / np.sum(q_tot) * 100.0), 1) if np.sum(q_tot) > 0 else 0.0,
                "RiverStor_mean_Mm3": round(float(np.mean(d["RS"]) / 1e6), 4),
                "FloodStor_mean_Mm3": round(float(np.mean(d["FS"]) / 1e6), 4),
                "FloodStor_max_Mm3": round(float(np.max(d["FS"]) / 1e6), 4),
                "RiverDepth_max_m": round(float(np.max(d["RD"])), 3),
                "FloodDepth_max_m": round(float(np.max(d["FD"])), 3),
                "FloodedFrac_max_pct": round(float(np.max(d["FF"]) * 100.0), 3),
                "V_chn_mean_reconstructed_ms": round(float(np.mean(v_chn)), 3),
                "fldwth_at_peak_reconstructed_m": round(float(fw_pk), 2),
                "fld_depth_l1_at_peak_reconstructed_m": round(float(fd1_pk), 3),
                "cell_residence_time_med_d": round(float(np.nanmedian(tau_cell_d)), 3),
                "peak_date": dates_2018[ipk].strftime("%Y-%m-%d"),
            })
    df_5c = pd.DataFrame(rows_5c)
    df_5c.to_csv(os.path.join(TAB, "channel_floodplain_five_cells_2018.csv"), index=False)
    print(df_5c[["cell_id", "model", "Q_tot_max_m3s", "Q_fld_max_m3s", "FloodStor_max_Mm3",
                 "fldwth_at_peak_reconstructed_m", "fld_depth_l1_at_peak_reconstructed_m", "cell_residence_time_med_d"]].to_string(index=False), flush=True)

    # Figure 3: 5-cell comparison HyMAP-2 L0 vs HyMAP-3 FP1
    fig, axes = plt.subplots(2, 3, figsize=(16.5, 8.8), constrained_layout=True)
    zm = (dates_2018 >= "2018-02-25") & (dates_2018 <= "2018-05-15")
    dz = dates_2018[zm]
    for idx, (cid, cname, rr, cc) in enumerate(cells):
        ax = axes[idx // 3, idx % 3]
        ax.plot(dz, ts["HyMAP2_L0"][cid]["Q"][zm], color="#111111", lw=1.7, ls="-", label="HyMAP-2 L0 Q_tot")
        ax.plot(dz, ts["HyMAP2_L0"][cid]["FQ"][zm], color="#555555", lw=1.2, ls=":", label="HyMAP-2 L0 FloodQ")
        ax.plot(dz, ts["HyMAP3_FP1"][cid]["Q"][zm], color="#1f77b4", lw=1.8, ls="-", label="HyMAP-3 FP1 Q_tot")
        ax.plot(dz, ts["HyMAP3_FP1"][cid]["FQ"][zm], color="#ff7f0e", lw=1.3, ls="--", label="HyMAP-3 FP1 FloodQ")
        ax2 = ax.twinx()
        ax2.fill_between(dz, 0, ts["HyMAP3_FP1"][cid]["FS"][zm] / 1e6, color="#1f77b4", alpha=0.14, label="HyMAP-3 FloodStor")
        ax2.plot(dz, ts["HyMAP2_L0"][cid]["FS"][zm] / 1e6, color="#111111", lw=0.9, ls="-.", alpha=0.6)
        ax.set_ylabel("Débit (m³/s)"); ax2.set_ylabel("FloodStor (Mm³)", color="#1f77b4")
        ax.set_title(f"({chr(97+idx)}) {cname} (r={rr}, c={cc})", fontsize=9.8, fontweight="bold", loc="left")
        ax.grid(True, ls=":", alpha=0.45)
        if idx == 0:
            ax.legend(fontsize=7.6, loc="upper left")
    # 6th panel: ratio of residence time & FloodStor_max across the 5 cells
    ax = axes[1, 2]
    x = np.arange(5)
    hymap2_fs = [df_5c[(df_5c["cell_id"] == c[0]) & (df_5c["model"] == "HyMAP2_L0")]["FloodStor_max_Mm3"].iloc[0] for c in cells]
    hymap3_fs = [df_5c[(df_5c["cell_id"] == c[0]) & (df_5c["model"] == "HyMAP3_FP1")]["FloodStor_max_Mm3"].iloc[0] for c in cells]
    ax.bar(x - 0.18, np.maximum(hymap2_fs, 1e-4), width=0.35, color="#555555", edgecolor="#111", label="HyMAP-2 linres=0")
    ax.bar(x + 0.18, np.maximum(hymap3_fs, 1e-4), width=0.35, color="#1f77b4", edgecolor="#111", label="HyMAP-3 FP1")
    ax.set_yscale("log")
    ax.set_xticks(x); ax.set_xticklabels(["LC", "SJ", "Azzaba", "Gharb", "DarElH."], fontsize=8.8)
    ax.set_ylabel("FloodStor max (Mm³, log)")
    ax.set_title("(f) Stock plaine max 2018 (SIMGM) : HyMAP-2 L0 vs HyMAP-3 FP1", fontsize=9.8, fontweight="bold", loc="left")
    ax.legend(fontsize=8.2); ax.grid(True, which="both", axis="y", ls=":", alpha=0.45)
    fig.suptitle("Diagnostic ciblé chenal–plaine sur 5 mailles représentatives (SIMGM, mars–mai 2018)",
                 fontsize=12.6, fontweight="bold")
    save_fig(fig, "channel_floodplain_five_cells")
    print("=== HYDRAULIC PROVENANCE & 5-CELL DIAGNOSTIC COMPLETE ===", flush=True)


if __name__ == "__main__":
    main()
