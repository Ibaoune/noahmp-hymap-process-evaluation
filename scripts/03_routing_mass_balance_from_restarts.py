#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Instantaneous restart-based 2018 routing mass balance and negative-flow audit.

Description:
    Recomputes 2018 domain volumetric closure using instantaneous restart storages
    (RIVSTO, FLDSTO, RNFSTO, BSFSTO) and classifies local-inertia negative flows
    into physically admissible reverse flow versus non-physical excursions.
Inputs:
    Reuses routing registry and paths from scripts/02_hydraulic_variants_evaluation.py
    (resolved via configs/paths.yaml).
Outputs:
    results/hydraulics/tables/{routing_mass_balance_restarts_2018,
    routing_negative_flow_classification_2018}.csv.
Usage:
    python scripts/03_routing_mass_balance_from_restarts.py
Dependencies:
    NumPy, pandas, netCDF4; scripts/02_hydraulic_variants_evaluation.py.
Provenance:
    Adapted from the NoahMP_Morocco simulation repository
    (tag hydro-eval-sims-v1). See docs/NAMING_MAP.md.
Author:
    M. El Aabaribaoune (@um6p)
Created: 2026-12-08    Last modified: 2026-12-10
"""

import os, sys
import numpy as np
import pandas as pd
import netCDF4 as nc

import importlib.util as _ilu
_ev_path = os.path.join(os.path.dirname(os.path.abspath(__file__)), "02_hydraulic_variants_evaluation.py")
_ev_spec = _ilu.spec_from_file_location("hydraulic_variants_evaluation", _ev_path)
ev = _ilu.module_from_spec(_ev_spec)
_ev_spec.loader.exec_module(ev)  # reuse registry, paths, masks

BASE = ev.BASE_DIR


def read_rst_stock(subdir, tag):
    ym = tag[:6]
    fp = os.path.join(ev.ROUT_OUT, subdir, "ROUTING", ym, f"LIS_RST_HYMAP{'2' if 'hymap2' in subdir else '3'}_router_{tag}.d01.nc")
    if not os.path.exists(fp):
        return None
    with nc.Dataset(fp) as ds:
        out = {}
        for v in ["RIVSTO", "FLDSTO", "RNFSTO", "BSFSTO"]:
            out[v] = float(np.nansum(np.asarray(ds[v][:], dtype=np.float64))) / 1e6 if v in ds.variables else 0.0
    return out


def main():
    with nc.Dataset(ev.LDT_ORIG) as ds:
        grarea = ds["HYMAP_grid_area"][:].filled(0.0).astype(np.float64)
        fdx = ds["HYMAP_flow_direction_x"][:].filled(-9999).astype(np.int32)
        active = ds["HYMAP_basin_mask"][:].filled(0) > 0
    outlet = active & (fdx <= 0)
    dates = pd.date_range("2018-01-01", "2018-12-31", freq="D")

    vin = {}
    for _, lbl, exp_id, _ in ev.SCHEMES:
        tot = 0.0
        for dt in dates:
            nd = dt + pd.Timedelta(days=1)
            fp = os.path.join(ev.REMAP_BASE, exp_id, "SURFACEMODEL", nd.strftime("%Y%m"), f"LIS_HIST_{nd.strftime('%Y%m%d0000')}.d01.nc")
            with nc.Dataset(fp) as d:
                q = (np.squeeze(d["Qs_tavg"][:].filled(0.0)) + np.squeeze(d["Qsb_tavg"][:].filled(0.0))).astype(np.float64)
                tot += float(np.sum((q * grarea / 1000.0 * 86400.0)[active]))
        vin[lbl] = tot / 1e6

    bal_rows, neg_rows = [], []
    for cfg_id, cfg_lbl, sch, subdir, wtag in ev.RUN_REGISTRY:
        if not os.path.exists(os.path.join(ev.ROUT_OUT, subdir, "ROUTING/201901/LIS_HIST_201901010000.d01.nc")):
            continue
        s0 = read_rst_stock(subdir, "201712312345")
        s1 = read_rst_stock(subdir, "201812312345")
        if s0 is None or s1 is None:
            print(f"[SKIP no restart] {subdir}")
            continue
        vout = 0.0
        n_nan = n_neg = n_rev_ok = n_inv = 0
        vneg = 0.0
        qneg_min = 0.0
        for dt in dates:
            nd = dt + pd.Timedelta(days=1)
            fp = os.path.join(ev.ROUT_OUT, subdir, "ROUTING", nd.strftime("%Y%m"), f"LIS_HIST_{nd.strftime('%Y%m%d0000')}.d01.nc")
            with nc.Dataset(fp) as d:
                sf = np.squeeze(d["Streamflow_tavg"][:].filled(np.nan)).astype(np.float64)
                rs = np.squeeze(d["RiverStor_tavg"][:].filled(0.0)).astype(np.float64)
                fs = np.squeeze(d["FloodStor_tavg"][:].filled(0.0)).astype(np.float64)
            vout += float(np.nansum(sf[outlet]) * 86400.0 / 1e6)
            sa = sf[active]
            bad = ~np.isfinite(sa)
            n_nan += int(bad.sum())
            neg = np.isfinite(sa) & (sa < -1e-6)
            if neg.any():
                stor = (rs + fs)[active]
                vol = -sa[neg] * 86400.0
                plaus = vol <= stor[neg]
                n_neg += int(neg.sum())
                n_rev_ok += int(plaus.sum())
                n_inv += int((~plaus).sum()) 
                vneg += float(vol.sum() / 1e6)
                qneg_min = min(qneg_min, float(sa[neg].min()))
            n_inv += int(bad.sum())
        ds_inst = sum(s1.values()) - sum(s0.values())
        eps = vin[sch] - vout - ds_inst
        bal_rows.append({
            "config": cfg_id, "scheme": sch, "subdir": subdir,
            "Vin_Mm3": round(vin[sch], 2), "Vout_outlets_Mm3": round(vout, 2),
            "S_inst_20180101_Mm3": round(sum(s0.values()), 2), "S_inst_20190101_Mm3": round(sum(s1.values()), 2),
            "dS_inst_Mm3": round(ds_inst, 2),
            "dS_by_component_Mm3": ";".join(f"{k}={s1[k]-s0[k]:.2f}" for k in s0),
            "Residual_inst_Mm3": round(eps, 2), "Abs_Residual_inst_pct": round(abs(eps) / vin[sch] * 100.0, 3),
        })
        neg_rows.append({
            "config": cfg_id, "scheme": sch, "n_nan_cell_days": n_nan, "n_negative_cell_days": n_neg,
            "n_reverse_plausible": n_rev_ok, "n_invalid_or_nonphysical": n_inv,
            "net_negative_volume_Mm3": round(vneg, 3), "net_negative_vs_Vout_pct": round(vneg / vout * 100.0, 4) if vout > 0 else np.nan,
            "min_Q_m3s": round(qneg_min, 3),
        })
        print(f"{cfg_id:12s} {sch:9s} Vin={vin[sch]:9.1f} Vout={vout:9.1f} dS_inst={ds_inst:8.1f} eps={eps:8.2f} ({abs(eps)/vin[sch]*100:.3f}%)", flush=True)

    pd.DataFrame(bal_rows).to_csv(os.path.join(ev.TAB_DIR, "routing_mass_balance_restarts_2018.csv"), index=False)
    pd.DataFrame(neg_rows).to_csv(os.path.join(ev.TAB_DIR, "routing_negative_flow_classification_2018.csv"), index=False)
    print("DONE restart-based balance")


if __name__ == "__main__":
    main()
