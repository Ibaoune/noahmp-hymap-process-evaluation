#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Process-level streamflow diagnostics: extended flood windows, low flows, and recessions.

Description:
    Extracts cached 10-station daily routing series and monthly channel/floodplain
    storage, then computes strict zero-flow diagnostics, segment-level recession
    failure taxonomies, common-valid recession subsets, and non-overlapping floods.
Inputs:
    Configs keys: routing_output, ldt_hymap, obs_daily_csv, four_schemes_routing_2016_2020;
    upstream daily_surface_series_zone_scheme_2016_2020.csv.
Outputs:
    results/process_metrics/tables/*.csv (7 tables) and
    results/process_metrics/cache/{routing_ten_stations_daily,routing_sws_monthly_mm}_2016_2020.npz.
Usage:
    python scripts/11_streamflow_process_metrics.py
Dependencies:
    NumPy, pandas, netCDF4; internal module noahmp_hymap_eval.paths.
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
import netCDF4 as nc

import sys as _sys
from pathlib import Path as _Path
_sys.path.insert(0, str(_Path(__file__).resolve().parents[1] / 'src'))
from noahmp_hymap_eval.paths import load_paths as _load_eval_paths  # noqa: E402
_PATHS = _load_eval_paths()
BASE = str(_PATHS.noahmp_root)
ROUT_OUT = str(_PATHS.input_key("routing_output"))
ROUTING_MAP = _PATHS.sim_run("four_schemes_routing_2016_2020")
LDT_HYMAP = str(_PATHS.input_key("ldt_hymap"))
OBS_D = str(_PATHS.obs("obs_daily.csv"))
SURF_DAILY = str(_PATHS.out_key("four_schemes", "tables") / "daily_surface_series_zone_scheme_2016_2020.csv")
REV_DIR = str(_PATHS.out_key("process_metrics", mkdir=True))
TAB_DIR = f"{REV_DIR}/tables"
CACHE_DIR = f"{REV_DIR}/cache"
os.makedirs(TAB_DIR, exist_ok=True)
os.makedirs(CACHE_DIR, exist_ok=True)

SCHEMES = ["SIMGM", "SIMTOP", "SCHAAKE96", "BATS"]
ROUTERS = ["HYMAP2L0", "HYMAP3FP1"]
STATIONS = [
    {"id": "b_l_chafia",     "nom": "Lalla Chafia",   "r": 75, "c": 71,  "freq": "daily"},
    {"id": "b_s_jabeur",     "nom": "Sidi Jabeur",    "r": 71, "c": 71,  "freq": "daily"},
    {"id": "ain_timedrine",  "nom": "Ain Timedrine",  "r": 74, "c": 108, "freq": "monthly"},
    {"id": "ait_khabbach",   "nom": "Ait Khabbach",   "r": 68, "c": 103, "freq": "monthly"},
    {"id": "azzaba",         "nom": "Azzaba",         "r": 75, "c": 108, "freq": "monthly"},
    {"id": "dar_el_hamra",   "nom": "Dar El Hamra",   "r": 75, "c": 112, "freq": "monthly"},
    {"id": "pont_de_mdez",   "nom": "Pont de Mdez",   "r": 72, "c": 109, "freq": "monthly"},
    {"id": "pont_ait_aissa", "nom": "Pont Ait Aissa", "r": 62, "c": 98,  "freq": "monthly"},
    {"id": "el_mers",        "nom": "El Mers",        "r": 68, "c": 112, "freq": "monthly"},
    {"id": "adamna",         "nom": "Adamna",         "r": 29, "c": 6,   "freq": "monthly"},
]


def max_run(arr_bool):
    best = cur = 0
    for v in arr_bool:
        if v:
            cur += 1
            if cur > best:
                best = cur
        else:
            cur = 0
    return int(best)


def load_or_extract_routing(dates):
    cache_q = f"{CACHE_DIR}/routing_ten_stations_daily_2016_2020.npz"
    cache_sws = f"{CACHE_DIR}/routing_sws_monthly_mm_2016_2020.npz"
    if os.path.exists(cache_q) and os.path.exists(cache_sws):
        print("[CACHE] Chargement routing_10st & sws_monthly depuis cache...", flush=True)
        dq = np.load(cache_q)
        q_8 = {(r, s): {st["id"]: dq[f"{r}_{s}_{st['id']}"] for st in STATIONS}
               for r in ROUTERS for s in SCHEMES}
        return q_8

    with nc.Dataset(LDT_HYMAP) as ds:
        garea = ds["HYMAP_grid_area"][:].filled(np.nan).astype(np.float64)  # m2
        hmask = ds["HYMAP_basin_mask"][:].filled(0) > 0
        lat_h = ds["lat"][:, 0].astype(np.float64)
        lon_h = ds["lon"][0, :].astype(np.float64)
    ny_h, nx_h = garea.shape
    T = len(dates)
    ym_idx = (dates.year.values - 2016) * 12 + (dates.month.values - 1)  # 0..59
    days_per_m = np.bincount(ym_idx, minlength=60).astype(np.float64)

    q_pack = {}
    sws_pack = {"lat_h": lat_h, "lon_h": lon_h, "hmask": hmask, "garea": garea}
    q_8 = {}
    for rtr in ROUTERS:
        for sch in SCHEMES:
            sub = ROUTING_MAP[rtr][sch]
            q_8[(rtr, sch)] = {st["id"]: np.full(T, np.nan, dtype=np.float64) for st in STATIONS}
            riv_mo = np.zeros((60, ny_h, nx_h), dtype=np.float64)
            fld_mo = np.zeros((60, ny_h, nx_h), dtype=np.float64)
            for i, d in enumerate(dates):
                nd = d + pd.Timedelta(days=1)
                fp = f"{ROUT_OUT}/{sub}/ROUTING/{nd:%Y%m}/LIS_HIST_{nd:%Y%m%d0000}.d01.nc"
                with nc.Dataset(fp) as ds:
                    sf = np.squeeze(ds["Streamflow_tavg"][:].filled(np.nan))
                    for st in STATIONS:
                        q_8[(rtr, sch)][st["id"]][i] = float(sf[st["r"], st["c"]])
                    rs = np.squeeze(ds["RiverStor_tavg"][:].filled(0.0))
                    fs = np.squeeze(ds["FloodStor_tavg"][:].filled(0.0))
                    m_i = ym_idx[i]
                    riv_mo[m_i] += rs
                    fld_mo[m_i] += fs
            # Convert m3 mean monthly -> mm equivalent water height over HYMAP_grid_area
            riv_mm = np.where(hmask[None, :, :] & (garea[None, :, :] > 0),
                              (riv_mo / days_per_m[:, None, None]) / garea[None, :, :] * 1000.0, np.nan)
            fld_mm = np.where(hmask[None, :, :] & (garea[None, :, :] > 0),
                              (fld_mo / days_per_m[:, None, None]) / garea[None, :, :] * 1000.0, np.nan)
            sws_pack[f"{rtr}_{sch}_riv_mm"] = riv_mm.astype(np.float32)
            sws_pack[f"{rtr}_{sch}_fld_mm"] = fld_mm.astype(np.float32)
            for st in STATIONS:
                q_pack[f"{rtr}_{sch}_{st['id']}"] = q_8[(rtr, sch)][st["id"]]
            print(f"  [PASS] Loaded {sub} (1827 j, streamflow + RiverStor + FloodStor)", flush=True)

    np.savez_compressed(cache_q, **q_pack)
    np.savez_compressed(cache_sws, **sws_pack)
    print(f"  -> Caches saved in {CACHE_DIR}", flush=True)
    return q_8


def run_lowflows(dates, obs_d, q_8):
    print("\n[A] Etiages revises : assecs stricts (Q=0) vs <=0.10 vs <=0.50, toutes periodes...", flush=True)
    yrs = dates.year.values
    mos = dates.month.values
    jjas = np.isin(mos, [6, 7, 8, 9])
    jja = np.isin(mos, [6, 7, 8])

    period_defs = [
        ("ALL_2016_2020_full", np.ones(len(dates), bool)),
        ("ALL_2016_2020_JJAS", jjas),
        ("ALL_2016_2020_JJA", jja),
        ("No2018_4yrs_JJAS", jjas & (yrs != 2018)),
        ("No2018_4yrs_JJA", jja & (yrs != 2018)),
        ("WetYr_2018_JJAS", jjas & (yrs == 2018)),
        ("WetYr_2018_JJA", jja & (yrs == 2018)),
        ("DryYrs_17_19_20_JJAS", jjas & np.isin(yrs, [2017, 2019, 2020])),
        ("DryYrs_17_19_20_JJA", jja & np.isin(yrs, [2017, 2019, 2020])),
    ] + [(f"{y}_JJAS", jjas & (yrs == y)) for y in range(2016, 2021)]

    rows = []
    for rtr in ROUTERS:
        for sch in SCHEMES:
            for sid in ["b_l_chafia", "b_s_jabeur"]:
                obs = obs_d[sid]
                sim = q_8[(rtr, sch)][sid]
                val = np.isfinite(obs) & np.isfinite(sim)
                for ptag, pm in period_defs:
                    mv = pm & val
                    oo, so = obs[mv], sim[mv]
                    rows.append({
                        "router": rtr, "scheme": sch, "station_id": sid, "period": ptag,
                        "N_days_period": int(pm.sum()), "N_days_valid": int(mv.sum()),
                        "N_obs_missing": int((pm & ~np.isfinite(obs)).sum()),
                        "Qobs_mean": round(float(np.mean(oo)), 3),
                        "Qsim_mean": round(float(np.mean(so)), 3),
                        "MAE_daily_m3s": round(float(np.mean(np.abs(so - oo))), 3),
                        "AbsErr_mean_m3s": round(float(abs(np.mean(so) - np.mean(oo))), 3),
                        "Q95exc_obs": round(float(np.percentile(oo, 5)), 3),
                        "Q95exc_sim": round(float(np.percentile(so, 5)), 3),
                        "Q99exc_obs": round(float(np.percentile(oo, 1)), 3),
                        "Q99exc_sim": round(float(np.percentile(so, 1)), 3),
                        "Qobs_min": round(float(np.min(oo)), 4),
                        "Qsim_min": round(float(np.min(so)), 4),
                        "days_strict_zero_obs": int((oo == 0.0).sum()),
                        "days_strict_zero_sim": int((so == 0.0).sum()),
                        "maxdur_strict_zero_obs": max_run(oo == 0.0),
                        "days_lt0005_obs": int((oo < 0.005).sum()),
                        "days_lt0005_sim": int((so < 0.005).sum()),
                        "days_0_to_010_obs": int(((oo > 0.0) & (oo <= 0.10)).sum()),
                        "days_0_to_010_sim": int(((so > 0.0) & (so <= 0.10)).sum()),
                        "days_le010_obs": int((oo <= 0.10).sum()),
                        "days_le010_sim": int((so <= 0.10).sum()),
                        "maxdur_le010_obs": max_run(oo <= 0.10),
                        "days_le050_obs": int((oo <= 0.50).sum()),
                        "days_le050_sim": int((so <= 0.50).sum()),
                    })
    df = pd.DataFrame(rows)
    df.to_csv(f"{TAB_DIR}/lowflows_process_daily_2016_2020.csv", index=False)
    print(f"  -> Saved lowflows_process_daily_2016_2020.csv ({len(df)} rows)", flush=True)


def extract_obs_recessions_strict(obs, p_day, dates, min_len=5, check_first_day_rain=True):
    """
    Extraction stricte des segments de recession observes :
    - Decroissance observee monotone (obs[k+1] <= obs[k]), Qobs > 0.10 m3/s
    - Pluie effectivement injectee dans Noah-MP (Rainf_tavg + Snowf_tavg) STRICTEMENT FINIE et < 1.0 mm/j
      (AUCUN remplacement de NaN par 0 !)
    - Verification de la pluie sur le 1er jour i0 du segment lorsque check_first_day_rain=True
    - Ajustement log-lineaire exponentiel : R2 >= 0.80 et -pente > 1e-4 j^-1 (tau < 10 000 j)
    """
    segs = []
    n = len(obs)
    i = 0
    while i < n - 1:
        cond_start = (
            np.isfinite(obs[i]) and obs[i] > 0.10
            and np.isfinite(obs[i + 1]) and obs[i + 1] < obs[i] and obs[i + 1] > 0.10
        )
        if check_first_day_rain:
            cond_start = cond_start and np.isfinite(p_day[i + 1]) and (p_day[i + 1] < 1.0)
        if cond_start:
            j = i + 1
            while (
                j < n - 1
                and np.isfinite(obs[j + 1])
                and obs[j + 1] <= obs[j]
                and obs[j + 1] > 0.10
                and np.isfinite(p_day[j + 1])
                and p_day[j + 1] < 1.0
            ):
                j += 1
            i0 = i + 1
            L = j - i0 + 1
            if L >= min_len:
                t = np.arange(L, dtype=float)
                y = np.log(obs[i0:j + 1])
                sl, ic = np.polyfit(t, y, 1)
                sst = float(np.sum((y - y.mean()) ** 2))
                r2 = float(1.0 - np.sum((y - (ic + sl * t)) ** 2) / sst) if sst > 1e-12 else 0.0
                if (-sl) > 1e-4 and r2 >= 0.80:
                    segs.append({
                        "i0": i0, "j": j, "L": L,
                        "start_date": dates[i0].strftime("%Y-%m-%d"),
                        "end_date": dates[j].strftime("%Y-%m-%d"),
                        "year": int(dates[i0].year),
                        "month": int(dates[i0].month),
                        "q_start_obs": float(obs[i0]),
                        "q_end_obs": float(obs[j]),
                        "p_max_mm": float(np.max(p_day[i0:j + 1])),
                        "tau_obs_d": float(-1.0 / sl),
                        "r2_obs": r2,
                    })
            i = j
        else:
            i += 1
    return segs


def run_recessions(dates, obs_d, p_day, q_8):
    print("\n[B] Recessions revisees : masque pluie strict, detail par segment, taxonomie & segments communs...", flush=True)
    # Audit both old (no first-day rain check) and strict (first-day rain check + no NaN->0)
    obs_segs_strict = {}
    obs_segs_no1st = {}
    for sid in ["b_l_chafia", "b_s_jabeur"]:
        obs_segs_strict[sid] = extract_obs_recessions_strict(obs_d[sid], p_day[sid], dates, min_len=5, check_first_day_rain=True)
        obs_segs_no1st[sid] = extract_obs_recessions_strict(obs_d[sid], p_day[sid], dates, min_len=5, check_first_day_rain=False)
        print(f"  {sid}: n_segs strict (P[i0]<1 & finie) = {len(obs_segs_strict[sid])} | sans P[i0] = {len(obs_segs_no1st[sid])}", flush=True)

    # Evaluate every segment on strict set with exhaustive failure taxonomy
    TAU_MAX_PHYSICAL = 200.0  # days (beyond 200 d on semi-arid wadi = flat/ultralong)
    seg_rows = []
    for sid in ["b_l_chafia", "b_s_jabeur"]:
        for si, sg in enumerate(obs_segs_strict[sid], 1):
            seg_id = f"{sid}_S{si:02d}_{sg['start_date'].replace('-', '')}"
            i0, j, L = sg["i0"], sg["j"], sg["L"]
            t = np.arange(L, dtype=float)
            for rtr in ROUTERS:
                for sch in SCHEMES:
                    ss = q_8[(rtr, sch)][sid][i0:j + 1]
                    if np.any(~np.isfinite(ss)) or np.any(ss <= 1e-4):
                        seg_rows.append({
                            "station_id": sid, "seg_id": seg_id, "year": sg["year"], "month": sg["month"],
                            "start_date": sg["start_date"], "end_date": sg["end_date"], "length_d": L,
                            "q_start_obs": round(sg["q_start_obs"], 3), "q_end_obs": round(sg["q_end_obs"], 3),
                            "p_max_mm": round(sg["p_max_mm"], 3),
                            "tau_obs_d": round(sg["tau_obs_d"], 2), "r2_obs": round(sg["r2_obs"], 3),
                            "router": rtr, "scheme": sch,
                            "slope_sim": np.nan, "tau_sim_d": np.nan, "r2_sim": np.nan,
                            "tau_ratio": np.nan, "log10_tau_ratio": np.nan,
                            "n_rising_steps": np.nan, "is_monotone": False,
                            "class_strict": "missing_or_zero", "is_valid_r2_only": False, "is_valid_strict": False,
                        })
                        continue
                    y = np.log(ss)
                    sl, ic = np.polyfit(t, y, 1)
                    sst = float(np.sum((y - y.mean()) ** 2))
                    r2 = float(1.0 - np.sum((y - (ic + sl * t)) ** 2) / sst) if sst > 1e-12 else 0.0
                    n_up = int(np.sum(np.diff(ss) > 1e-4 * np.maximum(ss[:-1], 1e-3)))
                    is_mono = (n_up == 0)
                    ts = float(-1.0 / sl) if sl < -1e-9 else np.nan
                    valid_r2_only = bool((sl < -1e-4) and (r2 >= 0.80))
                    # Exhaustive mutually exclusive failure taxonomy:
                    if sl > 0.0:
                        fcls = "positive_slope"
                    elif sl >= -1e-4:
                        fcls = "flat_slope_ge_m1e4"
                    elif ts > TAU_MAX_PHYSICAL:
                        fcls = "ultralong_tau_gt200d"
                    elif r2 < 0.80 and not is_mono:
                        fcls = "non_monotone_poor_fit"
                    elif r2 < 0.80 and is_mono:
                        fcls = "monotone_poor_fit"
                    else:
                        fcls = "valid_slow_100_200d" if ts > 100.0 else "valid_exp"
                    is_val_strict = fcls in ("valid_exp", "valid_slow_100_200d")
                    ratio = ts / sg["tau_obs_d"] if (np.isfinite(ts) and ts > 0) else np.nan
                    seg_rows.append({
                        "station_id": sid, "seg_id": seg_id, "year": sg["year"], "month": sg["month"],
                        "start_date": sg["start_date"], "end_date": sg["end_date"], "length_d": L,
                        "q_start_obs": round(sg["q_start_obs"], 3), "q_end_obs": round(sg["q_end_obs"], 3),
                        "p_max_mm": round(sg["p_max_mm"], 3),
                        "tau_obs_d": round(sg["tau_obs_d"], 2), "r2_obs": round(sg["r2_obs"], 3),
                        "router": rtr, "scheme": sch,
                        "slope_sim": round(float(sl), 6),
                        "tau_sim_d": round(ts, 2) if (np.isfinite(ts) and ts < 1e6) else np.nan,
                        "r2_sim": round(r2, 3),
                        "tau_ratio": round(ratio, 3) if (np.isfinite(ratio) and ratio < 1e5) else np.nan,
                        "log10_tau_ratio": round(float(np.log10(ratio)), 3) if (np.isfinite(ratio) and 0 < ratio < 1e5) else np.nan,
                        "n_rising_steps": n_up, "is_monotone": is_mono,
                        "class_strict": fcls, "is_valid_r2_only": valid_r2_only, "is_valid_strict": is_val_strict,
                    })
    df_seg = pd.DataFrame(seg_rows)
    df_seg.to_csv(f"{TAB_DIR}/recessions_segments_detail_2016_2020.csv", index=False)

    # Summary by matched period + taxonomy counts (verifying exact sum == n_obs_segs!)
    per_map = {
        "ALL_2016_2020": [2016, 2017, 2018, 2019, 2020],
        "No2018_4yrs": [2016, 2017, 2019, 2020],
        "WetYr_2018": [2018],
        "DryYrs_17_19_20": [2017, 2019, 2020],
    }
    sum_rows = []
    for pname, ylist in per_map.items():
        sp = df_seg[df_seg["year"].isin(ylist)]
        for rtr in ROUTERS:
            for sch in SCHEMES:
                for sid in ["b_l_chafia", "b_s_jabeur"]:
                    sub = sp[(sp["router"] == rtr) & (sp["scheme"] == sch) & (sp["station_id"] == sid)]
                    n_tot = len(sub)
                    vc = sub["class_strict"].value_counts().to_dict()
                    n_val_s = int(sub["is_valid_strict"].sum())
                    n_val_r2 = int(sub["is_valid_r2_only"].sum())
                    n_nonmono_any = int((~sub["is_monotone"]).sum())
                    rate_s = n_val_s / n_tot * 100.0 if n_tot > 0 else np.nan
                    rate_r2 = n_val_r2 / n_tot * 100.0 if n_tot > 0 else np.nan
                    vs = sub[sub["is_valid_strict"]]
                    vr = sub[sub["is_valid_r2_only"]]
                    sum_rows.append({
                        "period": pname, "router": rtr, "scheme": sch, "station_id": sid,
                        "n_obs_segs": n_tot,
                        "n_valid_strict_le200d": n_val_s,
                        "n_valid_r2_only": n_val_r2,
                        "n_valid_exp_le100d": vc.get("valid_exp", 0),
                        "n_valid_slow_100_200d": vc.get("valid_slow_100_200d", 0),
                        "n_positive_slope": vc.get("positive_slope", 0),
                        "n_flat_slope": vc.get("flat_slope_ge_m1e4", 0),
                        "n_ultralong_gt200d": vc.get("ultralong_tau_gt200d", 0),
                        "n_nonmono_poor_fit": vc.get("non_monotone_poor_fit", 0),
                        "n_mono_poor_fit": vc.get("monotone_poor_fit", 0),
                        "n_missing_or_zero": vc.get("missing_or_zero", 0),
                        "n_any_rising_step": n_nonmono_any,
                        "repro_rate_strict_pct": round(rate_s, 1) if np.isfinite(rate_s) else np.nan,
                        "repro_rate_r2only_pct": round(rate_r2, 1) if np.isfinite(rate_r2) else np.nan,
                        "status_50pct": ("NA" if n_tot == 0 else ("reproduit" if rate_s >= 50.0 else "non_reproduit")),
                        "tau_obs_med_strict_d": round(float(vs["tau_obs_d"].median()), 2) if len(vs) else np.nan,
                        "tau_sim_med_strict_d": round(float(vs["tau_sim_d"].median()), 2) if len(vs) else np.nan,
                        "tau_ratio_med_strict": round(float(vs["tau_ratio"].median()), 2) if len(vs) else np.nan,
                        "abs_log10_tau_med_strict": round(float(vs["log10_tau_ratio"].abs().median()), 3) if len(vs) else np.nan,
                        "tau_ratio_med_r2only": round(float(vr["tau_ratio"].median()), 2) if len(vr) else np.nan,
                    })
                    assert sum(vc.values()) == n_tot
    df_sum = pd.DataFrame(sum_rows)
    df_sum.to_csv(f"{TAB_DIR}/recessions_summary_by_period_2016_2020.csv", index=False)

    # Common valid segments comparison (ALL 2016-2020)
    com_rows = []
    for sid in ["b_l_chafia", "b_s_jabeur"]:
        ss = df_seg[df_seg["station_id"] == sid]
        # 1. Common across 4 schemes within each router
        for rtr in ROUTERS:
            sr = ss[ss["router"] == rtr]
            sets = [set(sr[(sr["scheme"] == sc) & (sr["is_valid_strict"])]["seg_id"]) for sc in SCHEMES]
            inter = sorted(set.intersection(*sets))
            for sc in SCHEMES:
                sub = sr[(sr["scheme"] == sc) & (sr["seg_id"].isin(inter))]
                com_rows.append({
                    "scope": f"common_4schemes_{rtr}", "station_id": sid, "router": rtr, "scheme": sc,
                    "n_common_segs": len(inter),
                    "tau_obs_med_d": round(float(sub["tau_obs_d"].median()), 2) if len(sub) else np.nan,
                    "tau_sim_med_d": round(float(sub["tau_sim_d"].median()), 2) if len(sub) else np.nan,
                    "tau_ratio_med": round(float(sub["tau_ratio"].median()), 2) if len(sub) else np.nan,
                    "abs_log10_tau_med": round(float(sub["log10_tau_ratio"].abs().median()), 3) if len(sub) else np.nan,
                })
        # 2. Common across ALL 8 (router, scheme) runs
        sets8 = [set(ss[(ss["router"] == rtr) & (ss["scheme"] == sc) & (ss["is_valid_strict"])]["seg_id"])
                 for rtr in ROUTERS for sc in SCHEMES]
        inter8 = sorted(set.intersection(*sets8))
        for rtr in ROUTERS:
            for sc in SCHEMES:
                sub = ss[(ss["router"] == rtr) & (ss["scheme"] == sc) & (ss["seg_id"].isin(inter8))]
                com_rows.append({
                    "scope": "common_all_8runs", "station_id": sid, "router": rtr, "scheme": sc,
                    "n_common_segs": len(inter8),
                    "tau_obs_med_d": round(float(sub["tau_obs_d"].median()), 2) if len(sub) else np.nan,
                    "tau_sim_med_d": round(float(sub["tau_sim_d"].median()), 2) if len(sub) else np.nan,
                    "tau_ratio_med": round(float(sub["tau_ratio"].median()), 2) if len(sub) else np.nan,
                    "abs_log10_tau_med": round(float(sub["log10_tau_ratio"].abs().median()), 3) if len(sub) else np.nan,
                })
    pd.DataFrame(com_rows).to_csv(f"{TAB_DIR}/recessions_common_valid_2016_2020.csv", index=False)

    # Sensitivity to reproducibility threshold (30, 40, 50, 60, 70 %) on ALL_2016_2020
    th_rows = []
    s_all = df_sum[df_sum["period"] == "ALL_2016_2020"]
    for thr in [30, 40, 50, 60, 70]:
        for rtr in ROUTERS:
            sub = s_all[s_all["router"] == rtr]
            passed = [f"{r['scheme']}_{'LC' if r['station_id']=='b_l_chafia' else 'SJ'}"
                      for _, r in sub.iterrows() if r["repro_rate_strict_pct"] >= thr]
            th_rows.append({
                "threshold_pct": thr, "router": rtr,
                "n_pairs_passed_of_8": len(passed),
                "pairs_passed": ";".join(passed) if passed else "NONE",
            })
    pd.DataFrame(th_rows).to_csv(f"{TAB_DIR}/recessions_threshold_sensitivity_2016_2020.csv", index=False)
    print(f"  -> Saved segment detail ({len(df_seg)} rows), period summary, common valid & threshold sensitivity.", flush=True)


def run_flood_events(dates, obs_d, p_day, q_8):
    print("\n[C] Crues revisees : fenetres etendues non chevauchantes, censure, completude & episodes meteo...", flush=True)
    # 1. Select top 10 observed flood peaks per station (Qobs > P97, separated by >= 15 days)
    station_peaks = []
    for sid, sname in [("b_l_chafia", "Lalla Chafia"), ("b_s_jabeur", "Sidi Jabeur")]:
        o = obs_d[sid]
        p97 = float(np.nanpercentile(o, 97))
        cand = np.argsort(np.nan_to_num(o, nan=-1.0))[::-1]
        sel = []
        for idx in cand:
            if not np.isfinite(o[idx]) or o[idx] < p97:
                break
            if all(abs(idx - p) >= 15 for p in sel):
                sel.append(int(idx))
            if len(sel) >= 10:
                break
        for ei, pk in enumerate(sorted(sel), 1):
            station_peaks.append({
                "station_id": sid, "station_name": sname, "pk_i": pk,
                "pk_date": dates[pk], "q_peak_obs": float(o[pk]),
                "event_id": f"{'LC' if sid=='b_l_chafia' else 'SJ'}_E{ei:02d}_{dates[pk]:%Y%m%d}",
            })

    # 2. Cluster station-events into INDEPENDENT regional meteorological episodes (peaks within +/- 4 days)
    station_peaks_sorted = sorted(station_peaks, key=lambda x: x["pk_i"])
    ep_id = 0
    last_pk = -999
    for ev in station_peaks_sorted:
        if ev["pk_i"] - last_pk > 4:
            ep_id += 1
        ev["meteo_episode_id"] = f"M{ep_id:02d}_{ev['pk_date']:%Y%m}"
        last_pk = ev["pk_i"]
    # Harmonize episode label to earliest peak date of the cluster
    ep_first = {}
    for ev in station_peaks_sorted:
        ep_num = ev["meteo_episode_id"].split("_")[0]
        ep_first.setdefault(ep_num, ev["pk_date"].strftime("%Y%m%d"))
        ev["meteo_episode_id"] = f"{ep_num}_{ep_first[ep_num]}"
    n_ep = len(ep_first)
    print(f"  -> 20 evenements stationnels regroupes en {n_ep} episodes meteorologiques independants.", flush=True)

    # 3. Determine IDENTICAL extended non-overlapping right-boundary per station-event (max +25 d)
    #    Also compute reference fixed [-5, +10 d] window for exact before/after comparison!
    nT = len(dates)
    by_st = {sid: sorted([e for e in station_peaks if e["station_id"] == sid], key=lambda x: x["pk_i"])
             for sid in ["b_l_chafia", "b_s_jabeur"]}
    for sid, evs in by_st.items():
        o = obs_d[sid]
        p = p_day[sid]
        for k, ev in enumerate(evs):
            pk = ev["pk_i"]
            # Left bound: max(-5 d, after previous peak trough)
            i0_ext = max(0, pk - 5)
            if k > 0:
                prev_pk = evs[k - 1]["pk_i"]
                if pk - prev_pk <= 12:
                    trough = prev_pk + int(np.nanargmin(o[prev_pk:pk + 1]))
                    i0_ext = max(i0_ext, trough)
            # Right bound: extend up to +25 d with STRICT non-overlap against next selected event window
            # AND stop before any independent subsequent rainfall episode (P >= 9.0 mm/d after >= 2 light days < 3.0 mm/d)
            max_r = min(nT - 1, pk + 25)
            cap_next = False
            if k + 1 < len(evs):
                nxt_pk = evs[k + 1]["pk_i"]
                if nxt_pk - 6 < max_r:
                    trough_r = pk + 1 + int(np.nanargmin(o[pk + 1:nxt_pk]))
                    new_max = min(max_r, nxt_pk - 6, max(pk + 7, trough_r))
                    if new_max < max_r:
                        max_r = new_max
                        cap_next = True
            stop_r = max_r
            cap_rain = False
            for d_i in range(pk + 8, max_r + 1):
                if np.isfinite(p[d_i]) and p[d_i] >= 9.0:
                    prev2 = p[max(pk + 1, d_i - 2):d_i]
                    if len(prev2) >= 2 and np.all(np.isfinite(prev2)) and np.all(prev2 < 3.0):
                        stop_r = d_i - 1
                        cap_rain = True
                        break
            ev["i0_init"], ev["i1_init"] = max(0, pk - 5), min(nT - 1, pk + 10)
            ev["i0_ext"], ev["i1_ext"] = i0_ext, max(min(max_r, pk + 7), stop_r)
            ev["post_days_ext"] = int(ev["i1_ext"] - pk)
            ev["stop_reason"] = (
                "next_independent_rain" if cap_rain
                else ("next_major_event_nonoverlap" if cap_next else "max_25d")
            )

    rows = []
    for ev in station_peaks_sorted:
        sid = ev["station_id"]
        o_full = obs_d[sid]
        for wtype, i0, i1 in [("init_m5_p10", ev["i0_init"], ev["i1_init"]),
                              ("ext_nonoverlap", ev["i0_ext"], ev["i1_ext"])]:
            dts_w = dates[i0:i1 + 1]
            oo = o_full[i0:i1 + 1]
            wlen = len(oo)
            n_obs_ok = int(np.isfinite(oo).sum())
            obs_complete = (n_obs_ok == wlen)
            pk_o = float(np.nanmax(oo))
            d_o = dts_w[int(np.nanargmax(oo))]
            vl_o = float(np.sum(oo) * 86400.0 / 1e6) if obs_complete else np.nan
            for rtr in ROUTERS:
                for sch in SCHEMES:
                    ss = q_8[(rtr, sch)][sid][i0:i1 + 1]
                    sim_complete = (int(np.isfinite(ss).sum()) == wlen)
                    both_complete = obs_complete and sim_complete
                    pk_s = float(np.nanmax(ss)) if np.any(np.isfinite(ss)) else np.nan
                    idx_s = int(np.nanargmax(ss)) if np.any(np.isfinite(ss)) else 0
                    d_s = dts_w[idx_s]
                    vl_s = float(np.sum(ss) * 86400.0 / 1e6) if both_complete else np.nan
                    c_left = bool(idx_s == 0)
                    c_right = bool(idx_s == wlen - 1)
                    rows.append({
                        "window_type": wtype,
                        "meteo_episode_id": ev["meteo_episode_id"],
                        "event_id": ev["event_id"],
                        "station_id": sid, "station_name": ev["station_name"],
                        "year": int(d_o.year),
                        "win_start": dts_w[0].strftime("%Y-%m-%d"),
                        "win_end": dts_w[-1].strftime("%Y-%m-%d"),
                        "win_len_d": wlen, "post_days": int(i1 - ev["pk_i"]),
                        "stop_reason": "fixed_10d" if wtype == "init_m5_p10" else ev["stop_reason"],
                        "obs_complete": obs_complete, "sim_complete": sim_complete,
                        "n_obs_missing": wlen - n_obs_ok,
                        "router": rtr, "scheme": sch,
                        "Qobs_peak": round(pk_o, 2), "Qsim_peak": round(pk_s, 2),
                        "Peak_ratio": round(pk_s / pk_o, 3),
                        "Err_peak_pct": round((pk_s - pk_o) / pk_o * 100.0, 1),
                        "Abs_err_peak_pct": round(abs(pk_s - pk_o) / pk_o * 100.0, 1),
                        "Vobs_Mm3": round(vl_o, 2) if np.isfinite(vl_o) else np.nan,
                        "Vsim_Mm3": round(vl_s, 2) if np.isfinite(vl_s) else np.nan,
                        "Err_vol_pct": round((vl_s - vl_o) / vl_o * 100.0, 1) if (np.isfinite(vl_o) and vl_o > 0 and np.isfinite(vl_s)) else np.nan,
                        "Lag_days": int((d_s - d_o).days),
                        "censored_left": c_left, "censored_right": c_right,
                        "is_uncensored": not (c_left or c_right),
                    })
    df_ev = pd.DataFrame(rows)
    df_ev.to_csv(f"{TAB_DIR}/flood_events_extended_windows_2016_2020.csv", index=False)

    # Summary table (all 20 station-events, uncensored only, and independent meteorological episodes mean)
    srows = []
    for wtype in ["init_m5_p10", "ext_nonoverlap"]:
        sw = df_ev[df_ev["window_type"] == wtype]
        for rtr in ROUTERS:
            for sch in SCHEMES:
                sub = sw[(sw["router"] == rtr) & (sw["scheme"] == sch)]
                unc = sub[sub["is_uncensored"]]
                # Episode-aggregated (1 value per independent meteorological episode -> no double-counting shared storms)
                ep_df = sub.groupby("meteo_episode_id")[["Peak_ratio", "Abs_err_peak_pct", "Err_vol_pct", "Lag_days"]].mean()
                srows.append({
                    "window_type": wtype, "router": rtr, "scheme": sch,
                    "n_station_events": len(sub), "n_meteo_episodes": len(ep_df),
                    "n_complete_vol": int(sub["Err_vol_pct"].notna().sum()),
                    "n_cens_left": int(sub["censored_left"].sum()),
                    "n_cens_right": int(sub["censored_right"].sum()),
                    "n_uncensored": len(unc),
                    "med_peak_ratio_all": round(float(sub["Peak_ratio"].median()), 3),
                    "med_abs_peak_err_all": round(float(sub["Abs_err_peak_pct"].median()), 1),
                    "med_vol_err_all": round(float(sub["Err_vol_pct"].median()), 1),
                    "med_lag_all_d": round(float(sub["Lag_days"].median()), 1),
                    "med_peak_ratio_uncens": round(float(unc["Peak_ratio"].median()), 3) if len(unc) else np.nan,
                    "med_lag_uncens_d": round(float(unc["Lag_days"].median()), 1) if len(unc) else np.nan,
                    "med_peak_ratio_meteo_ep": round(float(ep_df["Peak_ratio"].median()), 3),
                    "med_vol_err_meteo_ep": round(float(ep_df["Err_vol_pct"].median()), 1),
                    "med_lag_meteo_ep_d": round(float(ep_df["Lag_days"].median()), 1),
                })
    df_s = pd.DataFrame(srows)
    df_s.to_csv(f"{TAB_DIR}/flood_events_extended_summary_2016_2020.csv", index=False)
    print(df_s[["window_type", "router", "scheme", "n_cens_left", "n_cens_right", "med_peak_ratio_all", "med_vol_err_all", "med_lag_all_d", "med_peak_ratio_meteo_ep"]].to_string(index=False), flush=True)


def main():
    dates = pd.date_range("2016-01-01", "2020-12-31", freq="D")
    df_od = pd.read_csv(OBS_D)
    df_od["date"] = pd.to_datetime(df_od["date"])
    obs_d = {}
    for sid in ["b_l_chafia", "b_s_jabeur"]:
        sub = df_od[(df_od["station_id"] == sid) & (df_od["q_m3s"] >= 0)].set_index("date")["q_m3s"].reindex(dates)
        obs_d[sid] = sub.values.astype(np.float64)

    # Exact Noah-MP injected daily precipitation (NO nan_to_num replacement!)
    dfs = pd.read_csv(SURF_DAILY)
    dfs["date"] = pd.to_datetime(dfs["date"])
    p_day = {}
    for sid in ["b_l_chafia", "b_s_jabeur"]:
        p_day[sid] = dfs[(dfs["scheme"] == "SIMGM") & (dfs["zone"] == sid)].set_index("date")["P"].reindex(dates).values.astype(np.float64)
        assert int(np.isnan(p_day[sid]).sum()) == 0, f"Unexpected NaN in P for {sid}"

    q_8 = load_or_extract_routing(dates)
    run_lowflows(dates, obs_d, q_8)
    run_recessions(dates, obs_d, p_day, q_8)
    run_flood_events(dates, obs_d, p_day, q_8)
    print("\n[STAGE 1 DONE] Hydrometrie, etiages, recessions & crues revises termines !", flush=True)


if __name__ == "__main__":
    main()
