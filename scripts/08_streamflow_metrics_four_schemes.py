#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Multi-year four-scheme streamflow evaluation across two harmonized routers (2016-2020).

Description:
    Evaluates SIMGM, SIMTOP, Schaake96, and BATS routed through HyMAP-2 L0 and
    HyMAP-3 FP1 against 10 ABH gauging stations: multi-period KGE/NSE/PBIAS,
    fixed flood thresholds, JJAS low flows, flow duration curves, and recessions.
Inputs:
    Configs keys: routing_output, obs_daily_csv, obs_monthly_csv,
    four_schemes_routing_2016_2020; upstream daily_surface_series_zone_scheme_2016_2020.csv.
Outputs:
    results/four_schemes/tables/*.csv (6 tables) and
    results/four_schemes/figures/hydrographs_four_schemes_HYMAP2L0_2016_2020.png.
Usage:
    python scripts/08_streamflow_metrics_four_schemes.py [--pilot-2018]
Dependencies:
    NumPy, pandas, netCDF4, Matplotlib; internal module noahmp_hymap_eval.paths.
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
import netCDF4 as nc
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.dates as mdates

import sys as _sys
from pathlib import Path as _Path
_sys.path.insert(0, str(_Path(__file__).resolve().parents[1] / 'src'))
from noahmp_hymap_eval.paths import load_paths as _load_eval_paths  # noqa: E402
_PATHS = _load_eval_paths()
BASE = str(_PATHS.noahmp_root)
ROUT_OUT = str(_PATHS.input_key("routing_output"))
ROUTING_MAP = _PATHS.sim_run("four_schemes_routing_2016_2020")
PILOT_ROUTING_MAP = _PATHS.sim_run("pilot_2018_routing_hymap3")
OBS_D = str(_PATHS.obs("obs_daily.csv"))
OBS_M = str(_PATHS.obs("obs_monthly.csv"))
OUT_ROOT = str(_PATHS.out_key("four_schemes", mkdir=True))

SCHEMES = ["SIMGM", "SIMTOP", "SCHAAKE96", "BATS"]
COLORS = {"SIMGM": "#1f77b4", "SIMTOP": "#2ca02c", "SCHAAKE96": "#ff7f0e", "BATS": "#9467bd"}
ROUTERS = ["HYMAP2L0", "HYMAP3FP1"]

STATIONS = [
    {"id": "b_l_chafia",     "nom": "Lalla Chafia",   "bassin": "Bouregreg",      "r": 75, "c": 71,  "freq": "daily",   "tier": "core"},
    {"id": "b_s_jabeur",     "nom": "Sidi Jabeur",    "bassin": "Bouregreg/Grou", "r": 71, "c": 71,  "freq": "daily",   "tier": "core"},
    {"id": "ain_timedrine",  "nom": "Ain Timedrine",  "bassin": "Sebou",          "r": 74, "c": 108, "freq": "monthly", "tier": "core"},
    {"id": "ait_khabbach",   "nom": "Ait Khabbach",   "bassin": "Sebou/Guigou",   "r": 68, "c": 103, "freq": "monthly", "tier": "core"},
    {"id": "azzaba",         "nom": "Azzaba",         "bassin": "Sebou",          "r": 75, "c": 108, "freq": "monthly", "tier": "core"},
    {"id": "dar_el_hamra",   "nom": "Dar El Hamra",   "bassin": "Sebou/Zloul",    "r": 75, "c": 112, "freq": "monthly", "tier": "core"},
    {"id": "pont_de_mdez",   "nom": "Pont de Mdez",   "bassin": "Sebou",          "r": 72, "c": 109, "freq": "monthly", "tier": "core"},
    {"id": "pont_ait_aissa", "nom": "Pont Ait Aissa", "bassin": "Sebou/Guigou",   "r": 62, "c": 98,  "freq": "monthly", "tier": "core"},
    {"id": "el_mers",        "nom": "El Mers",        "bassin": "Sebou/Masser",   "r": 68, "c": 112, "freq": "monthly", "tier": "sec_16_17"},
    {"id": "adamna",         "nom": "Adamna",         "bassin": "Ksob",           "r": 29, "c": 6,   "freq": "monthly", "tier": "sec_16_17"},
]


def max_run(arr_bool):
    best = cur = 0
    for v in arr_bool:
        if v:
            cur += 1
            best = max(best, cur)
        else:
            cur = 0
    return int(best)


def metrics(sim, obs, weights=None):
    ok = np.isfinite(sim) & np.isfinite(obs)
    n = int(ok.sum())
    if n < 3:
        return {k: np.nan for k in ["N", "Qobs_mean", "Qsim_mean", "KGE", "r", "alpha", "beta", "NSE", "RMSE", "MAE", "PBIAS"]}
    s, o = sim[ok], obs[ok]
    mu_s, mu_o = float(np.mean(s)), float(np.mean(o))
    sd_s, sd_o = float(np.std(s, ddof=1)), float(np.std(o, ddof=1))
    r = float(np.corrcoef(s, o)[0, 1]) if (sd_s > 1e-12 and sd_o > 1e-12) else np.nan
    alpha = sd_s / sd_o if sd_o > 1e-12 else np.nan
    beta = mu_s / mu_o if abs(mu_o) > 1e-12 else np.nan
    kge = float(1.0 - np.sqrt((r - 1.0)**2 + (alpha - 1.0)**2 + (beta - 1.0)**2)) if np.all(np.isfinite([r, alpha, beta])) else np.nan
    denom = float(np.sum((o - mu_o)**2))
    nse = float(1.0 - np.sum((s - o)**2) / denom) if denom > 1e-12 else np.nan
    rmse = float(np.sqrt(np.mean((s - o)**2)))
    mae = float(np.mean(np.abs(s - o)))
    if weights is not None:
        w = weights[ok]
        vo, vs = float(np.sum(o * w)), float(np.sum(s * w))
        pb = (vs - vo) / vo * 100.0 if vo > 1e-12 else np.nan
        mu_o, mu_s = vo / float(np.sum(w)), vs / float(np.sum(w))
    else:
        pb = (np.sum(s) - np.sum(o)) / np.sum(o) * 100.0 if np.sum(o) > 1e-12 else np.nan
    return {"N": n, "Qobs_mean": mu_o, "Qsim_mean": mu_s, "KGE": kge, "r": r, "alpha": alpha, "beta": beta,
            "NSE": nse, "RMSE": rmse, "MAE": mae, "PBIAS": pb}


def read_run_daily(subdir, dates):
    q = {st["id"]: np.full(len(dates), np.nan) for st in STATIONS}
    for i, d in enumerate(dates):
        nd = d + pd.Timedelta(days=1)
        fp = os.path.join(ROUT_OUT, subdir, "ROUTING", nd.strftime("%Y%m"), f"LIS_HIST_{nd.strftime('%Y%m%d0000')}.d01.nc")
        if not os.path.exists(fp):
            return None
        with nc.Dataset(fp) as ds:
            sf = np.squeeze(ds["Streamflow_tavg"][:].filled(np.nan))
            for st in STATIONS:
                q[st["id"]][i] = float(sf[st["r"], st["c"]])
    return q


def extract_obs_recessions(obs, p_day, min_len=5):
    """Segments de recession observes stricts (decroissance monotone >= min_len j, P < 1 mm, R2 >= 0.80)."""
    segs = []
    n = len(obs)
    i = 0
    while i < n - 1:
        if np.isfinite(obs[i]) and obs[i] > 0.1 and np.isfinite(obs[i + 1]) and obs[i + 1] < obs[i]:
            j = i + 1
            while j < n - 1 and np.isfinite(obs[j + 1]) and obs[j + 1] <= obs[j] and obs[j + 1] > 0.1 and p_day[j + 1] < 1.0:
                j += 1
            i0 = i + 1
            L = j - i0 + 1
            if L >= min_len:
                t = np.arange(L, dtype=float)
                y = np.log(obs[i0:j + 1])
                sl, ic = np.polyfit(t, y, 1)
                sst = float(np.sum((y - y.mean())**2))
                r2 = float(1.0 - np.sum((y - (ic + sl * t))**2) / sst) if sst > 1e-12 else 0.0
                if (-sl) > 1e-4 and r2 >= 0.80:
                    segs.append((i0, j, L, float(-1.0 / sl)))
            i = j
        else:
            i += 1
    return segs


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--pilot-2018", action="store_true", help="Run 2018 pilot routing only")
    args = ap.parse_args()

    years = [2018] if args.pilot_2018 else list(range(2016, 2021))
    tag = "pilot2018" if args.pilot_2018 else "2016_2020"
    tab_dir = os.path.join(OUT_ROOT, "tables" if not args.pilot_2018 else f"tables_{tag}")
    fig_dir = os.path.join(OUT_ROOT, "figures" if not args.pilot_2018 else f"figures_{tag}")
    os.makedirs(tab_dir, exist_ok=True)
    os.makedirs(fig_dir, exist_ok=True)

    dates = pd.date_range(f"{years[0]}-01-01", f"{years[-1]}-12-31", freq="D")
    yrs = dates.year.values
    mos = dates.month.values
    wet = np.isin(mos, [10, 11, 12, 1, 2, 3, 4, 5])
    jjas = np.isin(mos, [6, 7, 8, 9])
    jja = np.isin(mos, [6, 7, 8])

    # Load observations (fixed 2016-2020 thresholds!)
    df_od = pd.read_csv(OBS_D)
    df_od["date"] = pd.to_datetime(df_od["date"])
    df_od_ref = df_od[(df_od["date"] >= "2016-01-01") & (df_od["date"] <= "2020-12-31") & (df_od["q_m3s"] >= 0)]
    fixed_thresh = {}
    obs_d = {}
    for st in STATIONS:
        if st["freq"] == "daily":
            sid = st["id"]
            ref_v = df_od_ref[df_od_ref["station_id"] == sid]["q_m3s"].dropna().values
            fixed_thresh[sid] = {
                "P75": float(np.percentile(ref_v, 75)),
                "P90": float(np.percentile(ref_v, 90)),
                "P95": float(np.percentile(ref_v, 95)),
                "Q95exc": float(np.percentile(ref_v, 5)),
            }
            obs_d[sid] = df_od_ref[df_od_ref["station_id"] == sid].set_index("date")["q_m3s"].reindex(dates).values.astype(float)
    pd.DataFrame([{"station_id": k, "ref_period": "2016-2020", **v} for k, v in fixed_thresh.items()]).to_csv(
        os.path.join(tab_dir, "fixed_observed_thresholds_2016_2020.csv"), index=False
    )

    df_om = pd.read_csv(OBS_M)
    df_om = df_om[(df_om["annee"].isin(years)) & df_om["q_m3s"].notna() & (df_om["q_m3s"] >= 0)]
    ym_idx = [(y, m) for y in years for m in range(1, 13)]
    days_ym = np.array([pd.Period(f"{y}-{m:02d}").days_in_month for y, m in ym_idx], dtype=float)
    yr_ym = np.array([y for y, _ in ym_idx])
    mo_ym = np.array([m for _, m in ym_idx])
    obs_m = {}
    for st in STATIONS:
        if st["freq"] == "monthly":
            sub = df_om[df_om["station_id"] == st["id"]].set_index(["annee", "mois"])["q_m3s"]
            obs_m[st["id"]] = np.array([float(sub.loc[k]) if k in sub.index else np.nan for k in ym_idx], dtype=float)

    # Load daily precipitation for recession dry-day mask (from four-scheme daily surface series if present)
    p_day = {sid: np.zeros(len(dates)) for sid in obs_d}
    surf_csv = os.path.join(tab_dir, f"daily_surface_series_zone_scheme_{tag}.csv")
    if os.path.exists(surf_csv):
        dfs = pd.read_csv(surf_csv)
        dfs["date"] = pd.to_datetime(dfs["date"])
        s0 = dfs["scheme"].iloc[0]
        for sid in obs_d:
            subp = dfs[(dfs["scheme"] == s0) & (dfs["zone"] == sid)].set_index("date")["P"].reindex(dates).values
            if np.any(np.isfinite(subp)):
                p_day[sid] = np.nan_to_num(subp, nan=0.0)

    # Map (router, scheme) -> routing output subdir
    runs = {}
    if args.pilot_2018:
        for sch, sub in PILOT_ROUTING_MAP.items():
            q = read_run_daily(sub, dates)
            if q is not None:
                runs[("HYMAP3FP1", sch)] = q
    else:
        for rtr in ROUTERS:
            for sch in SCHEMES:
                sub = ROUTING_MAP[rtr][sch]
                q = read_run_daily(sub, dates)
                if q is not None:
                    runs[(rtr, sch)] = q
                else:
                    print(f"[SKIP ROUTING] {sub} incomplet ou absent.", flush=True)

    if not runs:
        print("Aucun routage complet disponible — arret propre.", flush=True)
        return
    print(f"Routages charges ({len(runs)}): {list(runs.keys())}", flush=True)

    # Periods definition (Section 5)
    periods_d = [("ALL", np.ones(len(dates), bool)), ("Wet_OctMay", wet), ("Dry_JJAS", jjas), ("Dry_JJA", jja)]
    periods_m = [("ALL", np.ones(len(ym_idx), bool)), ("Wet_OctMay", np.isin(mo_ym, [10, 11, 12, 1, 2, 3, 4, 5])), ("Dry_JJAS", np.isin(mo_ym, [6, 7, 8, 9]))]
    if not args.pilot_2018:
        periods_d += [("2018_Explo", yrs == 2018), ("No2018", yrs != 2018), ("DryYrs_17_19_20", np.isin(yrs, [2017, 2019, 2020]))] + [(str(y), yrs == y) for y in years]
        periods_m += [("2018_Explo", yr_ym == 2018), ("No2018", yr_ym != 2018), ("DryYrs_17_19_20", np.isin(yr_ym, [2017, 2019, 2020]))] + [(str(y), yr_ym == y) for y in years]

    gen_rows, flood_rows, low_rows, fdc_rows, rec_rows = [], [], [], [], []
    obs_segs = {sid: extract_obs_recessions(obs_d[sid], p_day[sid]) for sid in obs_d}

    for (rtr, sch), qmap in runs.items():
        for st in STATIONS:
            sid = st["id"]
            if st["freq"] == "daily":
                obs, sim = obs_d[sid], qmap[sid]
                th = fixed_thresh[sid]
                for ptag, pm in periods_d:
                    m = metrics(sim[pm], obs[pm])
                    gen_rows.append({"router": rtr, "scheme": sch, "station_id": sid, "station_name": st["nom"], "freq": "daily", "tier": st["tier"], "period": ptag,
                                     **{k: (round(v, 3) if np.isfinite(v) else np.nan) for k, v in m.items()}})
                # Flood thresholds (fixed observed 2016-2020 P75/P90/P95)
                v = np.isfinite(obs) & np.isfinite(sim)
                for qname in ["P75", "P90", "P95"]:
                    mm = v & (obs > th[qname])
                    mf = metrics(sim[mm], obs[mm])
                    flood_rows.append({"router": rtr, "scheme": sch, "station_id": sid, "threshold": qname, "thresh_m3s": round(th[qname], 3),
                                       "N_days": mf["N"], "KGE": round(mf["KGE"], 3), "PBIAS_pct": round(mf["PBIAS"], 1), "RMSE": round(mf["RMSE"], 2)})
                # Low flows: daily MAE vs abs err of seasonal mean, Q95exc, frequencies & max consecutive durations
                for ptag, pm in [("ALL", np.ones(len(dates), bool)), ("Dry_JJAS", jjas), ("Dry_JJA", jja)] + ([("DryYrs_17_19_20_JJAS", jjas & np.isin(yrs, [2017, 2019, 2020]))] if not args.pilot_2018 else []):
                    mv = pm & v
                    so, oo = sim[mv], obs[mv]
                    low_rows.append({
                        "router": rtr, "scheme": sch, "station_id": sid, "period": ptag, "N_days": int(mv.sum()),
                        "Qobs_mean": round(float(np.mean(oo)), 3), "Qsim_mean": round(float(np.mean(so)), 3),
                        "MAE_daily_m3s": round(float(np.mean(np.abs(so - oo))), 3),
                        "AbsErr_mean_m3s": round(float(abs(np.mean(so) - np.mean(oo))), 3),
                        "Q95exc_obs": round(float(np.percentile(oo, 5)), 3), "Q95exc_sim": round(float(np.percentile(so, 5)), 3),
                        "days_le010_obs": int((oo <= 0.1).sum()), "days_le010_sim": int((so <= 0.1).sum()),
                        "maxdur_le010_obs": max_run(oo <= 0.1), "maxdur_le010_sim": max_run(so <= 0.1),
                        "days_le050_obs": int((oo <= 0.5).sum()), "days_le050_sim": int((so <= 0.5).sum()),
                    })
                # FDC quantiles
                for qp in [5, 10, 25, 50, 75, 90, 95]:
                    fdc_rows.append({"router": rtr, "scheme": sch, "station_id": sid, "exceedance_pct": qp,
                                     "Qobs_m3s": round(float(np.percentile(obs[v], 100 - qp)), 3),
                                     "Qsim_m3s": round(float(np.percentile(sim[v], 100 - qp)), 3)})
                # Paired recessions
                segs = obs_segs[sid]
                n_val = n_nonm = 0
                ratios, taus_s, taus_o = [], [], []
                for i0, j, L, to in segs:
                    ss = sim[i0:j + 1]
                    if np.any(~np.isfinite(ss)) or np.any(ss <= 1e-4):
                        continue
                    t = np.arange(L, dtype=float)
                    y = np.log(ss)
                    sl, ic = np.polyfit(t, y, 1)
                    sst = float(np.sum((y - y.mean())**2))
                    r2 = float(1.0 - np.sum((y - (ic + sl * t))**2) / sst) if sst > 1e-12 else 0.0
                    if sl >= -1e-4:
                        n_nonm += 1
                    elif r2 >= 0.80:
                        n_val += 1
                        ts = float(-1.0 / sl)
                        taus_s.append(ts)
                        taus_o.append(to)
                        ratios.append(ts / to)
                rate = n_val / len(segs) * 100.0 if segs else np.nan
                rec_rows.append({
                    "router": rtr, "scheme": sch, "station_id": sid, "n_obs_segs": len(segs),
                    "n_valid_sim": n_val, "n_non_monotone": n_nonm,
                    "repro_rate_pct": round(rate, 1) if np.isfinite(rate) else np.nan,
                    "status": "reproduit" if (np.isfinite(rate) and rate >= 50.0) else "non_reproduit",
                    "tau_obs_med_d": round(float(np.median(taus_o)), 2) if taus_o else np.nan,
                    "tau_sim_med_d": round(float(np.median(taus_s)), 2) if taus_s else np.nan,
                    "tau_ratio_med": round(float(np.median(ratios)), 2) if ratios else np.nan,
                })
            else:
                # Monthly aggregation ONLY on complete months (>= days_in_month - 1 valid days!)
                obs = obs_m[sid]
                sd = qmap[sid]
                sim = np.full(len(ym_idx), np.nan)
                for idx_m, (y, m_num) in enumerate(ym_idx):
                    mm = (yrs == y) & (mos == m_num)
                    vals_m = sd[mm]
                    if int(np.isfinite(vals_m).sum()) >= int(days_ym[idx_m]) - 1:
                        sim[idx_m] = float(np.nanmean(vals_m))
                for ptag, pm in periods_m:
                    m = metrics(sim[pm], obs[pm], weights=days_ym[pm])
                    gen_rows.append({"router": rtr, "scheme": sch, "station_id": sid, "station_name": st["nom"], "freq": "monthly", "tier": st["tier"], "period": ptag,
                                     **{k: (round(v, 3) if np.isfinite(v) else np.nan) for k, v in m.items()}})

    pd.DataFrame(gen_rows).to_csv(os.path.join(tab_dir, f"streamflow_metrics_ten_stations_{tag}.csv"), index=False)
    pd.DataFrame(flood_rows).to_csv(os.path.join(tab_dir, f"flood_thresholds_daily_{tag}.csv"), index=False)
    pd.DataFrame(low_rows).to_csv(os.path.join(tab_dir, f"lowflows_daily_{tag}.csv"), index=False)
    pd.DataFrame(fdc_rows).to_csv(os.path.join(tab_dir, f"flow_duration_curves_daily_{tag}.csv"), index=False)
    pd.DataFrame(rec_rows).to_csv(os.path.join(tab_dir, f"recessions_paired_daily_{tag}.csv"), index=False)

    # Quick FDC + Hydrograph summary figure
    r0 = sorted({k[0] for k in runs})[0]
    fig, axes = plt.subplots(1, 2, figsize=(13.5, 4.8))
    for ax, sid, title in [(axes[0], "b_l_chafia", "Lalla Chafia"), (axes[1], "b_s_jabeur", "Sidi Jabeur")]:
        ax.plot(dates, obs_d[sid], color="#111111", lw=1.2, label="Obs ABH")
        for sch in SCHEMES:
            if (r0, sch) in runs:
                ax.plot(dates, runs[(r0, sch)][sid], color=COLORS[sch], lw=1.0, alpha=0.85, label=sch)
        ax.set_title(f"{title} ({r0}, {tag})", fontsize=10, fontweight="bold")
        ax.set_ylabel("Débit (m³/s)")
        ax.grid(alpha=0.25)
    axes[0].legend(fontsize=8)
    fig.tight_layout()
    fig.savefig(os.path.join(fig_dir, f"hydrographs_four_schemes_{r0}_{tag}.png"), dpi=250)
    plt.close(fig)
    print(f"DONE four-scheme streamflow evaluation ({tag}) -> {tab_dir}", flush=True)


if __name__ == "__main__":
    main()
