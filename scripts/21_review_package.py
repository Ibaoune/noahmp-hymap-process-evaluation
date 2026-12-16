#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Master orchestrator, MANIFEST.tsv builder, and ABH privacy auditor for the Augusto review package.

Description:
    Single entry-point regenerating the entire Augusto Getirana technical review
    package from existing validated results:
      1. Runs scripts/19_augusto_review_figures.py (shareable & internal figures/tables)
      2. Runs scripts/20_build_augusto_review_pdfs.py (shareable & internal PDFs)
      3. Writes results/review_augusto/MANIFEST.tsv mapping every figure, table,
         and PDF to its source files and ABH observed-series flag ('yes'/'no')
      4. Executes strict confidentiality and naming checks:
         - Every 'shareable' entry in MANIFEST.tsv must have contains_abh_observed_series == 'no'
         - Regex scan across results/review_augusto/shareable/ and docs/review_augusto/
           for forbidden ABH filenames, column names, and invertible (Qsim, PBIAS) pairs
         - Naming compliance check on docs/review_augusto/
Inputs:
    Existing validated outputs under results/ and read-only NoahMP_Morocco inputs
    resolved via configs/paths.yaml; docs/review_augusto/* Markdown/CSS sources.
Outputs:
    results/review_augusto/shareable/{augusto_hymap_review_shareable.pdf,figures/*,tables/*}
    results/review_augusto/internal/{augusto_hymap_review_internal.pdf,figures/*,tables/*}
    results/review_augusto/MANIFEST.tsv
Usage:
    PYTHONPATH=src python -B scripts/21_review_package.py
    PYTHONPATH=src python -B scripts/21_review_package.py --audit-only
Dependencies:
    Python 3.11+, pandas, pandoc, weasyprint; scripts 19 and 20; internal module
    noahmp_hymap_eval.paths.
Provenance:
    Standalone review-package builder and privacy verifier in
    noahmp-hymap-process-evaluation.
Author:
    M. El Aabaribaoune (@um6p)
Created: 2026-12-16    Last modified: 2026-12-16
"""

from __future__ import annotations

import argparse
import csv
import os
import re
import subprocess
import sys
from pathlib import Path

import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))
from noahmp_hymap_eval.paths import load_paths  # noqa: E402

PATHS = load_paths()
REPO_ROOT = PATHS.repo_root
DOC_DIR = REPO_ROOT / "docs" / "review_augusto"
OUT_ROOT = PATHS.out_dir("review_augusto")
SHARE_DIR = OUT_ROOT / "shareable"
INT_DIR = OUT_ROOT / "internal"
MANIFEST_PATH = OUT_ROOT / "MANIFEST.tsv"

MANIFEST_ENTRIES = [
    # Shareable PDF (Class C only)
    (
        "shareable/augusto_hymap_review_shareable.pdf",
        "shareable",
        "pdf",
        "docs/review_augusto/hymap_process_review_note.md; shareable/figures/fig01..fig06",
        "no",
    ),
    # Shareable figures
    (
        "shareable/figures/fig01_hydraulic_parameters_maps_and_hist.png",
        "shareable",
        "figure",
        "NoahMP_Morocco/experiments/NorthMor/routing/ldt_hymap/lis_input_corrigee.d01.nc; NoahMP_Morocco/data/Hymap_params_from_Augusto/extracted/lis_param/lis_rivwth_005.bin; NoahMP_Morocco/experiments/NorthMor/routing_sensitivity_hydraulics_2018/ldt_exp/lis_input_hydraulics_rivhgt.d01.nc",
        "no",
    ),
    (
        "shareable/figures/fig02_remap_volume_by_basin.png",
        "shareable",
        "figure",
        "NoahMP_Morocco/experiments/NorthMor/routing/ldt_hymap/lis_input_corrigee.d01.nc; NoahMP_Morocco/experiments/NorthMor/routing/runoff_remap_180x120/runoff_schemes_{BATS,SIMGM}/2018*; configs/experiments.yaml",
        "no",
    ),
    (
        "shareable/figures/fig03_process_evaluation_synthesis.png",
        "shareable",
        "figure",
        "results/four_schemes/tables/streamflow_metrics_ten_stations_2016_2020.csv; results/four_schemes/tables/flood_thresholds_daily_2016_2020.csv; results/process_metrics/tables/recessions_summary_by_period_2016_2020.csv (dimensionless scores only)",
        "no",
    ),
    (
        "shareable/figures/fig04_sebou_bias_and_sensitivity.png",
        "shareable",
        "figure",
        "results/four_schemes/tables/streamflow_metrics_ten_stations_2016_2020.csv (PBIAS only); results/sensitivity/summary/tables/sensitivity_sebou_seasonal_pbias.csv",
        "no",
    ),
    (
        "shareable/figures/fig05_hymap2_vs_hymap3_2018_floods.png",
        "shareable",
        "figure",
        "results/process_metrics/cache/routing_ten_stations_daily_2016_2020.npz; results/hydraulics/tables/flood_events_detail_2018.csv (sim-vs-sim normalized & ratios only)",
        "no",
    ),
    (
        "shareable/figures/fig06_floodplain_storage_and_variants.png",
        "shareable",
        "figure",
        "NoahMP_Morocco/experiments/NorthMor/routing/output/*2018*/ROUTING; results/hydraulics/tables/{streamflow_and_flood_metrics_eight_stations_2018,routing_mass_balance_stability_2018,routing_mass_balance_restarts_2018}.csv",
        "no",
    ),
    # Shareable tables
    (
        "shareable/tables/summary_hydraulic_params.csv",
        "shareable",
        "table",
        "NoahMP_Morocco/experiments/NorthMor/routing/ldt_hymap/lis_input_corrigee.d01.nc; lis_rivwth_005.bin; lis_input_hydraulics_rivhgt.d01.nc",
        "no",
    ),
    (
        "shareable/tables/summary_remap_volume_by_basin.csv",
        "shareable",
        "table",
        "NoahMP_Morocco/experiments/NorthMor/routing/ldt_hymap/lis_input_corrigee.d01.nc; runoff_remap_180x120/runoff_schemes_{BATS,SIMGM}/2018*",
        "no",
    ),
    (
        "shareable/tables/summary_process_daily_dimensionless.csv",
        "shareable",
        "table",
        "results/four_schemes/tables/{streamflow_metrics_ten_stations,flood_thresholds_daily}_2016_2020.csv; results/process_metrics/tables/recessions_summary_by_period_2016_2020.csv",
        "no",
    ),
    (
        "shareable/tables/summary_process_monthly_dimensionless.csv",
        "shareable",
        "table",
        "results/four_schemes/tables/streamflow_metrics_ten_stations_2016_2020.csv (dimensionless scores only)",
        "no",
    ),
    (
        "shareable/tables/summary_sebou_sensitivity_pbias.csv",
        "shareable",
        "table",
        "results/sensitivity/summary/tables/sensitivity_sebou_seasonal_pbias.csv",
        "no",
    ),
    (
        "shareable/tables/summary_h3_vs_h2_2018_floods.csv",
        "shareable",
        "table",
        "results/hydraulics/tables/flood_events_detail_2018.csv (sim-vs-sim ratios & lags only)",
        "no",
    ),
    (
        "shareable/tables/summary_domain_floodstor_2018_daily.csv",
        "shareable",
        "table",
        "NoahMP_Morocco/experiments/NorthMor/routing/output/*2018*/ROUTING (simulated FloodStor state only)",
        "no",
    ),
    # Internal PDF, figures, and tables (CONTAINS ABH OBSERVED SERIES / CLASS B DERIVATIVES)
    (
        "internal/augusto_hymap_review_internal.pdf",
        "internal",
        "pdf",
        "docs/review_augusto/hymap_process_review_note.md; shareable/figures/*; internal/figures/*; internal/tables/*",
        "yes",
    ),
    (
        "internal/figures/figA1_internal_observed_hydrographs_2018.png",
        "internal",
        "figure",
        "NoahMP_Morocco/data/streamflow_clean/obs_daily.csv; results/process_metrics/cache/routing_ten_stations_daily_2016_2020.npz; 2018 routing outputs",
        "yes",
    ),
    (
        "internal/figures/figA2_internal_sebou_monthly_hydrographs.png",
        "internal",
        "figure",
        "NoahMP_Morocco/data/streamflow_clean/obs_monthly.csv; results/process_metrics/cache/routing_ten_stations_daily_2016_2020.npz",
        "yes",
    ),
    (
        "internal/tables/internal_full_ten_stations_2016_2020.csv",
        "internal",
        "table",
        "results/four_schemes/tables/streamflow_metrics_ten_stations_2016_2020.csv (includes Qsim_mean + PBIAS invertible Class B pair)",
        "yes",
    ),
]

FORBIDDEN_ABH_PATTERNS = [
    r"obs_daily\.csv",
    r"obs_monthly\.csv",
    r"ABH_stations",
    r"discharge_obs",
    r"debits_obs",
    r"\bQobs\b",
    r"\bq_obs\b",
    r"\bqobs\b",
    r"\bQ_obs\b",
    r"\bVobs\b",
    r"\bv_obs\b",
    r"\btau_obs\b",
    r"\bobs_days_zero\b",
    r"figA1_internal",
    r"figA2_internal",
]

FORBIDDEN_NAMING_PATTERNS_CS = [
    r"\bP[1-4]\b",
    r"\bH([1-9]|1[0-2])\b",
]
FORBIDDEN_NAMING_PATTERNS_CI = [
    r"\bpaper1\b",
    r"\bphase\b",
]


def write_manifest() -> None:
    with MANIFEST_PATH.open("w", encoding="utf-8", newline="") as fh:
        w = csv.writer(fh, delimiter="\t")
        w.writerow(["artifact_path", "tier", "artifact_type", "source_files", "contains_abh_observed_series"])
        for row in MANIFEST_ENTRIES:
            w.writerow(row)
    print(f"[OK] Wrote MANIFEST.tsv ({len(MANIFEST_ENTRIES)} entries): {MANIFEST_PATH}", flush=True)


def run_privacy_and_naming_audit() -> None:
    errors: list[str] = []

    # 1. Verify MANIFEST.tsv completeness & tier rule
    if not MANIFEST_PATH.is_file():
        errors.append(f"Missing MANIFEST.tsv: {MANIFEST_PATH}")
    else:
        with MANIFEST_PATH.open("r", encoding="utf-8") as fh:
            reader = csv.DictReader(fh, delimiter="\t")
            listed_share = set()
            for row in reader:
                rel = row["artifact_path"]
                full = OUT_ROOT / rel
                if not full.is_file():
                    errors.append(f"Manifest artifact missing on disk: {rel}")
                if row["tier"] == "shareable":
                    listed_share.add(rel)
                    if row["contains_abh_observed_series"].strip().lower() != "no":
                        errors.append(f"Shareable entry flagged as containing ABH data: {rel}")

        # Ensure EVERY file inside shareable/ is listed in MANIFEST.tsv
        for fp in sorted(SHARE_DIR.rglob("*")):
            if fp.is_file():
                rel = str(fp.relative_to(OUT_ROOT))
                if rel not in listed_share:
                    errors.append(f"Unlisted file inside shareable/: {rel}")

    # 2. Grep scan across docs/review_augusto/ and results/review_augusto/shareable/ (text/md/css/csv/tsv)
    text_exts = {".md", ".css", ".csv", ".tsv", ".txt", ".html", ".py"}
    scan_roots = [DOC_DIR, SHARE_DIR]
    for root in scan_roots:
        for fp in sorted(root.rglob("*")):
            if not fp.is_file() or fp.suffix.lower() not in text_exts:
                continue
            txt = fp.read_text(encoding="utf-8", errors="ignore")
            for pat in FORBIDDEN_ABH_PATTERNS:
                if re.search(pat, txt, flags=re.IGNORECASE):
                    errors.append(f"ABH forbidden pattern /{pat}/ matched in {fp.relative_to(REPO_ROOT)}")
            if root == DOC_DIR:
                for pat in FORBIDDEN_NAMING_PATTERNS_CS:
                    if re.search(pat, txt):
                        errors.append(f"Forbidden naming token /{pat}/ matched in {fp.relative_to(REPO_ROOT)}")
                for pat in FORBIDDEN_NAMING_PATTERNS_CI:
                    if re.search(pat, txt, flags=re.IGNORECASE):
                        errors.append(f"Forbidden naming token /{pat}/ matched in {fp.relative_to(REPO_ROOT)}")

    # 3. Check every CSV in shareable/tables/ for invertible (Qsim, PBIAS) column pairs or ABH columns
    for csv_fp in sorted((SHARE_DIR / "tables").glob("*.csv")):
        df = pd.read_csv(csv_fp, nrows=5)
        cols_lower = [c.lower() for c in df.columns]
        has_qsim = any("qsim" in c or "vsim" in c for c in cols_lower)
        has_pbias = any("pbias" in c or "err_peak" in c or "bias_pct" in c for c in cols_lower)
        if has_qsim and has_pbias:
            errors.append(f"Invertible (Qsim + PBIAS) pair found in shareable CSV: {csv_fp.name}")
        for c in cols_lower:
            if any(tok in c for tok in ("qobs", "q_obs", "vobs", "tau_obs", "obs_days")):
                errors.append(f"Forbidden ABH column '{c}' in shareable CSV: {csv_fp.name}")

    if errors:
        print("[FAIL] PRIVACY / NAMING AUDIT FAILED:", flush=True)
        for e in errors:
            print(f"  - {e}", flush=True)
        sys.exit(1)

    print("[PASS] ABH privacy & naming audit: 0 violations across MANIFEST.tsv, shareable/, and docs/review_augusto/.", flush=True)


def main() -> None:
    parser = argparse.ArgumentParser(description="Build and audit the Augusto Getirana review package.")
    parser.add_argument("--audit-only", action="store_true", help="Only regenerate MANIFEST.tsv and run privacy audit.")
    args = parser.parse_args()

    py = sys.executable
    env = os.environ.copy()
    env["PYTHONPATH"] = str(REPO_ROOT / "src")

    if not args.audit_only:
        subprocess.run([py, "-B", "-u", str(REPO_ROOT / "scripts/19_augusto_review_figures.py")], env=env, check=True)
        subprocess.run([py, "-B", "-u", str(REPO_ROOT / "scripts/20_build_augusto_review_pdfs.py")], env=env, check=True)

    write_manifest()
    run_privacy_and_naming_audit()


if __name__ == "__main__":
    main()
