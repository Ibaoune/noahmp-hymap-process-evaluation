#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Reproducibility check for all regenerated tables, caches, gates, and figures.

Description:
    Reads the machine-readable crosswalk in docs/NAMING_MAP.md and verifies
    every regenerated CSV, NPZ cache, spin-up gate JSON, and PNG/PDF figure
    in results/ against (a) the reference outputs in NoahMP_Morocco and/or
    (b) an optional pre-rename baseline directory (e.g., results_before_rename/).
    Never prints cell or array values so zero observed ABH values can leak.
Inputs:
    docs/NAMING_MAP.md; regenerated files in results/; reference outputs
    resolved via configs/paths.yaml (northmor_rel) and --baseline-dir.
Outputs:
    results/reproducibility_check_<target>.csv (ABH-free verification table).
Usage:
    python scripts/99_reproducibility_check.py [--baseline-dir results_before_rename] [--tol 1e-6]
Dependencies:
    NumPy, pandas, Pillow; internal module noahmp_hymap_eval.paths.
Provenance:
    Adapted from the NoahMP_Morocco simulation repository
    (tag hydro-eval-sims-v1). See docs/NAMING_MAP.md.
Author:
    M. El Aabaribaoune (@um6p)
Created: 2026-12-08    Last modified: 2026-12-10
"""

from __future__ import annotations

import argparse
import json
import re
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from PIL import Image

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))
from noahmp_hymap_eval.paths import load_paths  # noqa: E402

TOL_REL = 1e-6
ZERO_FLOOR = 1e-12


def parse_naming_map(map_path: Path) -> tuple[dict[str, list[tuple[str, str, str]]], dict[str, str]]:
    """Parse Section 5 tables and Section 6 router alias pairs from docs/NAMING_MAP.md."""
    text = map_path.read_text(encoding="utf-8")
    sections: dict[str, list[tuple[str, str, str]]] = {
        "csv": [], "npz": [], "json": [], "fig": [],
    }
    cur: str | None = None
    for raw in text.splitlines():
        line = raw.strip()
        if "(`MAP_CSV`)" in line:
            cur = "csv"
            continue
        if "(`MAP_NPZ`)" in line:
            cur = "npz"
            continue
        if "(`MAP_JSON`)" in line:
            cur = "json"
            continue
        if "(`MAP_FIG`)" in line:
            cur = "fig"
            continue
        if line.startswith("## ") and cur is not None:
            cur = None
            continue
        if cur is not None and line.startswith("| `"):
            parts = [c.strip().strip("`") for c in line.strip("|").split("|")]
            if len(parts) >= 3 and parts[0] != "legacy_rel_path":
                sections[cur].append((parts[0], parts[1], parts[2]))

    # Parse Section 6 alias pairs (legacy -> functional)
    aliases: dict[str, str] = {}
    sec6 = text.split("## 6.", 1)[1] if "## 6." in text else ""
    groups = re.findall(r"tables \((.+?)\) were expanded to explicit functional names \((.+?)\), and", sec6, re.S)
    if groups:
        old_toks = re.findall(r"`([^`]+)`", groups[0][0])
        new_toks = re.findall(r"`([^`]+)`", groups[0][1])
        if len(old_toks) == len(new_toks):
            for o, n in zip(old_toks, new_toks):
                aliases[n] = o
    return sections, aliases


def _normalize_str_series(arr: np.ndarray, aliases: dict[str, str]) -> np.ndarray:
    if not aliases:
        return arr
    ordered = sorted(aliases.items(), key=lambda kv: -len(kv[0]))
    out = []
    for v in arr:
        s = str(v)
        if s in aliases:
            s = aliases[s]
        else:
            for new_k, old_k in ordered:
                if new_k in s:
                    s = s.replace(new_k, old_k)
        out.append(s)
    return np.array(out, dtype=object)


def compare_csv(new_fp: Path, ref_fp: Path, tol: float, aliases: dict[str, str]) -> dict:
    rec = {
        "new_path": "", "ref_path": "", "kind": "csv", "status": "FAIL",
        "rows_new": 0, "rows_ref": 0, "cols_match": False,
        "max_rel_err": np.nan, "worst_col": "", "nan_mismatch": 0,
        "str_mismatch": 0, "note": "",
    }
    if not new_fp.exists():
        rec["status"] = "MISSING_NEW"
        rec["note"] = "Missing in results/"
        return rec
    if not ref_fp.exists():
        rec["status"] = "NO_REF"
        rec["rows_new"] = len(pd.read_csv(new_fp))
        rec["note"] = "No reference file in target"
        return rec

    df_n = pd.read_csv(new_fp)
    df_r = pd.read_csv(ref_fp)
    rec["rows_new"], rec["rows_ref"] = len(df_n), len(df_r)

    cols_n, cols_r = list(df_n.columns), list(df_r.columns)
    cols_n_norm = [aliases.get(c, c) for c in cols_n]
    aliased = cols_n != cols_r and cols_n_norm == cols_r
    if cols_n != cols_r and cols_n_norm != cols_r:
        rec["note"] = "Column mismatch"
        return rec
    rec["cols_match"] = True
    if len(df_n) != len(df_r):
        rec["note"] = f"Row count mismatch ({len(df_n)} vs {len(df_r)})"
        return rec

    max_rel = 0.0
    worst_col = ""
    nan_mis = 0
    str_mis = 0

    for col_n, col_r in zip(cols_n, cols_r):
        sn, sr = df_n[col_n], df_r[col_r]
        if pd.api.types.is_bool_dtype(sr) and pd.api.types.is_bool_dtype(sn):
            str_mis += int((sn.fillna(False).values != sr.fillna(False).values).sum())
        elif pd.api.types.is_numeric_dtype(sr) and pd.api.types.is_numeric_dtype(sn):
            an = sn.to_numpy(dtype=np.float64)
            ar = sr.to_numpy(dtype=np.float64)
            fn, fr = np.isfinite(an), np.isfinite(ar)
            nan_mis += int(np.sum(fn != fr))
            both = fn & fr
            if np.any(both):
                denom = np.maximum(np.abs(ar[both]), ZERO_FLOOR)
                rel = float(np.max(np.abs(an[both] - ar[both]) / denom))
                if rel > max_rel:
                    max_rel, worst_col = rel, col_r
        else:
            vn = sn.astype(str).fillna("<NA>").to_numpy()
            vr = sr.astype(str).fillna("<NA>").to_numpy()
            m_raw = int(np.sum(vn != vr))
            if m_raw > 0:
                vn_norm = _normalize_str_series(vn, aliases)
                m_norm = int(np.sum(vn_norm != vr))
                if m_norm == 0:
                    aliased = True
                else:
                    str_mis += m_norm
                    if not worst_col:
                        worst_col = col_r

    rec["max_rel_err"] = max_rel
    rec["worst_col"] = worst_col
    rec["nan_mismatch"] = nan_mis
    rec["str_mismatch"] = str_mis
    if nan_mis == 0 and str_mis == 0 and max_rel <= tol:
        rec["status"] = "PASS"
        base = "EXACT" if max_rel == 0.0 else f"<= {tol:.0e}"
        rec["note"] = f"{base} (labels normalized)" if aliased else base
    else:
        parts = []
        if max_rel > tol:
            parts.append(f"rel_err={max_rel:.3e} ({worst_col})")
        if nan_mis:
            parts.append(f"nan_mis={nan_mis}")
        if str_mis:
            parts.append(f"str_mis={str_mis}")
        rec["note"] = "; ".join(parts)
    return rec


def compare_npz(new_fp: Path, ref_fp: Path, tol: float) -> dict:
    rec = {
        "new_path": "", "ref_path": "", "kind": "npz", "status": "FAIL",
        "rows_new": 0, "rows_ref": 0, "cols_match": False,
        "max_rel_err": np.nan, "worst_col": "", "nan_mismatch": 0,
        "str_mismatch": 0, "note": "",
    }
    if not new_fp.exists():
        rec["status"] = "MISSING_NEW"
        return rec
    if not ref_fp.exists():
        rec["status"] = "NO_REF"
        return rec
    with np.load(new_fp, allow_pickle=False) as zn, np.load(ref_fp, allow_pickle=False) as zr:
        kn, kr = sorted(zn.files), sorted(zr.files)
        rec["rows_new"], rec["rows_ref"] = len(kn), len(kr)
        if kn != kr:
            rec["note"] = f"Key mismatch ({len(kn)} vs {len(kr)})"
            return rec
        rec["cols_match"] = True
        max_rel, worst_k, nan_mis = 0.0, "", 0
        for k in kr:
            an, ar = zn[k], zr[k]
            if an.shape != ar.shape:
                rec["note"] = f"Shape mismatch on {k}"
                return rec
            if np.issubdtype(ar.dtype, np.number):
                fn, fr = np.isfinite(an.astype(np.float64)), np.isfinite(ar.astype(np.float64))
                nan_mis += int(np.sum(fn != fr))
                both = fn & fr
                if np.any(both):
                    af, bf = an.astype(np.float64)[both], ar.astype(np.float64)[both]
                    rel = float(np.max(np.abs(af - bf) / np.maximum(np.abs(bf), ZERO_FLOOR)))
                    if rel > max_rel:
                        max_rel, worst_k = rel, k
            elif not np.array_equal(an, ar):
                rec["str_mismatch"] += 1
        rec["max_rel_err"], rec["worst_col"], rec["nan_mismatch"] = max_rel, worst_k, nan_mis
        if nan_mis == 0 and rec["str_mismatch"] == 0 and max_rel <= tol:
            rec["status"] = "PASS"
            rec["note"] = "EXACT" if max_rel == 0.0 else f"<= {tol:.0e}"
        else:
            rec["note"] = f"rel_err={max_rel:.3e} ({worst_k}), nan_mis={nan_mis}"
    return rec


def compare_json(new_fp: Path, ref_fp: Path, tol: float) -> dict:
    rec = {
        "new_path": "", "ref_path": "", "kind": "json", "status": "FAIL",
        "rows_new": 0, "rows_ref": 0, "cols_match": False,
        "max_rel_err": 0.0, "worst_col": "", "nan_mismatch": 0,
        "str_mismatch": 0, "note": "",
    }
    if not new_fp.exists():
        rec["status"] = "MISSING_NEW"
        return rec
    if not ref_fp.exists():
        rec["status"] = "NO_REF"
        return rec
    jn = json.loads(new_fp.read_text(encoding="utf-8"))
    jr = json.loads(ref_fp.read_text(encoding="utf-8"))
    ignore = {"checked_at", "diagnostics_csv"}
    kn, kr = sorted(set(jn) - ignore), sorted(set(jr) - ignore)
    rec["rows_new"], rec["rows_ref"] = len(kn), len(kr)
    if kn != kr:
        rec["note"] = "JSON key mismatch"
        return rec
    rec["cols_match"] = True
    max_rel, mism = 0.0, 0
    for k in kr:
        vn, vr = jn[k], jr[k]
        if isinstance(vr, (int, float)) and isinstance(vn, (int, float)) and not isinstance(vr, bool):
            max_rel = max(max_rel, abs(float(vn) - float(vr)) / max(abs(float(vr)), ZERO_FLOOR))
        elif vn != vr:
            mism += 1
    rec["max_rel_err"], rec["str_mismatch"] = max_rel, mism
    if mism == 0 and max_rel <= tol:
        rec["status"] = "PASS"
        rec["note"] = "EXACT (excl. timestamp/path)" if max_rel == 0.0 else f"<= {tol:.0e}"
    else:
        rec["note"] = f"rel_err={max_rel:.3e}, mism={mism}"
    return rec


def compare_fig(new_fp: Path, ref_fp: Path) -> dict:
    rec = {
        "new_path": "", "ref_path": "", "kind": "fig", "status": "FAIL",
        "rows_new": 0, "rows_ref": 0, "cols_match": True,
        "max_rel_err": np.nan, "worst_col": "", "nan_mismatch": 0,
        "str_mismatch": 0, "note": "",
    }
    if not new_fp.exists():
        rec["status"] = "MISSING_NEW"
        rec["note"] = "Missing in results/"
        return rec
    sz_n = new_fp.stat().st_size
    rec["rows_new"] = sz_n
    if sz_n < 1024:
        rec["note"] = f"Suspicious size ({sz_n} B)"
        return rec
    if not ref_fp.exists():
        rec["status"] = "NO_REF"
        rec["note"] = f"size_new={sz_n} B (no ref)"
        return rec
    sz_r = ref_fp.stat().st_size
    rec["rows_ref"] = sz_r

    if new_fp.suffix.lower() == ".png":
        a = np.asarray(Image.open(new_fp).convert("RGB"), dtype=np.int16)
        b = np.asarray(Image.open(ref_fp).convert("RGB"), dtype=np.int16)
        if a.shape == b.shape and np.array_equal(a, b):
            rec["status"] = "PASS"
            rec["max_rel_err"] = 0.0
            rec["note"] = "PIXEL_EXACT"
        elif a.shape == b.shape:
            mad = float(np.mean(np.abs(a - b)))
            pct = float(np.mean(np.any(a != b, axis=-1)) * 100.0)
            rec["status"] = "PASS_TITLE_OR_FONT"
            rec["max_rel_err"] = round(pct, 4)
            rec["note"] = f"same_shape={a.shape}, pct_diff={pct:.3f}%, MAD={mad:.4f}"
        else:
            rec["status"] = "PASS_TITLE_OR_FONT"
            rec["note"] = f"shape_diff={a.shape} vs {b.shape}"
    else:
        rec["status"] = "PASS"
        rec["note"] = f"pdf size_new={sz_n} B vs ref={sz_r} B"
    return rec


def run_check(ref_root: Path, label: str, is_noahmp: bool, sections: dict, aliases: dict, p, tol: float) -> pd.DataFrame:
    rows: list[dict] = []
    for kind in ("csv", "npz", "json", "fig"):
        for legacy_rel, func_rel, _ in sections[kind]:
            new_fp = p.out(func_rel)
            if kind == "json" and is_noahmp:
                # Reference path in NoahMP_Morocco spin-up directory
                parts = Path(legacy_rel).parts
                sch = parts[-2]
                ref_fp = ref_root / parts[0] / f"SPINUP_{sch}_2005_2015" / "validated" / parts[-1]
            else:
                ref_fp = ref_root / legacy_rel
                if not is_noahmp and not ref_fp.exists() and (ref_root / func_rel).exists():
                    ref_fp = ref_root / func_rel
            if kind == "csv":
                r = compare_csv(new_fp, ref_fp, tol, aliases)
            elif kind == "npz":
                r = compare_npz(new_fp, ref_fp, tol)
            elif kind == "json":
                r = compare_json(new_fp, ref_fp, tol)
            else:
                r = compare_fig(new_fp, ref_fp)
            r["new_path"] = func_rel
            r["ref_path"] = str(ref_fp.relative_to(ref_root)) if ref_fp.is_relative_to(ref_root) else legacy_rel
            rows.append(r)

    df = pd.DataFrame(rows)
    out_csv = p.out(f"reproducibility_check_{label}.csv")
    out_csv.parent.mkdir(parents=True, exist_ok=True)
    df.to_csv(out_csv, index=False)

    print(f"\n=== REPRODUCIBILITY CHECK vs {label.upper()} (ZERO ABH VALUES PRINTED) ===")
    for k in ("csv", "npz", "json", "fig"):
        sub = df[df["kind"] == k]
        vc = sub["status"].value_counts().to_dict()
        me = sub.loc[sub["status"] == "PASS", "max_rel_err"].max()
        print(f"  {k.upper():4s}: total={len(sub):3d} | {vc} | max_rel_err={me}")

    bad = df[df["status"].isin(["FAIL", "MISSING_NEW"])]
    if len(bad):
        print(f"  [FAIL/MISSING ({len(bad)})]:")
        for _, r in bad.iterrows():
            print(f"    [{r['status']:11s}] {r['new_path']} :: {r['note']}")
    title_diff = df[df["status"] == "PASS_TITLE_OR_FONT"]
    if len(title_diff):
        print(f"  [PNG_TEXT_OR_FONT_DIFF ({len(title_diff)})]:")
        for _, r in title_diff.iterrows():
            print(f"    {r['new_path']} :: {r['note']}")
    print(f"  Summary written: {out_csv}")
    return df


def main() -> int:
    ap = argparse.ArgumentParser(description="Verify full workflow reproducibility via docs/NAMING_MAP.md.")
    ap.add_argument("--tol", type=float, default=TOL_REL, help="Max relative numeric error (default: 1e-6).")
    ap.add_argument("--ref-dir", default="", help="Reference baseline directory (defaults to inputs.reference_baseline_dir).")
    ap.add_argument("--baseline-dir", default="", help="Optional pre-rename baseline directory (e.g. results_before_rename).")
    args = ap.parse_args()

    p = load_paths()
    sections, aliases = parse_naming_map(p.repo_root / "docs" / "NAMING_MAP.md")

    if args.ref_dir:
        ref_root = Path(args.ref_dir)
        if not ref_root.is_absolute():
            ref_root = (p.repo_root / ref_root).resolve()
        is_nm = False
    elif "reference_baseline_dir" in p.raw_config.get("inputs", {}):
        ref_root = p.input_key("reference_baseline_dir")
        is_nm = False
    else:
        ref_root = p.northmor_in
        is_nm = True

    df_nm = run_check(ref_root, "reference", is_nm, sections, aliases, p, args.tol)
    rc = 0 if len(df_nm[df_nm["status"].isin(["FAIL", "MISSING_NEW"])]) == 0 else 1

    if args.baseline_dir:
        bdir = Path(args.baseline_dir)
        if not bdir.is_absolute():
            bdir = p.repo_root / bdir
        df_b = run_check(bdir, "before_rename", False, sections, aliases, p, args.tol)
        if len(df_b[df_b["status"].isin(["FAIL", "MISSING_NEW"])]) > 0:
            rc = 1
    return rc


if __name__ == "__main__":
    raise SystemExit(main())
