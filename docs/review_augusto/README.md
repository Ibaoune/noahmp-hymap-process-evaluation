# HyMAP-3 Hydraulic & Process-Evaluation Review Package (Augusto Getirana)

This directory stores the tracked, strictly **ABH-free (Class C)** Markdown source, cover email draft, and print CSS stylesheets for the technical consultation dossier prepared for Dr. Augusto Getirana (NASA GSFC) after internal review with our team hydrologist:

- `hymap_process_review_note.md` — English technical dossier (`8–12` pages in PDF; experimental setup, LDT hydraulic parameters & basin remapping effect, process-based evaluation, Upper Sebou case, 2018 routing/floodplain sensitivities, seven numbered questions, and next steps). Contains **zero observed hydrometric series or values**.
- `email_draft.md` — Short cover email draft to Dr. Augusto Getirana (for review only; never sent automatically).
- `shareable.css` — Print stylesheet for the external **shareable** PDF.
- `internal.css` — Print stylesheet stamping **`INTERNAL — ABH data, not for distribution`** on every page of the internal review PDF.

## Regenerating the Full Package and Running Privacy Checks

Run locally (in `postproc_env`, with `TMPDIR`/`MPLCONFIGDIR`/`XDG_CACHE_HOME` under `ROOT/_transition/tmp/`) or via SLURM:

```bash
PYTHONPATH=src python -B scripts/21_review_package.py
# or via SLURM:
sbatch jobs/job_07_augusto_review_dossier.slurm
```

`scripts/21_review_package.py` orchestrates:
1. `scripts/19_augusto_review_figures.py` — regenerates all shareable and internal figures and summary tables from existing validated results.
2. `scripts/20_build_augusto_review_pdfs.py` — compiles both PDFs via `pandoc` + `WeasyPrint`.
3. `results/review_augusto/MANIFEST.tsv` generation — maps every figure, table, and PDF to its exact source files and records whether it contains observed hydrometric series (`yes`/`no`).
4. Automated privacy & naming audit — enforces that every `shareable/` entry has `contains_abh_observed_series = no`, checks `shareable/` and `docs/review_augusto/` against forbidden hydrometric filenames, column names, and invertible pairs, and verifies naming rules.

## Output Layout (Git-Ignored under `results/review_augusto/`)

- `results/review_augusto/shareable/` — **Safe to share externally** after internal approval:
  - `augusto_hymap_review_shareable.pdf` (`8–12` pages, strictly Class C)
  - `figures/fig01..fig06_*.png`
  - `tables/summary_*.csv`
- `results/review_augusto/internal/` — **Strictly internal (UM6P / team hydrologist only, never commit, never share externally)**:
  - `augusto_hymap_review_internal.pdf` (adds Appendix A observed hydrographs, Appendix B complete 10-station metrics tables, Appendix C dedicated page *"Points to Discuss with the Team Hydrologist"*, and Appendix D source-file traceability)
  - `figures/*.png` (watermarked observed-vs-simulated daily Bouregreg and monthly Upper Sebou hydrographs)
  - `tables/internal_full_ten_stations_2016_2020.csv`
- `results/review_augusto/MANIFEST.tsv` — Full artifact-to-source traceability and privacy manifest.
