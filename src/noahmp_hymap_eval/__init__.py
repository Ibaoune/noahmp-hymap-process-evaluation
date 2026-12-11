"""
Shared hydrological evaluation package for Noah-MP and HyMAP over northern Morocco.

Description:
    Provides centralized path resolution, conservative spatial regridding, D8
    catchment masking, skill metrics, and shared sensitivity evaluation helpers
    for the process-based evaluation workflow.
Inputs:
    Configuration files in configs/paths.yaml and configs/experiments.yaml.
Outputs:
    None (library package imported by analysis scripts in scripts/).
Usage:
    from noahmp_hymap_eval import load_paths
Dependencies:
    PyYAML, NumPy, pandas, netCDF4.
Provenance:
    Adapted from the NoahMP_Morocco simulation repository
    (tag hydro-eval-sims-v1). See docs/NAMING_MAP.md.
Author:
    M. El Aabaribaoune (@um6p)
Created: 2026-12-08    Last modified: 2026-12-10
"""

from .paths import EvalPaths, load_paths

__all__ = ["EvalPaths", "load_paths"]
