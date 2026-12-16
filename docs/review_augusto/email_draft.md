Subject: Follow-up on Northern Morocco Noah-MP / HyMAP-3 process evaluation and LDT hydraulic parameters

Dear Augusto,

Thank you again for sharing the 0.05° MERIT-Hydro HyMAP parameter binaries and for your earlier advice to evaluate our Northern Morocco simulations by hydrological process (wet-season KGE, high-flow days above P75/P90, dry-season response, and recessions).

We have completed the multi-year (2016–2020) evaluation of all four Noah-MP v4.0.1 runoff schemes (SIMGM, SIMTOP, Schaake96, BATS) coupled offline to both HyMAP-2 (linres=0) and HyMAP-3 (kinematic, FP1), together with isolated 2018 hydraulic and floodplain sensitivity runs (FP0, +RivHgt, +RivMan=0.035, Local Inertia FP1/FP2) and ERA5/SLOPE sensitivities.

I have attached a concise technical dossier (strictly dimensionless metrics, model-vs-model diagnostics, and LDT parameter maps; zero restricted gauge time series) summarizing our findings and seven specific questions where your guidance would be invaluable before we finalize the manuscript:

1. Whether the native LDT semi-arid parameter limits (rivhgt = 0.50 m and rivman = 0.10416 > fldman on 99.94% of active cells, plus narrowed rivwth_merged at incised gauges) are expected defaults.
2. Which geomorphological relations you recommend for channel roughness, bankfull height, and river width in flash-flood semi-arid basins.
3. Options for representing river-bed transmission losses and dry-bed intermittency in HyMAP-3.
4. The relevance of active floodplain dynamics (FP1) and local inertia (FP1/FP2) in steep incised valleys, as well as the FP0 static-sink behavior we observed.
5. Best practice for handling the MERIT IHU grarea vs regular-grid runoff remapping mismatch (−4% to −17% across Upper Sebou sub-basins).
6. Whether you recommend benchmarking your faster HyMAP-3 version (option "3") on this domain.
7. Your advice on framing the routing baseline in our paper (retaining HyMAP-2 linres=0 alongside a HyMAP-3 hydraulic diagnostic vs re-running 2016–2020 HyMAP-3 with revised LDT parameters).

We would be very grateful for any comments or brief call at your convenience.

Best regards,
Mohammad El Aabaribaoune
UM6P, Morocco
