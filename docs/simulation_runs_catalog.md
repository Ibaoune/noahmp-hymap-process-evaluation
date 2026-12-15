# Registre des Expériences — Projet NoahMP_Morocco

Ce document constitue le registre de référence exhaustif de toutes les simulations et expériences du projet **NoahMP_Morocco** sous NASA LIS (Land Information System) et Noah-MP 4.0.1 sur le domaine **NorthMor** (181 × 121 = 21 901 points de grille, résolution ~5 km).

---

## 1. Expériences de Production (Sanctuarisées)

| Nom de l'expérience | Type | Membres | Scaling | Irrigation | Période simulée | Statut & Sorties | Emplacement | Rôle scientifique |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :--- | :--- |
| **`SPINUP_OPL`** | OL (déterministe) | 1 | Aucun | Non | 2005-01-01 à 2016-01-01 | 11 ans terminés (11 tranches annuelles) | `experiments/NorthMor/spinup_reference_2005_2015/SPINUP_OPL` | Étape 1 du spinup : équilibrage physique des stocks profonds et de la nappe. Génère le restart 20160101 pour OPL. |
| **`ENS_OPL_2015`** | Ensemble OL | 20 | Aucun | Non | 2015-01-01 à 2016-01-01 | 12 mois terminés (1 an) | `experiments/NorthMor/spinup_reference_2005_2015/ENS_OPL_2015` | Étape 2 du spinup : propagation de la dispersion d'ensemble pour initialiser les perturbations d'assimilation. |
| **`SPINUP_DA`** | DA EnKF | 20 | Aucun | Non | 2015-04-01 à 2016-01-01 | 9 mois terminés (avr–déc 2015) | `experiments/NorthMor/spinup_reference_2005_2015/SPINUP_DA` | Étape 3 du spinup : stabilisation du filtre EnKF avec SMAP. Génère les restarts surf + pert au 20160101 pour les runs DA 2016–2020. |
| **`OPL_noirr_2016_2020`** | OL (déterministe) | 1 | Aucun | Non | 2016-01-01 à 2021-01-01 | 60 mois terminés (100%) | `experiments/NorthMor/smap_assimilation_2016_2020/OPL_noirr_2016_2020` | Simulation de référence unperturbed (Open Loop). Sert de base au calcul de la climatologie modèle pour la CDF. |
| **`DA_nocdf_noirr_2016_2020`** | DA EnKF | 20 | Aucun (direct) | Non | 2016-01-01 à 2021-01-01 | 60 mois terminés (100%) | `experiments/NorthMor/smap_assimilation_2016_2020/DA_nocdf_noirr_2016_2020` | Assimilation SMAP brute sans correction de biais. Baseline pour quantifier l'impact de la CDF. |
| **`DA_cdf_noirr_2016_2020`** | DA EnKF | 20 | CDF matching | Non | 2016-01-01 à 2021-01-01 | 60 mois terminés (100%) | `experiments/NorthMor/smap_assimilation_2016_2020/DA_cdf_noirr_2016_2020` | Simulation DA principale de production avec CDF corrigée sur NorthMor (16 030 points terre). |
| **`CDF`** | LDT CDF matching | 1 | CDF matching | Non | 2016-01-01 à 2021-01-01 | Terminé | `experiments/NorthMor/smap_assimilation_2016_2020/CDF` | Dépendance critique : calcul des paramètres CDF modèle (`noahmp_model_cdf_NorthMor.nc`) et obs (`smap_obs_cdf_NorthMor.nc`). |
| **`_ARCHIVE_WRONG_CDF_DOMAIN`** | DA EnKF | 20 | CDF (Maroc global) | Non | 2016-01-01 à 2021-01-01 | 60 mois | `experiments/NorthMor/smap_assimilation_2016_2020/_ARCHIVE_WRONG_CDF_DOMAIN` | Archive historique : simulation initiale avec CDF calculée sur le domaine national au lieu de NorthMor. |

---

## 2. Expériences de Test et Diagnostics (`smap_assimilation_2016_2020/tests/`)

| Nom | Type | Membres | Période | Statut | Binaire LIS | Objet & Conclusion |
| :--- | :---: | :---: | :---: | :---: | :---: | :--- |
| **`DA_nocdf_TEST_nowilt`** | DA EnKF | 20 | 2018-07 à 2018-09 | 2 mois terminés | `src/lisf_nowilt/lis/LIS` | Test de l'effet du seuil de flétrissement du QC : condition `smobs - smcwlt < 0.02` désactivée dans `noahmp401_qc_soilmobs.F90`. |
| **`DA_cdf_TEST`** | DA EnKF | 20 | 2018-01 & 2018-08 | 2 mois terminés | `src/lisf/lis/LIS` | Test de validation préliminaire de la chaîne DA avec la nouvelle CDF NorthMor corrigée. |
| **`DA_cdf_TEST_1619`** | DA EnKF | 20 | 2018-01 & 2018-08 | 2 mois terminés | `src/lisf/lis/LIS` | Test de sensibilité sur la fenêtre d'échantillonnage de la CDF (calculée sur 2016–2019 au lieu de 2016–2020). |
| **`DA_repro_check_3days`** | DA EnKF | 20 | 2018-07-01 au 2018-07-04 | 3 jours terminés | `src/lisf/lis/LIS` | Test court de reproductibilité numérique du filtre EnKF sur juillet 2018. |
| **`ENS_OPL_TEST_3days`** | ENS OL | 20 | 3 jours (2018) | Terminé | `src/lisf/lis/LIS` | **NON CONCLUANT** : la dispersion des membres était héritée du restart DA initial plutôt qu'induite par les perturbations de forçage pures. |
| **`OPL_hourly_201807`** | OL (déterministe) | 1 | 2018-07 | 1 mois terminé | `src/lisf/lis/LIS` | Test diagnostique avec pas de sortie horaire pour analyser le cycle diurne en été. |

---

## 3. Expériences Prévues (`smap_assimilation_2016_2020/planned/`)

| Nom | Type | Membres | Scaling | Statut | Remarques critiques |
| :--- | :---: | :---: | :---: | :---: | :--- |
| **`DA_anomaly_noirr_2016_2020`** | DA EnKF | 20 | Anomaly (Kwon et al. 2022) | Non exécutée | Scaling par anomalies SMAP. **ATTENTION :** son template pointe actuellement vers un chemin CDF obsolète (`matrix_2016/CDF/OUTPUT_noirr/smap_cdf.nc`) et doit impérativement être mis à jour avant exécution. |
| **`ENS_OPL_2018`** | ENS OL | 20 | Aucun | Suspendue | Ensemble Open Loop 2018 (20 membres). Tâche suspendue conformément aux consignes. |

---

## 4. Module de Routage Hydraulique (`experiments/NorthMor/routing/`)

* **Simulations de référence (2016–2020)** :
  - `OPL_2016_2020_corrigee` : Routage hydrodynamique 5 ans continu Open-Loop avec paramètre `tbasflw` corrigé.
  - `DA_nocdf_2016_2020` : Routage hydrodynamique 5 ans continu SMAP DA sans CDF matching.
  - `DA_cdf_2016_2020` : Expérience prévue après validation de la CDF corrigée.
* **Prétraitements** : `ldt_hymap/` (paramètres physiographiques Augusto, `lis_input_corrigee.d01.nc`), `runoff_remap_180x120/` (remapping conservatif de $Q_s$ et $Q_{sb}$ vers la grille $180 \times 120$ à 0.05°).
* **Documentation de référence** : [`experiments/NorthMor/routing/README_HYMAP.md`](../experiments/NorthMor/routing/README_HYMAP.md) et fiches techniques d'audit associées ([`checks/`](../experiments/NorthMor/routing/checks/)).


---

## 3. Expériences de Sensibilité 2018 (`smap_assimilation_2016_2020/sensitivity_2018/`)

| Nom | Type | Membres | Période | Sorties | Binaire LIS | Objet & Hypothèse |
| :--- | :---: | :---: | :---: | :---: | :--- | :--- |
| **`OL_ctrl_hourly_2018`** | OL (déterministe) | 1 | 2018-01-01 au 2019-01-01 | **1 heure** (inst + tavg) | `src/lisf/lis/make/LIS` (Production) | Contrôle horaire avec config production (Sakaguchi & Zeng, `OPT_RSF=1`). Sert à vérifier la reproduction exacte de OPL_noirr. |
| **`OL_rsf2_hourly_2018`** | OL (déterministe) | 1 | 2018-01-01 au 2019-01-01 | **1 heure** (inst + tavg) | `src/lisf/lis/make/LIS` (Production) | Sensibilité physique : résistance de surface alternative de Sellers 1992 (`OPT_RSF=2`, sans dépendance à SMCWLT). |
| **`DA_nocdf_nowilt_2018`** | DA EnKF | 20 | 2018-01-01 au 2019-01-01 | 1 jour (DAOBS, incréments, spread) | `src/lisf_nowilt/lis/LIS` (Patché sans filtre flétrissement) | Sensibilité DA : assimilation SMAP sans censure du point de flétrissement (`smobs - smcwlt < 0.02` désactivé). |
| **`HyMAP2_nowilt_2018`** | Routage hydrodynamique | 1 | 2018-01-01 au 2019-01-01 | 1 jour (débits stations) | `src/lisf/lis/make/LIS` (Production) | Routage HyMAP2 du ruissellement issu de DA_nocdf_nowilt_2018 après remapping 180×120. |

---

## 5. Programme Hydrologique de Référence HyMAP-3 (`data audit`–`2018 pilot streamflow evaluation`, Branche `main`, tag `hydro-eval-sims-v1`)

### 5.1 Simulations HyMAP-3 Standard (`linres=0`, `kinematic`, `floodplain=1`, 2017–2018)

Toutes les simulations utilisent le binaire `src/lisf/lis/LIS`, la grille LDT `experiments/NorthMor/routing/ldt_hymap/lis_input_corrigee.d01.nc`, 16 MPI, $\Delta t = 15\text{ mn}$, `coldstart` au `2017-01-01` (2017 mise en régime, 2018 évaluation exploratoire).

| Code HyMAP-3/2018 pilot forcing audit | Schéma Noah-MP (`opt_run`) | Job SLURM | Statut & Durée | Fichiers HIST / RST | Fermeture vol. 2018 | Config & Script SLURM | Répertoire de sortie |
| :--- | :--- | :---: | :---: | :---: | :---: | :--- | :--- |
| **`HyMAP-3-R1`** *(réut. HyMAP-3-STD)* | `OL_R1_SIMGM` (`1`) — identique bit à bit à `OPL_noirr_2016_2020` | `8460503` | **Terminé** (11m45s) | 730 / 25 (0 NaN) | `0,00117 %` | `routing/configs/lis_hymap3_opl_benchmark_2018_standard.config` *(contrôle : `lis_hymap3_noahmp_r1_simgm.config`)* | `experiments/NorthMor/routing/output/benchmark_2018_hymap3_standard` |
| **`HyMAP-3-R2`** | `OL_R2_SIMTOP` (`2`) | `8473133` | **Terminé** (12m00s) | 730 / 25 (0 NaN) | `0,00021 %` | `routing/configs/lis_hymap3_noahmp_r2_simtop.config`<br>`routing/jobs/run_hymap3_noahmp_r2_simtop.sh` | `experiments/NorthMor/routing/output/hymap3_noahmp_r2_simtop` |
| **`HyMAP-3-R3`** | `OL_R3_SCHAAKE96` (`3`) | `8473134` | **Terminé** (11m50s) | 730 / 25 (0 NaN) | `0,00187 %` | `routing/configs/lis_hymap3_noahmp_r3_schaake96.config`<br>`routing/jobs/run_hymap3_noahmp_r3_schaake96.sh` | `experiments/NorthMor/routing/output/hymap3_noahmp_r3_schaake96` |
| **`HyMAP-3-R4`** | `OL_R4_BATS` (`4`) | `8473135` | **Terminé** (12m37s) | 730 / 25 (0 NaN) | `0,00117 %` | `routing/configs/lis_hymap3_noahmp_r4_bats.config`<br>`routing/jobs/run_hymap3_noahmp_r4_bats.sh` | `experiments/NorthMor/routing/output/hymap3_noahmp_r4_bats` |

### 5.2 Jobs d'Analyse HPC 2018 pilot evaluation (`experiments/NorthMor/pilot_2018_evaluation/`)

| Phase | Script Python | Script SLURM | Job ID (final) | Statut & Durée | Sorties principales |
| :--- | :--- | :--- | :---: | :---: | :--- |
| **Forcing audit (2018 pilot)** | `pilot_forcing_evaluation.py` | `run_pilot_forcing.sh` | `8473169` | **Terminé** (32s) | 5 tables CSV (`pilot_2018_*.csv`), 5 figures PNG+PDF (`figures/forcing_audit/`) |
| **Multivariable & processes (2018 pilot)** | `pilot_multivariable_and_processes.py` | `run_pilot_multivar.sh` | `8473334` | **Terminé** (9m06s) | 8 tables CSV (`pilot_2018_*.csv`), 9 figures PNG+PDF (`figures/multivariable/`, `figures/runoff_partition/`) |
| **Streamflow & Pareto (2018 pilot)** | `pilot_streamflow_and_multicriteria.py` | `run_pilot_eval.sh` | `8473335` | **Terminé** (1m46s) | 10 tables CSV (`pilot_2018_*.csv`), 9 figures PNG+PDF (`figures/streamflow/`, `figures/multicriteria/`) |

### 5.3 Documentation et Archive de Référence HyMAP-3–2018 pilot streamflow evaluation (pour reprise de session)

- Protocole validé : `docs/evaluation protocol (archived in NoahMP_Morocco)`
- Rapport scientifique complet 2018 pilot evaluation : `docs/2018 pilot evaluation report (archived in NoahMP_Morocco)`
- Synthèse exécutive 2018 pilot evaluation : `docs/2018 pilot synthesis (archived in NoahMP_Morocco)`
- Archive autonome vérifiée : `NoahMP_HyMAP3_pilot_2018_pilot_2018_Evaluation_2018.zip`
- **État pour reprise routing configuration :** Candidats prioritaires **`SIMTOP (R2)`** et **`BATS (R4)`** (`Schaake96` en référence étiage, `SIMGM` baseline). **Verrou P0 en entrée de routing configuration :** diagnostiquer l'atténuation excessive des crues et le retard de 2–11 j sous HyMAP-3 (`floodplain=1`) dans le Bouregreg par rapport à HyMAP-2 (`linres=0`), avant les spin-ups dédiés et les runs pluriannuels 2016–2020.

---

## 6. Floodplain sensitivity — Sensibilité HyMAP-3 `floodplain=0` vs `1` (`experiments/NorthMor/floodplain_sensitivity/`)

### 6.1 Simulations HyMAP-3 `FP0` (`HYMAP3 floodplain dynamics: 0`, `linres=0`, `kinematic`, `coldstart` 2017–2018)

Toutes les simulations utilisent le même binaire `./src/lisf/lis/LIS`, le même LDT (`lis_input_corrigee.d01.nc`), les mêmes flux remappés `OL_R1..R4`, 16 MPI, $\Delta t = 15\text{ mn}$, `coldstart` au `2017-01-01` (aucun restart FP1 réutilisé), et sont comparées aux 4 runs `FP1` de la section 5.1 ainsi qu'au repère HyMAP-2 (`linres=0`, `FP1`).

| Expérience | Schéma Noah-MP | Job SLURM | Statut & Durée | Fichiers HIST / RST (NaN) | $\max|Q_{\text{fld}}|$ | Fermeture vol. 2018 | Config & Script SLURM | Répertoire de sortie |
| :--- | :--- | :---: | :---: | :---: | :---: | :---: | :--- | :--- |
| **`SIMGM_FP0`** | `OL_R1_SIMGM` (`1`) | `8475923` | **Terminé** (12m59s) | 730 / 25 (0) | `0,000 m³/s` | `+0,00272 %` | `routing_sensitivity_floodplain_2018/configs/lis_hymap3_noahmp_r1_simgm_fp0.config`<br>`routing_sensitivity_floodplain_2018/jobs/run_hymap3_noahmp_r1_simgm_fp0.sh` | `experiments/NorthMor/routing/output/hymap3_noahmp_r1_simgm_fp0` |
| **`SIMTOP_FP0`** | `OL_R2_SIMTOP` (`2`) | `8475924` | **Terminé** (12m30s) | 730 / 25 (0) | `0,000 m³/s` | `−0,00056 %` | `routing_sensitivity_floodplain_2018/configs/lis_hymap3_noahmp_r2_simtop_fp0.config`<br>`routing_sensitivity_floodplain_2018/jobs/run_hymap3_noahmp_r2_simtop_fp0.sh` | `experiments/NorthMor/routing/output/hymap3_noahmp_r2_simtop_fp0` |
| **`SCHAAKE96_FP0`** | `OL_R3_SCHAAKE96` (`3`) | `8475925` | **Terminé** (12m12s) | 730 / 25 (0) | `0,000 m³/s` | `+0,00497 %` | `routing_sensitivity_floodplain_2018/configs/lis_hymap3_noahmp_r3_schaake96_fp0.config`<br>`routing_sensitivity_floodplain_2018/jobs/run_hymap3_noahmp_r3_schaake96_fp0.sh` | `experiments/NorthMor/routing/output/hymap3_noahmp_r3_schaake96_fp0` |
| **`BATS_FP0`** | `OL_R4_BATS` (`4`) | `8475926` | **Terminé** (12m22s) | 730 / 25 (0) | `0,000 m³/s` | `+0,00239 %` | `routing_sensitivity_floodplain_2018/configs/lis_hymap3_noahmp_r4_bats_fp0.config`<br>`routing_sensitivity_floodplain_2018/jobs/run_hymap3_noahmp_r4_bats_fp0.sh` | `experiments/NorthMor/routing/output/hymap3_noahmp_r4_bats_fp0` |

### 6.2 Analyse et Livrables floodplain sensitivity

- **Job d'analyse HPC :** `run_floodplain_analysis.sh` (`floodplain_analysis.py`), Job **`8476332`** (**Terminé**, 1m07s, `ExitCode 0:0`) → 12 tables CSV (`floodplain_sensitivity/tables/floodplain_4A..4E_*.csv`) + 7 figures prioritaires `floodplain_F1`–`floodplain_F7` PNG 300 DPI & PDF (`floodplain_sensitivity/figures/`).
- **Rapport complet floodplain sensitivity :** `docs/floodplain sensitivity report (archived in NoahMP_Morocco)`
- **Archive autonome vérifiée :** `NoahMP_HyMAP3_floodplain_Floodplain_Sensitivity.zip`
- **Conclusion floodplain sensitivity & état pour reprise routing hydraulic configuration :** `floodplain=0` est **rejeté** (réservoir latéral stagnant : `HYMAP3_calc_fldstg_lev` reste actif tandis que `fldout=0`, ce qui multiplie `FloodStor` par 5–8× et aggrave l'écrêtage, les retards et les biais d'étiage). L'écart HyMAP-3 vs HyMAP-2 est expliqué dans le code (`fldwth=(fldare-rivare)/rivlen`, `flddph1=flddph` couplé à `rivhgt=0,50 m`, `rivman=0,1042 > fldman`). **routing hydraulic configuration proposé (`local inertia` + `floodplain=2` + sensibilité contrôlée `rivman`/`rivhgt`), non encore lancé.**

---

## 7. Phases routing hydraulic configuration–final hydrological synthesis — Finalisation hydrologique Noah-MP–HyMAP (`main`, tag `hydro-eval-sims-v1`, Décembre 2026)

### 7.1 Simulations hydrauliques routing hydraulic configuration-C (Vague 1 : 6 runs ; Vague 2 : 4 runs ; 16 MPI, 2017–2018)

| Expérience | Variante | Schéma | Job SLURM | Statut & Durée | `|ε_masse|` | `FloodStor` moy (Mm³) | `n_neg` | Verdict routing hydraulic configuration |
| :--- | :--- | :--- | :---: | :---: | :---: | :---: | :---: | :--- |
| `hydraulics_2018_kine_fp1_rivhgt_r2_simtop` | `KINE FP1 + RivHgt` | `SIMTOP` | `8476876` | **Terminé** (11m59s) | 0,010 % | 449,95 (−62 %) | 0 | **Valide (gain fort)** |
| `hydraulics_2018_kine_fp1_rivhgt_r4_bats` | `KINE FP1 + RivHgt` | `BATS` | `8476877` | **Terminé** (11m49s) | 0,032 % | 514,43 (−60 %) | 0 | **Valide (gain fort)** |
| `hydraulics_2018_iner_fp1_r2_simtop` | `Local Inertia FP1` | `SIMTOP` | `8476890` | **Terminé** (39m41s) | 0,001 % | 1775,31 (+49 %) | 1 368 | **Rejeté (`fslpmax=1e-5`)** |
| `hydraulics_2018_iner_fp1_r4_bats` | `Local Inertia FP1` | `BATS` | `8476891` | **Terminé** (40m41s) | 0,007 % | 2013,31 (+57 %) | 1 827 | **Rejeté (`fslpmax=1e-5`)** |
| `hydraulics_2018_iner_fp2_r2_simtop` | `Local Inertia FP2` | `SIMTOP` | `8476892` | **Terminé** (1h25m) | **2,619 %** | **20 795,7** | **29 408** | **Échec hydraulique (`Q=0`)** |
| `hydraulics_2018_iner_fp2_r4_bats` | `Local Inertia FP2` | `BATS` | `8476893` | **Terminé** (1h52m) | **6,944 %** | **25 122,0** | **23 588** | **Échec hydraulique (`Q=0`)** |
| `hydraulics_2018_kine_fp1_rivhgt_r1_simgm` | `KINE FP1 + RivHgt` | `SIMGM` | `8478846` | **Terminé** (12m14s) | 0,029 % | 176,48 (−73 %) | 0 | **Valide (4/4 schémas)** |
| `hydraulics_2018_kine_fp1_rivhgt_r3_schaake96` | `KINE FP1 + RivHgt` | `Schaake96` | `8478847` | **Terminé** (12m26s) | 0,064 % | 197,01 (−70 %) | 0 | **Valide (4/4 schémas)** |
| `hydraulics_2018_kine_fp1_rivman_r2_simtop` | `KINE FP1 + RivMan=0,035` | `SIMTOP` | `8478848` | **Terminé** (12m38s) | 0,004 % | 617,35 (−48 %) | 0 | **Valide (`KGE LC=+0,437`)** |
| `hydraulics_2018_kine_fp1_rivman_r4_bats` | `KINE FP1 + RivMan=0,035` | `BATS` | `8478849` | **Terminé** (12m38s) | 0,019 % | 688,48 (−46 %) | 0 | **Valide (`r LC=0,732`)** |

### 7.2 Jobs d'analyse routing hydraulic configuration–multi-criteria Pareto selection et infrastructure multi-year spin-up and reference runs

- **Évaluation multi-year evaluation multi-annuelle 2016–2020 :** Job **`8476984`** (`four_schemes_analysis.py`, **Terminé**, 24m58s, `ExitCode 0:0`).
- **Évaluation finale routing hydraulic configuration (17 runs 2D) + multi-criteria Pareto selection Pareto (3 routeurs × 4 schémas) :** Job **`8478869`** (`02_hydraulic_variants_evaluation.py && multicriteria_pareto.py`, **Terminé**, 3m00s, `ExitCode 0:0`).
- **Infrastructure multi-year spin-up and reference runs (`2005–2020`) :** `experiments/NorthMor/spinup_and_reference_runs/scripts/chain_multiyear_scheme.py` vérifié en dry-run pour `R2_SIMTOP`, `R3_SCHAAKE96`, `R4_BATS` (non lancé en session : ~39 h mur en parallèle).
- **Archive consolidée finale vérifiée :** `NoahMP_HyMAP_Multiyear_Final_Evaluation.zip`.

---

## 8. Exécution multi-year spin-up and reference runs (2005–2020), routage harmonisé (2015–2020) et évaluation finale multi-year evaluation/multi-criteria Pareto selection (`61 / 61 COMPLETED`, 4–5 décembre 2026)

### 8.1 Chaînes longues Noah-MP multi-year spin-up and reference runs (`afterok`, 32 MPI, `multiyear_job_registry.csv`)
| Chaîne | `opt_run` | Spin-up `2005–2015` | Porte spin-up | Production `2016–2020` | Statut final (`2026-12-04`) |
| :--- | :---: | :---: | :---: | :---: | :--- |
| **`R2_SIMTOP`** | 2 | `8479251`–`8479261` | `8479262` (**`PASS`**) | `8479263`–`8479267` | **`17/17 COMPLETED`** (`ExitCode 0:0`, `37,4 h`, fin `13:58`) |
| **`R3_SCHAAKE96`** | 3 | `8479268`–`8479278` | `8479279` (**`PASS`**) | `8479280`–`8479284` | **`17/17 COMPLETED`** (`ExitCode 0:0`, `37,4 h`, fin `13:58`) |
| **`R4_BATS`** | 4 | `8479285`–`8479295` | `8479296` (**`PASS`**) | `8479297`–`8479301` | **`17/17 COMPLETED`** (`ExitCode 0:0`, `39,3 h`, fin `15:49`) |

*(Première tentative `8479157`/`8479174`/`8479191` échouée en 5 s sur `set -u` + `lmod`, annulée proprement et remplacée après correction `set -eo pipefail`.)*

### 8.2 Chaîne aval harmonisée (4 schémas, `coldstart 2015-01-01`, LDT original, `multiyear_routing_job_ids.json`)
- **Remappage 4 schémas (`2015–2020`) :** Job **`8479372`** — **`COMPLETED`** (`3m56s`, `0` flux négatif, ratio `dst/src = 1,005–1,012`).
- **4 routages `HyMAP-2 linres=0` :** Jobs **`8479373`** (`SIMGM`), **`8479374`** (`SIMTOP`), **`8479375`** (`SCHAAKE96`), **`8479376`** (`BATS`) — **`4/4 COMPLETED`** (`ExitCode 0:0`, fin `17:40`).
- **4 routages `HyMAP-3 kinematic FP1` :** Jobs **`8479377`** (`SIMGM`), **`8479378`** (`SIMTOP`), **`8479379`** (`SCHAAKE96`), **`8479380`** (`BATS`) — **`4/4 COMPLETED`** (`ExitCode 0:0`, fin `17:40`).
- **Évaluation finale multi-year evaluation + multi-criteria Pareto selection (4 schémas 2016–2020) :** Job **`8479547`** — **`COMPLETED`** (`1h15m36s`, `ExitCode 0:0`, fin **`2026-12-04 18:57:20`**).

### 8.3 Jobs de correction, validation et post-traitement final (zéro simulation supplémentaire)
- **routing hydraulic configuration fermeture volumique exacte par restarts & classification débits inverses :** Job **`8479322`** (`03_routing_mass_balance_from_restarts.py`, **`COMPLETED`**, `ExitCode 0:0`) → `hydraulics_D1b_restart_based_mass_balance_2018.csv`, `hydraulics_D1c_negative_flow_classification_2018.csv`.
- **pilot checks 2018 du pipeline 4 schémas multi-year evaluation/multi-criteria Pareto selection :** Jobs **`8479520`** (`COMPLETED`, `11m19s`) et **`8479546`** (`COMPLETED`, `53s`).
- **Post-traitement complémentaire multi-year synthesis (`10_main_figures_and_tables.py`, 5 décembre 2026) :** Job **`8511396`** (a sauvegardé les 5 tables `spin-up`, `continuité`, `composantes ET`, `WaPOR v3`, `ESA CCI / ASCAT`, puis annulé à `33/45 min` sur la décompression des archives globales brutes `Copernicus LAI 300 m` `2,01 Go`/décade) + finalisation locale des 20 crues isolées (`streamflow_flood_events_2016_2020_daily.csv`), robustesse Pareto 32 cas (`multicriteria_pareto_robustness_full_2016_2020.csv`) et figures **`F01`–`F12`** / **`FS01`–`FS04`** (PNG 300 dpi + PDF).
- **Archive finale définitive vérifiée :** `NoahMP_HyMAP_Multiyear_2016_2020_Final.zip` *(+ révision finale validée `NoahMP_HyMAP_Multiyear_Final_Revision.zip`, post-traitement pur)*.

---

## 9. Phase targeted sensitivity experiments — Expériences de sensibilité ciblées (`36 / 36 COMPLETED`, 5–6 décembre 2026)

Registre complet : `experiments/NorthMor/sensitivity/sensitivity_job_registry.csv` & `.json`. Routeur commun : **`HyMAP-2 linres=0`** (`coldstart 2015-01-01`). Fenêtre réelle : `2026-12-05 19:01:17` → **`2026-12-06 15:25:39 +01`** (**`20 h 24 min` mur**). Coût HPC réel mesuré (`sacct`) : **`1 146,1 CPU-h`** (`ERA5-forcing sensitivity = 509,0`, `Schaake96 drainage-slope sensitivity = 637,0`, `final_pkg = 0,01 CPU-h`, + `0,46 CPU-h` 1ʳᵉ tentative `Gate 0` `8518173`). **La qualification `HyMAP-3 Faster` est définitivement retirée du planning.**

| Chaîne / Étape | Description | Période | Job IDs SLURM | Dépendances `afterok` | Cœurs | Statut final (`2026-12-06`) & durée |
| :--- | :--- | :---: | :---: | :--- | :---: | :--- |
| **`Schaake96 drainage-slope sensitivity` (`R3_SCHAAKE96_SLOPE035`)** | Sensibilité drainage `SLOPE = 0,10 → 0,35` (`GENPARM_slope035.TBL` isolée, `GENPARM.TBL` intact, ≠ calibration) | `2013–2020` (`13–15` spin-up) | `8517509`–`8517516` | Séquentiel `8517509 → … → 8517516` | `32` | **`8/8 COMPLETED 0:0`** (`2h19–2h37/an`, fin `14:38:55`, `8/8` restarts SHA256) |
| **`Schaake96 drainage-slope sensitivity` Remap + `HyMAP-2 L0`** | Remappage 4 coins + routage `HyMAP-2 linres=0` | `2015–2020` | `8517517` | `afterok:8517516` | `16` | **`COMPLETED 0:0`** (`34m09s`, fin `15:13:10`) |
| **`Schaake96 drainage-slope sensitivity` Évaluation** | `15_sensitivity_drainage_slope_schaake96.py` (`SLOPE 0,35` vs `0,10` ; `BATS` sec.) | `2013–2020` | `8517518` | `afterok:8517517` | `4` | **`COMPLETED 0:0`** (`12m04s`, fin `15:25:19`, `8/8` CSV) |
| **`ERA5-forcing sensitivity` Prep `ERA5` (7 jobs //)** | Conversion `ERA5` horaire `0,25°` → `LDT-generated` (`res(D) → (D+1) 00:00 UTC` + bornes `201401010000`, `202101010100`) | `2014–2020` | `8518166`–`8518172` | Aucune (parallèles) | `7 × 4` | **`7/7 COMPLETED 0:0`** (`20s–1m31s`, `61 370` fich.) |
| **`ERA5-forcing sensitivity` `Gate 0` (bloquant)** | Test 48 h horaires (`1hr`, `2016-01-01..03`), `6` contrôles `verify_gate0_era5.py` | `48 h` | `8518256` *(rempl. `8518173` `FAILED 3:0`)* | `prep` `COMPLETED` | `32` | **`COMPLETED 0:0`** (`51 s`, `6/6 PASS`, `r=0,9997`, `lag=0 h`) |
| **`ERA5-forcing sensitivity` `R4_BATS_ERA5`** | Noah-MP `opt_run=4`, overlay `ERA5` `Rainf_tavg` seule (`MERRA-2` inchangé) | `2014–2020` (`14–15` spin-up) | `8518174`–`8518180` | `8518256 → 8518174 → … → 8518180` | `32` | **`7/7 COMPLETED 0:0`** (`1h05–1h06/an`, fin `03:01:26`, `7/7` restarts SHA256) |
| **`ERA5-forcing sensitivity` `R4_BATS` `HyMAP-2 L0`** | Remappage + routage `HyMAP-2 linres=0` | `2015–2020` | `8518181` | `afterok:8518180` | `16` | **`COMPLETED 0:0`** (`34m34s`, fin `03:36:05`) |
| **`ERA5-forcing sensitivity` `R3_SCHAAKE96_ERA5`** | Noah-MP `opt_run=3`, overlay `ERA5` `Rainf_tavg` seule (`MERRA-2` inchangé) | `2014–2020` (`14–15` spin-up) | `8518182`–`8518188` | `8518256 → 8518182 → … → 8518188` | `32` | **`7/7 COMPLETED 0:0`** (`1h05–1h06/an`, fin `03:01:31`, `7/7` restarts SHA256) |
| **`ERA5-forcing sensitivity` `R3_SCHAAKE96` `HyMAP-2 L0`** | Remappage + routage `HyMAP-2 linres=0` | `2015–2020` | `8518189` | `afterok:8518188` | `16` | **`COMPLETED 0:0`** (`37m01s`, fin `03:39:03`) |
| **`ERA5-forcing sensitivity` Évaluation** | `14_sensitivity_era5_forcing.py` (`BATS` & `Schaake96` séparés, `ERA5` vs `IMERG`) | `2014–2020` | `8518190` | `afterok:8518181:8518189` | `4` | **`COMPLETED 0:0`** (`14m46s`, fin `03:54:10`, `8/8` CSV) |
| **`targeted sensitivity experiments` Livrables & ZIP final** | `18_sensitivity_summary_figures.py` (`6` figures PNG+PDF, tables, rapports, `NoahMP_HyMAP_sensitivity_Final_Sensitivity.zip`) | `2013–2020` | `8518191` | `afterok:8518190:8517518` | `2` | **`COMPLETED 0:0`** (`18 s`, fin **`15:25:39`**) |

- **Archive consolidée vérifiée :** `NoahMP_HyMAP_sensitivity_Final_Sensitivity.zip` *(reconstruite en clôture avec les rapports targeted sensitivity experiments–final hydrological synthesis actualisés et `sensitivity_seasonal_and_basin_fluxes.csv`, `testzip = OK`, zéro observation ABH protégée)*.
