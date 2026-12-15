# full process evaluation — Document de clôture scientifique et de reprise (`HANDOFF`)

**Date :** 6 décembre 2026  
**Répertoire racine :** `${NOAHMP_ROOT}`  
**Branche Git :** `main` (tag `hydro-eval-sims-v1` ; `HEAD = ec16171` — **aucune écriture Git effectuée ; aucun résultat historique ni `GENPARM.TBL` modifié**)  
**File SLURM :** **vide (`0` job actif)**

---

## 1. État final de toutes les phases (programme full process evaluation CLÔTURÉ)

| Phase | Statut | Détails & Job IDs SLURM |
| :--- | :---: | :--- |
| **initial qualification and 2018 pilot (+ révision)** | **`TERMINÉE`** | Qualification LISF/HyMAP-3, protocole HyMAP-3, étude exploratoire 2018 révisée |
| **floodplain sensitivity** | **`TERMINÉE`** | `FP0` rejeté (piège latéral statique `×5–8 FloodStor`) ; `docs/floodplain sensitivity report (archived in NoahMP_Morocco)` |
| **routing hydraulic configuration** | **`TERMINÉE & CORRIGÉE`** | Bilans volumiques instantanés (`8479322`, `≤ 0,002 %` `kinematic`), provenance LDT (`0,50 m` / `0,10416` sur `99,94 %`), rejet `INER FP2` (`Q=0`). Double référence : `HyMAP-2 L0` + `HyMAP-3 FP1`. |
| **multi-year spin-up and reference runs (Surface `2005–2020`)** | **`TERMINÉE — 51/51 COMPLETED`** | `R2_SIMTOP` (`8479251`–`8479267`), `R3_SCHAAKE96` (`8479268`–`8479284`), `R4_BATS` (`8479285`–`8479301`) : `11/11` spin-up + `3/3` portes **`PASS`** + `5/5` prod validés (`restarts SHA256`). |
| **multi-year spin-up and reference runs (Remap & 8 Routages)** | **`TERMINÉE — 9/9 COMPLETED`** | Remap `2015–2020` (`8479372`) + `4` `HyMAP-2 L0` (`8479373`–`8479376`) + `4` `HyMAP-3 FP1` (`8479377`–`8479380`), `coldstart 2015-01-01`. |
| **multi-year and multi-criteria evaluation (+ révision finale)** | **`TERMINÉE & VALIDÉE`** | `8479547` + révision post-traitement pur validée indépendamment (Pareto apparié `56`/`54`/`32` cas, crues étendues, ajustements exponentiels admissibles + monotonie stricte, GRACE/SMAP 2D conservatifs, WaPOR `2018∩19∩20`, audit 2D `SIMGM`). Archives : `NoahMP_HyMAP_Multiyear_2016_2020_Final.zip` & `NoahMP_HyMAP_Multiyear_Final_Revision.zip` *(intactes)*. |
| **ERA5-forcing sensitivity (`ERA5` horaire)** | **`TERMINÉE — 25/25 COMPLETED`** | `8518166`–`8518172` (`prep`, `61 370` fich., convention minuit `res(D) → (D+1) 00:00 UTC`), `8518256` (`Gate 0` `6/6 PASS`, `r=0,9997`, `lag=0 h` ; rempl. `8518173`), `R4_BATS_ERA5` (`8518174`–`8518181`), `R3_SCHAAKE96_ERA5` (`8518182`–`8518189`), `eval` (`8518190`) — **`509,0 CPU-h`**. |
| **Schaake96 drainage-slope sensitivity (`SLOPE = 0,35`)** | **`TERMINÉE — 10/10 COMPLETED`** | `R3_SCHAAKE96_SLOPE035` (`2013–2020`, copie isolée `GENPARM_slope035.TBL`, `GENPARM.TBL` intact `sha256=9c02832a...`) : `8517509`–`8517516` + `8517517` (`HyMAP-2 L0`) + `8517518` (`eval`) — **`637,0 CPU-h`**. *(Sensibilité causale, ≠ calibration.)* |
| **targeted sensitivity experiments–final hydrological synthesis Clôture & ZIP** | **`TERMINÉE — 8518191 COMPLETED`** | `97` jobs SLURM cumulés (`61` multi-year four-scheme workflow + `36` targeted sensitivity experiments, **`100 % COMPLETED 0:0`**). Rapports `sensitivity synthesis report (archived in NoahMP_Morocco)`, `hydrological_evaluation_synthesis.md`, `manuscript_outline.md`, `6` figures `F_sensitivity_01..06` (PNG+PDF), table `sensitivity_seasonal_and_basin_fluxes.csv` et archive vérifiée **`NoahMP_HyMAP_sensitivity_Final_Sensitivity.zip`**. |
| **`HyMAP-3 Faster`** | **`RETIRÉ`** | **Définitivement retiré du planning** (non installé, non exécuté). |

---

## 2. Synthèse opérationnelle des livrables et des 4 rôles scientifiques

- **Trois archives autonomes vérifiées à la racine (sans aucune observation ABH protégée) :**
  1. `NoahMP_HyMAP_Multiyear_2016_2020_Final.zip` *(exploitation initiale spin-up to synthesis workflow, intacte)*.
  2. `NoahMP_HyMAP_Multiyear_Final_Revision.zip` *(révision finale multi-year synthesis validée indépendamment, intacte)*.
  3. **`NoahMP_HyMAP_sensitivity_Final_Sensitivity.zip`** *(expériences ciblées ERA5-forcing sensitivity & Schaake96 drainage-slope sensitivity + synthèses targeted sensitivity experiments–final hydrological synthesis consolidées + 6 figures PNG/PDF + scripts + configs + `MANIFEST.csv`)*.
- **Quatre rôles scientifiques conservés (aucun vainqueur universel forcé) :**
  - **`R4 — BATS` (`opt_run=4`) :** référence hydrométrique principale (crues, ET GLEAM, `SJ` `5/5` ans, Haut-Sebou ; robuste au passage `ERA5`, où `Azzaba KGE` passe de `0,290` à `0,823` et `Dar El Hamra` de `0,132` à `0,648` ; défaut : surestimation à `Lalla Chafia`, surtout en `2019–2020` `+122/+156 %` ERA5, et inversion `+64,9 %` à `Pont de Mdez`).
  - **`R3 — Schaake96` (`opt_run=3`, `SLOPE=0,10` réf.) :** référence étiages `JJAS` (`MAE 0,920 m³/s` IMERG, `0,943` ERA5) et tarissements (`72,2 %` adm. / `60,6 %` mono. IMERG) ; très sensible au lissage `ERA5` (`Qs ÷ 2`, `LC KGE 0,515 → 0,018`). `Schaake96 drainage-slope sensitivity` (`SLOPE = 0,35`, ≠ calibration) prouve que `~98 %` de l'écart d'écoulement résiduel vs `BATS` vient de `Qs` (`INFIL`) et qu'accroître `SLOPE` dégrade `MAE JJAS` (`+30 % à +51 %`).
  - **`R2 — SIMTOP` (`opt_run=2`) :** compromis volumique 5 ans sous `IMERG` (`|PBIAS| = 19,2 %`, seul à dominer `SIMGM`, mais dominé en hydrométrie par `BATS` hors `2018` et `+83,8 %` LC sec).
  - **`R1 — SIMGM` (`opt_run=1`) :** archive historique DA SMAP (`DA_cdf_noirr_2016_2020`) et meilleur `r` GRACE 2D (`0,691`).
- **Routeurs :** **`HyMAP-2 linres=0`** (référence hydrométrique comparative) et **`HyMAP-3 kinematic FP1`** (référence technique sur LDT original).

---

## 3. Étapes ultérieures possibles (hors clôture présente — aucune lancée)

1. **Versionnement Git manuel** par l'utilisateur (commandes exactes fournies en fin de clôture targeted sensitivity experiments–final hydrological synthesis ; aucune écriture Git réalisée par l'agent).
2. **Rédaction de l'article** à partir de `docs/manuscript_outline.md` (insertion des références bibliographiques vérifiées Zotero/BibTeX à la place des marqueurs `[Réf. à insérer]`).
3. **Phase suivante — Assimilation SMAP (EnKF)** : recalcul obligatoire des CDF `2016–2020` propres à chaque couple `(schéma, forçage)` (`16 030` tuiles, `check_cdf_domain.py`) ; tests en miroir `SIMGM` (archive) vs `BATS` et `Schaake96` sous `HyMAP-2 linres=0`.
4. **Dernière étape du projet (non préparée à ce stade) :** discussion technique éventuelle avec Augusto Getirana au sujet des paramètres hydrauliques semi-arides de `HyMAP-3`.

---

## 4. Commande de reconstruction de l'archive targeted sensitivity experiments

```bash
${P2_PYTHON} \
  experiments/NorthMor/sensitivity/18_sensitivity_summary_figures.py --skip-report
```
