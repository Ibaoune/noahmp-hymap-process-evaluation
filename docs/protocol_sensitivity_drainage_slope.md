# Protocole Schaake96 drainage-slope sensitivity — Sensibilité au drainage de `Schaake96` (`R3_SCHAAKE96_SLOPE035`)

**Statut :** `VALIDÉ ET EN COURS D'EXÉCUTION` (`8517509`–`8517518` + livrables finaux `8518191`, `2026-12-05 19:01` ; `GENPARM_slope035.TBL` vérifié lu en `lislog` L109 et ratio `Qsb = 3,433×` au `2013-01-01`)  
**Nature de l'expérience :** **test de sensibilité causale unique**, et **en aucun cas une calibration** (aucun ajustement par station, aucune grille multi-valeurs).

## 1. Hypothèse physique testée
Sur `2016–2020` (`HyMAP-2 linres=0`), **`R3_SCHAAKE96`** obtient le meilleur `KGE` à Lalla Chafia (`+0,515`), la meilleure `MAE JJAS` (`0,920 m³/s`), le meilleur taux d'ajustements exponentiels admissibles (`72,2 %` ; seul schéma `≥ 50 %` aux deux stations sous contrainte de monotonie stricte : `60,6 %` moy.) et le seul biais réaliste en années sèches à Lalla Chafia (`−17,8 %`, `+0,6 %` en `2020`). En revanche, il sous-estime fortement **Sidi Jabeur (`−53,1 %`)** et le **Haut-Sebou (`−76,1 %`)**.

L'objectif est d'isoler la part causale du facteur de drainage profond **`SLOPE = 0,10`** (passé à **`0,35`**, classe de pente `4` standard de `GENPARM.TBL`) par rapport à la formulation d'infiltration `INFIL`/`Qs` propre à `Schaake96`, et de vérifier si un drainage accru améliore les débits du Sebou et de Sidi Jabeur **sans dégrader** les performances en années sèches (`2017`, `2019`, `2020`), les étiages `JJAS` et les tarissements.

## 2. Mécanisme Fortran exact vérifié dans Noah-MP 4.0.1 (LISF)
L'audit exhaustif de `src/lisf/lis/surfacemodels/land/noahmp.4.0.1/` ne recense que **3 occurrences** de `%SLOPE` :
1. **`NoahMP401_setup.F90:L257, L260, L578` (chemin actif dans LIS ; `module_sf_noahmpdrv_401.F90:L738` est commenté) :** `SLOPETYP = 1` est codé en dur pour toutes les tuiles → `parameters%SLOPE = SLOPE_TABLE(1)`, lu à la **ligne 4** de `GENPARM.TBL` (`0.1 `).
2. **`module_sf_noahmplsm_401.F90:L8085–8087` (routine `SRT`, couche profonde `K = NSOIL = 4`, `1,0–2,0 m`) :**
   ```fortran
   IF (OPT_RUN == 3) QDRAIN = parameters%SLOPE * WCND(K)
   ```
   *(à comparer à `OPT_RUN == 4` `BATS` : `QDRAIN = (1.0 - FCRMAX) * WCND(K)`).*
3. **`module_sf_noahmplsm_401.F90:L8102` et `L6593` :** `QDRAIN` alimente `WFLUX(4)` et `RUNSUB = RUNSUB + QDRAIN` (`Qsb`). **Aucun effet direct** sur `INFIL` ni sur `ET` (uniquement rétroaction indirecte via l'assèchement de `SMC_L4` et des couches sus-jacentes).

## 3. Isolation stricte de la table `GENPARM`
- **Table historique (intouchée) :** `data/land_params/noahmp401_parms/GENPARM.TBL` (`sha256 = 9c02832a0e4a2ecaf47fcee485539aad95cd732c379c5c258161a88eb3d25ea2`).
- **Copie dédiée :** `experiments/NorthMor/sensitivity/drainage_slope/params/GENPARM_slope035.TBL`.
- **Unique modification :** ligne 4 `0.1 ` → `0.35` (vérifiée automatiquement avant chaque génération/soumission par `verify_genparm_isolation()`). **Zéro recompilation Fortran.** Tous les forçages (`MERRA-2` + `IMERG V07B`), options physiques, grille `5 km` et autres tables (`VEGPARM`, `SOILPARM`, `MPTABLE`) sont strictement identiques à `multi-year spin-up and reference runs R3_SCHAAKE96`.

## 4. Restarts, mise en régime et période d'évaluation
- **Restarts disponibles vérifiés :** tous les restarts annuels `2006–2016` existent dans `SPINUP_R3_SCHAAKE96_2005_2015/restarts/` (`~1,4–1,5 Mo` chacun).
- **Initialisation retenue :** `LIS_RST_NOAHMP401_201301010000.d01.nc` (**`2013-01-01 00:00`**).
- **Justification de `3 ans` de mise en régime (`2013–2015`) :** `Schaake96` n'a **pas** d'aquifère `WA` actif (`WA = 4 900 mm` figé), mais sa couche `L4` (`1,0–2,0 m`) présente au `2013-01-01` un excédent initial de **`+15,3 mm`** face à `BATS` (`SMC_L4 = 0,24632` vs `0,23101 m³/m³`). Trois années contrastées (`2013` sèche `244 mm`, `2014` humide `353 mm`, `2015` sèche `213 mm`) permettent à `SMC_L4` de relaxer vers le nouvel équilibre de drainage (courbe de relaxation auditée dans `15_sensitivity_drainage_slope_schaake96.py`), tout en fournissant l'année `2015` de mise en régime hydraulique pour **`HyMAP-2 linres=0`** (`coldstart 2015-01-01`).
- **Évaluation :** **`2016–2020`** (`5 ans` complets, comparabilité `1:1` avec `R3_SCHAAKE96` `SLOPE=0,10` et `R4_BATS`).

## 5. Métriques comparées (`15_sensitivity_drainage_slope_schaake96.py`)
Comparaison directe **`R3_SLOPE035` vs `R3_SLOPE010` (référence)** et **`R4_BATS`** :
- **Relaxation spin-up `2013–2015` :** `SMC_L1..L4`, `SoilStor_0_2m`, `Qsb`, `ET` depuis les restarts annuels.
- **Surface `2016–2020` (annuel & par régime `2016`, `2018`, `2017/19/20`) :** `P`, `ET` (`TVeg`, `ESoil`, `ECanop`), `Qs`, `Qsb`, ratio `Qsb/(Qs+Qsb)`, `SM1–SM4`, stocks actifs `0–2 m`, fermeture de bilan hydrique.
- **Hydrométrie `HyMAP-2 linres=0` (`10` stations ABH) :** `KGE`, `NSE`, `r`, `PBIAS`, `RMSE` sur `2016–2020`, `hors 2018`, `2018` et `années sèches` (`2017/19/20`), en particulier **Haut-Sebou** (`4` stations cœur) et **Bouregreg** (`Lalla Chafia`, `Sidi Jabeur`).
- **Crues :** mêmes `20` événements stationnels (`14` regroupements temporels `±4 j`) et mêmes fenêtres étendues non chevauchantes (`streamflow_rev_flood_events_2016_2020.csv`).
- **Étiages & tarissements :** `MAE JJAS`, `Q95`, jours `Q == 0` (assecs stricts) vs `0 < Q ≤ 0,10 m³/s`, **ajustements exponentiels admissibles** (`R² ≥ 0,80`, `τ ≤ 200 j`) **et** taux sous **monotonie stricte** (`n_rising == 0`) sur les mêmes segments observés (`59` LC + `52` SJ).

## 6. Coût HPC estimé (`sacct` `multi-year spin-up and reference runs` : `2,33 h/an` × 32 cœurs, `35 min` `HyMAP-2` × 16 cœurs)
- Noah-MP (`8 ans` `2013–2020` × `2,33 h` × `32 cœurs`) : **`596 CPU-h`** (`~18,6 h` mur séquentiel)
- Remappage 4 coins (`~1 min` × `16 cœurs`) : **`0,3 CPU-h`**
- Routage `HyMAP-2 linres=0` (`2015–2020`, `35 min` × `16 cœurs`) : **`9,4 CPU-h`**
- Post-traitement `15_sensitivity_drainage_slope_schaake96.py` : **`< 0,1 CPU-h`**
- **Total : `~606 CPU-h`** (`~19,3 h` mur séquentiel).

## 7. Commandes prêtes (À NE LANCER QU'APRÈS VALIDATION)
```bash
# 1. Dry-run (vérifie l'intégrité SHA256 de GENPARM.TBL, génère configs & scripts, zéro soumission)
${P2_PYTHON} \
  experiments/NorthMor/sensitivity/drainage_slope/scripts/chain_slope035_slope035.py

# 2. Soumission chaînée complète (après validation du protocole)
${P2_PYTHON} \
  experiments/NorthMor/sensitivity/drainage_slope/scripts/chain_slope035_slope035.py --submit
```
