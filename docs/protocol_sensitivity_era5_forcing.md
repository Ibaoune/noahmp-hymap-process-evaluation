# Protocole ERA5-forcing sensitivity — Sensibilité aux précipitations (`ERA5` horaire, `BATS` & `Schaake96`)

**Statut :** `VALIDÉ ET SOUMIS` (`8518166`–`8518190` + livrables finaux `8518191`, `2026-12-05 19:12`)

## 1. Objectif et limites interprétatives
Quantifier la sensibilité des conclusions hydrologiques `2016–2020` aux incertitudes pluviométriques sur le **Haut-Sebou** (`IMERG` vs `ERA5` : `−146` à `−198 mm/an`) et le **Bouregreg** (`−20 % à −37 %` en `2019–2020`), en testant les deux schémas contrastés **`R4_BATS`** (`opt_run=4`) et **`R3_SCHAAKE96`** (`opt_run=3`).

- **Précaution 1 :** ni `ERA5` ni `MSWEP` ni `IMERG` n'est présenté comme une vérité observationnelle (absence de pluviomètres ABH après `2014`).
- **Précaution 2 :** cette expérience **ne permet pas d'isoler quantitativement** la contribution respective du **karst** (Haut-Sebou) ni de l'**irrigation** (inversion `WaPOR`).

## 2. Audit des données HPC et choix d'un seul produit alternatif
| Produit | Chemin vérifié sur HPC | Résol. spatiale | Résol. temporelle | Couverture | Lecteur natif LISF | Retenu ? |
| :--- | :--- | :---: | :---: | :---: | :---: | :---: |
| **`ERA5` horaire** | `<archive ERA5 horaire>/era5_YYYY.nc` | `0,25°` | **1 h** *(23 h/j : `01–23 UTC`)* | `1979–2023` | `"LDT-generated"` (overlay `Rainf_tavg` seule) | **OUI (unique)** |
| **`ERA5` journalier** | `${NOAHMP_ROOT}/data/validation/precipitation/ERA5/era5_total_precipitation.nc` | `0,25°` | `1 j` *(moy. 24 h)* | `1940–2026` | Sert à fermer `00:00 UTC` | Complément exact |
| **`MSWEP` (Maroc)** | `${NOAHMP_ROOT}/data/validation/precipitation/MSWEP/mswep_1979_2020.nc` | `0,10°` | **`1 j` uniquement** | `1979–2020` | **Aucun** | NON *(pas de 3h local + `< IMERG` sur Sebou)* |

- **Fermeture algébrique exacte et convention minuit prouvée (zéro désagrégation arbitraire) :** le test de corrélation sur `2014–2020` démontre que `res(D) = 24 × tp_daily(D) − Σ_{h=01..23} tp_hourly(D, h)` correspond à **`(D + 1) 00:00 UTC`** (cumul `[D 23:00, D+1 00:00]` : `r(hour23(D)) = 0,854–0,881`, `r(hour01(D+1)) = 0,859–0,886` vs `r(hour23(D-1)) = 0,091–0,170`). `res(D)` est donc affecté à **`LDT_HIST_(D+1)0000.d01.nc`**, incluant les frontières annuelles (`201401010000 <= res(2013-12-31)`, `202101010000 <= res(2020-12-31)`, + `202101010100`). Impact de l'écrêtage des faibles négatifs d'arrondi (`min ∈ [−0,0065 ; −0,0050] mm`, `0,0000 % < −0,01 mm`) : **`+0,0305` à `+0,0458 mm/an` (`+0,0103 %` à `+0,0170 %` de `P`)**.
- **`Snowf` & partition pluie/neige :** `Snowf` est désactivé (`selectOpt = 0`) dans `shared/forcing_variables.txt` (`NoahMP401_f2t.F90:L190`) ; Noah-MP reçoit uniquement `ERA5 tp` dans `Rainf` et effectue sa partition interne (`OPT_SNF=1`) sans ajout résiduel `MERRA-2`.
- **`Gate 0` bloquant (`48 h` horaires, `2016-01-01 → 2016-01-03`, épisode humide `max 15,0 mm/j`, sorties `1hr`) :** vérifie les `6` critères obligatoires via `verify_gate0_era5.py` (`2015-01-01..02` étant sec `0,000 mm`).
- **Note sur `MF_ERA5` :** le lecteur natif `era5` de LISF exige 7–9 variables atmosphériques globales (`1440×720`, `340 819` tuiles) et écraserait `MERRA-2`. L'interface native compilée **`"LDT-generated"`** (`MF_LDT_GENERATED`, `LIS_plugins.h:L18`) en mode `overlay` permet de remplacer **exclusivement `Rainf_tavg`** (`kg m-2 s-1`, interpolation conservative `budget-bilinear` `0,25° → 0,05°`) en conservant `Tair`, `Qair`, `SWdown`, `LWdown`, `Wind_E`, `Wind_N`, `Psurf` de `MERRA-2` et tous les paramètres Noah-MP identiques à `multi-year spin-up and reference runs` (**zéro recompilation**).

## 3. Initialisation, mise en régime et période
- **Restarts d'entrée :** restarts validés `multi-year spin-up and reference runs` au **`2014-01-01 00:00`** (`SPINUP_R4_BATS_2005_2015` & `SPINUP_R3_SCHAAKE96_2005_2015`).
- **Mise en régime surface :** **`2 ans` (`2014–2015`)** — `BATS` et `Schaake96` n'ont aucun aquifère `WA` actif (`WA = 4900 mm` figé) ; la colonne `0–2 m` subit un cycle humide (`2014`, `+78/+81 mm`) puis sec (`2015`, `−87/−90 mm`), et `2015` assure le spin-up hydraulique `HyMAP-2 linres=0` (`coldstart 2015-01-01`).
- **Évaluation :** **`2016–2020`** (`5 ans` complets, comparabilité `1:1` avec `multi-year spin-up and reference runs`).
- **Routeur :** **`HyMAP-2 linres=0`** uniquement.

## 4. Coût HPC estimé (d'après `sacct` `multi-year spin-up and reference runs` : `2,33 h/an` × 32 cœurs, `35 min` `HyMAP-2` × 16 cœurs)
- Préparation NetCDF `ERA5 → LDT-generated` (`2014–2020`, `~1,1 Go`) : `~15 min × 16` = **`4 CPU-h`**
- `Gate 0` pilot check bloquant (`48 h` `BATS`) : `~2 min × 32` = **`1 CPU-h`**
- Noah-MP (`2 schémas × 7 ans × 2,33 h × 32 cœurs`) : **`1 044 CPU-h`** *(option minimale `2015–2020` : `895 CPU-h`)*
- Remappage + `HyMAP-2 L0` (`2 schémas`, `16 cœurs`) : **`20 CPU-h`**
- **Total : `~1 069 CPU-h`** (`~17,5 h` mur avec les 2 chaînes en parallèle).

## 5. Commandes prêtes (À NE LANCER QU'APRÈS VALIDATION)
```bash
# 1. Dry-run (génère configs & scripts, zéro soumission)
${P2_PYTHON} \
  experiments/NorthMor/sensitivity/era5_forcing/scripts/chain_era5_precip.py --start-year 2014

# 2. Soumission chaînée complète (après validation du protocole)
${P2_PYTHON} \
  experiments/NorthMor/sensitivity/era5_forcing/scripts/chain_era5_precip.py --start-year 2014 --submit
```
