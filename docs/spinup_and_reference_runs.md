# multi-year spin-up and reference runs — Validation synthétique des spin-ups (2005–2015), productions Open-Loop (2016–2020) et routages harmonisés

**Date :** 5 décembre 2026  
**Branche Git :** `main` (tag `hydro-eval-sims-v1`) *(zéro écriture Git)*  
**Statut opérationnel :** **`TERMINÉ ET VALIDÉ — 61 / 61 JOBS SLURM COMPLETED (ExitCode 0:0), 3 / 3 PORTES SPIN-UP PASS`**

---

## 1. Achèvement complet de la chaîne multi-year four-scheme workflow (61 jobs SLURM)

Toutes les simulations longues, validations post-segments, portes scientifiques, remappages et routages harmonisés se sont achevés sans erreur ni blocage le **4 décembre 2026** :

| Composante | Chaîne / Périmètre | Job IDs SLURM | Statut | Durée / Fin réelle | Contrôles validés |
| :--- | :--- | :---: | :---: | :--- | :--- |
| **`R1_SIMGM` surface** | Historique (`SPINUP_OPL` + `OPL_noirr_2016_2020`) | Réutilisé (audit bit-à-bit) | **`VALIDÉ`** | Identité 100 % options/forçages/grilles | 11 ans spin-up + 5 ans OPL + sorties `2015` |
| **`R2_SIMTOP` (`opt_run=2`)** | Spin-up `2005–2015` + Porte + OPL `2016–2020` | `8479251`–`8479267` (porte `8479262`) | **`17/17 COMPLETED`** | `25,6 h` spin-up ; `37,4 h` total (`12-04 13:58`) | `16/16 VALIDATED_YYYY.json`, `16/16` RST SHA256, **`GATE PASS`** |
| **`R3_SCHAAKE96` (`opt_run=3`)** | Spin-up `2005–2015` + Porte + OPL `2016–2020` | `8479268`–`8479284` (porte `8479279`) | **`17/17 COMPLETED`** | `25,6 h` spin-up ; `37,4 h` total (`12-04 13:58`) | `16/16 VALIDATED_YYYY.json`, `16/16` RST SHA256, **`GATE PASS`** |
| **`R4_BATS` (`opt_run=4`)** | Spin-up `2005–2015` + Porte + OPL `2016–2020` | `8479285`–`8479301` (porte `8479296`) | **`17/17 COMPLETED`** | `25,6 h` spin-up ; `39,3 h` total (`12-04 15:49`) | `16/16 VALIDATED_YYYY.json`, `16/16` RST SHA256, **`GATE PASS`** |
| **Remappage `2015–2020`** | 4 schémas `121×181` → `120×180` | `8479372` | **`COMPLETED`** | `3m56s` (`12-04 15:53`) | `0` flux négatifs, ratio `dst/src = 1,005–1,012` |
| **4 routages `HyMAP-2 L0`** | `coldstart 2015-01-01 → 2021-01-01` (LDT original) | `8479373`–`8479376` | **`4/4 COMPLETED`** | Fin `12-04 17:40` | Mise en régime `2015` + évaluation `2016–2020` |
| **4 routages `HyMAP-3 FP1`** | `coldstart 2015-01-01 → 2021-01-01` (LDT original) | `8479377`–`8479380` | **`4/4 COMPLETED`** | Fin `12-04 17:40` | Mise en régime `2015` + évaluation `2016–2020` |
| **Évaluation finale multi-year evaluation/multi-criteria Pareto selection** | Surface 4 schémas + Hydrométrie 8 routages + Pareto | `8479547` | **`COMPLETED`** | `1h15m36s` (`12-04 18:57:20`) | 15 tables `surface_*`/`streamflow_*` + 2 tables `multicriteria_final_*` |

**Audit de couverture réelle des forçages `IMERG V07B` (`2005–2020`) et traitement LIS :**
- Les lacunes demi-horaires IMERG (`1 230` créneaux en `2007`, dont une coupure continue de `24,6 j` du `07/12/2007` au `31/12/2007` pendant le spin-up ; puis `47` créneaux / `23,5 h` chaque `31 décembre` sur `2010–2020`, soit `0,27–0,36 %/an`) sont traitées de manière strictement identique pour les 4 schémas : `read_imerg.F90` / `timeinterp_imerg.F90` affectent `LIS_rc%udef` (aucune mise à zéro artificielle) et le mode `overlay` bascule automatiquement sur **`MERRA-2`**.

---

## 2. Bilan comparatif des spin-ups `2005–2015` des quatre schémas Noah-MP

Sources vérifiées :
- `experiments/NorthMor/main_figures/tables/spinup_spinup_comparative_4schemes_2005_2015.csv`
- `experiments/NorthMor/spinup_and_reference_runs/SPINUP_{R2_SIMTOP,R3_SCHAAKE96,R4_BATS}_2005_2015/validated/SPINUP_GATE_SUMMARY.json`
- Figures : **`F03_spinup_evolution_2005_2015`** (principale) et **`FS01_spinup_4layers_and_LAI`** (supplémentaire).

### 2.1. Trajectoire des états actifs, des états fantômes et des flux sur `2005–2015`

| Schéma (`opt_run`) | États souterrains **actifs** | États **fantômes** (gelés) | `SMC_L4` fin `2005` → fin `2015` (m³/m³) | Stock sol `0–2 m` fin `2005` → fin `2015` (mm) | `WA` fin `2005` → fin `2015` (mm) | `ZWT` fin `2005` → fin `2015` (m) | `LAI` fin `2015` (m²/m²) | `ET` moy. `06–15` (mm/an) | `Qs` moy. `06–15` (mm/an) | `Qsb` moy. `06–15` (mm/an) | Part `Qsb` `06–15` (%) |
| :--- | :--- | :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| **`R1 — SIMGM`** (1) | `SMC(0–2 m)` + **`WA`, `WT`, `ZWT`** | Aucun | `0,2050` → **`0,2393`** | `414,3` → **`418,9`** | `4830,8` → **`4787,8`** *(−42,9 mm)* | `2,846` → **`3,061`** | `0,201` | `296,7` | `12,4` | `25,7` | `67,5 %` |
| **`R2 — SIMTOP`** (2) | `SMC(0–2 m)` + **`ZWT` diag.** | `WA = 4900`, `WT = 4900` | `0,1953` → **`0,2210`** | `401,4` → **`392,0`** | `4900,0` → `4900,0` *(Δ=0)* | `2,848` → **`2,872`** *(span 0,65 m)* | `0,194` | `281,2` | `16,1` | `30,4` | `65,4 %` |
| **`R3 — Schaake96`** (3) | `SMC(0–2 m)` seul | `WA = 4900`, `WT = 4900`, `ZWT = 2,5` | `0,2028` → **`0,2378`** | `412,7` → **`417,5`** | `4900,0` → `4900,0` *(Δ=0)* | `2,500` → `2,500` *(Δ=0)* | `0,204` | `295,1` | `12,7` | `17,6` | `58,1 %` |
| **`R4 — BATS`** (4) | `SMC(0–2 m)` seul | `WA = 4900`, `WT = 4900`, `ZWT = 2,5` | `0,1981` → **`0,2223`** | `405,3` → **`396,0`** | `4900,0` → `4900,0` *(Δ=0)* | `2,500` → `2,500` *(Δ=0)* | `0,181` | `268,9` | `32,1` | `25,5` | `44,3 %` |

**Observations physiques majeures sur `2005–2015` :**
1. **Ajustement rapide de la colonne de sol `0–2 m` (`SMC_L1` à `SMC_L4`) :** dès `2008` (4e année), les quatre couches de sol suivent étroitement la variabilité pluviométrique interannuelle (recharges marquées en années humides `2008–2010` et `2014`, vidanges synchrones en années sèches `2013` et `2015`). Les écarts entre schémas reflètent directement leur physique de drainage profond :
   - **`SIMGM` (`0,2393`) et `Schaake96` (`0,2378`)** maintiennent la couche 4 (`1–2 m`) nettement plus humide (`+0,016` à `+0,018 m³/m³`, soit `+21` à `+27 mm` de stock sol `0–2 m` fin `2015`) que **`SIMTOP` (`0,2210`) et `BATS` (`0,2223`)**, mais pour deux raisons opposées : la nappe libre active `WA` sous `SIMGM` contre le verrou de drainage `SLOPETYP=1 → SLOPE=0,10` sous `Schaake96`.
2. **Comportement distinct de la nappe libre `WA` sous `SIMGM` :** initialisée à `4 900 mm` (`ZWT = 2,5 m`), la nappe `WA` perd `-69,2 mm` dès 2005 (`Qsb = 70,8 mm`), puis se vide progressivement jusqu'à `4 787,8 mm` fin `2015` (`|ΔWA| = 0,8–2,5 mm/an` sur `2013–2015`), tandis que les états `WA`/`WT` sous `R2–R4` restent strictement gelés à `4 900,0 mm` (`max|ΔWA| = 0,0 mm`).
3. **Hiérarchie des flux déjà établie dès le spin-up :** `BATS` génère le plus fort ruissellement de surface (`Qs = 32,1 mm/an`, soit `2,5×` `SIMGM`/`Schaake96`) et la plus faible ET (`268,9 mm/an`), `SIMTOP` génère le plus fort drainage souterrain (`Qsb = 30,4 mm/an`), et `Schaake96` génère le plus faible écoulement total (`Qtot = 30,3 mm/an` vs `57,6 mm/an` pour `BATS` et `46,5 mm/an` pour `SIMTOP`).

### 2.2. Fermeture des bilans hydriques annuels en spin-up (`2006–2015`)

- **`R2_SIMTOP`, `R3_SCHAAKE96`, `R4_BATS` :** résidus médians absolus de fermeture par stocks instantanés de **`0,33`**, **`0,29`** et **`0,27 mm/an`** (`max ≤ 1,10 mm/an` en `2008`, soit `< 0,3 %` de `P`).
- **`R1_SIMGM` (`SPINUP_OPL`) :** résidus systématiquement plus élevés et négatifs de **`-1,27` à `-2,78 mm/an`** sur `2010–2015` (`-2,65 mm` en `2015`). Ce comportement est résolu de façon exacte en multi-year evaluation (§1.3 de `docs/multi-year evaluation report (archived in NoahMP_Morocco)`) : il provient de l'**arrondi IEEE-754 simple précision (`float32`) sur la variable `WA ≈ 4 800 mm`** (`half-ULP = 0,000244 mm/pas de 15 mn`), et non d'un défaut d'initialisation ou de restart.

---

## 3. Examen des trois portes scientifiques `PASS` et distinction « stabilité vs convergence prouvée »

### 3.1. Synthèse des trois portes (`SPINUP_GATE_SUMMARY.json`)

| Critère porte scientifique | `R2_SIMTOP` (`8479262`) | `R3_SCHAAKE96` (`8479279`) | `R4_BATS` (`8479296`) | Verdict |
| :--- | :---: | :---: | :---: | :---: |
| **Statut global (`status`)** | **`PASS`** | **`PASS`** | **`PASS`** | `3 / 3 PASS` |
| **Anomalies bloquantes (`issues`)** | `[]` *(0)* | `[]` *(0)* | `[]` *(0)* | Aucune |
| **Gel états fantômes `max|ΔWA|` (mm)** | `0,0` | `0,0` | `0,0` | Strictement vérifié |
| **Amplitude `ZWT` (`2005–2015`, m)** | `0,6516` *(diag. actif)* | `0,0` *(gelé)* | `0,0` *(gelé)* | Conforme au Fortran |
| **Résidu WB médian / max (`2006–2015`, mm/an)** | `0,33` / `1,10` | `0,29` / `1,09` | `0,27` / `0,94` | Fermeture `< 0,3 % P` |
| **Tendance `SMC_L4` (`2010–2015`, m³/m³/an)** | `-0,00179` | `-0,00118` | `-0,00070` | Très faible, pilotée par climat |
| **`SMC_L4` final `2016-01-01` (m³/m³)** | `0,22097` | `0,23784` | `0,22233` | Cohérent physiquement |
| **`LAI` final `2016-01-01` (m²/m²)** | `0,1940` | `0,2038` | `0,1805` | Cohérent hiver sec fin `2015` |

### 3.2. Nuance méthodologique obligatoire : stabilité interannuelle vs convergence prouvée vis-à-vis des conditions initiales

Une rigueur scientifique stricte impose de **ne pas sur-interpréter** ces 3 portes `PASS` :
1. **Ce qui est rigoureusement démontré :** sur un spin-up de **11 ans (`2005–2015`)** couvrant des années humides (`2008–2010`, `2014`) et sèches (`2005`, `2013`, `2015`), les trois schémas sans nappe libre active (`SIMTOP`, `Schaake96`, `BATS`) atteignent un **régime interannuel stable** piloté par le forçage climatique, sans dérive numérique ni artefact de bilan de masse. Les très légères pentes négatives de `SMC_L4` sur `2010–2015` (`-0,0007` à `-0,0018 m³/m³/an`) reflètent l'opposition climatique entre `2010` très humide (`442 mm`) et `2015` sec (`213 mm`), et non une dérive systématique du modèle.
2. **Ce qui n'est PAS formellement prouvé par un unique spin-up coldstart :** sans expérience jumelle à **conditions initiales contrastées** (par exemple un démarrage « sec » `SMC = 0,10` contre un démarrage « humide » `SMC = 0,35`, ou un bouclage répété d'une même séquence climatique), on ne dispose pas d'une **preuve mathématique d'oubli à 100 % des conditions initiales** (`|θ_sec(t) − θ_humide(t)| → 0`). Pour `R2–R4` (colonne limitée à `2 m`, temps de résidence `< 2–4 ans`), un spin-up de 11 ans est largement suffisant au sens physique standard des LSM ; en revanche, pour `R1_SIMGM` (réservoir libre `WA ≈ 4 800 mm`), une mémoire résiduelle lente de `WA` (quelques mm/an) peut subsister au-delà de 11 ans — raison pour laquelle la sensibilité aux conditions initiales est conservée en priorité `P2` dans `docs/targeted sensitivity report (archived in NoahMP_Morocco)`.

---

## 4. Continuité stricte entre spin-up (`2015`) et production (`2016`)

La vérification directe entre le restart final de spin-up (`LIS_RST_NOAHMP401_201601010000.d01.nc`) et la première sortie journalière de production (`2016-01-01`, `spinup_continuity_spinup_to_prod_2016.csv`) confirme une **continuité parfaite sans aucune discontinuité d'initialisation** pour les 4 schémas :

| Schéma | `SMC_L1` restart `2016-01-01` | `SMC_L1` jour 1 (`2016-01-01`) | `SMC_L4` restart `2016-01-01` | `SMC_L4` jour 1 (`2016-01-01`) | `ΔSMC_L4` (1 jour) | `WA` restart (mm) | `ZWT` restart (m) |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| **`SIMGM`** | `0,14618` | `0,14573` | `0,23934` | `0,23932` | `-2,4 × 10⁻⁵` | `4787,84` | `3,0608` |
| **`SIMTOP`** | `0,13868` | `0,13822` | `0,22097` | `0,22094` | `-2,9 × 10⁻⁵` | `4900,00` | `2,8721` |
| **`Schaake96`** | `0,14691` | `0,14645` | `0,23784` | `0,23781` | `-3,1 × 10⁻⁵` | `4900,00` | `2,5000` |
| **`BATS`** | `0,14021` | `0,13975` | `0,22233` | `0,22230` | `-2,5 × 10⁻⁵` | `4900,00` | `2,5000` |

Les variations infimes (`-2,4` à `-3,1 × 10⁻⁵ m³/m³` sur `SMC_L4` en 24 h) correspondent exactement à 1 journée de drainage hivernal normal sans pluie ; aucun saut numérique n'existe entre spin-up et production.

---

## 5. Audit du remappage conservatif `2015–2020` (`Job 8479372`)

Le fichier `experiments/NorthMor/spinup_and_reference_runs/tables/spinup_remap_audit_2015_2020.csv` confirme pour les 4 schémas sur toutes les années `2015–2020` (+ `2021-01-01`) :
- **`0` flux négatif** sur l'ensemble des `~8 764` fichiers remappés (`4 schémas × 2 191 j`).
- **Ratio `Qtot_dst / Qtot_src = 1,0064–1,0123`** (écart constant de `+0,7 %` à `+1,2 %` lié uniquement à la troncature géométrique d'une ligne et d'une colonne de bordure entre la grille LSM `121×181` et la grille HyMAP `120×180`, identique à l'historique).
- Les 8 routages (`4 × HyMAP-2 linres=0` et `4 × HyMAP-3 kinematic FP1`) partagent désormais exactement le **même protocole de mise en régime hydraulique (`coldstart 2015-01-01`, 2015 exclu de l'évaluation, 2016–2020 évalué)** et le **même LDT original intact** (`lis_input_corrigee.d01.nc`).
