# multi-criteria Pareto selection — Sélection multicritère finale (2016–2020, 4 schémas × 2 routeurs harmonisés)

**Date :** 5 décembre 2026  
**Branche Git :** `main` (tag `hydro-eval-sims-v1`) *(aucune simulation nouvelle ; post-traitement des sorties multi-year spin-up and reference runs)*  
**Statut :** **`TERMINÉE ET CONSOLIDÉE (RÉVISION FINALE — PÉRIODES STRICTEMENT APPARIÉES)`** — sélection fondée exclusivement sur `2016–2020`, sans score pondéré ni vainqueur universel forcé.

Sources :
- `experiments/NorthMor/process_metrics/tables/multicriteria_rev_matrix_period_matched.csv` *(tous critères strictement appariés par période)*
- `experiments/NorthMor/process_metrics/tables/multicriteria_rev_pareto_robustness_matched.csv` *(56 combinaisons = 2 routeurs × 4 périodes × 7 jeux de critères, dont analogue 32 combinaisons)*
- `experiments/NorthMor/multicriteria/tables/multicriteria_final_matrix_2016_2020.csv` & `multicriteria_final_pareto_2016_2020.csv` *(tables initiales Job `8479547` préservées intactes)*
- Figure révisée : **`F11_multicriteria_pareto_2016_2020`**

---

## 1. Matrice finale 2016–2020 et critères effectivement utilisés

| Routeur | Schéma | KGE Bouregreg | \|PBIAS\| Brg (%) | MAE JJAS (m³/s) | KGE Haut-Sebou (4 st.) | \|Biais ET\| Brg cumul (%) | r SMAP cons. | r GRACE 2D (`land`) | Ajust. exp. adm. (%) | Statut récess. (`50 %`) | \|log10 τ\| *(si 2/2)* |
| :--- | :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| HyMAP-2-L0 | SIMGM | 0,052 | 23,6 | 2,369 | −0,270 | 5,01 | 0,8543 | **0,691** | 52,1 | `reproduit_1of2` | `non_reproduit` *(LC)* |
| HyMAP-2-L0 | **SIMTOP** | **0,345** | **19,2** | 1,800 | 0,095 | 3,53 | 0,8556 | 0,674 | 69,9 | `reproduit_2of2` | 0,504 |
| HyMAP-2-L0 | **Schaake96** | 0,285 | 34,4 | **0,920** | −0,131 | 6,14 | 0,8538 | 0,644 | **72,2** | `reproduit_2of2` | 0,357 |
| HyMAP-2-L0 | **BATS** | 0,339 | 33,5 | 1,600 | **0,291** | **2,39** | **0,8560** | 0,603 | 67,2 | `reproduit_2of2` | **0,262** |
| HyMAP-3-FP1 | SIMGM | −0,180 | 23,6 | 2,496 | −0,258 | 5,01 | 0,8543 | **0,691** | 26,5 | `non_reproduit_0of2` | `non_reproduit` |
| HyMAP-3-FP1 | SIMTOP | 0,046 | **19,3** | 2,277 | 0,088 | 3,53 | 0,8556 | 0,674 | 35,6 | `non_reproduit_0of2` | `non_reproduit` |
| HyMAP-3-FP1 | Schaake96 | 0,051 | 34,0 | **1,028** | −0,100 | 6,14 | 0,8538 | 0,644 | **47,9** | `reproduit_1of2` *(SJ=50,0%)* | `non_reproduit` *(LC)* |
| HyMAP-3-FP1 | BATS | **0,127** | 33,6 | 2,023 | **0,294** | **2,39** | **0,8560** | 0,603 | 43,3 | `non_reproduit_0of2` | `non_reproduit` |

**Lecture des critères (séparation taux vs `τ`, et `NA` ≠ échec) :**
- Les critères **ET, SMAP et GRACE** sont **indépendants du routeur** (avec stockage fluvial HyMAP ajouté, `|Δr_GRACE| ≤ 0,003`). `SMAP` est quasi invariant entre schémas (`0,8538–0,8560`).
- Le **taux d'ajustements exponentiels admissibles** (`Rec_repro_rate_pct` : `R² ≥ 0,80`, `pente < −10⁻⁴`, `τ ≤ 200 j` ; pouvant comporter des remontées ponctuelles) et l'**erreur de constante de tarissement** (`|log10(τ_sim/τ_obs)|`, exigée sur `2/2` stations `≥ 50 %`) sont **strictement séparés**. Le contrôle indépendant avec monotonie stricte supplémentaire confirme l'avantage relatif de `Schaake96` (`55,9 %` LC / `65,4 %` SJ sous `HyMAP-2-L0`, seul `≥ 50 %` aux deux stations).
- **`NA` véritable ≠ `non_reproduit` :** `Pont de Mdez` et `Ait Khabbach` en `2020` sont réellement `NA` (pas d'observation, exclus des moyennes) ; `GRACE` en `2018` seule est signalé petit échantillon (`n = 5` mois). À l'inverse, l'absence de `|log10 τ|` sous `HyMAP-3-FP1` (et pour `SIMGM` à LC) correspond à un **échec de reproduction (`< 50 %`)**, explicitement traité comme inférieur à un schéma reproduit dans `With_Rec_Tau_2of2`.

## 2. Front de Pareto officiel (Job `8479547`)

| Routeur | Non dominés | SIMGM dominé par | Avec récessions |
| :--- | :--- | :--- | :--- |
| HyMAP-2-L0 | **SIMTOP, Schaake96, BATS** | **SIMTOP seul** | identique |
| HyMAP-3-FP1 | **SIMTOP, Schaake96, BATS** | **SIMTOP seul** | identique |

Contrairement à 2018, **BATS ne domine plus SIMGM** sur 2016–2020 : son \|PBIAS\| 5 ans (33,5 %) est plus élevé que celui de SIMGM (23,6 %). Ce dernier chiffre est toutefois artificiellement bas, par compensation entre la sous-estimation de 2018 et la surestimation de 2019–2020 (voir §4).

## 3. Robustesse temporelle strictement appariée (`56` et `32` combinaisons, `multicriteria_rev_pareto_robustness_matched.csv`)

Tous les critères (`KGE`, `|PBIAS|`, `MAE_JJAS`, `KGE_seb`, `|ET_brg|` cumulé, `SMAP_r`, `GRACE_r`, taux de récessions et `|log10 τ|`) sont recalculés sur **la même période** (`ALL_2016_2020`, `No2018_4yrs`, `DryYrs_17_19_20`, `WetYr_2018`).

| Période | Routeur | `Core_3` *(sans JJAS)* | `Core_Hydro_4` | `+ ET/SMAP` | `+ GRACE` | `Bouregreg_3` | `+ Taux récess.` | `+ \|log10 τ\| (2/2)` |
| :--- | :--- | :--- | :--- | :--- | :--- | :--- | :--- | :--- |
| **2016–2020** | HyMAP-2-L0 | SIMTOP, BATS | SIMTOP, SCH, BATS | SIMTOP, SCH, BATS | 4 schémas | SIMTOP, SCH, BATS | SIMTOP, SCH, BATS | SIMTOP, SCH, BATS |
| **2016–2020** | HyMAP-3-FP1 | SIMTOP, BATS | SIMTOP, SCH, BATS | SIMTOP, SCH, BATS | 4 schémas | SIMTOP, SCH, BATS | SIMTOP, SCH, BATS | SIMTOP, SCH, BATS* |
| **Hors 2018** | HyMAP-2-L0 | **SIMGM, SCH, BATS** | **SIMGM, SCH, BATS** | **4 schémas** | **4 schémas** | **SIMGM, SCH, BATS** | **SIMGM, SCH, BATS** | **SIMGM, SCH, BATS** |
| **Hors 2018** | HyMAP-3-FP1 | **SIMGM, SCH, BATS** | **SIMGM, SCH, BATS** | **4 schémas** | **4 schémas** | **SIMGM, SCH, BATS** | **SIMGM, SCH, BATS** | **SIMGM, SCH, BATS*** |
| **Années sèches** | HyMAP-2-L0 | SIMTOP, SCH, BATS | SIMTOP, SCH, BATS | 4 schémas | 4 schémas | **SCH, BATS** | SIMTOP, SCH, BATS | SIMTOP, SCH, BATS |
| **Années sèches** | HyMAP-3-FP1 | SIMGM, SCH, BATS | SIMGM, SCH, BATS | 4 schémas | 4 schémas | SIMGM, SCH, BATS | SIMGM, SCH, BATS | SIMGM, SCH, BATS* |
| **2018 seule** | HyMAP-2-L0 | SIMTOP, BATS | SIMTOP, SCH, BATS | SIMTOP, SCH, BATS | 4 sch. *(n=5)* | SIMTOP, SCH | SIMTOP, SCH, BATS | SIMTOP, SCH, BATS |
| **2018 seule** | HyMAP-3-FP1 | SIMTOP, SCH, BATS | SIMTOP, SCH, BATS | SIMTOP, SCH, BATS | 4 sch. *(n=5)* | SIMTOP, SCH, BATS | SIMTOP, SCH, BATS | SIMTOP, SCH, BATS |

*\*Tous les schémas sont `non_reproduit_0of2` ou `1of2` → critère `τ (2/2)` en échec commun.*

**Comptages de non-dominance *(comptages de sensibilité, et NON probabilités de supériorité)*** :
- **Analogue `32` combinaisons** (`Core_Hydro_4`, `+ ET/SMAP`, `Bouregreg_3`, `+ Taux récess.`) : **`Schaake96` `32/32`**, **`BATS` `31/32`**, **`SIMTOP` `22/32`**, **`SIMGM` `13/32`**.
- **Matrice complète `56` combinaisons** (`7` jeux × `4` périodes × `2` routeurs) : **`BATS` `55/56`**, **`Schaake96` `53/56`**, **`SIMTOP` `40/56`**, **`SIMGM` `27/56`**. **Hors `2` combinaisons `GRACE 2018` (`n = 5` mois seulement, fronts à 4 schémas) :** **`BATS` `53/54`**, **`Schaake96` `51/54`**, **`SIMTOP` `38/54`**, **`SIMGM` `25/54`** — aucune conclusion de Pareto n'est modifiée. *(Ces comptes dépendent directement du choix des jeux de critères et ne doivent jamais être interprétés comme des probabilités bayésiennes ou fréquentistes.)*

**Vérification cruciale — hors `2018` (`No2018_4yrs`, `HyMAP-2-L0`), tous critères strictement appariés :**

| Hors 2018 (`HyMAP-2-L0`) | KGE Brg | \|PBIAS\| Brg | MAE JJAS *(4 étés)* | KGE Sebou | Récess. (%) | \|log10 τ\| | \|ET\| Brg *(dom.)* | r SMAP cons. | r GRACE 2D |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| `SIMGM` | −0,009 | **26,0 %** | 1,736 | −0,262 | 52,0 | `non_rep.` | 2,00 % *(12,19 %)* | 0,8263 | **0,685** |
| `SIMTOP` | 0,129 | 43,7 % | 1,587 | 0,123 | 65,2 | 0,502 | 6,00 % *(4,89 %)* | **0,8275** | 0,672 |
| `Schaake96` | 0,049 | 38,6 % | **0,718** | −0,157 | **70,4** | 0,347 | **1,66 %** *(10,43 %)* | 0,8263 | 0,640 |
| **`BATS`** | **0,282** | 42,6 % | 1,175 | **0,147** | 65,2 | **0,258** | 7,44 % *(**2,97 %**)* | 0,8273 | 0,600 |

- **En hydrométrie et récessions (`5/5` jeux de critères, sous `HyMAP-2-L0` et `HyMAP-3-FP1`) :** la dominance stricte de **`BATS` sur `SIMTOP` hors `2018` est pleinement confirmée** après appariement de `MAE_JJAS` (`1,175 < 1,587 m³/s` sous `HyMAP-2-L0` ; `1,448 < 1,907` sous `HyMAP-3-FP1`) et des récessions.
- **Avec critères multivariables appariés (`+ ET/SMAP` et `+ GRACE`) :** **`BATS` ne domine PLUS `SIMTOP` hors `2018`** car `SIMTOP` obtient un biais cumulé ET légèrement plus faible sur le Bouregreg (`6,00 %` vs `7,44 %`, bien que `BATS` reste meilleur sur le domaine : `2,97 %` vs `4,89 %`), un `r_SMAP` quasi égal (`0,8275` vs `0,8273`, `+0,0002`) et un meilleur `r_GRACE` (`0,672` vs `0,600`). En `2018` seule (`Bouregreg_3`, `HyMAP-2-L0`), `BATS` est à son tour dominé par **`SIMTOP` et `Schaake96`** (`MAE_JJAS 2018` : `3,302` vs `2,654` et `1,731 m³/s`). `SIMGM` revient sur le front hors `2018` uniquement grâce à un `|PBIAS|` abaissé par compensation interannuelle d'erreurs.

**Robustesse par bassin et par année (KGE annuel journalier, HyMAP-2-L0) :**

| Année | Meilleur KGE à Lalla Chafia | Meilleur KGE à Sidi Jabeur |
| :--- | :--- | :--- |
| 2016 (intermédiaire) | BATS (0,443) | BATS (0,347) |
| 2017 (sec) | SIMTOP (0,193) | BATS (0,321) |
| 2018 (humide) | SIMTOP (0,589) ≈ Schaake96 (0,574) | BATS (0,466) |
| 2019 (sec) | Schaake96 (0,317) | BATS (0,110) |
| 2020 (sec) | Schaake96 (0,403) | BATS (0,199) |

- **Sidi Jabeur : BATS 5 ans sur 5.**
- **Lalla Chafia : Schaake96 sur les années sèches 2019–2020** (PBIAS −26 % et +0,6 % ; seul schéma à KGE positif en 2020), SIMTOP en 2017–2018.
- **Haut-Sebou : BATS** (KGE 0,291 ; Azzaba 0,290, Pont de Mdez 0,448, Ain Timedrine 0,295).

**Robustesse par processus :** crues et années sèches agrégées → BATS ; étiages JJAS, ajustements exponentiels admissibles (et monotonie stricte) et stabilité volumique LC → Schaake96 ; bilan volumique 5 ans → SIMTOP ; corrélation et amplitude GRACE 2D → SIMGM (0,691), puis SIMTOP (0,674).

**Limites résiduelles :** le Haut-Sebou est évalué au pas mensuel uniquement (4 stations cœur dont une à 44 mois) ; `GRACE` ne dispose que de `5` mois en `2018` (`43` sur 5 ans, `8` mascons `3°×3°`) ; aucun jeu de critères ne permet de trancher en faveur d'un vainqueur universel sans pondération subjective.

## 4. Quatre rôles scientifiques conservés (sans vainqueur universel forcé)

| Rôle scientifique | Schéma | Justification issue des données `2016–2020` | Défaut / réserve connue |
| :--- | :--- | :--- | :--- |
| **Crues, ET (5 ans) & Haut-Sebou** | **BATS** (`opt_run=4`) | Comptages Pareto `31/32` (`55/56`) ; domine `SIMTOP` hors `2018` en hydrométrie ; meilleur KGE Sidi Jabeur (`5/5` ans), Haut-Sebou (`0,291`), crues (`ratio 0,578`), ET GLEAM domaine (`+5,4 %` cumulé) | Surestime Lalla Chafia (`+66,2 %`, `+89,1 %` sec) ; ne domine pas `SIMTOP` hors `2018` si `ET_brg/SMAP/GRACE` inclus ; `GRACE r = 0,603` |
| **Étiages JJAS & récessions** | **Schaake96** (`opt_run=3`) | Comptages Pareto `32/32` (`53/56`) ; meilleurs étiages JJAS (`0,920 m³/s` ; `0,718` hors `2018`), récessions (`72,2 %`, seul `≥ 70 %` aux 2 st.) et stabilité sèche LC (`−17,8 %`) | Sous-estime Sidi Jabeur (`−53,1 %`) et Haut-Sebou (`−76,1 %`) ; facteur `SLOPE=0,10` codé en dur (part causale à isoler en `P1`) |
| **Compromis volumique (5 ans)** | **SIMTOP** (`opt_run=2`) | Meilleur `|PBIAS|` 5 ans (`19,2 %`), meilleur `KGE_all` 5 ans (`0,345`), seul à dominer `SIMGM` sur `2016–2020` (`22/32` ; `40/56`) | Avantage concentré sur `2018` ; dominé par `BATS` hors `2018` en hydrométrie ; `+83,8 %` à LC en années sèches |
| **Référence historique DA SMAP** | **SIMGM** (`opt_run=1`) | Continuité avec `DA_cdf_noirr_2016_2020` ; meilleur `r` GRACE 2D (`0,691`, `std_ratio = 0,946`) (`13/32` ; `27/56`) | Drainage estival excessif (`+431 %` JJAS LC), compensation interannuelle, résidu bilan `−1,9 à −5,9 mm/an` *(hypothèse `float32 WA`)* |

**Niveau de confiance :** **moyen**. Aucun schéma unique ne satisfait simultanément les volumes de Lalla Chafia, les étiages et le Haut-Sebou ; les quatre rôles scientifiques sont donc conservés explicitement (aucun vainqueur universel n'est forcé).

**Routeur :** HyMAP-2 `linres=0` reste la référence hydrométrique provisoire (`7/8` couples récessions `≥ 50 %`). Sous HyMAP-3 FP1 (LDT global original), le front 5 ans est identique, mais seulement `1/8` couple atteint `50 %` (`Schaake96 SJ = 50,0 %`, `0/8` à `≥ 60 %`) ; HyMAP-3 FP1 reste la référence technique comparative.
