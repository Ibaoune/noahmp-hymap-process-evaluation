# Politique de confidentialité des données hydrométriques ABH

**Portée :** Projet `NoahMP_Morocco` (Agences de Bassin Hydraulique — ABH Bouregreg & Chaouia, ABH Sebou).  
**Date :** 7 décembre 2026 *(établie à la clôture technique `full process evaluation`, avant réorganisation ultérieure du dépôt)*.

---

## 1. Principe directeur

Les séries hydrométriques observées fournies par les ABH (journalières, mensuelles, brutes ou nettoyées) **ne sont pas redistribuables sans autorisation écrite explicite des ABH**. Elles restent stockées **exclusivement sur le HPC** (hors Git public et hors archives partageables).

---

## 2. Classification des données et règles de versionnement

| Classe | Contenu | Git public | Archive partageable (ZIP) | Stockage HPC / Archive `INTERNAL` |
| :--- | :--- | :---: | :---: | :---: |
| **Classe A — Strictement restreint** | Séries brutes ou nettoyées (`/data/streamflow_data/`, `/data/streamflow_clean/`, `obs_daily.csv`, `obs_monthly.csv`, tout CSV contenant `q_obs_m3s` / `Qobs` journalier ou mensuel) | **Interdit** | **Interdit** | Autorisé (accès restreint) |
| **Classe B — Dérivés internes reconstructibles** | Tables événementielles (`Qobs_peak`, `Date_pic_obs`, `Vobs_Mm3`), segments de tarissement (`q_start_obs`, `q_end_obs`, `tau_obs_d`), courbes FDC (`Qobs_m3s`), tables stationnelles/annuelles exposant `Qobs_mean`, `Q95_obs`, `obs_days_*`, seuils observés **ou toute paire algébriquement inversible** *(ex. `Qsim_mean` + `PBIAS_pct`, `Qsim_peak` + `Err_peak_pct`)* | **Interdit** *(sauf autorisation ABH explicite)* | **Interdit** *(séparé dans `*_INTERNAL.zip`)* | Autorisé (`02_tables/internal_abh_restricted/`) |
| **Classe C — Métriques agrégées & modèle partageables** | Flux et états simulés (`P`, `ET`, `Qs`, `Qsb`, `SM1–SM4`, `LAI`, bilans, restarts audités), scores sans dimension (`KGE`, `NSE`, `r`, `PBIAS_pct` **seul**, `MAE_JJAS`, ratios/erreurs médians, `%` de récessions admissibles/monotones), scripts, configurations, figures de métriques agrégées | **Autorisé** | **Autorisé** | Autorisé |

*Règle anti-reconstruction croisée :* avant toute publication ou ajout Git, vérifier qu’aucune **combinaison de deux fichiers distincts** ne permet de recalculer `Qobs = Qsim / (1 + PBIAS/100)` ou `Qobs_peak = Qsim_peak / (1 + Err_peak/100)`.

*Figures :*
- Autorisées : figures de flux simulés, bilans, barres de scores agrégés et comptages (`F_sensitivity_01..06`, `F05`, `F06`, `F08`, `F11`, `F12`, `FS05`).
- À traiter comme livrables de publication (hors Git public par défaut en vectoriel haute résolution contenant des points bruts) : hydrogrammes observés et courbes FDC (`F07`, `F09`, anciens PDF pré-routing configuration).

*Rapports Markdown :* limiter les valeurs observées citées en texte aux moyennes pluriannuelles/saisonnières agrégées strictement nécessaires à l’interprétation scientifique (non inversibles en séries ou événements).

---

## 3. Règles techniques pour la future réorganisation du dépôt

1. **Séparation physique systématique des sorties** dans chaque expérience :
   - `tables/shareable/` → Classe C uniquement (versionnable dans Git et empaquetable dans les ZIP publics).
   - `tables/internal_abh/` → Classes A & B (ajout global recommandé dans `.gitignore` lors de la réorganisation : `**/internal_abh/`).
2. **Zéro `git add` de répertoires entiers de tables ou `git add -A`** : ajouter uniquement des listes explicites de fichiers validés.
3. **Contrôle automatisé à l’empaquetage** (modèle : `verify_zip_and_manifest()` dans `experiments/NorthMor/sensitivity/18_sensitivity_summary_figures.py`) :
   - rejet automatique des extensions binaires/données brutes (`.nc`, `.nc4`, `.bin`, `.rst`, `.xlsx`, etc.) ;
   - rejet des colonnes ABH interdites et des paires `(Qsim, PBIAS/Err)` dans les archives partageables ;
   - unicité stricte des chemins et vérification complète SHA-256 (`64` hex) de `MANIFEST.csv`.
4. **Visibilité Git et traçabilité :**
   - maintenir le dépôt en **privé** tant que des commits historiques contenant des données de Classe A/B restent présents ;
   - avant toute ouverture publique définitive, exécuter une purge d’historique dédiée (ex. `git filter-repo`, décision explicite du responsable de projet) sur les commits exposant les `20` tables `multi-year synthesis` (`ec16171`, `8997eb3`, `d1ec8d2`) et les `17` anciens CSV pré-routing configuration (`bc4846e`, `1f429db`, `b9d4679`, `f2a99d2`, `d4f26e5`) ;
   - ne **jamais** effacer physiquement les tables sur le HPC : utiliser uniquement `git rm --cached` pour les retirer de l’index Git.

---

## 4. Inventaire de référence protégé dans `.gitignore` (`37` fichiers)

- **Lot `multi-year synthesis` / `targeted sensitivity experiments` (`20` tables)** : déjà dé-suivies dans `1a64b88`, listées dans `.gitignore` (`L89–L111`). Commits historiques poussés : `ec16171` (`7`), `8997eb3` (`8`), `d1ec8d2` (`5`).
- **Lot historique pré-routing configuration (`17` CSV)** : listés dans `.gitignore` (`L113–L135`). Commits historiques poussés : `bc4846e` (`11`), `1f429db` (`1`), `b9d4679` (`2`), `f2a99d2` (`2`), `d4f26e5` (`1`). Inclut `2` séries journalières critiques (`streamflow_all_stations_2018.csv`, `lalla_chafia_fluxes_2016_2020.csv`), `3` tables de crues, `9` tables de statistiques observées et `3` tables de métadonnées/effectifs (par précaution).
- **Mention manuscrit (*Data Availability Statement*) :** indiquer que les séries hydrométriques ABH sont soumises à restriction d’accès et doivent être demandées directement aux Agences de Bassin Hydraulique concernées ; seuls le code, les configurations et les scores agrégés sont mis à disposition.
