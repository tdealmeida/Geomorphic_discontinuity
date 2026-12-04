# Continuity or Discontinuity in Longitudinal Organization of Channel Planforms : Insight from the French Metropolitan Network

## Présentation du projet

Ce dépôt rassemble les scripts R développés pour caractériser les discontinuités géomorphologiques le long du réseau hydrographique, identifier les transitions entre styles morphologiques et étudier leur association avec différents facteurs susceptibles de contrôler ou d'expliquer ces transitions.

Le workflow combine des données spatiales et des métriques morphologiques et hydrologiques à l'échelle de tronçons élémentaires (DGO) et de tronçons homogènes. Il permet de :

- identifier les transitions entre styles successifs ;
- quantifier l'intensité de transition entre chaque changement de style ;
- mesurer la proximité de ces transitions avec différents facteurs (drivers) ;
- comparer les distances observées à des distributions obtenues par simulations aléatoires ;
- évaluer la significativité des associations entre drivers ;
- extraire les transitions significatives pour leur analyse spatiale et leur cartographie.

Les scripts constituent un workflow de recherche. Plusieurs étapes dépendent d'objets intermédiaires produits par les scripts précédents et de données qui ne sont pas nécessairement incluses dans le dépôt.

------------------------------------------------------------------------

## 1. Organisation générale du workflow

Le workflow peut être divisé en quatre grands ensembles :

1.  **Préparation et caractérisation des données** : importation et préparation des données (drivers, etc.)
2.  **Identification et caractérisation des discontinuités** : construction des transitions entre styles, analyse discriminante et calcul des distances aux facteurs.
3.  **Analyse statistique des facteurs de contrôle** : simulations, calcul des p-values, analyse des chevauchements et extraction des transitions significatives.

Les scripts doivent être exécutés dans un ordre cohérent avec ces dépendances. Les scripts d'analyse des drivers ne sont pas autonomes : ils utilisent notamment les transitions morphologiques et les couches de points préparées en amont.

------------------------------------------------------------------------

## 2. Description des scripts

Les noms ci-dessous correspondent aux fichiers annotés présents dans le dépôt. Certains scripts représentent des étapes amont nécessaires à l'analyse des discontinuités ; les derniers scripts se concentrent plus directement sur les transitions et leurs facteurs associés.

### 2.1 Préparation des données et des facteurs susceptibles d'être associés aux discontinuités

| Script | Rôle |
|------------------------------------|------------------------------------|
| `Data_acquisition.R` | Prépare plusieurs catégories de points susceptibles de marquer des discontinuités : ouvrages ROE, confluences et ruptures détectées dans la pente du talweg, le corridor riverain et la largeur du fond de vallée. |
| `Discontinuities_planforms.R` | Calcule et assemble les métriques morphologiques et hydrologiques à l'échelle des styles fluviaux; les tronçons homogènes successifs avec le même style fluvial sont agrégés. |
| `strength_boundaries.R` | Réalise une analyse discriminante linéaire (LDA) à partir des variables morphologiques, puis calcule les distances dans l'espace discriminant : distance aux centroïdes de classe, distance entre points successifs et distance entre centroïdes successifs. |

Les principaux facteurs considérés dans les scripts sont :

- **ROE** : ouvrages référencés dans la base de données ROE ;
- **confluences** : points de confluence du réseau hydrographique ;
- **VB (valley bottom)** : points associés aux ruptures de largeur du fond de vallée.

### 2.2 Simulations, significativité et chevauchement entre drivers

| Script | Rôle |
|------------------------------------|------------------------------------|
| `distance_to_drivers.R` | Calcule la distance entre chaque points de transitions avec chaque drivers. |
| `Random_simulations.R` | Compare les distances observées entre transitions et drivers à des distances obtenues en simulant des positions aléatoires le long des axes. Calcule des p-values à différentes échelles et des ratios de proximité. |
| `drivers_analysis.R` | Extrait les transitions significatives pour les confluences et le fond de vallée, regroupe certaines classes morphologiques, sélectionne des relations amont-aval ciblées et exporte les géométries sous forme de points terminaux. |
| `table.R` & `graphical.R` | Tableaux et graphiques développés pour l'article |

------------------------------------------------------------------------

## 3. Logique de l'analyse des discontinuités

### 3.1 Définition des transitions morphologiques

Les transitions sont construites à partir des styles successifs le long d'un même axe hydrographique. Les styles sont ordonnés selon leur mesure longitudinale (`measure`) et une transition est identifiée lorsque la classe morphologique change entre deux styles successifs.

Les objets utilisés dans les scripts portent notamment les informations suivantes :

- `axis` : identifiant de l'axe hydrographique ;
- `ID_styles` : identifiant du style morphologique ;
- `prediction` : classe morphologique du style courant ;
- `prediction_aval` : classe morphologique du style suivant ;
- `measure` : position longitudinale de la transition ;
- `step_AC`, `step_sin`, `step_VB` et leurs variantes relatives : variations de métriques entre styles ;
- `conf_simple` et `conf_simple_aval` : catégories de confinement des styles successifs.

Les transitions sont notamment stockées dans l'objet `Discon_final` et peuvent être associées à leur géométrie pour les analyses spatiales.

### 3.2 Localisation des facteurs

Les points associés aux facteurs sont préparés séparément. Les positions longitudinales des facteurs sont comparées aux positions des transitions sur un même axe.

Les distances sont calculées en tenant compte du sens amont-aval défini par les mesures longitudinales et d'une tolérance maximale pour certaines recherches. Les conventions de sens doivent être vérifiées entre les fonctions de calcul, car elles dépendent de l'orientation de `measure` sur les axes.

### 3.3 Comparaison avec des positions aléatoires

Les simulations génèrent des positions aléatoires le long des axes afin de constituer une distribution de référence des distances aux drivers. Les distances observées sont ensuite comparées à cette distribution.

Dans la version annotée du script de simulation, les paramètres généraux indiqués sont :

- `nsim = 1000` simulations ;
- `tol = 600` pour la tolérance longitudinale utilisée dans les recherches de proximité.

Les résultats comprennent notamment des p-values par point et par driver, des p-values globales, des ratios entre proportions observées et simulées et des graphiques de comparaison.

### 3.4 Significativité

Le script d'analyse des chevauchements utilise un seuil de significativité de **p-value \< 0,1**. Il permet de distinguer :

- les transitions significatives pour un seul driver ;
- les transitions significatives pour plusieurs drivers ;
- les combinaisons de drivers qui partagent des transitions significatives.

## 4. Données d'entrée et objets nécessaires

Les données exactes dépendent des scripts exécutés. Les principales sources et objets mentionnés dans le workflow sont :

| Donnée ou objet | Utilisation |
|------------------------------------|------------------------------------|
| `Data` / `metrique` | Données élémentaires et métriques hydro-géomorphologiques préparées pour la détection des ruptures. |
| `TGH_conf.gpkg` / `TGH` | Segments hydro-géomorphologiques et attributs associés. |
| `ALL_SUBDATA` | Unités élémentaires affectées aux segments et utilisées pour reconstruire les géométries et les transitions. |
| `roe` | Points des ouvrages ROE. |
| `confluence` | Points de confluence préparés pour l'analyse. |
| `vb` | Points associés aux ruptures de largeur du fond de vallée. |

## 6. Principales sorties

Les sorties varient selon les blocs activés. Les fichiers ci-dessous sont les principaux GeoPackages et objets mentionnés dans les scripts.

### 6.1 Segmentation et styles morphologiques

- `Data_points` : points de rupture issus de la segmentation ;
- `ALL_SUBDATA` : unités élémentaires associées aux segments ;
- `TGH` : synthèse des segments hydro-géomorphologiques ;
- `TGH_ID` : segments enrichis avec leurs identifiants et métriques complémentaires ;
- `resultat_seg.gpkg` : segments élémentaires associés à un identifiant de style ;
- `resultat_style.gpkg` : styles agrégés et indicateurs moyens ;
- `DGO_transition.gpkg` : unités DGO enrichies avec les informations des styles ;
- `transition_style.gpkg` : points de transition entre styles successifs ;
- `resultat_style_carte.gpkg` : couche préparée pour la cartographie.

### 6.2 Facteurs et points de rupture

Selon les traitements activés :

- `ruptures_roe.gpkg` : points associés aux ouvrages ROE ;
- `confluence_final.gpkg` : confluences dédoublonnées ;
- `confluence_shifted.gpkg` : confluences repositionnées le long des axes ;
- `ruptures_confluence.gpkg` : points de rupture associés aux confluences ;
- `ruptures_pente.gpkg` : ruptures détectées dans la pente du talweg ;
- `ruptures_urbain.gpkg` : ruptures détectées dans le pourcentage de corridor riverain ;
- `ruptures_vb.gpkg` : ruptures associées à la largeur du fond de vallée.

### 6.3 Distances, simulations et significativité

Les objets intermédiaires comprennent notamment :

- `resultat_distances_lda` et `resultat_distances_lda_3d` : distances calculées dans l'espace discriminant ;
- `centroids_all` et `centroids_3d` : coordonnées des centroïdes ;
- `Discon_final` : transitions enrichies avec les distances aux facteurs ;
- `simulation_resultats` : distances observées et simulées ;
- `p_points`, `p_globales_points`, `p_transitions` et `p_globales` : résultats statistiques ;
- `ratio_transitions`, `ratio_global_drivers` et `ratio_global_seuils` : ratios de proximité observés et simulés ;
- tableaux de synthèse des transitions significatives et des chevauchements entre drivers.

### 6.4 Sélections finales

Le script de sélection des transitions significatives produit notamment :

- `confluence_final_geom.gpkg` : transitions significatives associées aux confluences ;
- `vb_final_geom.gpkg` : transitions significatives associées au fond de vallée ;
- `confluence_final_geom_significatif.gpkg` : points terminaux correspondant à des relations morphologiques sélectionnées.

Les noms de fichiers sont ceux utilisés dans les scripts actuels. Certains exports réutilisent un même nom avec `delete_layer = TRUE` : le dernier export exécuté peut donc remplacer une sortie précédente.
