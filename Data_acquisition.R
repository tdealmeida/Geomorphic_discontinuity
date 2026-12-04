# -----------------------------------------------------------------------------
# Acquisition et préparation de points de rupture hydro-géomorphologiques
# -----------------------------------------------------------------------------
# DONNÉES ET OBJETS EN ENTRÉE.
# - ALL_SUBDATA.gpkg : couche des DGO avec leurs attributs morphologiques.
# - Base de données mapd'o pour accèder aux données ROE 
# - confluence.gpkg : points de confluence à traiter.
# - network_axis.gpkg : réseau hydrographique et axes associés.
# - surface_drainee.csv : surfaces drainées associées aux axes.
# - confluence_measure_50m.gpkg : confluences avec leur mesure longitudinale,
#   utilisées pour produire les points de rupture de confluence.
#
# DONNÉES PRODUITES EN SORTIE
# - ruptures_roe.gpkg : points des ouvrages ROE avec leurs attributs utiles.
# - ruptures_confluence.gpkg : points de confluence avec leur mesure
#   longitudinale ajustée.
# - ruptures_vb.gpkg : points associés aux ruptures détectées dans la largeur
#   du fond de vallée.
#
# Ce script prépare plusieurs types de points susceptibles de marquer des
# discontinuités le long du réseau hydrographique. Il importe les ouvrages
# référencés dans la base ROE et les confluences, puis détecte des changements
# longitudinaux à partir de variables telles que la pente du talweg, le
# pourcentage de corridor riverain et la largeur du fond de vallée.
#
# Les ruptures statistiques sont détectées séparément pour chaque axe à l'aide
# de fonctions PELT définies dans un autre module. Les indices obtenus sont
# ensuite associés aux unités DGO correspondantes et convertis en points
# géographiques, exportés au format GeoPackage pour les étapes suivantes.
#
# Le script suppose que les données et objets intermédiaires nécessaires
# (notamment DGO_transition et les fonctions run_pelt_*) sont disponibles, et
# que les fichiers d'entrée ainsi que la connexion à la base ROE sont accessibles.
# -----------------------------------------------------------------------------

# ============================================
# Chargement des Bibliothèques
# ============================================
library(dplyr)
library(RPostgreSQL)
library(purrr)
library(tidyr)
library(sf)
library(ggplot2)
library(zoo)
library(patchwork)
library(circlize)
library(caret)
library(randomForest)
library(units)
library(concaveman)
library(changepoint)
library(stringr)
library(Rbeast)
library(lwgeom)       
library(qgisprocess)  
library(rpart)
library(rpart.plot)
library(ggpubr)
library(forcats)
library(ggtext)
library(ggh4x)
library(corrplot)
library(scales)
library(ragg)
library(here)
library(classInt)
library(knitr)
library(kableExtra)
library(FactoMineR)
library(factoextra)
library(ggrepel)
library(ALEPlot)
library(effects)
library(igraph)
library(ggraph)
library(tidygraph)
library(scales)
library(RColorBrewer)
library(viridisLite)
library(viridis)
library(fields)
library(ComplexUpset)
library(progress)
library(grid)
library(ggnewscale)
# remotes::install_github("davidsjoberg/ggstream")

# ============================================
# Import des ROE
# ============================================
# Connexion à PostgreSQL à partir de variables d'environnement.
con <- dbConnect(
  RPostgres::Postgres(),
  host = Sys.getenv("DBMAPDO_HOST"),
  port = Sys.getenv("DBMAPDO_PORT"),
  dbname = Sys.getenv("DBMAPDO_NAME"),
  user = Sys.getenv("DBMAPDO_USER"),
  password  = Sys.getenv("DBMAPDO_PASS"))

# Requête sur la table des ouvrages référencés (ROE) pour le territoire français.
query <- "SELECT * FROM roe" 
roe <- sf::st_read(dsn = con, query = query) 

# Fermeture de la connexion à la base de données
dbDisconnect(con) 

# Conservation des champs nécessaires à la localisation et à la caractérisation des ouvrages.
points_roe <- roe %>%
  select(gid, gid_region, axis, distance_axis, lbtypeouvr) %>%
  rename(measure = distance_axis)

# Sauvegarde des ouvrages sous forme de couche GeoPackage réutilisable.
st_write(points_roe, "Résultats/ruptures_roe.gpkg", delete_layer = TRUE)

# ============================================
# Import et préparation des points de confluence
# ============================================
# import des points de confluence (brute = double)
confluence <- st_read("Data/confluence.gpkg") %>%
  select(axis,toponyme)

# Import du réseau hydrographique représenté par les axes.
network <- st_read("Data/network_axis.gpkg")

# Import des surfaces drainées et harmonisation du nom de la mesure longitudinale.
surface_draine <- st_read("Data/surface_drainee.csv") %>%
  rename(measure_me = measure) %>%
  mutate(axis = as.character(axis))

# Agrégation des surfaces drainées par axe pour obtenir une surface totale associée à chaque axe.
surface_axis <- surface_draine %>%
  mutate(
    axis = as.character(axis),
    measure_me = as.character(measure_me)
  ) %>%
  mutate(
    drainage_area = as.numeric(drainage_area)
  ) %>%
  group_by(axis) %>%
  summarise(
    drainage_area_sum = sum(drainage_area, na.rm = TRUE), # Regroupement par axe puis somme des surfaces drainées ; les valeurs manquantes sont ignorées.
    .groups = "drop"
  ) 

# Ajout de la surface drainée agrégée au réseau d'axes après projection en Lambert-93 (EPSG:2154).
network_1 <- network %>%
  mutate(
    axis = as.character(axis),
  ) %>%
  st_transform(2154) %>%
  left_join(
    surface_axis 
    %>% select(axis, drainage_area_sum),
    by = c("axis")
  )

# Sélection exploratoire des axes dont l'identifiant est vide (à vérifier selon les données).
te <- network_1 %>%
  filter(axis == "")

# Calcul de la longueur totale de chaque axe dans un système projeté exprimé en mètres.
axis_length <- network %>%
  st_transform(2154) %>%
  mutate(L = as.numeric(st_length(.))) %>%
  st_drop_geometry() %>%
  group_by(axis) %>%
  summarise(Ltot = sum(L), .groups = "drop")

# Association de la longueur totale à chaque point de confluence pour départager les doublons spatiaux.
confluence <- confluence %>%
  left_join(axis_length, by = "axis")

# Extraction des coordonnées des confluences afin de construire un identifiant spatial.
xy <- st_coordinates(confluence)

# Création d'un identifiant à partir des coordonnées XY ; les points superposés partagent le même identifiant.
confluence$id_conf <- paste(xy[,1], xy[,2], sep = "_")

# En cas de doublons au même emplacement, conservation de la confluence associée à l'axe le plus long.
confluence_final <- confluence %>%
  group_by(id_conf) %>%
  slice_max(Ltot, n = 1, with_ties = FALSE) %>%
  ungroup() %>%
  select(-id_conf, -Ltot)

# Export de la couche de confluences dédoublonnée.
# st_write(confluence_final,"confluence_final.gpkg")

# Fonction : déplace un point le long d'une ligne selon la direction locale de celle-ci.
move_point <- function(pt, line, offset = 50){
  
  # Récupération des coordonnées de la ligne et du point dans leur système de coordonnées courant.
  coords <- st_coordinates(line)
  xy <- st_coordinates(pt)
  
  # Recherche du sommet de la ligne le plus proche du point initial.
  d <- sqrt((coords[,1]-xy[1])^2 + (coords[,2]-xy[2])^2)
  k <- which.min(d)
  
  # Choix du segment adjacent au sommet le plus proche pour estimer la direction locale de l'axe.
  if(k < nrow(coords)){
    p1 <- coords[k, 1:2]
    p2 <- coords[k+1, 1:2]
  } else {
    p1 <- coords[k-1, 1:2]
    p2 <- coords[k, 1:2]
  }
  
  # Calcul du vecteur directeur puis normalisation pour obtenir une direction de longueur unitaire.
  v <- p2 - p1
  v <- v / sqrt(sum(v^2))
  
  # Translation du point d'une distance 'offset' le long de la direction estimée.
  newxy <- p1 + offset * v
  
  st_point(newxy)
}

# Retourne la nouvelle géométrie ponctuelle
new_geom <- vector("list", nrow(confluence_final))

# Traitement individuel des points de confluence.
for(i in seq_len(nrow(confluence_final))){
  
  # Récupération de l'identifiant de l'axe auquel appartient la confluence.
  ax <- confluence_final$axis[i]
  pt <- st_geometry(confluence_final)[i]
  
  # Récupération de la géométrie de l'axe correspondant dans le réseau.
  line <- st_geometry(network[network$axis == ax, ])[[1]]
  
  # Décalage de 50 unités dans le système de coordonnées de la géométrie.
  new_geom[[i]] <- move_point(pt, line, offset = 50)
}

# Copie de la couche initiale, puis remplacement de ses géométries par les points déplacés.
confluence_shifted <- confluence_final
st_geometry(confluence_shifted) <- st_sfc(new_geom, crs = st_crs(confluence_final))

# Export des confluences décalées, utilisées ensuite pour le calcul de leur mesure longitudinale.
# st_write(confluence_shifted, "confluence_shifted.gpkg", delete_layer = TRUE)


# Réimport de la couche issue de l'étape de mesure des confluences (fichier préparé en amont, par exemple dans QGIS).
point_confluence <- st_read("Data/confluence_measure_50m.gpkg") %>%
  mutate(LOCM = ifelse(axis != AXIS_0, NA, LOCM),
         LOCM = LOCM - 30 # Correction de la mesure : retrait de 30 m après le décalage initial de 50 m, pour conserver un décalage net de 20 m.
         ) %>%
  rename(measure = LOCM)

# Export des points de rupture associés aux confluences.
st_write(point_confluence, "Résultats/ruptures_confluence.gpkg", delete_layer = TRUE)

# ============================================
# Import des changements de valley bottom width
# ============================================
# Chargement de la fonction de segmentation mean PELT AIC
run_pelt_mean_aic <- function(values) {
  result <- tryCatch({
    # Analyse de changement de moyenne avec PELT
    cpt_result_pelt <- cpt.mean(
      values,
      method = "PELT",
      penalty = "AIC",
      minseglen = 4  # 4 pour avoir au moins 3 segments valides
    )
    # Extraire les points de changement
    cpt_pelt <- cpt_result_pelt@cpts
    cpt_pelt <- cpt_pelt[-length(cpt_pelt)]  # retirer le dernier, c'est juste la fin
    
    # Retourner un tibble
    tibble(
      cp = list(cpt_pelt),
      cpt = length(cpt_pelt)
    )
    
  }, error = function(e) {
    # En cas d'erreur -> pas de changements
    tibble(
      cp = list(integer(0)),
      cpt = 0
    )
  })
  
  return(result)
}

DGO <- st_read("Data/All_SUBDATA.gpkg")

# Détection des changements de pente axe par axe à partir des unités élémentaires DGO.
rupture_vb <- DGO %>%
  st_drop_geometry() %>%
  group_by(axis) %>%
  arrange(measure) %>%
  summarize(run_pelt_mean_aic(log(valley_bottom_width+1))) %>%
  filter(cpt > 0)

# Reconstruction des entités correspondant aux indices de rupture.
# Pour chaque axe, récupérer les lignes correspondant aux ruptures
point_vb_1 <- map_dfr(seq_len(nrow(rupture_vb)), function(i){
  
  ax <- rupture_vb$axis[i]
  
  # Extraction des DGO de l'axe courant, triés longitudinalement.
  subdata <- DGO %>%
    filter(axis == ax) %>%
    arrange(measure)
  
  # Récupération des indices de rupture associés à l'axe.
  cp <- rupture_vb$cp[[i]]
  
  # Vérification des indices avant extraction des lignes correspondantes.
  cp <- cp[cp >= 1 & cp <= nrow(subdata)]
  
  # Sélection des DGO situés aux positions de rupture.
  subdata[cp, ]
})

# Construction de la couche spatiale des points de rupture de largeur du fond de vallée.
point_vb <- point_vb_1 %>%
  select(axis, measure, valley_bottom_width, gid_region, geom) %>%
  st_as_sf() %>%
  mutate(
    geom = st_sfc(map(geom, ~ {
      coords <- st_coordinates(.x)
      st_point(coords[nrow(coords), 1:2]) # prend le dernier point
    }), crs = st_crs(.))
  ) %>%
  st_as_sf() %>%
  mutate(geom = st_zm(geom, drop = TRUE, what = "ZM")) %>%
  ungroup() %>%
  st_transform(2154)

# Export des points de rupture liés à la largeur du fond de vallée.
st_write(point_vb, "Résultats/ruptures_vb.gpkg", delete_layer = TRUE)



rm(axis_length,con,confluence,confluence_final,confluence_shifted,
   line,network,network_1,new_geom,pt,roe,surface_axis,surface_draine,te,
   xy,ax,i,query,rupture_vb,point_vb_1)
