# ==========================================================
# Analyse discriminante (LDA) et distances entre points et centroïdes
# ==========================================================
# Objectif :
#   Réaliser une analyse discriminante linéaire (LDA) à partir des variables
#   morphologiques sélectionnées, puis calculer plusieurs distances dans
#   l'espace discriminant :
#     - distance de chaque point au centroïde de sa classe ;
#     - distance entre points successifs d'un même axe ;
#     - distance entre les centroïdes des classes successives.
#   Les distances sont ensuite classées en niveaux d'intensité et associées
#   aux transitions morphologiques pour produire des couches SIG et des
#   graphiques d'exploration.
#
# Entrées principales :
#   - resultat_style : données attributaires et géométriques contenant les
#     variables explicatives et la classe prédite ("prediction") ;
#   - DGO_transition : segments de transition et attributs associés ;
#   - resultat_style : utilisé plus loin pour ajouter la variable mean_AC.
#
# Sorties principales :
#   - resultat_distances_lda et resultat_distances_lda_3d : distances calculées ;
#   - centroids_all et centroids_3d : coordonnées des centroïdes ;
#   - intensite_lda.gpkg : transitions enrichies avec les distances ;
#   - transition_style_lda.gpkg et transition.gpkg : points de transition ;
#   - plusieurs graphiques de scores, centroïdes et corrélations.
# ==========================================================

# ============================================
# Distance entre les centroides successifs selon analyse discirminante
# ============================================
library(MASS)
# library(dplyr)

# # Détacher MASS
# if ("package:MASS" %in% search()) {
#   detach("package:MASS", unload = TRUE)
# }
# 
# # Détacher dplyr
# if ("package:dplyr" %in% search()) {
#   detach("package:dplyr", unload = TRUE)
# }

# ==========================================================
# Sélection des variables explicatives de la LDA
# ==========================================================
# Les géométries sont retirées et les éventuels regroupements sont annulés.
# Seules les variables morphologiques retenues sont conservées. Les valeurs
# manquantes de step_WC sont remplacées par zéro.
vars <- resultat_style %>%
  st_drop_geometry() %>%
  ungroup() %>%
  dplyr::select(
    Sinuosity_meander_2,
    mean_ACW_star,
    mean_WC,
    mean_idx_water,
    multi_chenaux_index,
    iles_veget,
    step_WC
  ) %>%
  mutate(
    step_WC = replace_na(step_WC, 0)
  )

# ==========================================================
# Identification des observations disposant d'une classe prédite
# ==========================================================
# Le masque ok permet de conserver uniquement les lignes dont la variable
# prediction est renseignée. Le facteur grp sert de variable de groupes.
ok <- !is.na(resultat_style$prediction)

grp <- factor(resultat_style$prediction[ok])

lda_mod <- lda(
  x = vars[ok, ],
  grouping = grp
)

pred <- predict(
  lda_mod,
  newdata = vars[ok, ]
)

# ==========================================================
# Construction d'un tableau de scores conservant toutes les observations
# ==========================================================
# Le tableau reprend les identifiants et variables de suivi. Les colonnes LD
# sont initialisées à NA pour toutes les lignes, puis renseignées uniquement
# pour les observations utilisées dans la LDA.
scores <- resultat_style %>%
  st_drop_geometry() %>%
  transmute(
    ID,
    axis,
    ID_styles,
    source,
    prediction,
    step_AC,
    step_sin,
    step_VB
  )

# Tous les axes disponibles
ld_all <- colnames(pred$x)

for(nm in ld_all){
  scores[[nm]] <- NA_real_
}

scores[ok, ld_all] <- pred$x

# ==========================================================
# Fonction de calcul des distances dans l'espace discriminant
# ==========================================================
# Pour les axes discriminants fournis, la fonction calcule les centroïdes de
# chaque classe, puis trois distances : point-centroïde, point-point successif
# et centroïde-centroïde successif. Elle renvoie les distances et centroïdes.
calc_distances_lda <- function(scores, ld_cols){
  
  centroids <- scores %>%
    filter(!is.na(prediction)) %>%
    group_by(prediction) %>%
    summarise(
      across(all_of(ld_cols), mean),
      .groups = "drop"
    )
  
  scores2 <- scores %>%
    left_join(
      centroids,
      by = "prediction",
      suffix = c("", "_centroid")
    )
  
  # Distance euclidienne entre chaque observation et le centroïde de sa classe.
  scores2$distance_point_centroide <- apply(
    scores2,
    1,
    function(x){
      
      point <- as.numeric(x[ld_cols])
      
      if(any(is.na(point)))
        return(NA_real_)
      
      centre <- as.numeric(
        x[paste0(ld_cols,"_centroid")]
      )
      
      sqrt(sum((point-centre)^2))
      
    }
  )
  
  # Distance euclidienne entre deux observations consécutives du même axe.
  scores2$distance_points_successifs <- NA_real_
  
  for(i in 1:(nrow(scores2)-1)){
    
    if(scores2$axis[i] == scores2$axis[i+1]){
      
      p1 <- as.numeric(scores2[i, ld_cols])
      p2 <- as.numeric(scores2[i+1, ld_cols])
      
      if(!any(is.na(c(p1,p2)))){
        
        scores2$distance_points_successifs[i] <-
          
          sqrt(sum((p1-p2)^2))
        
      }
      
    }
    
  }
  
  # Distance euclidienne entre les centroïdes des classes portées par deux
  # observations consécutives du même axe.  
  scores2$distance_centroides_successifs <- NA_real_
  
  for(i in 1:(nrow(scores2)-1)){
    
    if(scores2$axis[i] == scores2$axis[i+1]){
      
      grp1 <- scores2$prediction[i]
      grp2 <- scores2$prediction[i+1]
      
      if(!is.na(grp1) & !is.na(grp2)){
        
        c1 <- centroids %>%
          filter(prediction == grp1) %>%
          dplyr::select(all_of(ld_cols))
        
        c2 <- centroids %>%
          filter(prediction == grp2) %>%
          dplyr::select(all_of(ld_cols))
        
        scores2$distance_centroides_successifs[i] <-
          
          sqrt(sum((as.numeric(c1)-as.numeric(c2))^2))
        
      }
      
    }
    
  }
  
  # Différence entre la distance point-point et la distance centroïde-centroïde.
  scores2 <- scores2 %>%
    mutate(
      ecart_point_centroide =
        distance_points_successifs -
        distance_centroides_successifs
    )
  
  
  
  list(
    distances = scores2 %>%
      dplyr::select(
        ID,
        axis,
        ID_styles,
        prediction,
        step_AC,
        step_sin,
        step_VB,
        distance_point_centroide,
        distance_points_successifs,
        distance_centroides_successifs,
        ecart_point_centroide
      ),
    
    centroids = centroids
  )
  
}

# ==========================================================
# Calcul des distances en utilisant les trois premiers axes discriminants
# ==========================================================
# Si le modèle fournit moins de trois axes, seuls les axes disponibles sont
# retenus grâce à min().
ld3 <- ld_all[1:min(3,length(ld_all))]

res_3d <- calc_distances_lda(
  scores,
  ld3
)

resultat_distances_lda_3d <- res_3d$distances

centroids_3d <- res_3d$centroids


# ============================================
# Association des distances aux segments de transition (DGO)
# ============================================
# Les attributs utiles de DGO_transition sont joints aux distances LDA à partir
# des identifiants axis et ID_styles.
DGO_lda <- DGO_transition %>%
  dplyr::select(axis, ID_segment,ID_styles, measure,active_channel_width,
                valley_bottom_width,angle_deg,source_regroupee,prediction_aval,
                step_AC_pct,step_sin_pct,conf_simple,conf_simple_aval
                ) %>%
  left_join(
    resultat_distances_lda_3d %>% st_drop_geometry(),
    by = c("axis", "ID_styles")
  )

st_write(DGO_lda, "Résultats/intensite_lda.gpkg", delete_layer = TRUE)

# ==========================================================
# Extraction des points de transition à partir des géométries des segments
# ==========================================================
# Pour chaque couple axis / ID_styles, le segment est ordonné selon measure.
# La géométrie ponctuelle est construite à partir de la dernière coordonnée
# du segment retenu.
Transition_points_lda <- DGO_lda %>%
  group_by(axis, ID_styles) %>%
  arrange(measure) %>%
  slice_head(n = 1) %>%
  st_as_sf() %>%
  mutate(
    geom = st_sfc(map(geom, ~ {
      coords <- st_coordinates(.x)
      # st_point(coords[1, 1:2]) # prend le 1er point
      st_point(coords[nrow(coords), 1:2]) # prend le dernier point
    }), crs = st_crs(.))
  ) %>%
  st_as_sf() %>%
  mutate(geom = st_zm(geom, drop = TRUE, what = "ZM")) %>%
  ungroup() %>%
  group_by(axis) %>%
  slice_head(n = -1) %>%  #
  # slice(-1) %>%   # <-- supprime le dernier point car sinon crée un point de rupture pour le premier segment amont
  ungroup() %>%
  st_transform(2154)


# export des points de transitions
st_write(Transition_points_lda, "Résultats/transition_style_lda.gpkg", delete_layer = TRUE) # Export des données nettoyées en shapefile


# ==========================================================
# Préparation d'une couche de transitions avec des libellés anglais
# ==========================================================
# Les transitions sans classe amont ou aval sont exclues. Les modalités de
# prédiction sont traduites pour faciliter la production de cartes.
Transition_carto <- Transition_points_lda %>%
  filter(!is.na(prediction),
         !is.na(prediction_aval)
  ) %>%
  mutate(
    prediction = recode(
      prediction,
      "rectiligne"      = "Straight",
      "rectiligne bars" = "Straight with alternate bars",
      "sinueux"         = "Sinuous",
      "sinueux bars"    = "Sinuous with bars",
      "meandre actif"   = "Active meandering",
      "meandre passif"  = "Passive meandering",
      "tresse"          = "Braided",
      "ile eparses"     = "Sparse islands",
      "divagant"        = "Wandering",
      "anastomose"      = "Anastomosed",
      "anabranche"      = "Anabranching",
      "reservoir"       = "Reservoir",
      "intermittent"    = "Intermittent"
    ),
    prediction_aval = recode(
      prediction_aval,
      "rectiligne"      = "Straight",
      "rectiligne bars" = "Straight with alternate bars",
      "sinueux"         = "Sinuous",
      "sinueux bars"    = "Sinuous with bars",
      "meandre actif"   = "Active meandering",
      "meandre passif"  = "Passive meandering",
      "tresse"          = "Braided",
      "ile eparses"     = "Sparse islands",
      "divagant"        = "Wandering",
      "anastomose"      = "Anastomosed",
      "anabranche"      = "Anabranching",
      "reservoir"       = "Reservoir",
      "intermittent"    = "Intermittent"
    )
  )

# export des points de transitions
st_write(Transition_carto, "Résultats/transition_carto.gpkg", delete_layer = TRUE) # Export des données nettoyées en shapefile


rm(centroids_3d,pred,res_3d,ld_all,ld3,nm)

# library(MASS)
# library(dplyr)

# Détacher MASS
if ("package:MASS" %in% search()) {
  detach("package:MASS", unload = TRUE)
}

# Détacher dplyr
if ("package:dplyr" %in% search()) {
  detach("package:dplyr", unload = TRUE)
}

library(dplyr)


