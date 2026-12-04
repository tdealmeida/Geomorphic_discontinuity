# ==========================================================
# Analyse des facteurs de contrôle des transitions morphologiques
# ==========================================================
# Objectif :
#   Identifier les transitions morphologiques ("Discon"), mesurer leur
#   proximité avec différents facteurs potentiellement associés (drivers :
#   confluences, ROE, pente, milieu urbain et largeur du fond de vallée),
#   puis décrire la fréquence et la proximité de ces transitions par classe.
#   Le script prépare également des tableaux de synthèse pour comparer les
#   combinaisons de classes morphologiques amont-aval.
#
# Entrées principales :
#   - DGO_lda : transitions et attributs issus de l'analyse LDA précédente ;
#   - point_confluence, points_roe et point_vb : points représentant les
#     facteurs utilisés dans le calcul des distances ;
#
# Sorties principales :
#   - Discon_final.gpkg : transitions retenues et distances aux drivers ;
#   - Discon_final : table enrichie avec l'écart absolu point-centroïde ;
#   - force_comb, force_comb2, tab_comb et tab_comb_1000 : tableaux de
#     synthèse des transitions et de leur proximité aux facteurs ;
#   - tab_total_1000 : nombre total de transitions proches de chaque driver ;
#   - transitions_1000 : transitions situées à moins de 1000 m d'au moins
#     un driver.
# ==========================================================

# ============================================
# Extraction des transitions morphologiques depuis le tableau LDA
# ============================================
# Les lignes sans classe prédite sont écartées. Les attributs utiles sont
# conservés, puis les observations sont regroupées par axe et ordonnées selon
# measure décroissant. Une transition est signalée lorsque ID_styles diffère
# de celui de l'observation suivante sur le même axe.
Discon <- DGO_lda %>%
  filter(!is.na(prediction)) %>%
  select(axis,ID_segment, ID_styles,prediction, prediction_aval,
         measure,source_regroupee,step_AC,step_sin,step_VB,
         distance_centroides_successifs,distance_points_successifs,
         ecart_point_centroide, step_AC_pct, 
         step_sin_pct, conf_simple, conf_simple_aval
  ) %>%
  group_by(axis) %>%
  arrange(desc(measure)) %>%
  mutate(
    transition = ifelse(
      ID_styles != lead(ID_styles) &
        !is.na(lead(ID_styles)),
      "change",
      NA
    )
  ) %>%
  ungroup() 


# ==========================================================
# Conservation des seules transitions effectivement détectées
# ==========================================================
# Le tirage aléatoire de points témoins est laissé en commentaire ; le jeu
# actif ne contient donc que les lignes marquées comme un changement.
Discon_final <- Discon %>%
  filter(transition == "change")

# Export du jeu de transitions enrichi avec les distances aux drivers
# st_write(Discon_final, "Résultats/Discon_final.gpkg", delete_layer = TRUE)


# ==========================================================
# Fonction active de calcul de la distance à un driver
# ==========================================================
# Pour chaque transition, la fonction récupère les mesures des points du
# driver sur le même axe. Elle recherche le point le plus proche en amont
# (measure >= transition) et en aval (measure < transition). Le point aval
# n'est retenu que si sa distance ne dépasse pas tolerance. La plus petite
# distance admissible est renvoyée ; en l'absence de candidat, la valeur est NA.
calc_dist <- function(transitions, points, tolerance = 600){
  
  pts_list <- split(points$measure, points$axis)
  
  dist <- rep(NA_real_, nrow(transitions))
  
  for(i in seq_len(nrow(transitions))){
    
    drv <- pts_list[[transitions$axis[i]]]
    
    if(is.null(drv))
      next
    
    drv <- drv[!is.na(drv)]
    
    if(length(drv) == 0 || is.na(transitions$measure[i]))
      next
    
    pt <- transitions$measure[i]
    
    ## Premier driver en amont
    amont <- drv[drv >= pt]
    
    ## Driver aval le plus proche
    aval <- drv[drv < pt]
    
    d_amont <- Inf
    if(length(amont) > 0)
      d_amont <- min(amont) - pt
    
    d_aval <- Inf
    if(length(aval) > 0){
      d_aval <- pt - max(aval)
      
      ## l'aval n'est accepté que dans la tolérance
      if(d_aval > tolerance)
        d_aval <- Inf
    }
    
    d <- min(d_amont, d_aval)
    
    if(is.finite(d))
      dist[i] <- d
  }
  
  dist
}

# ==========================================================
# Application de la fonction aux différents facteurs disponibles
# ==========================================================
Discon_final$dist_confluence <- calc_dist(Discon_final, point_confluence)
Discon_final$dist_roe        <- calc_dist(Discon_final, points_roe)
Discon_final$dist_vb         <- calc_dist(Discon_final, point_vb)


# ==========================================================
# Calcul de la valeur absolue de l'écart entre distances LDA
# ==========================================================
# Cette variable reprend la valeur absolue de ecart_point_centroide afin
# d'étudier l'amplitude de l'écart sans tenir compte de son signe.
Discon_final <- Discon_final %>%
  mutate(
    distance_points_centroide = abs(ecart_point_centroide)
  )

# Export du jeu de transitions enrichi avec les distances aux drivers
st_write(Discon_final, "Résultats/Discon_final.gpkg", delete_layer = TRUE)





