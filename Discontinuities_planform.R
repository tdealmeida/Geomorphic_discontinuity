# ------------------------------------------------------------------------------
# Construction des styles morphologiques et des transitions entre styles
# ------------------------------------------------------------------------------
# OBJECTIF
# Ce script regroupe les segments élémentaires en séquences morphologiques
# homogènes, calcule des indicateurs moyens à l'échelle de chaque style,
# caractérise leur niveau de confinement et identifie les points de transition
# entre styles successifs. Il prépare également une couche destinée à la
# cartographie, avec les classes morphologiques traduites en anglais.
#
# DONNÉES ET OBJETS EN ENTRÉE
# - TGH_conf.gpkg : couche des segments TGH avec leurs attributs morphologiques
#   et de confinement
#
# DONNÉES PRODUITES EN SORTIE
# - `resultat_seg.gpkg` : segments élémentaires associés à un ID de style.
# - `resultat_style.gpkg` : styles agrégés, indicateurs moyens, variations
#   entre styles et informations de confinement.
# - `DGO_transition.gpkg` : unités DGO enrichies avec les informations des styles.
# - `transition_style.gpkg` : points représentant les transitions entre styles.
# - `resultat_style_carte.gpkg` : styles avec les classes morphologiques
#   traduites en anglais pour la cartographie.
#
# Le script suppose que les champs mentionnés sont présents dans les couches
# d'entrée. Les opérations utilisant `lead()` dépendent de l'ordre des styles
# au sein de chaque axe. Les chemins des fichiers doivent être accessibles
# depuis le répertoire de travail R.
# ------------------------------------------------------------------------------

# ============================================
# Attribution d'un identifiant aux séquences continues de même classe
# ============================================
# Chargement de la couche des segments homogènes
TGH <- st_read("Data/TGH_conf.gpkg") 

# Pour chaque axe, les segments sont ordonnés selon leur mesure décroissante.
resultat_seg <- TGH %>%
  group_by(axis) %>% 
  arrange(desc(measure), .by_group = TRUE) %>%
  mutate(
    Prediction_tmp = replace_na(Prediction, "__NA__"),
    ID_styles = c(
      1,
      cumsum(
        Prediction_tmp[-1] != Prediction_tmp[-n()]
      ) + 1
    )
  ) %>%
  ungroup() %>%
  select(
    axis, strahler, ID_segment, longueur_data, ID_styles, Prediction,
    Sinuosity_meander_2, mean_ACW_star,
    mean_idx_water, mean_WC,mean_VB,
    multi_chenaux_index, iles_veget,
    mean_AC, source, longueur_data, Probabilite,
    mean_Slope_talweg,mean_elevation,longueur_data
  )

# Les sources séparées par « + » sont triées puis recombinées afin d'obtenir
# une chaîne normalisée et indépendante de leur ordre initial.
resultat_seg$source_regroupee <- sapply(
  strsplit(resultat_seg$source, "\\+"),
  function(x) paste(sort(x), collapse = "+")
)


# ------------------------------------------------------------------------------
# 2. Ajout des informations du segment aval
# ------------------------------------------------------------------------------
# Décaler la source d'un segment : après tri par ID_segment décroissant,
resultat_seg <- resultat_seg %>%
  group_by(axis) %>%
  arrange(desc(ID_segment), .by_group = TRUE) %>%
  mutate(
    source_regroupee = lead(source_regroupee)
  ) %>%
  ungroup()

# Même opération pour récupérer la classe prédite du segment suivant.
resultat_seg <- resultat_seg %>%
  group_by(axis) %>%
  arrange(desc(ID_segment), .by_group = TRUE) %>%
  mutate(
    prediction_aval = lead(Prediction)
  ) %>%
  ungroup()

# Export de la couche des segments élémentaires avec leur ID de style.
st_write(resultat_seg, "Résultats/resultat_seg.gpkg", delete_layer = TRUE) # Export des données nettoyées en shapefile


# ------------------------------------------------------------------------------
# 3. Agrégation des segments élémentaires à l'échelle des styles
# ------------------------------------------------------------------------------
# Chaque groupe correspond à un axe et à une séquence continue de même classe.
# Les variables quantitatives sont moyennées et les longueurs sont additionnées.
resultat_style_1 <- resultat_seg %>%
  group_by(axis, ID_styles) %>%
  summarise(
    count = n(),
    strahler = first(strahler),
    prediction = first(Prediction),
    Sinuosity_meander_2 = mean(Sinuosity_meander_2, na.rm = TRUE),
    mean_ACW_star = mean(mean_ACW_star, na.rm = TRUE),
    mean_WC = mean(mean_WC, na.rm = TRUE),
    mean_AC = mean(mean_AC, na.rm = TRUE),
    mean_VB = mean(mean_VB, na.rm = TRUE),
    mean_idx_water = mean(mean_idx_water, na.rm = TRUE),
    multi_chenaux_index = mean(multi_chenaux_index, na.rm = TRUE),
    iles_veget = mean(iles_veget, na.rm = TRUE),
    slope = mean(mean_Slope_talweg, na.rm = TRUE),
    elevation = mean(mean_elevation, na.rm = TRUE),
    source = first(source_regroupee),
    length = sum(longueur_data, na.rm = TRUE),
    do_union = FALSE,
    .groups = "drop"
  ) %>%
  group_by(axis) %>%
  arrange(ID_styles, .by_group = TRUE) %>%
  mutate(
    step_WC = lead(mean_WC) - mean_WC,
    step_AC = lead(mean_AC) - mean_AC,
    step_sin = lead(Sinuosity_meander_2) - Sinuosity_meander_2,
    step_VB = lead(mean_VB) - mean_VB,
    step_AC_pct = if_else(
      mean_AC < 5 & lead(mean_AC) > mean_AC,
      1,
      (lead(mean_AC) - mean_AC) / mean_AC
    ),
    step_sin_pct = (lead(Sinuosity_meander_2) - Sinuosity_meander_2) / Sinuosity_meander_2 
  ) %>%
  ungroup() %>%
  mutate(ID = row_number())

# Ajout de la classe prédite du style suivant sur le même axe.
resultat_style_2 <- resultat_style_1 %>%
  group_by(axis) %>%
  arrange(ID_styles, .by_group = TRUE) %>%
  mutate(
    prediction_aval = lead(prediction)
  ) %>%
  ungroup()


# ------------------------------------------------------------------------------
# 4. Réintégration des styles dans les DGO et calcul du confinement
# ------------------------------------------------------------------------------
# Association de chaque DGO à son segment et à son style à partir des identifiants
# de l'axe et du segment. La géométrie des DGO est conservée.
DGO_transition <- DGO %>%  # DGO est deja importé depuis 'Data_acquisition.R'
  left_join(resultat_seg %>%
              st_drop_geometry(), by = c("axis", "ID_segment"))

# Agrégation des indicateurs de confinement à l'échelle de chaque style.
conf_style <- DGO_transition %>%
  st_drop_geometry() %>%
  group_by(axis, ID_styles) %>%
  summarise(
    sum_conf_degree = sum(conf_degree, na.rm = TRUE),
    sum_length = sum(unique(longueur_data), na.rm = TRUE),
    mean_AC = mean(mean_AC, na.rm = TRUE),
    mean_VB = mean(mean_VB, na.rm = TRUE),
    Prediction = first(Prediction),
    mean_Slope_talweg = mean(mean_Slope_talweg, na.rm = TRUE)
  )

# Calcul du rapport entre le degré de confinement cumulé et la longueur du style.
conf_style <- conf_style %>%
  mutate(CD = sum_conf_degree / sum_length)

# Calcul de l'indice inverse de confinement et classification des styles.
conf_style <- conf_style %>%
  mutate(
    idx_conf_inverse = mean_VB / mean_AC,
    CD = ifelse(mean_AC < 4 & mean_Slope_talweg > 0.05, 1, CD), # pour eviter mettre en non confiné les secteurs pentu sans ac
    
    # Regroupement des classes morphologiques selon leur organisation en plan.
    type_plan = Prediction %in% c(
      "rectiligne", "rectiligne bars",
      "sinueux", "sinueux bars",
      "ile eparses", "divagant",
      "meandre passif", "meandre actif" 
    ),
    type_multi = Prediction %in% c(
      "tresse", "anastomose", "anabranche"
    ),
    type_reservoir = Prediction %in% c("retenue"),
    
    # Attribution d'une classe de confinement à partir de CD et de l'indice
    # inverse. Les seuils sont spécifiques aux types planaires et multichenaux.
    conf_simple = case_when(
      
      # chenal unique
      type_plan & (
        CD > 0.90 |
          (CD > 0.10 & CD <= 0.90 & idx_conf_inverse <= 1.5)
      ) ~ "confined",
      
      type_plan & (
        (CD > 0.10 & CD <= 0.90 & idx_conf_inverse > 1.5) |
          (CD <= 0.10 & idx_conf_inverse <= 5)
      ) ~ "partly confined",
      
      type_plan & (
        CD <= 0.10 & idx_conf_inverse > 5 |
          (CD = 0 & idx_conf_inverse > 5)
      ) ~ "unconfined",
      
      
      # multi-chenaux
      type_multi & (
        CD > 0.90 |
          (CD > 0.10 & CD <= 0.90 & idx_conf_inverse <= 1.5)
      ) ~ "confined",
      
      type_multi & (
        (CD > 0.10 & CD <= 0.90 & idx_conf_inverse > 1.5) |
          (CD <= 0.10 & idx_conf_inverse <= 2)
      ) ~ "partly confined",
      
      type_multi & (
        CD <= 0.10 & idx_conf_inverse > 2 |
          (CD == 0 & idx_conf_inverse > 2)
      ) ~ "unconfined",
      
      type_reservoir ~ "partly confined",
      
      TRUE ~ NA_character_
    ),
  )

# Jointure des indicateurs de confinement à la table des styles.
resultat_style <- resultat_style_2 %>% 
  left_join(conf_style %>%
              select(axis, ID_styles, sum_conf_degree, sum_length,
                     idx_conf_inverse,CD,conf_simple), by = c("axis", "ID_styles")
  ) %>%
  group_by(axis) %>%
  mutate(
    conf_simple_aval=lead(conf_simple)
  )

# Export de la couche des styles enrichie des indicateurs de confinement.
st_write(resultat_style, "Résultats/resultat_style.gpkg", delete_layer = TRUE) # Export des données nettoyées en shapefile


# Réintégration dans chaque DGO des variations morphologiques et des classes
# de confinement calculées à l'échelle du style.
DGO_transition <- DGO_transition %>% 
  left_join(resultat_style_final %>%
              st_drop_geometry() %>%
              select(axis, ID_styles,step_AC_pct,step_sin_pct,
                     conf_simple,conf_simple_aval
              ),
            , by = c("axis", "ID_styles"))

# Export de la couche DGO enrichie.
st_write(DGO_transition,"Résultats/DGO_transition.gpkg", delete_layer = TRUE)


# ------------------------------------------------------------------------------
# 5. Création des points de transition entre styles
# ------------------------------------------------------------------------------
# Pour chaque axe et chaque style, sélection du premier DGO dans l'ordre des
# mesures. La géométrie est ensuite remplacée par son dernier sommet.
Transition_points <- DGO_transition %>%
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

st_write(Transition_points, "Résultats/transition_style.gpkg", delete_layer = TRUE) # Export des données nettoyées en shapefile

# ------------------------------------------------------------------------------
# 6. Préparation de la couche des styles pour la cartographie
# ------------------------------------------------------------------------------
# Exclusion des styles sans prédiction, puis traduction des classes
# morphologiques en anglais pour faciliter la production des cartes.
resultat_style_carte <- resultat_style %>%
  filter(!is.na(prediction)) %>%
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
    )
  )

# Export de la couche finale destinée à la cartographie.
st_write(resultat_style_carte,"Résultats/resultat_style_carte.gpkg", delete_layer = TRUE)


rm(resultat_style_1,resultat_style_2,conf_style)


