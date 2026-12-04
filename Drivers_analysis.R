# =============================================================================
# Sélection des transitions significatives associées aux confluences et aux fonds
# de vallée, regroupement des classes morphologiques et export des géométries.
#
# Entrées : Discon_final, p_points 
# Sorties : confluence_final_geom.gpkg, confluence_final_geom_significatif.gpkg,
#           vb_final_geom.gpkg.
#
# Attention : les identifiants `point` sont reconstruits avec row_number().
# Ils doivent correspondre à l'ordre des lignes utilisé pour calculer p_points.
# =============================================================================

# =============================================================================
# # 1. Sélection des transitions significatives associées aux confluences
# =============================================================================
Discon_final_signi_confluence <- Discon_final %>%
  mutate(point = row_number()) %>%
  semi_join(
    p_points %>%
      filter(
        p_value < 0.1,
        driver == "confluence"
      ),
    by = "point"
  ) %>%
  mutate(
    prediction_2 = case_when(
      prediction %in% c(
        "rectiligne",
        "rectiligne bars"
      ) ~ "rectiligne",
      
      prediction %in% c(
        "sinueux",
        "sinueux bars"
      ) ~ "sinueux",
      
      TRUE ~ prediction
    ),
    
    prediction_aval_2 = case_when(
      prediction_aval %in% c(
        "rectiligne",
        "rectiligne bars"
      ) ~ "rectiligne",
      
      prediction_aval %in% c(
        "sinueux",
        "sinueux bars"
      ) ~ "sinueux",
      
      # prediction_aval %in% c(
      #   "meandre passif",
      #   "meandre actif"
      # ) ~ "meandre",
      
      TRUE ~ prediction_aval
    )
  ) %>%
  mutate(relation_unique = paste(prediction_2, prediction_aval_2, sep = "-")
  )


st_write(Discon_final_signi_confluence, "confluence_final_geom.gpkg", delete_layer = TRUE)



abc <- Discon_final_signi_confluence %>%
  filter(
    relation_unique %in% c(
      "meandre actif-tresse",
      "meandre actif-divagant",
      "meandre actif-rectiligne",
      "meandre actif-sinueux",
      "sinueux-tresse",
      "sinueux-divagant",
      "sinueux-meandre actif",
      # "sinueux-rectiligne",
      # "rectiligne-sinueux",
      "rectiligne-tresse",
      "rectiligne-divagant",
      "rectiligne-meandre actif",
      "divagant-tresse",
      "divagant-meandre actif",
      "divagant-sinueux",
      "divagant-rectiligne",
      "tresse-divagant",
      "tresse-meandre actif",
      "tresse-sinueux",
      "tresse-rectiligne"
    )
    # "rectiligne-sinueux bars",
    # "reservoir-sinueux",
    # "rectiligne bars-sinueux",
    # "meandre-tresse",
    # "rectiligne bars-tresse",
    # "divagant-rectiligne bars",
    # "anabranche-sinueux",
    # "rectiligne-rectiligne bars",
    # "divagant-tresse",
    # "divagant-sinueux",
    # "divagant-sinueux bars",
    # "sinueux-sinueux bars",
    # "rectiligne-reservoir",
    # "ile eparses-sinueux bars",
    # "rectiligne bars-sinueux bars",
    # "ile eparses-sinueux",
    # "sinueux bars-tresse",
    # "rectiligne-sinueux",
    # "meandre actif-rectiligne bars",
    # "meandrce passif-sinueux bars",
    # "meandre passif-reservoir",
    # "anastomose-ile eparses",
    # "anabranche-rectiligne",
    # "ile eparses-rectiligne",
    # "anabranche-rectiligne bars",
    # "reservoir-sinueux bars",
    # "meandre passif-rectiligne",
    # "meandre actif-sinueux",
    # "anastomose-sinueux",
    # "anabranche-reservoir",
    # "ile eparses-meandre passif",
    # "anabranche-ile eparses",
    # "divagant-reservoir",
    # "anastomose-rectiligne",
    # "ile eparses-reservoir",
    # "rectiligne bars-reservoir",
    # "meandre actif-sinueux bars",
    # "meandre passif-rectiligne bars",
    # "divagant-meandre actif",
    # "ile eparses-meandre actif",
    # "meandre actif-rectiligne",
    # "meandre actif-meandre passif",
    # "anabranche-sinueux bars",
    # "ile eparses-rectiligne bars",
    # "anabranche-divagant",
    # "sinueux-tresse",
    # "anastomose-sinueux bars",
    # "anastomose-rectiligne bars",
    # "meandre actif-tresse",
    # "divagant-rectiligne",
    # "rectiligne-tresse"
    # )
  )


abc <- abc %>%
  mutate(
    geom = st_sfc(
      lapply(st_geometry(.), function(x) {
        coords <- st_coordinates(x)
        st_point(coords[nrow(coords), 1:2])
      }),
      crs = st_crs(.)
    )
  ) %>%
  st_as_sf() %>%
  mutate(
    geom = st_zm(
      geom,
      drop = TRUE,
      what = "ZM"
    )
  ) %>%
  st_transform(2154)

st_write(abc, "confluence_final_geom_significatif.gpkg", delete_layer = TRUE)

# =============================================================================
# # 2. Filtrage de relations morphologiques ciblées pour les confluences
# =============================================================================
Discon_final_signi_vb <- Discon_final %>%
  mutate(point = row_number()) %>%
  semi_join(
    p_points %>%
      filter(
        p_value < 0.1,
        driver == "vb"
      ),
    by = "point"
  ) %>%
  mutate(
    prediction_2 = case_when(
      prediction %in% c(
        "rectiligne",
        "rectiligne bars"
      ) ~ "rectiligne",
      
      prediction %in% c(
        "sinueux",
        "sinueux bars"
      ) ~ "sinueux",
      
      TRUE ~ prediction
    ),
    
    prediction_aval_2 = case_when(
      prediction_aval %in% c(
        "rectiligne",
        "rectiligne bars"
      ) ~ "rectiligne",
      
      prediction_aval %in% c(
        "sinueux",
        "sinueux bars"
      ) ~ "sinueux",

      TRUE ~ prediction_aval
    )
  ) %>%
  mutate(relation_unique = paste(prediction_2, prediction_aval_2, sep = "-")
  )


st_write(Discon_final_signi_vb, "vb_final_geom.gpkg", delete_layer = TRUE)


abc <- Discon_final_signi_vb %>%
  filter(
    relation_unique %in% c(
      "meandre actif-rectiligne",
      "meandre actif-sinueux",
      "sinueux-tresse",
      "sinueux-divagant",
      "sinueux-meandre actif",
      "rectiligne-tresse",
      "rectiligne-divagant",
      "rectiligne-meandre actif",
      "divagant-sinueux",
      "tresse-divagant",
      "tresse-sinueux",
      "tresse-rectiligne"
    )
    # "rectiligne-sinueux bars",
    # "reservoir-sinueux",
    # "rectiligne bars-sinueux",
    # "meandre-tresse",
    # "rectiligne bars-tresse",
    # "divagant-rectiligne bars",
    # "anabranche-sinueux",
    # "rectiligne-rectiligne bars",
    # "divagant-tresse",
    # "divagant-sinueux",
    # "divagant-sinueux bars",
    # "sinueux-sinueux bars",
    # "rectiligne-reservoir",
    # "ile eparses-sinueux bars",
    # "rectiligne bars-sinueux bars",
    # "ile eparses-sinueux",
    # "sinueux bars-tresse",
    # "rectiligne-sinueux",
    # "meandre actif-rectiligne bars",
    # "meandrce passif-sinueux bars",
    # "meandre passif-reservoir",
    # "anastomose-ile eparses",
    # "anabranche-rectiligne",
    # "ile eparses-rectiligne",
    # "anabranche-rectiligne bars",
    # "reservoir-sinueux bars",
    # "meandre passif-rectiligne",
    # "meandre actif-sinueux",
    # "anastomose-sinueux",
    # "anabranche-reservoir",
    # "ile eparses-meandre passif",
    # "anabranche-ile eparses",
    # "divagant-reservoir",
    # "anastomose-rectiligne",
    # "ile eparses-reservoir",
    # "rectiligne bars-reservoir",
    # "meandre actif-sinueux bars",
    # "meandre passif-rectiligne bars",
    # "divagant-meandre actif",
    # "ile eparses-meandre actif",
    # "meandre actif-rectiligne",
    # "meandre actif-meandre passif",
    # "anabranche-sinueux bars",
    # "ile eparses-rectiligne bars",
    # "anabranche-divagant",
    # "sinueux-tresse",
    # "anastomose-sinueux bars",
    # "anastomose-rectiligne bars",
    # "meandre actif-tresse",
    # "divagant-rectiligne",
    # "rectiligne-tresse"
    # )
  )


abc <- abc %>%
  mutate(
    geom = st_sfc(
      lapply(st_geometry(.), function(x) {
        coords <- st_coordinates(x)
        st_point(coords[nrow(coords), 1:2])
      }),
      crs = st_crs(.)
    )
  ) %>%
  st_as_sf() %>%
  mutate(
    geom = st_zm(
      geom,
      drop = TRUE,
      what = "ZM"
    )
  ) %>%
  st_transform(2154)

st_write(abc, "vb_final_geom_significatif.gpkg", delete_layer = TRUE)


