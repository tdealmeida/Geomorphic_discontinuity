
# Abréviations
noms <- c(
  "anabranche" = "AnB",
  "anastomose" = "Ana",
  "divagant" = "Wan",
  "ile eparses" = "Isl",
  "meandre actif" = "Am",
  "meandre passif" = "Pm",
  "rectiligne" = "Str",
  "rectiligne bars" = "StB",
  "sinueux" = "Sin",
  "sinueux bars" = "SnB",
  "tresse" = "Bra",
  "reservoir" = "Res"
)

# Ordre souhaité
ordre <- c(
  "AnB", "Ana", "Wan", "Isl",
  "Am", "Pm", "Str", "StB",
  "Sin", "SnB", "Bra", "Res"
)

ordre_long <- c(
  "anabranche",
  "anastomose",
  "divagant",
  "ile eparses",
  "meandre actif",
  "meandre passif",
  "rectiligne",
  "rectiligne bars",
  "sinueux",
  "sinueux bars",
  "tresse",
  "reservoir"
)


ordre_long_2 <- c(
  "rectiligne",
  "sinueux",
  "meandre passif",
  "ile eparses",
  "anastomose",
  "rectiligne bars",
  "sinueux bars",
  "meandre actif",
  "divagant",
  "anabranche",
  "tresse",
  "reservoir"
)

# ==========================================================
# Matrice de transition idem sauf en %
# ==========================================================
matrice_transitions <- resultat_style_final %>%
  filter(
    !is.na(prediction),
    !is.na(prediction_aval)
  ) %>%
  st_drop_geometry() %>%
  arrange(axis, ID_styles) %>%
  group_by(axis) %>%
  mutate(
    prediction_suivante = lead(prediction)
  ) %>%
  ungroup() %>%
  filter(!is.na(prediction_suivante)) %>%
  count(prediction, prediction_suivante) %>%
  pivot_wider(
    names_from = prediction_suivante,
    values_from = n,
    values_fill = 0
  )

# Renommer les styles
matrice_transitions$prediction <- noms[matrice_transitions$prediction]

colnames(matrice_transitions)[-1] <- noms[colnames(matrice_transitions)[-1]]

matrice_transitions <- as.data.frame(matrice_transitions)

rownames(matrice_transitions) <- matrice_transitions$prediction

matrice_transitions$prediction <- NULL

# Ajouter lignes et colonnes manquantes
for(x in setdiff(ordre, rownames(matrice_transitions))){
  matrice_transitions[x, ] <- 0
}

for(x in setdiff(ordre, colnames(matrice_transitions))){
  matrice_transitions[[x]] <- 0
}

matrice_transitions <- matrice_transitions[
  ordre,
  ordre
]

# Pourcentages par ligne
tot_lignes <- rowSums(matrice_transitions)

mat_aff <- matrix(
  "",
  nrow = nrow(matrice_transitions),
  ncol = ncol(matrice_transitions),
  dimnames = dimnames(matrice_transitions)
)

for(i in seq_len(nrow(matrice_transitions))){
  
  for(j in seq_len(ncol(matrice_transitions))){
    
    # Diagonale
    if(i == j){
      
      mat_aff[i, j] <- "--"
      
    } else if(tot_lignes[i] == 0){
      
      mat_aff[i, j] <- "0"
      
    } else{
      
      mat_aff[i, j] <- sprintf(
        "%.1f\\%%",
        100 * matrice_transitions[i, j] /
          tot_lignes[i]
      )
      
      # mat_aff[i, j] <- sprintf(
      #   "%.1f",
      #   100 * matrice_transitions[i, j] /
      #     tot_lignes[i]
      # )
      
    }
    
  }
  
}

# Ajouter  Total
mat_aff <- cbind(
  Style = rownames(mat_aff),
  mat_aff
)

rownames(mat_aff) <- NULL

# Colonne vide pour le multirow
mat_aff <- cbind(
  vide = "",
  mat_aff
)


# Tableau LaTeX
kbl(
  mat_aff,
  format = "latex",
  booktabs = TRUE,
  escape = FALSE,
  caption = "Transition matrix between successive river styles (row percentages).",
  align = c(
    "c",
    "l",
    rep("c", ncol(mat_aff) - 2)
  )
) %>%
  add_header_above(
    c(
      " " = 2,
      "Upstream river style" = ncol(mat_aff) - 2
    )
  ) %>%
  kable_styling(
    latex_options = c(
      "hold_position",
      "scale_down"
    ),
    font_size = 10
  )



# ==========================================================
# Tableau comparatif nombre significant des limites associés selon plusieurs configurations
# ==========================================================
nb_drivers <- p_points %>%
  filter(driver %in% c("vb", "confluence", "roe")) %>%
  group_by(driver) %>%
  summarise(
    p_value_01 = sum(p_value < 0.1, na.rm = TRUE),
    p_value_05 = sum(p_value < 0.05, na.rm = TRUE),
    dist_1000 = sum(dist_obs < 1000, na.rm = TRUE),
    .groups = "drop"
  )

print(nb_drivers)


# ==========================================================
# Tableau comparatif des drivers avec informations générales
# ==========================================================
nb_points <- data.frame(
  driver = c("confluence", "vb", "roe"),
  nb_points = c(
    nrow(point_confluence),
    nrow(point_vb),
    nrow(points_roe)
  )
)

# Nombre de points significatifs par driver
nb_points_signi <- p_points %>%
  filter(
    driver %in% c("vb", "confluence", "roe"),
    p_value < 0.1
  ) %>%
  group_by(driver) %>%
  summarise(
    nb_points_signi = n(),
    .groups = "drop"
  )

# Tableau récapitulatif final
df_recap <- p_globales %>%
  select(
    driver,
    dist_obs_mediane,
    dist_sim_mediane,
    p_value
  ) %>%
  left_join(nb_points, by = "driver") %>%
  left_join(nb_points_signi, by = "driver") %>%
  select(
    driver,
    nb_points,
    dist_obs_mediane,
    dist_sim_mediane,
    p_value,
    nb_points_signi
  )

nb_total <- nrow(all_points)

df_recap <- df_recap %>%
  mutate(
    proportion_total = (nb_points_signi / nb_total) *100,
    pourcentage_signi_inverse = (nb_points_signi / nb_points) * 100
  )

print(df_recap)

