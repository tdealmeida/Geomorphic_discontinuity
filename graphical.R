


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




# ============================================
# Plan factorielle dans les 3 dimensions
# ============================================
# Scores utilisés pour les graphiques
scores_lda <- scores %>%
  filter(!is.na(prediction))

scores_lda$grp <- factor(scores_lda$prediction)

# Pourcentage de variance expliqué par chaque axe discriminant
var_exp <- (lda_mod$svd^2) / sum(lda_mod$svd^2) * 100

# Nommer les axes
names(var_exp) <- paste0("LD", seq_along(var_exp))

# Variables utilisées dans la LDA + variables supplémentaires
vars_corr <- cbind(
  vars,
  ACW = resultat_style$mean_AC
  # VB = resultat_style$mean_VB
)

# Corrélations avec les 3 axes
corr <- cor(
  vars_corr[ok, ],
  scores_lda[, c("LD1", "LD2", "LD3")],
  use = "pairwise.complete.obs"
)

corr <- as.data.frame(corr)
corr$var <- rownames(corr)

corr$var <- dplyr::recode(
  corr$var,
  
  "step_WC" = "Δ W",
  "mean_ACW_star" = "W*",
  "Sinuosity_meander_2" = "SI",
  "iles_veget" = "Islands",
  "mean_WC" = "W",
  "multi_chenaux_index" = "MI",
  "mean_idx_water" = "WI"
)

centroids <- scores_lda %>%
  mutate(
    grp_anglais = recode(grp,
                         "rectiligne"        = "Straight",
                         "rectiligne bars"   = "Straight with alternate bars",
                         "sinueux"           = "Sinuous",
                         "sinueux bars"      = "Sinuous with bars",
                         "meandre actif"     = "Active meandering",
                         "meandre passif"    = "Passive meandering",
                         "tresse"            = "Braided",
                         "ile eparses"       = "Sparse islands",
                         "divagant"          = "Wandering",
                         "anastomose"        = "Anastomosed",
                         "anabranche"        = "Anabranching",
                         "reservoir"         = "Reservoir",
                         "intermittent"      = "Intermittent",
    )
  ) %>%
  group_by(grp_anglais) %>%
  summarise(
    LD1 = mean(LD1),
    LD2 = mean(LD2),
    .groups = "drop"
  )

scores_lda <- scores_lda %>%
  mutate(
    grp_anglais = recode(grp,
                         "rectiligne"        = "Straight",
                         "rectiligne bars"   = "Straight with alternate bars",
                         "sinueux"           = "Sinuous",
                         "sinueux bars"      = "Sinuous with bars",
                         "meandre actif"     = "Active meandering",
                         "meandre passif"    = "Passive meandering",
                         "tresse"            = "Braided",
                         "ile eparses"       = "Sparse islands",
                         "divagant"          = "Wandering",
                         "anastomose"        = "Anastomosed",
                         "anabranche"        = "Anabranching",
                         "reservoir"         = "Reservoir",
                         "intermittent"      = "Intermittent",
    )
  )

palette_lits <- c(
  # Couleurs froides
  "Straight" = "#4BB8FA",
  "Sinuous" = "#2C5EAD",
  "Passive meandering" = "#121358",
  "Anastomosed" = "#3E7B27",
  "Anabranching" = "#6B4E2E",      # plus sombre, plus distinct
  "Sparse islands" = "#8FD694",    # un peu plus clair
  
  # Couleurs chaudes
  "Straight with alternate bars" = "#E7D283",
  "Sinuous with bars" = "#FCB429",
  "Active meandering" = "#D96C0E",
  "Braided" = "#DD0303",
  "Wandering" = "#7A1073",
  
  # Autres
  "Reservoir" = "#9E9E9E"
)

# LIMITES DES AXES
lims <- list(
  LD1 = c(-15, 10),
  LD2 = c(-15, 10),
  LD3 = c(-15, 10)
)


# FONCTION GRAPHIQUE
plot_lda_corr <- function(x, y) {
  
  # Limites du plan

  xlim_data <- lims[[x]]
  ylim_data <- lims[[y]]
  
  # On ajoute de l'espace à droite et en haut
  # uniquement pour le cercle
  xlim_plot <- c(
    xlim_data[1],
    xlim_data[2] + 4
  )
  
  ylim_plot <- c(
    ylim_data[1],
    ylim_data[2] + 4
  )
  
  
  # Centroïdes
  centroids <- scores_lda %>%
    group_by(grp_anglais) %>%
    summarise(
      x0 = mean(.data[[x]]),
      y0 = mean(.data[[y]]),
      .groups = "drop"
    )
  
  
  # POSITION DU CERCLE
  # Position relative au coin supérieur droit
  centre_x <- xlim_data[2] - 2
  centre_y <- ylim_data[2] 
  
  rayon <- 3
  
  
  # Cercle
  theta <- seq(
    0,
    2 * pi,
    length.out = 200
  )
  
  circle <- data.frame(
    x = centre_x + rayon * cos(theta),
    y = centre_y + rayon * sin(theta)
  )
  
  
  # Corrélations
  corr_plot <- corr %>%
    mutate(
      xend = centre_x + .data[[x]] * rayon,
      yend = centre_y + .data[[y]] * rayon
    )
  
  
  # Graphique
  ggplot(
    scores_lda,
    aes(
      .data[[x]],
      .data[[y]],
      colour = grp_anglais
    )
  ) +
    
  # INDIVIDUS
  geom_point(
    alpha = 0.1,
    size = 1
  ) +
    
  # ELLIPSES
  stat_ellipse(
    linewidth = 0.8
  ) +
    
  # LIGNES DE SÉPARATION
  # ligne sous le cercle
  geom_segment(
    aes(
      x = centre_x - rayon - 0.5,
      xend = centre_x + rayon + 0.5,
      y = centre_y - rayon - 0.5,
      yend = centre_y - rayon - 0.5
    ),
    inherit.aes = FALSE,
    colour = "grey60",
    linewidth = 0.5
  ) +
    
    # ligne à gauche du cercle
    geom_segment(
      aes(
        x = centre_x - rayon - 0.5,
        xend = centre_x - rayon - 0.5,
        y = centre_y - rayon - 0.5,
        yend = centre_y + rayon + 0.5
      ),
      inherit.aes = FALSE,
      colour = "grey60",
      linewidth = 0.5
    ) +
    
  # CERCLE
  geom_path(
    data = circle,
    aes(x, y),
    inherit.aes = FALSE,
    colour = "grey40",
    linewidth = 0.7
  ) +
    

  # AXE HORIZONTAL DU CERCLE
  geom_segment(
    aes(
      x = centre_x - rayon,
      xend = centre_x + rayon,
      y = centre_y,
      yend = centre_y
    ),
    inherit.aes = FALSE,
    linetype = 2,
    colour = "grey70",
    linewidth = 0.4
  ) +
    
  # AXE VERTICAL DU CERCLE
  geom_segment(
    aes(
      x = centre_x,
      xend = centre_x,
      y = centre_y - rayon,
      yend = centre_y + rayon
    ),
    inherit.aes = FALSE,
    linetype = 2,
    colour = "grey70",
    linewidth = 0.4
  ) +
    
  # VARIABLES
  geom_segment(
    data = corr_plot,
    aes(
      x = centre_x,
      y = centre_y,
      xend = xend,
      yend = yend
    ),
    inherit.aes = FALSE,
    arrow = arrow(
      length = unit(0.12, "cm")
    ),
    colour = "black",
    linewidth = 0.5
  ) +
    
    geom_text_repel(
      data = corr_plot,
      aes(
        x = xend,
        y = yend,
        label = var
      ),
      inherit.aes = FALSE,
      colour = "black",
      size = 2.3,
      box.padding = 0.35,
      point.padding = 0.15,
      force = 1,
      max.overlaps = Inf,
      seed = 123,
      segment.colour = "grey50",
      segment.size = 0.3
    ) +
    

  # CENTROÏDES
  geom_point(
    data = centroids,
    aes(
      x = x0,
      y = y0,
      fill = grp_anglais
    ),
    inherit.aes = FALSE,
    shape = 21,
    colour = "black",
    stroke = 0.8,
    size = 2
  ) +
    
    geom_text_repel(
      data = centroids,
      aes(
        x = x0,
        y = y0,
        label = grp_anglais
      ),
      inherit.aes = FALSE,
      colour = "black",
      fontface = "bold",
      size = 2.5,
      box.padding = 1,
      point.padding = 0.5,
      force = 9,
      seed = 123,
      segment.colour = "grey20",
      segment.size = 0.5,
      segment.alpha = 0.8,
      min.segment.length = 0,
      max.overlaps = Inf
    ) +
    

  # LIMITES DU PANNEAU
  scale_x_continuous(
    limits = xlim_plot,
    breaks = seq(
      xlim_data[1],
      xlim_data[2],
      by = 5
    ),
    expand = c(0, 0)
  ) +
    
    scale_y_continuous(
      limits = ylim_plot,
      breaks = seq(
        ylim_data[1],
        ylim_data[2],
        by = 5
      ),
      expand = c(0, 0)
    ) +
    

  # COULEURS
  scale_colour_manual(
    values = palette_lits,
    na.value = "black"
  ) +
    
    scale_fill_manual(
      values = palette_lits,
      na.value = "black"
    ) +
    

  # LABELS
  labs(
    x = sprintf(
      "%s (%.1f%%)",
      x,
      var_exp[x]
    ),
    y = sprintf(
      "%s (%.1f%%)",
      y,
      var_exp[y]
    )
  ) +
    

  # AXES PRINCIPAUX
  geom_segment(
    aes(
      x = xlim_data[1],
      xend = xlim_data[2],
      y = ylim_data[1],
      yend = ylim_data[1]
    ),
    inherit.aes = FALSE,
    colour = "black",
    linewidth = 1
  ) +
    
    geom_segment(
      aes(
        x = xlim_data[1],
        xend = xlim_data[1],
        y = ylim_data[1],
        yend = ylim_data[2]
      ),
      inherit.aes = FALSE,
      colour = "black",
      linewidth = 1
    ) +
    
    coord_fixed(
      ratio = 1
    ) +
    
  # THÈME
  theme_classic(
    base_size = 11
  ) +
    
    theme(
      # aspect.ratio = 1,
      legend.position = "none",
      axis.line = element_blank()
    )
}



# LES 3 PLANS FACTORIELS
p12 <- plot_lda_corr(
  "LD1",
  "LD2"
)

p13 <- plot_lda_corr(
  "LD1",
  "LD3"
)

figure_LDA <- (p12 | p13) +
  plot_annotation(
    tag_levels = "A"
  )


ggsave(
  filename = "Plot/Figure_LDA_correlations.png",
  plot = figure_LDA,
  width = 10,
  height = 5,
  units = "in",
  dpi = 600,
  bg = "white"
)


# ============================================================
# UPSET PLOT DES POINTS SIGNIFICATIFS 600 X 400
# ============================================================

p_points_signi_total <- p_points %>%
  filter(
    p_value < 0.1
  )

upset_data_all <- p_points_signi_total %>%
  
  distinct(
    point,
    driver
  ) %>%
  
  mutate(
    significant = TRUE
  ) %>%
  
  pivot_wider(
    names_from = driver,
    values_from = significant,
    values_fill = FALSE
  ) %>%
  mutate(
    "Transverse structure" = replace_na(
      roe,
      FALSE
    ),
    "Tributary confluence" = replace_na(
      confluence,
      FALSE
    ),
    
    "Valley-floor change" = replace_na(
      vb,
      FALSE
    )
  ) %>%
  select(
    point,
    "Transverse structure",
    "Tributary confluence",
    "Valley-floor change"
  ) %>%
  mutate(
    n_drivers =
      rowSums(
        across(
          c(
            "Transverse structure",
            "Tributary confluence",
            "Valley-floor change"
          )
        )
      )
  )


# 2. TOTAL DE POINTS SIGNIFICATIFS PAR DRIVER

n_total_driver <- c(
  
  "Transverse structure" =
    sum(upset_data_all$"Transverse structure"),
  
  "Tributary confluence" =
    sum(upset_data_all$"Tributary confluence"),
  
  "Valley-floor change" =
    sum(upset_data_all$"Valley-floor change")
)


# 3. POINTS COMBINÉS
# ============================================================
# On garde uniquement les points significatifs
# pour au moins 2 drivers.
upset_data <- upset_data_all %>%
  
  filter(
    n_drivers >= 2
  )



# 4. NOMBRE DE POINTS COMBINÉS PAR DRIVER
n_combined_driver <- c(
  "Transverse structure" =
    sum(upset_data$"Transverse structure"),  
  "Tributary confluence" =
    sum(upset_data$"Tributary confluence"),
  "Valley-floor change" =
    sum(upset_data$"Valley-floor change")
)

# 5. POURCENTAGE
#
# % = points significatifs du driver qui sont combinés
#     -----------------------------------------------
#     total des points significatifs du driver
#

pct_combined <- 100 *
  n_combined_driver /
  n_total_driver



# 6. TABLEAU DE CONTRÔLE
set_stats <- tibble(
  
  driver = names(
    n_combined_driver
  ),
  
  n_combined = as.numeric(
    n_combined_driver
  ),
  
  n_total = as.numeric(
    n_total_driver
  ),
  
  pct_combined = as.numeric(
    pct_combined
  )
) %>%
  
  arrange(
    n_combined
  )

# 7. UPSET
upset(
  
  upset_data,
  
  intersect = c(
    # "Slope",
    "Valley-floor change",
    "Tributary confluence",
    # "Embankment",
    "Transverse structure"
  ),
  
  min_size = 1,

  sort_intersections = "descending")+
  
  theme(
    # axis.text.y = element_text(size = 14),
    axis.title.x = element_blank(),
    axis.title = element_blank()
  )

# 8. AJOUT DES % SUR LE SET SIZE

# Ordre des drivers correspondant au nombre
# de points combinés croissant

pct_plot <- set_stats %>%
  arrange(
    n_combined
  )


# Positions verticales de tes 5 barres
y_positions <- c(
  0.178,
  # 0.168,
  0.26,
  # 0.28,
  0.345
)

# Afficher l'UpSet
grid.newpage()

upset(
  upset_data,
  intersect = c(
    "Valley-floor change",
    "Tributary confluence",
    "Transverse structure"
  ),
  
  min_size = 1,
  
  sort_intersections = "descending"
)


# Ajouter automatiquement les %
for(i in seq_len(nrow(pct_plot))){
  
  grid.text(
    
    paste0(
      round(
        pct_plot$pct_combined[i],
        1
      ),
      "%"
    ),
    
    x = 0.2,
    
    y = y_positions[i],
    
    gp = gpar(
      col = "white",
      fontsize = 8
    )
  )
}



# ============================================
# heatmap N significtaif  1000x500
# ============================================
transition_results <- p_points %>%
  group_by(driver, prediction, prediction_aval) %>%
  summarise(
    n_total = n(),
    n_positive = sum(p_value < 0.1, na.rm = TRUE),
    .groups = "drop"
  ) %>%
  
  ## On garde uniquement les combinaisons avec suffisamment
  ## de transitions
  filter(n_total > 5) %>%
  
  mutate(
    pct_positive = 100 * n_positive / n_total,
    
    ## Traduction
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
    ),
    
    ## Ordre des types
    prediction = factor(
      prediction,
      levels = c(
        "Reservoir",
        "Braided",
        "Anabranching",
        "Wandering",
        "Active meandering",
        "Sinuous with bars",
        "Straight with alternate bars",
        "Anastomosed",
        "Sparse islands",
        "Passive meandering",
        "Sinuous",
        "Straight"
      )
    ),
    
    prediction_aval = factor(
      prediction_aval,
      levels = c(
        "Reservoir",
        "Braided",
        "Anabranching",
        "Wandering",
        "Active meandering",
        "Sinuous with bars",
        "Straight with alternate bars",
        "Anastomosed",
        "Sparse islands",
        "Passive meandering",
        "Sinuous",
        "Straight"
      )
    ),
    
    ## Ordre + noms des drivers
    driver = factor(
      driver,
      levels = c(
        "roe",
        "confluence",
        "vb"
      ),
      labels = c(
        "Transverse structure",
        "Tributary confluence",
        "Valley-floor changes"
      )
    )
  )


ggplot(
  transition_results,
  aes(
    x = prediction_aval,
    y = prediction,
    fill = pct_positive
  )
) +
  
  geom_tile(
    color = "white"
  ) +
  
  facet_wrap(
    ~driver,
    ncol = 3
  ) +
  
  scale_fill_gradientn(
    colours = c(
      "#E5E7E6",  # 0 %
      "#EEE6D8",  # 5 %
      "#E8D5B5",  # 10 %
      "#DAAB3A",  # 15 %
      "#D09337",  # 20 %
      "#B67332",  # 25 %
      "#A45B26",  # 30 %
      "#93441A",  # 40 %
      "#7C3410",  # 50 %
      "#662506",  # 60 %
      "#3F1605"   # 100 %
    ),
    values = scales::rescale(
      c(0, 5, 10, 15, 20, 25, 30, 40, 50, 60, 100)
    ),
    breaks = c( 10, 30, 50, 100),
    labels = c("10", "30", "50", "100"),
    na.value = "grey50",
    name = "% significant geomorphic\nboundaries (p < 0.1)"
  ) +
  
  coord_equal() +
  
  theme_minimal(
    base_size = 12
  ) +
  
  theme(
    axis.text.x = element_text(
      angle = -60,
      hjust = 0,
      vjust = 1
    ),
    legend.title = element_text(
      vjust = 1.2),
    legend.position = "bottom",
    panel.grid = element_blank(),
    strip.text = element_text(
      face = "bold"
    )
  ) +
  
  labs(
    x = "Downstream",
    y = "Upstream"
  )



# ============================================
# boxplot cendroit distance par driver 
# ============================================
p_points_wide <- p_points %>%
  dplyr::select(
    point,
    driver,
    p_value
  ) %>%
  tidyr::pivot_wider(
    names_from = driver,
    values_from = p_value,
    names_glue = "p_value_{driver}"
  )


Discon_final_v3 <- Discon_final %>%
  mutate(
    point = row_number()
  ) %>%
  left_join(
    p_points_wide,
    by = "point"
  )

Discon_final_v3ID <- Discon_final_v3 %>%
  filter(
    if_any(
      starts_with("p_value_"),
      ~ !is.na(.x) & .x < 0.1
    )
  )

# Mettre les p-values au format long
p_values_long <- Discon_final_v3 %>%
  select(point, starts_with("p_value_")) %>%
  pivot_longer(
    cols = starts_with("p_value_"),
    names_to = "driver",
    values_to = "p_value"
  ) %>%
  mutate(
    driver = sub("^p_value_", "", driver)
  )

# Associer la distance à chaque driver
plot_data <- Discon_final_v3 %>%
  st_drop_geometry() %>%
  select(point, distance_centroides_successifs) %>%
  inner_join(
    p_values_long,
    by = "point"
  ) %>%
  filter(
    !is.na(distance_centroides_successifs),
    !is.na(p_value),
    p_value < 0.1
  )

# Ordre des drivers selon la médiane 
plot_data <- plot_data %>% 
  mutate( driver = reorder(driver, distance_centroides_successifs,
                           FUN = median, na.rm = TRUE) 
  )
plot_data <- plot_data %>%
  mutate(
    driver = recode(
      driver,
      "confluence" = "Confluence",
      "roe" = "Barrier",
      "pente" = "Slope breaks",
      "urbain" = "Embankment",
      "vb" = "Geological breaks"
    )
  )

# Boxplot
# Violin plot
ggplot(
  plot_data,
  aes(
    x = reorder(driver, distance_centroides_successifs, median, na.rm = TRUE),
    y = distance_centroides_successifs,
    fill = driver
  )
) +
  
  geom_violin(
    width = 0.75,
    trim = TRUE,
    scale = "width",
    colour = "black",
    linewidth = 0.4,
    alpha = 0.85
  ) +
  
  stat_summary(
    fun = median,
    geom = "point",
    shape = 21,
    size = 3,
    fill = "white",
    colour = "black",
    stroke = 0.7
  ) +
  
  scale_fill_manual(
    values = c(
      "Confluence" = "grey70",
      "Barrier" = "grey70",
      "Geological breaks" = "grey70"
    )
  ) +
  
  labs(
    x = NULL,
    y = "Centroid distance"
  ) +
  
  coord_flip() +
  
  scale_y_continuous(
    limits = c(0, 8),
    breaks = seq(0, 8, by = 2),
    expand = expansion(mult = c(0, 0.02))
  ) +
  
  theme_classic(base_size = 14) +
  
  theme(
    text = element_text(
      family = "Arial"
    ),
    
    axis.title.x = element_text(
      size = 20,
      colour = "black"
    ),
    
    axis.text.x = element_text(
      size = 18,
      colour = "black"
    ),
    
    axis.text.y = element_text(
      size = 18,
      colour = "black"
    ),
    
    axis.line.y = element_blank(),
    axis.ticks.y = element_blank(),
    
    axis.line = element_line(
      linewidth = 0.5,
      colour = "black"
    ),
    
    axis.ticks = element_line(
      linewidth = 0.5,
      colour = "black"
    ),
    
    axis.ticks.length = unit(2, "mm"),
    
    panel.grid = element_blank(),
    
    legend.position = "none"
  )


moyennes_drivers <- plot_data %>%
  group_by(driver) %>%
  summarise(
    moyenne_distance = mean(
      distance_centroides_successifs,
      na.rm = TRUE
    ),
    median_distance = median(
      distance_centroides_successifs,
      na.rm = TRUE
    ),
    n = sum(!is.na(distance_centroides_successifs)),
    .groups = "drop"
  ) %>%
  arrange(desc(moyenne_distance))



# ============================================
# histo des distances au drivers des boundaries 600x 600
# ============================================
p_points_significatifs <- p_points %>%
  filter(
    driver %in% c("vb", "confluence", "roe"),
    p_value < 0.1,
    dist_obs <= 5000
  ) %>%
  mutate(
    driver = recode(
      driver,
      "vb" = "Valley-floor change",
      "confluence" = "Tributary confluence",
      "roe" = "Transverse structure"
    )
  )


ggplot(
  p_points_significatifs,
  aes(x = dist_obs)
) +
  
  geom_histogram(
    binwidth = 200,
    boundary = 0,
    color = "white"
  ) +
  
  facet_wrap(
    ~driver,
    scales = "free_y",
    ncol = 1
  ) +
  
  scale_x_continuous(
    breaks = seq(
      0,
      ceiling(max(p_points_significatifs$dist_obs, na.rm = TRUE) / 200) * 200,
      by = 1000
    ),
    expand = c(0, 0)
  ) +
  
  theme_minimal(base_size = 12) +
  
  labs(
    x = "Distance to the driver",
    y = "Number of boundaries",
    # title = "Distribution of distances",
    # subtitle = "Statistically significant points (p < 0.1)"
  ) +
  
  theme(
    strip.text = element_text(
      face = "bold",
      size = 14
    )
    # panel.grid = element_blank()
  )

