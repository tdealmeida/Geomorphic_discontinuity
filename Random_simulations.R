# ==============================================================================
# SIMULATIONS ALEATOIRES ET EVALUATION DE L'ASSOCIATION ENTRE TRANSITIONS
# MORPHOLOGIQUES ET FACTEURS DE CONTROLE (DRIVERS)
#
# Objectif : comparer les distances observées entre les transitions de styles
# morphologiques et les points associés aux différents drivers (ROE,
# confluences et largeur du fond de vallée) à une distribution de distances
# obtenue par simulations de positions aléatoires le long des axes.
#
# Entrées principales :
# - Discon_final : transitions observées, classes amont/aval et distances
#   observées vers les drivers ;
# - DGO_transition : géométrie/mesures permettant de déterminer la longueur
#   maximale de chaque axe ;
# - points_roe, point_confluence et point_vb : positions des drivers ;
""
# Sorties principales :
# - simulation_resultats : distances simulées et observées par point et driver ;
# - p_points, p_globales_points, p_transitions et p_globales : indicateurs
#   statistiques calculés à différentes échelles ;
# - ratio_transitions, ratio_global_drivers et ratio_global_seuils :
#   comparaisons des proportions observées et attendues ;
# - graphiques des ratios par transition et selon le seuil de distance.
#
# Paramètres généraux : 1 000 simulations et tolérance aval de 600 m.
# ==============================================================================

# Fixe la graine aléatoire afin de rendre les simulations reproductibles.
set.seed(123)

# Définit le nombre de simulations et la tolérance maximale pour
# accepter un driver situé en aval de la position simulée.
nsim <- 1000
tol  <- 600

# Prépare la table des transitions observées : la géométrie est retirée,
# puis les lignes incomplètes sur les distances et la classe du centroïde
# sont exclues. Seules les variables utiles à l’analyse sont conservées.
all_points <- Discon_final %>%
  st_drop_geometry() %>%
  filter(
    !is.na(distance_centroides_successifs),
    !is.na(distance_points_successifs),
  ) %>%
  select(
    axis,
    ID_styles,
    prediction,
    prediction_aval,
    measure,
    starts_with("dist_")
  )

# Calcule, pour chaque axe, la plus grande mesure longitudinale. Cette
# valeur sert de borne supérieure pour tirer les positions aléatoires.
max_axis <- DGO_transition %>%
  st_drop_geometry() %>%
  group_by(axis) %>%
  summarise(
    max_measure = max(measure),
    .groups = "drop"
  )

all_points <- all_points %>% 
  left_join(max_axis, by = "axis")


# Fonction de simulation pour un driver donné. Pour chaque point observé,
# une position aléatoire est tirée sur son axe, puis la distance au driver
# le plus proche est calculée. Un driver aval n’est retenu que si sa distance
# reste inférieure ou égale à la tolérance définie.
simulation_driver <- function(all_points,
                              driver_points,
                              driver_name,
                              nsim = 1000,
                              tolerance = 600){
  
  # Regroupe les mesures des drivers par axe et les trie par ordre croissant.
  driver_list <- split(driver_points$measure, driver_points$axis)
  driver_list <- lapply(driver_list, function(x) sort(na.omit(x)))
  
  # Préalloue une liste pour stocker les résultats de chaque simulation.
  simulations <- vector("list", nsim)
  
  # Initialise une barre de progression pour suivre les simulations.
  pb <- progress_bar$new(
    format = paste0(
      driver_name,
      " [:bar] :percent | simulation :current/:total | ETA: :eta"
    ),
    total = nsim,
    clear = FALSE,
    width = 60
  )
  
  # Répète le tirage aléatoire et le calcul des distances nsim fois.
  for(s in seq_len(nsim)){
    
    pb$tick()
    
    # Tire une position indépendante pour chaque point, entre zéro et la
    # longueur maximale de l’axe correspondant.
    mesure_sim <- runif(
      nrow(all_points),
      min = 0,
      max = all_points$max_measure
    )
    
    dist_sim <- rep(NA_real_, nrow(all_points))
    
    for(i in seq_len(nrow(all_points))){
      
      drv <- driver_list[[all_points$axis[i]]]
      
      if(is.null(drv))
        next
      
      pt <- mesure_sim[i]
      
      # Sépare les drivers situés en amont et en aval de la position simulée.
      ## Driver en amont (mesure >= transition)
      amont <- drv[drv >= pt]
      
      ## Driver en aval (mesure < transition)
      aval <- drv[drv < pt]
      
      d_amont <- Inf
      if(length(amont) > 0)
        d_amont <- min(amont) - pt
      
      d_aval <- Inf
      if(length(aval) > 0){
        
        d_aval <- pt - max(aval)
        
        # Écarte le driver aval s’il est trop éloigné ; le driver amont, lui,
        # n’est pas soumis à cette tolérance dans cette implémentation.
        if(d_aval > tolerance)
          d_aval <- Inf
      }
      
      d <- min(d_amont, d_aval)
      
      if(is.finite(d))
        dist_sim[i] <- d
      
    }
    
    # Stocke les distances obtenues pour cette itération, avec l’identifiant
    # de simulation et l’index du point observé.
    simulations[[s]] <- tibble(
      simulation = s,
      point = seq_len(nrow(all_points)),
      dist_sim = dist_sim
    )
    
  }
  
  simulations <- bind_rows(simulations)
  
  # Reconstitue les informations observées et associe à chaque point la
  # distance observée correspondant au driver traité.
  observations <- all_points %>%
    transmute(
      point = seq_len(nrow(all_points)),
      axis,
      ID_styles,
      prediction,
      prediction_aval,
      measure,
      dist_obs = .data[[paste0("dist_", driver_name)]]
    )
  
  left_join(simulations, observations, by = "point") %>%
    mutate(driver = driver_name)
}

# Définit les drivers inclus dans les simulations. Les lignes commentées
# permettent d’ajouter d’autres catégories si leurs objets sont disponibles.
drivers <- list(
  roe          = points_roe,
  confluence   = point_confluence,
  vb           = point_vb
)

# Lance successivement les simulations pour chaque driver, puis rassemble
# tous les résultats dans une seule table.
simulation_resultats <- bind_rows(
  
  lapply(
    
    names(drivers),
    
    function(x){
      
      simulation_driver(
        
        all_points = all_points,
        
        driver_points = drivers[[x]],
        
        driver_name = x,
        
        nsim = nsim,
        
        tolerance = tol
        
      )
      
    }
    
  )
  
)


# Calcule une p-value empirique pour chaque point et chaque driver : elle
# correspond à la proportion (avec correction +1) de distances simulées
# inférieures ou égales à la distance observée. Le rang compare également
# la distance observée à l’ensemble des distances simulées.
pvalue_point <- function(df){
  
  df %>%
    
    group_by(driver, point) %>%
    
    summarise(
      
      axis = first(axis),
      
      ID_styles = first(ID_styles),
      
      prediction = first(prediction),
      
      prediction_aval = first(prediction_aval),
      
      dist_obs = first(dist_obs),
      
      n_sim = sum(!is.na(dist_sim)),
      
      p_value = ifelse(
        is.na(first(dist_obs)),
        NA_real_,
        (sum(dist_sim <= first(dist_obs), na.rm = TRUE) + 1) / (n_sim + 1)
      ),

      rang = ifelse(
        is.na(first(dist_obs)),
        NA_real_,
        rank(c(dist_sim, first(dist_obs)),
             ties.method = "average")[1000 + 1] / (1000 + 1)
      ),
      
      .groups = "drop"
      
    )
  
}

# Extrait les simulations associées à un point particulier pour examiner
# individuellement la distribution des distances du driver confluence.
p_points <- pvalue_point(simulation_resultats)


# Résume les p-values à l’échelle de chaque driver en comptant les points
# dont la p-value est inférieure à 0,1, puis calcule leur proportion.
pvalue_globale_points <- function(p_points){
  
  p_points %>%
    group_by(driver) %>%
    summarise(
      
      n_points = n(),
      
      n_significatifs = sum(p_value < 0.1, na.rm = TRUE),
      
      proportion_significative = n_significatifs / n_points,
      
      .groups = "drop"
      
    )
}

p_globales_points <- pvalue_globale_points(p_points)





# Calcule une p-value par combinaison de driver et de transition de classes.
# Les distances sont d’abord moyennées par simulation, puis la moyenne
# observée est comparée à la distribution des moyennes simulées.
pvalue_transition <- function(df){
  
  df %>%
    
    group_by(driver,
             prediction,
             prediction_aval,
             simulation) %>%
    
    summarise(
      
      D_sim = mean(dist_sim,na.rm=TRUE),
      
      D_obs = mean(dist_obs,na.rm=TRUE),
      
      .groups="drop"
      
    ) %>%
    
    group_by(driver,
             prediction,
             prediction_aval) %>%
    
    summarise(
      
      D_obs = first(D_obs),
      
      p_value = (sum(D_sim <= first(D_obs))+1)/(n()+1),
      
      n = n(),
      
      .groups="drop"
      
    )
  
}
p_transitions <- pvalue_transition(simulation_resultats)


# Évalue globalement chaque driver à partir de la médiane des distances :
# la médiane observée est comparée aux médianes obtenues dans chaque simulation.
pvalue_globale <- function(df){
  
  ## Distance observée
  obs <- df %>%
    group_by(driver) %>%
    summarise(
      obs_med = median(dist_obs, na.rm = TRUE),
      .groups = "drop"
    )
  
  ## Une médiane par simulation
  sim <- df %>%
    group_by(driver, simulation) %>%
    summarise(
      sim_med = median(dist_sim, na.rm = TRUE),
      .groups = "drop"
    )
  
  ## Calcul des statistiques
  sim %>%
    left_join(obs, by = "driver") %>%
    group_by(driver) %>%
    summarise(
      
      dist_obs_mediane = first(obs_med),
      
      dist_sim_mediane = median(sim_med, na.rm = TRUE),
      
      diff = dist_sim_mediane - dist_obs_mediane,
      
      n_sim = sum(!is.na(sim_med)),
      
      n_inf = sum(sim_med <= first(obs_med), na.rm = TRUE),
      
      p_value = (n_inf + 1) / (n_sim + 1),
      
      rang = rank(
        c(sim_med, first(obs_med)),
        ties.method = "average"
      )[n_sim + 1],
      
      percentile = 100 * (n_sim - rang + 1) / n_sim,
      
      .groups = "drop"
      
    )
  
}
p_globales <- pvalue_globale(simulation_resultats)


