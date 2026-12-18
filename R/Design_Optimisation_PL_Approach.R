# Function to propose measurement times with PL-based approach for a specific
# combination of parameters of interest

design_optimisation_pl_approach <- function(
    s, data_prof_lik, x_dMod, g_dMod, error_dMod, p_delta, sim_pars, 
    prof_lik_pars, design_grid, num_t_opt, design_pars_raw, 
    estimation_initial_cond, mouse_counter_all, sim_data_list) {
  
  # Extract parameters for design approach
  conf_quantile <- prof_lik_pars$conf_quantile
  num_y_samples <- prof_lik_pars$num_y_samples
  
  # Transform vector with parameters of interest for design optimisation
  design_pars_pattern <- paste(design_pars_raw, collapse = "|")
  
  # Load (if s=1) or conduct (if s>1) conditioned parameter estimation
  if (s == 1){
    p_dMod <- estimation_initial_cond$p_dMod
    bestfit <- estimation_initial_cond$bestfit
    pouter <- estimation_initial_cond$pouter
    fixed_par <- estimation_initial_cond$fixed_par
    profiles <- estimation_initial_cond$profiles
    conf_threshold <- estimation_initial_cond$obj_value + conf_quantile
    
  } else {

    estimation_cond <- parameter_inference(
      x_dMod = x_dMod, g_dMod = g_dMod, error_dMod = error_dMod, p_delta = p_delta, 
      data = data_prof_lik, sim_pars = sim_pars, cond_on_new_input = T,
      default_profile_grid = F)
    
    p_dMod <- estimation_cond$p_dMod
    bestfit <- estimation_cond$bestfit
    pouter <- estimation_cond$pouter
    fixed_par <- estimation_cond$fixed_par
    profiles <- estimation_cond$profiles
    conf_threshold <- estimation_cond$obj_value + conf_quantile
  }
  
  # Design optimisation
  # Extract profile values from confidence intervals 
  par_names_var <- names(bestfit)
  profile_sig <- profiles[profiles$data <= conf_threshold, c(
    "whichPar", par_names_var, "data")] 
  minimum_profile_points <- min((profile_sig %>% count(whichPar))[, 2])
  
  # Extract parameter names for design optimisation
  bestfit_names <- names(bestfit)
  design_pars <- bestfit_names[grepl(design_pars_pattern, bestfit_names)]
  
  # Simulate trajectories for profile values from confidence intervals with 
  # corresponding estimated parameter vectors
  traj_sim_list <- list()
  for (param in design_pars){ 
    profile_sig_param <- profile_sig[profile_sig$whichPar == param, par_names_var]
    profile_sig_disc <- round(
      seq(1, nrow(profile_sig_param), length.out = min(100, minimum_profile_points)))
    traj_sim <- apply(
      profile_sig_param[profile_sig_disc, ], 1, function(pars_sim_var){
        pars_sim <- c(pars_sim_var, pouter[fixed_par])
        traj <- (g_dMod*x_dMod*p_dMod)(pars_sim, times = design_grid)
        if (!(0 %in% design_grid)){
          traj <- lapply(traj, function(df) df[-1, ])
        }
        return(traj)
      })
    traj_sim_list <- c(traj_sim_list, list(trajectories = traj_sim))
    names(traj_sim_list)[length(traj_sim_list)] <- param
  }
  
  # Combine simulated trajectories for each mouse
  traj_combined_list <- lapply(1:length(traj_sim_list[[1]][[1]]), function(j) {
    do.call(
      cbind,
      lapply(traj_sim_list, function(sub1) {
        do.call(
          cbind,
          lapply(sub1, function(sub2) {
            sub2[[j]][, 2]}))}))})
  
  # Calculate standardised width of the range of simulated trajectories for each mouse
  rel_diff <- lapply(traj_combined_list, function(df) {
    apply(df, 1, function(x) {
      (max(x) - min(x)) / mean(x)
    })
  })
  
  # Calculate score via the sum of standardised widths for each mouse
  score <- Reduce(`+`, rel_diff)
  
  # Extract optimised time point
  t_new <- as.numeric(design_grid[which(score == max(score))])
  
  
  ### Design analysis continued if more than one measurement time should be proposed
  if (num_t_opt > 1){
    
    # Create replicates of the currently available data set for enlarging with 
    # possible observations for the optimised measurement times
    data_extended_list <- replicate(num_y_samples, data_prof_lik, simplify = FALSE)
    initial_predictions <- list(
      bestfit = bestfit, traj_combined_list = traj_combined_list)
    
    # Loop through the proposal of the next optimal measurement times for this 
    # sequential step
    for (u in 2:num_t_opt){
      
      # Determine range of reasonable observations for previously determined
      # measurement time point based on predicted trajectories of 
      # initial design of this sequential step
      bestfit <- initial_predictions$bestfit
      traj_combined_list <- initial_predictions$traj_combined_list
      
      q <- qnorm(0.975, mean = 0, sd = exp(as.numeric(bestfit["sigma"])))
      traj_lower <- traj_combined_list[[mouse_counter_all[u - 1]]] - q
      traj_upper <- traj_combined_list[[mouse_counter_all[u - 1]]] + q
      traj_lower[traj_lower < 0] <- 0
      traj_upper[traj_upper > 1] <- 1
      y_new_lower <- min(traj_lower[t_new[u - 1], ])
      y_new_upper <- max(traj_lower[t_new[u - 1], ])
      
      score_list <- list()
      
      # Generate grid for range of reasonable values and re-arrange them randomly
      grid_y_samples <- seq(y_new_lower, y_new_upper, length.out = num_y_samples)
      grid_y_samples <- sample(grid_y_samples)
      
      # Enlarged data sets and estimate parameters
      for (k in 1:num_y_samples){
        df_new <- data.frame(
          "y", mouse_counter_all[u - 1], t_new[u - 1], grid_y_samples[k])
        data_extended <- rbind(data_extended_list[[k]], setNames(
          df_new, nm = c("name", "mouse", "time", "value")))
        data_extended_list[[k]] <- data_extended
        
        estimation <- parameter_inference(
          x_dMod = x_dMod, g_dMod = g_dMod, error_dMod = error_dMod, p_delta = p_delta, 
          data = data_extended, sim_pars = sim_pars, cond_on_new_input = T,
          default_profile_grid = F)
        
        bestfit <- estimation$bestfit
        profiles <- estimation$profiles
        p_dMod <- estimation$p_dMod
        pouter <- estimation$pouter
        fixed_par <- estimation$fixed_par
        conf_threshold <- estimation$obj_value + conf_quantile
        
        # Design optimisation as before, now based on inference of enlarged data set.
        # Extract profile values from confidence intervals 
        par_names_var <- names(bestfit)
        profile_sig <- profiles[profiles$data <= conf_threshold, c(
          "whichPar", par_names_var, "data")] 
        minimum_profile_points <- min((profile_sig %>% count(whichPar))[, 2])
        
        # Extract parameter names for design optimisation
        bestfit_names <- names(bestfit)
        design_pars <- bestfit_names[grepl(design_pars_pattern, bestfit_names)]
        
        # Simulate trajectories for profile values from confidence intervals with 
        # corresponding estimated parameter vectors
        traj_sim_list <- list()
        for (param in design_pars){ 
          profile_sig_param <- profile_sig[profile_sig$whichPar == param, par_names_var]
          profile_sig_disc <- round(
            seq(1, nrow(profile_sig_param), length.out = min(100, minimum_profile_points)))
          traj_sim <- apply(
            profile_sig_param[profile_sig_disc, ], 1, function(pars_sim_var){
              pars_sim <- c(pars_sim_var, pouter[fixed_par])
              traj <- (g_dMod*x_dMod*p_dMod)(pars_sim, times = design_grid)
              if (!(0 %in% design_grid)){
                traj <- lapply(traj, function(df) df[-1, ])
              }
              return(traj)
            })
          traj_sim_list <- c(traj_sim_list, list(trajectories = traj_sim))
          names(traj_sim_list)[length(traj_sim_list)] <- param
        }
        
        # Combine simulated trajectories for each mouse
        traj_combined_list <- lapply(1:length(traj_sim_list[[1]][[1]]), function(l) {
          do.call(
            cbind,
            lapply(traj_sim_list, function(sub1) {
              do.call(
                cbind,
                lapply(sub1, function(sub2) {
                  sub2[[l]][, 2]}))}))})
        
        # Calculate standardised width of the range of simulated trajectories for each mouse
        rel_diff <- lapply(traj_combined_list, function(df) {
          apply(df, 1, function(x) {
            (max(x) - min(x)) / mean(x)
          })
        })
        
        # Calculate score via the sum of normalised spans for each mouse
        score <- Reduce(`+`, rel_diff)
        score_list <- c(score_list, list(score))
      }
      
      # Calculate score via the sum of standardised widths for each mouse
      score <- rowMeans(do.call(cbind, score_list))
      t_new <- c(t_new, as.numeric(design_grid[which(score == max(score))]))
    }
  }
  
  # Generate final data set of this sequential step based on proposed measurement
  # times and estimate parameters
  for (k in 1:num_t_opt){
    sim_data_new <- get_obs_times(sim_data_list[[k]][, c("t", "y")], time = t_new[k])
    df <- data.frame("y", mouse_counter_all[k], sim_data_new[, 1], sim_data_new[, 2])
    data_prof_lik <- rbind(data_prof_lik, setNames(
      df, nm = c("name", "mouse", "time", "value")))
  }
  
  estimation_final <- parameter_inference(
    x_dMod = x_dMod, g_dMod = g_dMod, error_dMod = error_dMod, p_delta = p_delta, 
    data = data_prof_lik, sim_pars = sim_pars, cond_on_new_input = F)
  
  # Output
  results <- list(
    data = data_prof_lik, bestfit = estimation_final$bestfit, 
    profiles = estimation_final$profiles, obj_value = estimation_final$obj_value,
    ci_0.95_list = estimation_final$ci_0.95_list, 
    ci_0.99255_list = estimation_final$ci_0.99255_list)

  return(results)
}

