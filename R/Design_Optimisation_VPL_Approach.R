# Function to propose measurement times with VPL-based approach 

design_optimisation_vpl_approach <- function(
    s, data_vpl, x_dMod, g_dMod, error_dMod, p_delta, sim_pars, vpl_pars, 
    design_grid, num_t_opt, estimation_initial_cond, mouse_counter_all, 
    sim_data_list) {
  
  # Extract parameters for design approach
  vpl_ci_level <- vpl_pars$vpl_ci_level
  num_z_samples <- vpl_pars$num_z_samples
  
  # Load (if s=1) or conduct (if s>1) conditioned parameter estimation
  if (s == 1){
    data_dMod <- estimation_initial_cond$data_dMod
    pouter <- estimation_initial_cond$pouter
    fixed_par <- estimation_initial_cond$fixed_par
    p_dMod <- estimation_initial_cond$p_dMod
    bestfit <- estimation_initial_cond$bestfit
    
  } else {

    estimation_cond <- parameter_inference(
      x_dMod = x_dMod, g_dMod = g_dMod, error_dMod = error_dMod, p_delta = p_delta, 
      data = data_vpl, sim_pars = sim_pars, cond_on_new_input = T)
    
    data_dMod <- estimation_cond$data_dMod
    pouter <- estimation_cond$pouter
    fixed_par <- estimation_cond$fixed_par
    p_dMod <- estimation_cond$p_dMod
    bestfit <- estimation_cond$bestfit
  }
  
  
  # Design optimisation
  # Data component of objective function for VPL calculation
  obj_data <- normL2(
    data = data_dMod, x = g_dMod*x_dMod*p_dMod, errmodel = error_dMod, 
    times = design_grid)
  
  # Prediction environment
  env_pred <- new.env()
  env_pred$prediction <- (g_dMod*x_dMod*p_dMod)(
    c(bestfit, pouter[fixed_par]), times = design_grid, 
    conditions = as.character(mouse_counter_all[1]))
  
  # Calculate trajectory based on estimated parameter values for new mouse
  traj_pred <- as.data.frame((g_dMod*x_dMod*p_dMod)(
    c(bestfit, pouter[fixed_par]), times = design_grid, 
    conditions = as.character(mouse_counter_all[1]))[[as.character(mouse_counter_all[1])]])
  
  # Delete trajectory value for t=0 (no candidate time point)
  traj_pred <- traj_pred[which(traj_pred[, "time"] != 0),]
  
  # Data frames for VCIs and VCI lengths
  vpl_ci <- data.frame(matrix(NA, nrow = length(design_grid), ncol = 3))
  colnames(vpl_ci) <- c("time", "lower", "upper")
  vpl_ci_length <- data.frame(matrix(NA, nrow = length(design_grid), ncol = 2))
  colnames(vpl_ci_length) <- c("time", "length")
  
  # Loop over grid of candidate time points to calculate VCIs
  for (k in 1:length(design_grid)) {
    
    # VPL component for objective function
    z_pred <- traj_pred[traj_pred$time == design_grid[k], "y"]
    obj_vpl <- datapointL2(
      name = "y", time = design_grid[k], value = "z", sigma = exp(as.numeric(bestfit["sigma"])), 
      condition = as.character(mouse_counter_all[1]))
    
    # Prior component for objective function and constraint objective
    pouter_vpl <- c(structure(c(
      as.numeric(bestfit), pouter[fixed_par], z_pred), 
      names = c(names(bestfit), fixed_par, "z")))
    obj_const <- constraintL2(pouter_vpl, sigma = 3)
    
    # Objective function for VPL computation
    obj_total <- obj_data + obj_vpl + obj_const
    
    # Estimate theta with enlarged data set
    fixed_par_vpl <- c(fixed_par, "z")
    fits_vpl <- mstrust(
      obj_total, pouter_vpl[!names(pouter_vpl) %in% fixed_par_vpl], 
      fixed = pouter_vpl[fixed_par_vpl], studyname = "multiple_fits", 
      rinit = 0.05, rmax = 3, fits = 20, samplefun = "runif", iterlim = 500)

    # Extract best estimate
    parframe_vpl <- as.parframe(fits_vpl)
    bestfit_vpl <- as.parvec(parframe_vpl)
    
    # Objective value for best estimation (without prior component)
    obj_vpl_value <- (obj_data + obj_vpl)(
      c(structure(as.numeric(bestfit), names = names(bestfit)), 
        pouter_vpl[fixed_par_vpl]))$value
    
    # Profiling z for VCI computation
    prof_vpl <- profile(
      obj = obj_total,
      pars = c(
        structure(as.numeric(bestfit_vpl), names = names(bestfit_vpl)), z = z_pred),
      fixed = pouter_vpl[fixed_par],
      whichPar = "z",                 
      alpha = 0.0001,                   
      method = "integrate")
    
    # Manipulate validation column of output from profile function:
    # substract prior component
    prof_vpl$validation <- prof_vpl$value - prof_vpl$prior 
    
    # Extract VCI
    vpl_ci_confint <- confint(
      prof_vpl, val.column = "validation", level = vpl_ci_level) 
    
    # If the VCI crosses confidence threshold more than twice, adapt extracted 
    # confidence interval; otherwise, VCI is just transformed to list
    vpl_ci_list <- ci_extraction_vpl(
      vpl_ci_confint, prof_vpl, obj_vpl_value, vpl_ci_level)

    # Calculate VCI length
    vpl_ci[k,] <- c(
      design_grid[k], min(unlist(vpl_ci_list$z)), max(unlist(vpl_ci_list$z)))
    vpl_ci_l <- sum(sapply(vpl_ci_list$z, function(x) x[2] - x[1]))
    vpl_ci_length[k,] <- c(design_grid[k], vpl_ci_l)
  } 
  
  # Extract optimised time point
  t_new <- as.numeric(
    design_grid[which(vpl_ci_length$length == max(vpl_ci_length$length, na.rm = T))])
  
  
  ### Design analysis continued if more than one measurement time should be proposed
  if (num_t_opt > 1){
    
    # Create replicates of the currently available data set for enlarging with 
    # possible observations for the optimised measurement times
    data_extended_list <- replicate(num_z_samples, data_vpl, simplify = FALSE)
    initial_vpl_ci <- vpl_ci
    
    # Loop through the proposal of the next optimal measurement times for this 
    # sequential step
    for (u in 2:num_t_opt){
      
      # Determine range of reasonable observations for previously determined
      # measurement time point based on VCIs of initial design of this sequential step
      z_new_lower <- initial_vpl_ci[initial_vpl_ci$time == t_new[u - 1], "lower"]
      z_new_upper <- initial_vpl_ci[initial_vpl_ci$time == t_new[u - 1], "upper"]
      
      score_list <- list()
      
      # Generate grid for range of reasonable values and re-arrange them randomly
      grid_z_samples <- seq(z_new_lower, z_new_upper, length.out = num_z_samples)
      grid_z_samples <- sample(grid_z_samples)
      
      # Enlarged data sets and estimate parameters
      for (v in 1:num_z_samples){
        df_new <- data.frame(
          "y", mouse_counter_all[u - 1], t_new[u - 1], grid_z_samples[v])
        data_extended <- rbind(data_extended_list[[v]], setNames(
          df_new, nm = c("name", "mouse", "time", "value")))
        data_extended_list[[v]] <- data_extended
        
        estimation <- parameter_inference(
          x_dMod = x_dMod, g_dMod = g_dMod, error_dMod = error_dMod, p_delta = p_delta, 
          data = data_extended, sim_pars = sim_pars, cond_on_new_input = T)
        
        data_dMod <- estimation$data_dMod
        pouter <- estimation$pouter
        fixed_par <- estimation$fixed_par
        p_dMod <- estimation$p_dMod
        bestfit <- estimation$bestfit
        
        # Design optimisation as before, now based on estimates of enlarged data set.
        # Data component of objective function for VPL calculation
        obj_data <- normL2(
          data = data_dMod, x = g_dMod*x_dMod*p_dMod, errmodel = error_dMod, 
          times = design_grid)
        
        # Prediction environment
        env_pred <- new.env()
        env_pred$prediction <- (g_dMod*x_dMod*p_dMod)(
          c(bestfit, pouter[fixed_par]), times = design_grid, 
          conditions = as.character(mouse_counter_all[u]))
        
        # Calculate trajectory based on estimated parameter values for new mouse
        traj_pred <- as.data.frame((g_dMod*x_dMod*p_dMod)(
          c(bestfit, pouter[fixed_par]), times = design_grid, 
          conditions = as.character(mouse_counter_all[u]))[[as.character(mouse_counter_all[u])]])
        
        # # Delete trajectory value for t=0 (no candidate time point)
        traj_pred <- traj_pred[which(traj_pred[, "time"] != 0),]
        
        # Data frames for VCIs and VCI lengths
        vpl_ci <- data.frame(matrix(NA, nrow = length(design_grid), ncol = 3))
        colnames(vpl_ci) <- c("time", "lower", "upper")
        vpl_ci_length <- data.frame(matrix(NA, nrow = length(design_grid), ncol = 2))
        colnames(vpl_ci_length) <- c("time", "length")
        
        # Loop over grid of candidate time points to calculate VCIs
        for (l in 1:length(design_grid)) {

          # VPL component for objective function
          z_pred <- traj_pred[traj_pred$time == design_grid[l], "y"]
          obj_vpl <- datapointL2(
            name = "y", time = design_grid[l], value = "z", sigma = exp(as.numeric(bestfit["sigma"])), 
            condition = as.character(mouse_counter_all[u]))
          
          # Prior component for objective function and constraint objective
          pouter_vpl <- c(structure(c(
            as.numeric(bestfit), pouter[fixed_par], z_pred), 
            names = c(names(bestfit), fixed_par, "z")))
          obj_const <- constraintL2(pouter_vpl, sigma = 3)
          
          # Objective function for VPL computation
          obj_total <- obj_data + obj_vpl + obj_const
          
          # Estimate parameters with enlarged data set
          fixed_par_vpl <- c(fixed_par, "z")
          
          fits_vpl <- mstrust(
            obj_total, pouter_vpl[!names(pouter_vpl) %in% fixed_par_vpl], 
            fixed = pouter_vpl[fixed_par_vpl], studyname = "multiple_fits", 
            rinit = 0.05, rmax = 3, fits = 20, samplefun = "runif", iterlim = 500)

          # Extract best estimate
          parframe_vpl <- as.parframe(fits_vpl)
          bestfit_vpl <- as.parvec(parframe_vpl)
          
          # Objective value for best estimation (without prior component)
          obj_vpl_value <- (obj_data + obj_vpl)(
            c(structure(as.numeric(bestfit), names = names(bestfit)), 
              pouter_vpl[fixed_par_vpl]))$value
          
          # Profiling z for VCI computation
          prof_vpl <- profile(
            obj = obj_total,
            pars = c(
              structure(as.numeric(bestfit_vpl), names = names(bestfit_vpl)), z = z_pred),
            fixed = pouter_vpl[fixed_par],
            whichPar = "z",                 
            alpha = 0.0001,                   
            method = "integrate")
          
          # Manipulate validation column of output from profile function:
          # substract prior component
          prof_vpl$validation <- prof_vpl$value - prof_vpl$prior 
          
          # Extract VCI
          vpl_ci_confint <- confint(
            prof_vpl, val.column = "validation", level = vpl_ci_level) 
          
          # If the VCI crosses confidence threshold more than twice, adapt extracted 
          # confidence interval; otherwise, VCI is just transformed to list
          vpl_ci_list <- ci_extraction_vpl(
            vpl_ci_confint, prof_vpl, obj_vpl_value, vpl_ci_level)
          
          # Calculate VCI length
          vpl_ci[l,] <- c(
            design_grid[l], min(unlist(vpl_ci_list$z)), max(unlist(vpl_ci_list$z)))
          vpl_ci_l <- sum(sapply(vpl_ci_list$z, function(x) x[2] - x[1]))
          vpl_ci_length[l,] <- c(design_grid[l], vpl_ci_l)
        }
        
        # Collect VCI lengths for reasonable value at proposed measurement time
        score_list <- c(score_list, list(vpl_ci_length$length))

      }
      
      # Calculate final score as mean of the single VCI lengths across
      # candidate time points
      score <- rowMeans(do.call(cbind, score_list))
      t_new <- c(t_new, as.numeric(design_grid[which(score == max(score))]))
    }
  }
  
  # Generate final data set of this sequential step based on proposed measurement
  # times and estimate parameters
  for (k in 1:num_t_opt){
    sim_data_new <- get_obs_times(sim_data_list[[k]][, c("t", "y")], time = t_new[k])
    df <- data.frame("y", mouse_counter_all[k], sim_data_new[,1], sim_data_new[,2])
    data_vpl <- rbind(data_vpl, setNames(
      df, nm = c("name", "mouse", "time", "value")))
  }
  
  estimation_final <- parameter_inference(
    x_dMod = x_dMod, g_dMod = g_dMod, error_dMod = error_dMod, p_delta = p_delta, 
    data = data_vpl, sim_pars = sim_pars, cond_on_new_input = F)
  
  # Output
  results <- list(
    data = data_vpl, bestfit = estimation_final$bestfit, 
    profiles = estimation_final$profiles, obj_value = estimation_final$obj_value,
    ci_0.95_list = estimation_final$ci_0.95_list, 
    ci_0.99255_list = estimation_final$ci_0.99255_list)

  return(results)
}
