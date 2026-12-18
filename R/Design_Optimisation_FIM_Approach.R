# Function to propose measurement times based on D-optimal design

design_optimisation_fim_approach <- function(
    s, data_fim, x_dMod, g_dMod, error_dMod, p_delta, sim_pars, fim_pars, design_grid, 
    T_max, num_t_opt, design_pars_raw, estimation_initial_cond,
    mouse_counter_all, sim_data_list) {
  
  # Extract parameters for design approach
  with_scales <- fim_pars$with_scales
  num_opt_runs <- fim_pars$num_opt_runs
  
  # Transform vector with parameters of interest for design optimisation
  design_pars_pattern <- paste(design_pars_raw, collapse = "|")
  
  # Specify information criterion based on parameters of interest
  if (setequal(design_pars_raw, c("lambda1", "delta", "x2"))) {
    criterion <- "d-criterion"
  } else {
    criterion <- "d_s-criterion"
  }
  
  # Load (if s=1) or conduct (if s>1) conditioned parameter estimation
  if (s == 1){
    p_dMod <- estimation_initial_cond$p_dMod
    bestfit <- estimation_initial_cond$bestfit
    pouter <- estimation_initial_cond$pouter
    fixed_par <- estimation_initial_cond$fixed_par
    
  } else {
    
    estimation_cond <- parameter_inference(
      x_dMod = x_dMod, g_dMod = g_dMod, error_dMod = error_dMod, p_delta = p_delta, 
      data = data_fim, sim_pars = sim_pars, cond_on_new_input = T)
    
    p_dMod <- estimation_cond$p_dMod
    bestfit <- estimation_cond$bestfit
    pouter <- estimation_cond$pouter
    fixed_par <- estimation_cond$fixed_par
  }
  
  
  # Design optimisation
  # Initialise empty list and vector for results of optimisation runs
  opt_results <- vector("list", num_opt_runs)
  opt_crit <- rep(NA_real_, num_opt_runs)
  
  # Extract estimated parameters for FIM computation
  theta_fit <- c(
    structure(as.numeric(bestfit), names = names(bestfit)), pouter[fixed_par])
  pars_fim <- names(bestfit[names(bestfit) != "sigma"])
  
  # Compute FIM for available data set
  FIM_fixed <- fim_computation_fixed_part(
    data = data_fim, theta = theta_fit, pars_fim = pars_fim, 
    x_pred = x_dMod*p_dMod)
  
  # Wrapper function for design optimisation with convergence assessment
  safe_optim <- function(
    par, FIM_fixed, pars_fim, T_max, theta_fit, with_scales, criterion, 
    pars_design, x_pred){
    
    tryCatch( {
      opt <- optim(par = par,
                   fn = objective_function_D_optimal_design,
                   method = "L-BFGS-B",
                   lower = -15,
                   upper = 15,
                   FIM_fixed = FIM_fixed,
                   pars_fim = pars_fim,
                   T_max = T_max,
                   theta = theta_fit,
                   with_scales = with_scales,
                   criterion = criterion,
                   pars_design = pars_design,
                   x_pred = x_pred)
      
      # Accept only a converged solution
      if (opt$convergence != 0 || !is.finite(opt$value)) {
        return(NULL)
      }
      
      return(opt)
    },
    error = function(e) {
      return(NULL)
    })
  }
  
  # Extract parameter names for design optimisation
  bestfit_names <- names(bestfit)
  design_pars <- bestfit_names[grepl(design_pars_pattern, bestfit_names)]
  
  # Generate multiple starting values for optimisation based on latin hypercube 
  # sampling (with sorted samples)
  starts_01 <- randomLHS(num_opt_runs, num_t_opt) 
  starts_1T   <- 1 + starts_01 * (T_max - 1)
  t_starts <- do.call(
    rbind, lapply(seq_len(nrow(starts_1T)), function(k) sort(starts_1T[k, ])))
  
  # Multiple optimisations
  for (k in 1:num_opt_runs) {
    
    # Extract starting values
    t_start <- as.numeric(t_starts[k, ])
    
    # Logit transformation of starting values
    t_start_star <- log((t_start - 1)/(T_max - t_start))
    
    opt <- safe_optim(
      par = t_start_star,
      FIM_fixed = FIM_fixed,
      pars_fim = pars_fim,
      T_max = T_max,
      theta_fit = theta_fit,
      with_scales = with_scales,
      criterion = criterion,
      pars_design = design_pars,
      x_pred = x_dMod * p_dMod)
    
    opt_results[[k]] <- opt
    
    if (!is.null(opt)) {
      opt_crit[k] <- opt$value
    }
  }
  
  # Extract best solution of multiple optimisations; 
  # if none converged, take best run; else return NA
  valid_idx <- which(!is.na(opt_crit))
  if (length(valid_idx) > 0) {
    
    best_idx <- valid_idx[which.min(opt_crit[valid_idx])]
    t_grid_star <- opt_results[[best_idx]]$par
    converged_grid <- TRUE
    run_with_finite_val <- TRUE
    
  } else {

    finite_vals <- sapply(opt_results, function(x) {
      if (is.null(x)) return(Inf)
      if (!is.finite(x$value)) return(Inf)
      return(x$value)
    })
    
    if (all(!is.finite(finite_vals))) {
      
      # All runs failed
      converged_grid <- FALSE
      run_with_finite_val <- FALSE
      
    } else {
      
      best_idx <- which.min(finite_vals)
      t_grid_star <- opt_results[[best_idx]]$par
      converged_grid <- FALSE
      run_with_finite_val <- TRUE
    }
  }
  
  # Optimisation starting in best solution of the multiple optimisations
  if (converged_grid | run_with_finite_val){
    opt_final <- safe_optim(
      par = t_grid_star,
      FIM_fixed = FIM_fixed,
      pars_fim = pars_fim,
      T_max = T_max,
      theta_fit = theta_fit,
      with_scales = with_scales,
      criterion = criterion,
      pars_design = design_pars_fim,
      x_pred = x_dMod * p_dMod)
    
    if (is.null(opt_final)) {
      t_new_star <- t_grid_star
      converged_final <- FALSE
    } else {
      t_new_star <- opt_final$par
      converged_final <- TRUE
    }
    
    # Determine and re-transform optimum run: either final run (if converged) 
    # or best run of multi-start optimisation
    # Inverse-logit transformation for optimised time point
    t_new <- rep(NA, length(t_new_star))
    t_new[1] <- 1 + (T_max - 1) * (1 / (1 + exp(-t_new_star[1])))
    
    # Round to closest value in candidate grid
    # (if it's right in the middle, round to lower one)
    t_new[1] <- design_grid[which.min(abs(design_grid - t_new[1]))]
    
    # If more than one measurement time was proposed, re-transform times iteratively
    if (length(t_new_star) > 1) {
      for (k in 2:length(t_new_star)) {
        t_new[k] <- t_new[k - 1] + (T_max - t_new[k - 1]) * (1 / (1 + exp(-t_new_star[k])))
        t_new[k] <- design_grid[which.min(abs(design_grid - t_new[k]))]
      }
    }
  } else {
    stop("no result from D-criterion optimisation")
  }
  
  # Generate final data set of this sequential step based on proposed measurement
  # times and estimate parameters
  for (k in 1:num_t_opt){
    sim_data_new <- get_obs_times(sim_data_list[[k]][, c("t", "y")], time = t_new[k])
    df <- data.frame("y", mouse_counter_all[k], sim_data_new[,1], sim_data_new[,2])
    data_fim <- rbind(data_fim, setNames(
      df, nm = c("name", "mouse", "time", "value")))
  }
  
  estimation_final <- parameter_inference(
    x_dMod = x_dMod, g_dMod = g_dMod, error_dMod = error_dMod, p_delta = p_delta, 
    data = data_fim, sim_pars = sim_pars, cond_on_new_input = F)

  # Output
  results <- list(
    data = data_fim, bestfit = estimation_final$bestfit, 
    profiles = estimation_final$profiles, obj_value = estimation_final$obj_value,
    ci_0.95_list = estimation_final$ci_0.95_list, 
    ci_0.99255_list = estimation_final$ci_0.99255_list, 
    FIM_fixed = FIM_fixed, converged_grid = converged_grid, 
    converged_final = converged_final)
  
  return(results)
}
