# Function which runs the simulation of one sequential experiment

sequential_design_simulation_run <- function(
    x_dMod, g_dMod, error_dMod, p_delta, smat, props, sim_pars, initial_design, 
    design_iterations, num_t_opt, T_max, design_methods, design_pars_combinations, 
    prof_lik_pars, vpl_pars, fim_pars){
  
  # Grid of candidate output time points
  design_grid <- seq(1, T_max, 1)
  
  # Evenly distributed time points
  even_time_points <- cumsum(rep(T_max/(design_iterations * num_t_opt), design_iterations * num_t_opt))
  
  # Lists for results of the single design approaches
  result_names_pl <- paste0(
    "results_", "pl", "_", vapply(
      design_pars_combinations, paste, collapse = "_", FUN.VALUE = character(1)))
  for (name in result_names_pl) {
    assign(name, list())
  }
  
  result_names_fim <- paste0(
    "results_", "fim", "_", vapply(
      design_pars_combinations, paste, collapse = "_", FUN.VALUE = character(1)))
  for (name in result_names_fim) {
    assign(name, list())
  }
  
  results_vpl <- list()
  results_even <- list()
  results_late <-list()
  
  # Initialise stopping variable for numerical failure and empty vector for error message
  stop_run <- FALSE
  error_messages <- c()
  
  # Simulate initial data set
  data_initial <- gillespie_simulation(
    theta = sim_pars[c("b1", "d1", "b2", "d2", "K")], 
    x0 = c(X1 = as.numeric(sim_pars["x1"]), 
           X2 = as.numeric(sim_pars["x2"])),
    sigma = sim_pars["sigma"], 
    smat = smat, 
    props = props,
    design = initial_design)
  
  # Parameter estimation for initial data set
  try_estimation <- tryCatch(
    { 
      estimation_result <- parameter_inference(
        x_dMod = x_dMod, g_dMod = g_dMod, error_dMod = error_dMod, p_delta = p_delta, 
        data = data_initial, sim_pars = sim_pars, cond_on_new_input = F)
      
      list(success = TRUE, result = estimation_result)
    },
    
    error = function(e) {
      list(
        success = FALSE,
        error_message = conditionMessage(e))
    }
  )
  
  if (!isTRUE(try_estimation$success)) {
    return(list("initial estimation failed"))
  } else {
    estimation_initial <- try_estimation$result
  }
  
  # Save estimation results for initial data set
  results_initial <- list(
    data = data_initial, bestfit = estimation_initial$bestfit, 
    fixed_par_values = estimation_initial$pouter[estimation_initial$fixed_par],
    profiles = estimation_initial$profiles, obj_value = estimation_initial$obj_value,
    ci_0.95_list = estimation_initial$ci_0.95_list, 
    ci_0.99255_list = estimation_initial$ci_0.99255_list)
  
  
  ##### Sequential design iterations
  
  for (s in 1:design_iterations){
    if (!stop_run) {
      
      # Simulation of one Gillespie trajectory for each mouse used within this sequential step
      sim_data_list <- list()
      df_zero <- data.frame(matrix(NA, nrow = 0, ncol = 4))
      mouse_counter_all <- c()
      
      for (m in 1:num_t_opt){
        mouse_counter <- max(unique(data_initial$mouse)) + num_t_opt * (s - 1) + m
        
        sim_data <- ssa(
          x0 = c(X1 = as.numeric(sim_pars["x1"]), X2 = as.numeric(sim_pars["x2"])),
          a = props,
          nu = smat,
          parms = sim_pars[c("b1", "d1", "b2", "d2", "K")],
          tf = T_max,
          method = ssa.otl(), 
          consoleInterval = 1)$data
        
        sim_data <- rbind(vector('numeric', length = 3), sim_data)
        
        # Simulate observations Y
        y <- (sim_data[, 2]/(sim_data[, 2] + sim_data[, 3])) + rnorm(
          n = nrow(sim_data), mean = 0, sd = as.numeric(sim_pars["sigma"]))
        y[which(y < 0)] <- 0 # Winsorisation: negative values to zero
        sim_data <- cbind(sim_data, y = y)
        sim_data_list <- c(sim_data_list, list(sim_data))
        names(sim_data_list)[length(sim_data_list)] <- mouse_counter
        
        # Extract input measurement from t=0
        sim_data_zero <- get_obs_times(sim_data[, c("t", "y")], time = 0)
        df_zero <- rbind(df_zero, data.frame(
          "y", mouse_counter, sim_data_zero[, 1], sim_data_zero[, 2]))
        mouse_counter_all <- c(mouse_counter_all, mouse_counter)
      }
      
      # In first sequential iteration, estimate parameters for initial data set 
      # plus input measurements
      if (s == 1){
        data_initial_cond <- rbind(data_initial, setNames(
          df_zero, nm = c("name", "mouse", "time", "value")))
        
        try_estimation <- tryCatch(
          { 
            estimation_result <- parameter_inference(
              x_dMod = x_dMod, g_dMod = g_dMod, error_dMod = error_dMod, p_delta = p_delta, 
              data = data_initial_cond, sim_pars = sim_pars, cond_on_new_input = T,
              default_profile_grid = F)
            
            list(success = TRUE, result = estimation_result)
          },
          
          error = function(e) {
            list(
              success = FALSE,
              error_message = conditionMessage(e))
          }
        )
        
        if (!isTRUE(try_estimation$success)) {
          return(list("initial conditioned estimation failed"))
          
          # In first sequential iteration, save estimation results for initial data
          # and input measurements. Generate list containing one data set for
          # each considered design approach.
        } else {
          estimation_initial_cond <- try_estimation$result
          
          method_names <- c(
            paste0("pl_", vapply(
                design_pars_combinations, paste, collapse = "_", FUN.VALUE = character(1))),
            paste0("fim_", vapply(
              design_pars_combinations, paste, collapse = "_", FUN.VALUE = character(1))),
            "vpl", "even", "late")
          
          data_list <- setNames(
            rep(list(data_initial_cond), length(method_names)), method_names)
        }
        
        # In a later sequential run (s>1), extend data sets with input measurements
        # from this run.
      } else {
        df_zero_named <- setNames(df_zero, c("name", "mouse", "time", "value"))
        data_list <- lapply(data_list, function(df) rbind(df, df_zero_named))
      }
      
      
      ### PL-based design approach
      
      if ("prof_lik" %in% design_methods){
        
        # Loop through combinations of parameters of interest 
        for (design_pars_combi in 1:length(design_pars_combinations)){
          
          # Design optimisation with one specific combination of the parameters 
          # of interest
          try_optimisation <- tryCatch(
            { 
              optimisation_result <- design_optimisation_pl_approach(
                s = s, 
                data_prof_lik = data_list[[
                  paste0("pl_", paste0(design_pars_combinations[[design_pars_combi]], collapse = "_"))]], 
                x_dMod = x_dMod, g_dMod = g_dMod, error_dMod = error_dMod, 
                p_delta = p_delta, sim_pars = sim_pars, prof_lik_pars = prof_lik_pars, 
                design_grid = design_grid, num_t_opt = num_t_opt,
                design_pars_raw = design_pars_combinations[[design_pars_combi]], 
                estimation_initial_cond = estimation_initial_cond,
                mouse_counter_all = mouse_counter_all, sim_data_list = sim_data_list)
              
              list(success = TRUE, result = optimisation_result)
            },
            
            error = function(e) {
              list(
                success = FALSE,
                error_message = conditionMessage(e))
            }
          )
          
          if (!isTRUE(try_optimisation$success)) {
            stop_run <- TRUE
            error_messages <- c(error_messages, 
                                paste0("pl: ", try_optimisation$error_message))
          } else {
            save_list <- get(
              paste0("results_pl_", paste0(design_pars_combinations[[design_pars_combi]], collapse = "_")))
            save_list[[paste0("step_", s)]] <- try_optimisation$result
            
            assign(
              paste0("results_pl_", paste0(design_pars_combinations[[design_pars_combi]], collapse = "_")), 
              save_list)
            
            data_list[[paste0(
              "pl_", paste0(design_pars_combinations[[design_pars_combi]], collapse = "_"))]] <- try_optimisation$result$data
          }
        }
      }
      
      
      ### VPL-based design approach
      
      if ("vpl" %in% design_methods){
        
        # Design optimisation
        try_optimisation <- tryCatch(
          { 
            optimisation_result <- design_optimisation_vpl_approach(
              s = s, data_vpl = data_list[["vpl"]], x_dMod = x_dMod, 
              g_dMod = g_dMod, error_dMod = error_dMod, 
              p_delta = p_delta, sim_pars = sim_pars, vpl_pars = vpl_pars, 
              design_grid = design_grid, num_t_opt = num_t_opt, 
              estimation_initial_cond = estimation_initial_cond,
              mouse_counter_all = mouse_counter_all, sim_data_list = sim_data_list)
            
            list(success = TRUE, result = optimisation_result)
          },
          
          error = function(e) {
            list(
              success = FALSE,
              error_message = conditionMessage(e))
          }
        )
        
        if (!isTRUE(try_optimisation$success)) {
          stop_run <- TRUE
          error_messages <- c(
            error_messages, paste0("vpl: ", try_optimisation$error_message))
        } else {
          results_vpl[[paste0("step_", s)]] <- try_optimisation$result
          data_list[["vpl"]] <- try_optimisation$result$data
        }
      }
      
      
      ### D-/D_S-optimal design
      if ("fim" %in% design_methods){
        
        # # Loop through combinations of parameters of interest
        for (design_pars_combi in 1:length(design_pars_combinations)){
          
          # Design optimisation with one specific combination of the parameters 
          # of interest
          try_optimisation <- tryCatch(
            { 
              optimisation_result <- design_optimisation_fim_approach(
                s = s, data_fim = data_list[[
                  paste0("fim_", paste0(design_pars_combinations[[design_pars_combi]], collapse = "_"))]], 
                x_dMod = x_dMod, g_dMod = g_dMod, error_dMod = error_dMod, 
                p_delta = p_delta, sim_pars = sim_pars, fim_pars = fim_pars, 
                design_grid = design_grid, T_max = T_max, num_t_opt = num_t_opt,
                design_pars_raw = design_pars_combinations[[design_pars_combi]], 
                estimation_initial_cond = estimation_initial_cond,
                mouse_counter_all = mouse_counter_all, sim_data_list = sim_data_list)
              
              list(success = TRUE, result = optimisation_result)
            },
            
            error = function(e) {
              list(
                success = FALSE,
                error_message = conditionMessage(e))
            }
          )
          
          if (!isTRUE(try_optimisation$success)) {
            stop_run <- TRUE
            error_messages <- c(
              error_messages, paste0("fim: ", try_optimisation$error_message))
          } else {
            save_list <- get(
              paste0("results_fim_", paste0(design_pars_combinations[[design_pars_combi]], collapse = "_")))
            save_list[[paste0("step_", s)]] <- try_optimisation$result
            
            assign(
              paste0("results_fim_", paste0(design_pars_combinations[[design_pars_combi]], collapse = "_")), 
              save_list)
            
            data_list[[paste0(
              "fim_", paste0(design_pars_combinations[[design_pars_combi]], collapse = "_"))]] <- try_optimisation$result$data
          }
        }
      }
      
      
      ### Even sampling
      if ("even" %in% design_methods){
        
        # Design optimisation
        try_optimisation <- tryCatch(
          { 
            optimisation_result <- design_optimisation_even(
              s = s, data_even = data_list[["even"]], x_dMod = x_dMod, 
              g_dMod = g_dMod, error_dMod = error_dMod, p_delta = p_delta, 
              sim_pars = sim_pars, num_t_opt = num_t_opt, 
              even_time_points = even_time_points, 
              design_iterations = design_iterations,
              mouse_counter_all = mouse_counter_all, sim_data_list = sim_data_list)
            
            list(success = TRUE, result = optimisation_result)
          },
          
          error = function(e) {
            list(
              success = FALSE,
              error_message = conditionMessage(e))
          }
        )
        
        if (!isTRUE(try_optimisation$success)) {
          stop_run <- TRUE
          error_messages <- c(
            error_messages, paste0("even: ", try_optimisation$error_message))
        } else {
          results_even[[paste0("step_", s)]] <- try_optimisation$result
          data_list[["even"]] <- try_optimisation$result$data
        }
      }
      
      
      ### Late sampling
      if ("late" %in% design_methods){
        
        # Design optimisation
        try_optimisation <- tryCatch(
          { 
            optimisation_result <- design_optimisation_late(
              s = s, data_late = data_list[["late"]], x_dMod = x_dMod, 
              g_dMod = g_dMod, error_dMod = error_dMod, p_delta = p_delta, 
              sim_pars = sim_pars, num_t_opt = num_t_opt, T_max = T_max, 
              mouse_counter_all = mouse_counter_all, sim_data_list = sim_data_list)
            
            list(success = TRUE, result = optimisation_result)
          },
          
          error = function(e) {
            list(
              success = FALSE,
              error_message = conditionMessage(e))
          }
        )
        
        if (!isTRUE(try_optimisation$success)) {
          stop_run <- TRUE
          error_messages <- c(
            error_messages, paste0("late: ", try_optimisation$error_message))
        } else {
          results_late[[paste0("step_", s)]] <- try_optimisation$result
          data_list[["late"]] <- try_optimisation$result$data
        }
      }
    }
  }
  
  # Prepare results of the simulated sequential experiment
  output_list <- c(
    list(results_initial = results_initial, results_vpl = results_vpl, 
         results_even = results_even, results_late = results_late),
    mget(c(result_names_pl, result_names_fim), envir = environment(), 
         inherits = TRUE),
    list(error_messages = error_messages))
  
  # Remove lists which are empty (for design approaches not considered)
  output_list <- output_list[lengths(output_list) > 0]
  
  return(output_list)
}