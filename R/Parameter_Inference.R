# Function for paramter inference of logistic growth model: 
# Estimation, profile likelihoods, confidence intervals

parameter_inference <- function(
    x_dMod, g_dMod, error_dMod, p_delta, data, sim_pars, cond_on_new_input, 
    default_profile_grid = T){
  
  # Prepare data set and parameter transformations for dMod 
  unique_mice <- unique(data$mouse)
  data_dMod <- NULL
  p_dMod <- NULL
  
  # Loop through all mice
  for (j in 1:length(unique_mice)){
    
    # Create datalist for each mouse
    data_m <- data[data$mouse == unique_mice[j], ]
    data_m <- data_m[, c("name", "time", "value")]
    data_m <- data_m[order(data_m$time), ]
    data_m$sigma <- NA
    data_m <- datalist(data_m)
    names(data_m) <- unique_mice[j]
    data_dMod <- data_dMod + data_m
    
    # Add initial conditions for each mouse to the parameter transformations
    trafo <- getEquations(p_delta, conditions = "lambda_diff")
    trafo["x1"] <- paste0("exp(x1_", unique_mice[j], ")")
    trafo["x2"] <- paste0("exp(x2_", unique_mice[j], ")")
    p_dMod <- p_dMod + P(trafo, condition = unique_mice[j])
  }
  
  # Extract mouse-specific initial values
  outerpars <- getParameters(p_dMod)
  outerpars_x1 <- outerpars[grepl("x1_", outerpars)]
  outerpars_x2 <- outerpars[grepl("x2_", outerpars)]
  
  # Starting values for estimation
  pouter <- structure(
    c(as.numeric(sim_pars["b1"] - sim_pars["d1"]), 
      as.numeric(sim_pars["b2"] - sim_pars["d2"] - (sim_pars["b1"] - sim_pars["d1"])), 
      log(as.numeric(sim_pars["K"])), 
      rep(log(sim_pars["x1"]), length(outerpars_x1)), 
      rep(log(sim_pars["x2"]), length(outerpars_x2)), 
      log(sim_pars["sigma"])), 
    names = c("lambda1", "delta", "K", outerpars_x1, outerpars_x2, "sigma"))
  
  # Objective function
  obj <- normL2(data_dMod, g_dMod*x_dMod*p_dMod, errmodel = error_dMod) + constraintL2(
    pouter, sigma = 3)
  
  # Fixed parameters, depending on whether the estimation is conditioned on a
  # new input measurement
  if (cond_on_new_input){
    data_zero <- data[data$time == 0,]
    data_non_zero <-  data[data$time != 0,]
    new_mice <- setdiff(data_zero$mouse, data_non_zero$mouse)
    fixed_par <- c("K", outerpars_x1, paste0("x2_", new_mice))
  } else {
    fixed_par <- c("K", outerpars_x1)
  }
  
  # Multiple start estimation
  fits <- mstrust(
    obj, pouter[!names(pouter) %in% fixed_par], fixed = pouter[fixed_par], 
    studyname = "multiple_fits", rinit = 0.05, rmax = 3, fits = 30, 
    samplefun = "runif", iterlim = 500)
  
  # Extract best estimate
  bestfit <- as.parvec(as.parframe(fits))
  obj_value <- normL2(data_dMod, g_dMod*x_dMod*p_dMod, errmodel = error_dMod)(
    c(bestfit, pouter[fixed_par]))$value
  
  # Compute profile likelihoods: either on a default grid or on a finer grid 
  # (for PL-based approach)
  if (default_profile_grid){
    profiles <- profile(
      obj = obj, pars = bestfit, fixed = pouter[fixed_par], 
      whichPar = names(pouter)[!names(pouter) %in% fixed_par], 
      alpha = 0.001, method = "integrate")
    
  } else {
    
    profiles <- profile(
      obj = obj, pars = bestfit, fixed = pouter[fixed_par],
      whichPar = names(pouter)[!names(pouter) %in% fixed_par],
      alpha = 0.001, method = "integrate", stepControl = list(
        stepsize = 1e-5, min = 1e-6, max = 1e-2, atol = 5e-4, rtol = 5e-4,
        limit = 300))
  }

  # Profile likelihood-based confidence intervals
  ci_0.99255_confint <- confint(profiles, val.column = "data", level = 0.99255)
  ci_0.95_confint <- confint(profiles, val.column = "data", level = 0.95)
  
  # If one of the confidence intervals crosses confidence threshold more than twice,
  # adapt extracted confidence intervals;
  # otherwise, CI is just transformed to list
  ci_0.99255_list <- ci_extraction(ci_0.99255_confint, profiles, obj_value, 0.99255)
  ci_0.95_list <- ci_extraction(ci_0.95_confint, profiles, obj_value, 0.95)
  
  # Collect results
  result_list <- list(
    data_dMod = data_dMod, pouter = pouter, fixed_par = fixed_par, 
    outerpars_x1 = outerpars_x1, outerpars_x2 = outerpars_x2,
    p_dMod = p_dMod, obj_value = obj_value, bestfit = bestfit, profiles = profiles, 
    ci_0.95_list = ci_0.95_list, ci_0.99255_list = ci_0.99255_list)

  return(result_list)
}