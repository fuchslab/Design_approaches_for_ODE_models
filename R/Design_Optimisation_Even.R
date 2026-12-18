# Function to propose measurement times based on even sampling

design_optimisation_even <- function(
    s, data_even, x_dMod, g_dMod, error_dMod, p_delta, sim_pars, num_t_opt, 
    even_time_points, design_iterations, mouse_counter_all, sim_data_list) {
  
  # Extract new output time point from vector of evenly spaced time points, 
  # starting at the end of the experimental time window. Extend data set.
  t_new <- even_time_points[cumsum(c((design_iterations - s) * num_t_opt + 1, rep(1, num_t_opt - 1)))]
  for (k in 1:num_t_opt){
    sim_data_new <- get_obs_times(sim_data_list[[k]][, c("t", "y")], time = t_new[k])
    df <- data.frame("y", mouse_counter_all[k], sim_data_new[,1], sim_data_new[,2])
    data_even <- rbind(data_even, setNames(
      df, nm = c("name", "mouse", "time", "value")))
  }
  
  # Estimate parameters for final data set
  estimation_final <- parameter_inference(
    x_dMod = x_dMod, g_dMod = g_dMod, error_dMod = error_dMod, p_delta = p_delta, 
    data = data_even, sim_pars = sim_pars, cond_on_new_input = F)
  
  # Output
  results <- list(
    data = data_even, bestfit = estimation_final$bestfit, 
    profiles = estimation_final$profiles, obj_value = estimation_final$obj_value,
    ci_0.95_list = estimation_final$ci_0.95_list, 
    ci_0.99255_list = estimation_final$ci_0.99255_list)
  
  return(results)
}
