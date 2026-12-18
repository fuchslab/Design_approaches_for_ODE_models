# Function to propose measurement times based on late sampling

design_optimisation_late <- function(
    s, data_late, x_dMod, g_dMod, error_dMod, p_delta, sim_pars, num_t_opt, 
    T_max, mouse_counter_all, sim_data_list) {
  
  # Set new output time point to maximum time point of experimental time
  # window and extend data set
  for (k in 1:num_t_opt){
    sim_data_new <- get_obs_times(sim_data_list[[k]][, c("t", "y")], time = T_max)
    df <- data.frame("y", mouse_counter_all[k], sim_data_new[,1], sim_data_new[,2])
    data_late <- rbind(data_late, setNames(
      df, nm = c("name", "mouse", "time", "value")))
  }
  
  # Parameter estimation
  estimation_final <- parameter_inference(
    x_dMod = x_dMod, g_dMod = g_dMod, error_dMod = error_dMod, p_delta = p_delta, 
    data = data_late, sim_pars = sim_pars, cond_on_new_input = F)

  # Output 
  results <- list(
    data = data_late, bestfit = estimation_final$bestfit, 
    profiles = estimation_final$profiles, obj_value = estimation_final$obj_value,
    ci_0.95_list = estimation_final$ci_0.95_list, 
    ci_0.99255_list = estimation_final$ci_0.99255_list)
  
  return(results)
}
