# Function for computing the FIM based on an available data set

fim_computation_fixed_part <- function(data, theta, pars_fim, x_pred){
  
  # Extract time points of available data set and sort the unique times
  # If t=0 not contained, add this time point (necessary for function ode())
  t <- data[, "time"]
  if (!0 %in% t){
    t_sim <- sort(unique(c(0, t)))
  } else {
    t_sim <- sort(unique(t))
  }
  
  # Extract unique mouse numbers of data set
  unique_mice <- unique(data$mouse)
  
  # Split parameter vector into parameters of interest for design optimisation
  # and nuisance parameters
  theta_fim <- theta[pars_fim]
  theta_rest <- theta[!(names(theta) %in% pars_fim)]
  
  # Simulate state variables x1 and x2 for each mouse
  sim_x <- state_variable_simulation(
    theta_fim, theta_rest, t_sim, x_pred, "all")
  
  sim_x <- sim_x |>
    mutate(time = t_sim) |>
    pivot_longer(
      cols = -time,
      names_to = c(".value", "mouse"),
      names_pattern = "(x[12])_(\\d+)")
  colnames(sim_x)[3:4] <- paste0(colnames(sim_x)[3:4], "_sim")
  sim_x$mouse <- as.numeric(sim_x$mouse)
  
  # Compute sensitivities of state variables for each mouse
  sensitivities_list <- list()
  
  for (state in c("x1", "x2")){
    
    sensitivities_state <- data.frame()
    
    for (j in seq_along(unique_mice)){
      
      sens <- jacobian(
        func = state_variable_simulation,
        x = theta_fim,
        theta_rest = theta_rest,
        t_sim = t_sim,
        x_pred = x_pred,
        out_state = paste0(state, "_", unique_mice[j]))
      
      sens <- cbind(mouse = unique_mice[j], time = t_sim, sens)
      colnames(sens)[3:(2 + length(pars_fim))] <- paste0(
        "partial_", state, "_", pars_fim)
      sensitivities_state <- rbind(sensitivities_state, sens)
    }
    
    sensitivities_list[[state]] <- sensitivities_state
  }
  
  # Join simulations of state variables and sensitivities
  data <- left_join(data, sim_x, by = c("mouse", "time"))
  data <- left_join(data, sensitivities_list[["x1"]], by = c("mouse", "time"))
  data <- left_join(data, sensitivities_list[["x2"]], by = c("mouse", "time"))
  
  # Partial derivatives of observable: partial h/partial x_i
  partial_h_x1 <- partial_h_partial_x1(data[, "x1_sim"], data[, "x2_sim"])
  partial_h_x2 <- partial_h_partial_x2(data[, "x1_sim"], data[, "x2_sim"])
  
  # Jacobian matrix
  num_obs  <- nrow(data)
  num_pars <- length(pars_fim)
  jac <- matrix(0, nrow = num_obs, ncol = num_pars)
  
  for (p in seq_along(pars_fim)){
    jac[, p] <-
      partial_h_x1 * data[[paste0("partial_x1_", pars_fim[p])]] +
      partial_h_x2 * data[[paste0("partial_x2_", pars_fim[p])]]
  }
  
  jac <- (1 / exp(as.numeric(theta_rest["sigma"]))) * jac
  
  # FIM
  fim <- t(jac) %*% jac
  colnames(fim) <- pars_fim
  rownames(fim) <- pars_fim
  
  return(fim)
}