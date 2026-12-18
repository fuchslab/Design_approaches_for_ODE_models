# Function for computing the variable part of the FIM containing time points
# which are optimised

fim_computation_variable_part <- function(t, theta, pars_fim, x_pred){
  
  # Time points for simulation (including t=0, necessary for function ode())
  t_sim <- c(0, t)
  
  # Split parameter vector into parameters of interest for design optimisation
  # and nuisance parameters
  theta_fim <- theta[pars_fim]
  theta_rest <- theta[!(names(theta) %in% pars_fim)]
  
  # Simulate state variables x1 and x2 for each additional mouse
  sim_x <- state_variable_simulation(
    theta_fim, theta_rest, t_sim, x_pred, "all")
  mouse_numbers <- sort(unique(as.numeric(sub(".*_", "", colnames(sim_x)))))
  mouse_numbers_opt <- tail(mouse_numbers, length(t))
  sim_x_new_names <- paste(
    rep(c("x1", "x2"), each = length(mouse_numbers_opt)),
    rep(mouse_numbers_opt, times = 2),
    sep = "_")
  sim_x <- sim_x[, sim_x_new_names]
  
  sim_x <- sim_x |>
    mutate(time = t_sim) |>
    pivot_longer(
      cols = -time,
      names_to = c(".value", "mouse"),
      names_pattern = "(x[12])_(\\d+)")
  colnames(sim_x)[3:4] <- paste0(colnames(sim_x)[3:4], "_sim")
  
  # Calculate Jacobian contributions separately for each additional mouse
  jac <- matrix(nrow = 0, ncol = length(theta_fim))
  
  for (j in 1:length(mouse_numbers_opt)){
    
    # Sensitivities of x1
    sens_x1 <- jacobian(
      func = state_variable_simulation,
      x = theta_fim,
      theta_rest = theta_rest,
      t_sim = t_sim,
      x_pred = x_pred,
      out_state = paste0("x1_", mouse_numbers_opt[j]))
    
    # Sensitivities of x2
    sens_x2 <- jacobian(
      func = state_variable_simulation,
      x = theta_fim,
      theta_rest = theta_rest,
      t_sim = t_sim,
      x_pred = x_pred,
      out_state = paste0("x2_", mouse_numbers_opt[j]))
    
    # Remove t=0 (added for function ode())
    sim_x_m <- sim_x[sim_x$mouse == mouse_numbers_opt[j] & sim_x$time != 0, ]
    sim_x_m <- sim_x_m[order(sim_x_m$time), ]
    sim_x_m <- sim_x_m[j, ]
    sens_x1 <- sens_x1[j + 1, , drop = FALSE]
    sens_x2 <- sens_x2[j + 1, , drop = FALSE]
    
    sens_x1 <- as.matrix(sens_x1)
    sens_x2 <- as.matrix(sens_x2)
    
    # Partial derivatives of observable: partial h/partial x_i
    partial_h_x1 <- as.numeric(partial_h_partial_x1(sim_x_m[, "x1_sim"], sim_x_m[, "x2_sim"]))
    partial_h_x2 <- as.numeric(partial_h_partial_x2(sim_x_m[, "x1_sim"], sim_x_m[, "x2_sim"]))
    
    # Jacobian matrix
    jac_m <- sens_x1 * partial_h_x1 + sens_x2 * partial_h_x2
    jac <- rbind(jac, jac_m)
  }
  
  jac <- (1 / exp(as.numeric(theta_rest["sigma"]))) * jac
  
  # FIM
  FIM_var <- t(jac) %*% jac
  colnames(FIM_var) <- pars_fim
  rownames(FIM_var) <- pars_fim
  
  return(FIM_var)
}