# Function which is optimised for the D-optimal design

objective_function_D_optimal_design <- function(
    t_star, FIM_fixed, pars_fim, T_max, theta, with_scales, criterion, 
    pars_design, x_pred){
  
  # Number of time points to be optimised and initialise vector for 
  # re-transformed time points 
  n <- length(t_star)
  t <- numeric(n)
  
  # Inverse-logit transformation for t_1
  t[1] <- 1 + (T_max - 1) * (1 / (1 + exp(-t_star[1])))
  
  # Inverse-logit transformations for t_k, k>=2
  if (n > 1) {
    for (j in 2:n) {
      t[j] <- t[j - 1] + (T_max - t[j - 1]) * (1 / (1 + exp(-t_star[j])))
    }
  }
  
  # Variable part of FIM containing the time points which are optimised
  FIM_var <- fim_computation_variable_part(t, theta, pars_fim, x_pred)
  
  # Total FIM
  FIM <- FIM_fixed + FIM_var
  
  # If required, FIM is scaled
  if (with_scales == TRUE){
    scales <- theta[pars_fim]
    
    # Prefix for initial condition x2 which is log-transformed
    log_prefix <- "^x2_"
    
    # Back-transform x2
    idx_prefix <- grepl(log_prefix, names(scales))
    scales[idx_prefix] <- exp(scales[idx_prefix])
    
    # Scaling
    S <- diag(as.numeric(scales))
    FIM <- S %*% FIM %*% S
    colnames(FIM) <- pars_fim
    rownames(FIM) <- pars_fim
  }
  
  # Calculate design criterion 
  if (criterion == "d-criterion"){
    
    objective <- as.numeric(determinant(FIM, logarithm = T)$modulus)
    
  } else if (criterion == "d_s-criterion"){
    
    non_pars_design <- colnames(FIM)[which(! colnames(FIM) %in% pars_design)]
    FIM_non_pars_design <- as.matrix(FIM[non_pars_design, non_pars_design])
    objective <- (as.numeric(determinant(FIM, logarithm = T)$modulus) - 
                    as.numeric(determinant(FIM_non_pars_design, logarithm = T)$modulus))
  }
  
  # Return negative objective value because optim minimises objective function
  return(- objective) 
}