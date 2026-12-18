# Function for simulating state variables x1 and x2 for each mouse of logistic 
# growth model, which are used to compute FIM

state_variable_simulation <- function(x, theta_rest, t_sim, x_pred, out_state){
  
  # Simulate state variables
  x_sim_list <- x_pred(t_sim, c(x, theta_rest))
  x_sim_list <- lapply(x_sim_list, as.data.frame)
  cols <- vector("list", length(x_sim_list))
  
  # Store results for all mice in a data frame
  for (j in 1:length(cols)){
    df <- x_sim_list[[j]][, -1, drop = FALSE]
    colnames(df) <- paste0(colnames(df), "_", names(x_sim_list)[j])
    cols[[j]] <- df
  }
  x_sim_df <- as.data.frame(cols)
  
  # Output the desired state variable for the desired mice according to out_state 
  if (out_state == "all"){
    out <- x_sim_df
  } else {
    out <- as.numeric(x_sim_df[, out_state])
  }
  
  return(out)
}