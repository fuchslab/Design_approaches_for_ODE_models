# Simulate initial data set based on specifications from design using Gillespie's algorithm  

gillespie_simulation <- function(theta, x0, sigma, smat, props, design){
  
  # Empty data frame for simulation results per mouse and time point: 
  # values for x1, x2 and the observable, here called "value"
  data <- as.data.frame(matrix(NA, nrow = 0, ncol = 4))
  column_names <- c("name", "mouse", "time", "value")
  colnames(data) <- column_names
  
  # Simulation of one Gillespie trajectory for each mouse and simulation of 
  # observations
  pdx_counter <- 1
  for(d in 1:nrow(design)){
    for (t in 1:design[d,"num_pdx"]) {
      out <- ssa(
        x0 = x0,
        a = props,
        nu = smat,
        parms = theta,
        tf = design[d,"output_day"],
        method = ssa.otl(), 
        consoleInterval = 1
      )
      out_data <- out$data
      
      # Extract simulated values for specified time points
      out_data <- rbind(vector('numeric', length = length(x0) + 1), out_data)
      out_obs <- get_obs_times(
        out_data, time = as.numeric(design[d, c("input_day","output_day")]))
      
      # Obtain observable value by linear transformation
      obs <- out_obs[,2]/(out_obs[,2] + out_obs[,3])
      
      # Add observable value to data set
      df <- data.frame(
        rep("y", 2), rep(pdx_counter, 2), out_obs[, 1], obs)
      data <- rbind(data, setNames(df, nm = column_names))
      
      # Increase mouse (PDX) counter by 1
      pdx_counter <- pdx_counter + 1
    }
  }
  
  # Add normally distributed error to simulated observable
  data[,"value"] <- data[,"value"] + rnorm(n = nrow(data), mean = 0, sd = sigma)
  
  # Set negative values to zero
  data[data$value < 0, "value"] <- 0
  
  # Order data
  data <- data[order(data$time, data$mouse),]
  
  return(data)
}

