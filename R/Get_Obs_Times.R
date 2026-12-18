# Function to extract values from Gillespie trajectory for specified time points
get_obs_times <- function(xmat, time){
  numCol <- ncol(xmat)
  indizes <- sapply(time, function(x) max(which(xmat[, 1] <= x)))
  res_mat <- matrix(NA, ncol = numCol, nrow = length(indizes))
  res_mat[, 2:numCol] <- xmat[indizes, 2:numCol]
  res_mat[, 1] <- time
  return(res_mat)
}