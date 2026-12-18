# Functions with partial derivatives of the observable with respect to the
# state variables x1 and x2 for computing the Jacobian matrix 

partial_h_partial_x1 <- function(x1, x2){
  return(x2/((x1^2)*(1+x2/x1)^2))
}

partial_h_partial_x2 <- function(x1, x2){
  return(-1/(x1*(1+x2/x1)^2))
}