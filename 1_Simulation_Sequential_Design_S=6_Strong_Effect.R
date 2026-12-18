# R script to simulate 100 sequential experiments for S=6 (maximum number of 
# sequential steps) and the strong knockout effect scenario.

# The same script can be used for the simulation of the no- and weak-effect 
# scenarios as well as for the simulation of all three scenarios for S=3.
# The necessary changes are indicated.

################################################################################
############################### Preparation ####################################
################################################################################

# Load R packages
library("dMod")
library("dplyr")
library("tidyr")
library("numDeriv")
library("GillespieSSA")
library("foreach")
library("doParallel")
library("parallel")
library("doRNG")
library("lhs")

# Folder path of this file to save data
#folder.path <- dirname(rstudioapi::getActiveDocumentContext()$path) 

# Load functions stored in folder R
# files <- list.files(".../R", pattern = "\\.[Rr]$", full.names = TRUE)
# for (f in sort(list.files("R", pattern = "\\.R$", full.names = TRUE))) source(f)


################################################################################
############################### Simulations ####################################
################################################################################

### Logistic growth model for dMod package
# ODE system, observable, noise scale parameter
ode_equation <- eqnvec(
  x1 = "lambda1*x1*(1-(x1+x2)/K)", x2 = "lambda2*x2*(1-(x1+x2)/K)")
model <- odemodel(ode_equation, modelname = "log_model_2D") 
x_dMod <- Xs(model) 
observable <- eqnvec(y = "x1/(x1+x2)")
g_dMod <- Y(observable, x_dMod, compile = T, attach.input = F)
error_pars <- eqnvec(y = "sigma")
error_dMod <- Y(
  error_pars, f = c(observable, ode_equation), attach.input = T, compile = T)

# Global parameters
p_global <- P(
  eqnvec(
    lambda1 = "lambda1", lambda2 = "exp(lambda2)", K = "exp(K)", 
    x1 = "exp(x1)", x2 = "exp(x2)", sigma = "exp(sigma)"), condition = "global")

# Parameter transformation introducing delta
equations <- getEquations(p_global)
equations[["global"]]["lambda2"] <- "delta+lambda1"
p_delta <- P(equations[["global"]], condition = "lambda_diff")


### Framework for Gillespie's algorithm for GillespieSSA package
# Stoichiometry matrix
smat <- matrix(0, nrow = 2, ncol = 4)
smat[1,1] <- 1
smat[1,2] <- -1
smat[2,3] <- 1
smat[2,4] <- -1
rownames(smat) <- c("X1", "X2")

# Propensity vector
props <- c(
  "b1*X1",
  "(d1+(b1-d1)*(X1+X2)/K)*X1",
  "b2*X2",
  "(d2+(b2-d2)*(X1+X2)/K)*X2") 

# Simulation parameters
sim_pars <- c(
  b1 = 0.5, d1 = 0.2, b2 = 0.5, d2 = 0.1, K = 1e9, x1 = 50000, x2 = 50000, 
  sigma = 0.02)
initial_design <- data.frame(input_day = 0, output_day = c(14, 40), num_pdx = 2) 
# Adapt d1 according to the knockout effect scenario (see Section 4.2 in the paper)


### Specifications for the experimental design approaches
# General
num_simulations <- 100 # Number of simulation runs
design_iterations <- 6 # S
num_t_opt <- 1 # n_opt
T_max <- 40 # T_2
# Approaches
design_methods <- c("prof_lik", "vpl", "fim", "even", "late") 
# Combinations of parameters of interest
design_pars_combinations <- list(
  c("lambda1", "delta", "x2"), c("delta", "x2"), c("delta"))

# Parameters for PL-based approach
conf_quantile <- qchisq(p = 0.99255, df = 1) # for threshold 7.16
num_y_samples <- 10 # Number of grid points for observable value if num_t_opt>1
prof_lik_pars <- list(
  conf_quantile = conf_quantile, num_y_samples = num_y_samples)

# Parameters for VPL-based approach
vpl_ci_level <- 0.95 # Confidence level vor VCIs
num_z_samples <- 10 # Number of grid points for observable value if num_t_opt>1
vpl_pars <- list(
  vpl_ci_level = vpl_ci_level, num_z_samples = num_z_samples)

# Parameters for D-optimal design
with_scales <- T # Scaling of FIM?
num_opt_runs <- 5 # Number of optimisations
fim_pars <- list(with_scales = with_scales, num_opt_runs = num_opt_runs)


### Sequential design simulations
# Function for one simulation run
run_simulation <- function(
    x_dMod, g_dMod, error_dMod, p_delta, smat, props, sim_pars, initial_design, 
    design_iterations, num_t_opt, T_max, design_methods, design_pars_combinations, 
    prof_lik_pars, vpl_pars, fim_pars){
  
  simulation_result <- sequential_design_simulation_run(
    x_dMod = x_dMod, g_dMod = g_dMod, error_dMod = error_dMod, p_delta = p_delta, 
    smat = smat, props = props, sim_pars = sim_pars, 
    initial_design = initial_design, design_iterations = design_iterations, 
    num_t_opt = num_t_opt, T_max = T_max, design_methods = design_methods, 
    design_pars_combinations = design_pars_combinations, 
    prof_lik_pars = prof_lik_pars, vpl_pars = vpl_pars, fim_pars = fim_pars)
  
  return(simulation_result)
}


# Detect the number of available cores and activate cluster
cl <- makeCluster(detectCores() - 1)
registerDoParallel(cl)
registerDoRNG(501)
# Adapt seed according to knockout effect scenario and S:
# S=6, strong effect: 501
# S=6, weak effect: 601
# S=6, none effect: 701
# S=3, strong effect: 502
# S=3, weak effect: 602
# S=3, none effect: 702

# Run multiple sequential experiment simulations in parallel
simulation_results <- foreach(
  i = 1:num_simulations, 
  .packages = c("dMod", "GillespieSSA", "numDeriv", "dplyr", "tidyr", "lhs")
) %dopar% {
  
  run_simulation(
    x_dMod = x_dMod, g_dMod = g_dMod, error_dMod = error_dMod, 
    p_delta = p_delta, smat = smat, props = props, sim_pars = sim_pars, 
    initial_design = initial_design, design_iterations = design_iterations, 
    num_t_opt = num_t_opt, T_max = T_max, design_methods = design_methods,
    design_pars_combinations = design_pars_combinations,
    prof_lik_pars = prof_lik_pars, vpl_pars = vpl_pars, fim_pars = fim_pars)
}

# Stop cluster
stopCluster(cl)

# Save results
results_to_save <- list(
  results = simulation_results, 
  simulation_info = list(sim_pars = sim_pars, initial_design = initial_design))
# filename <- "..." 
# file.path <- paste0(folder.path, filename, ".rds")
# saveRDS(results_to_save, file = file.path)

