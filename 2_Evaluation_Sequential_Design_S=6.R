# R script to evaluate the simulated sequential experiments for S=6 sequential
# steps and all three knockout effect scenarios.
# The evaluation for S=3 works analogously.


################################################################################
############################### Preparation ####################################
################################################################################

# Load R packages
library("ggplot2")
library("gsDesign")
library("patchwork")
library("latex2exp")
library("dplyr")
library("tidyr")

# Load functions stored in folder R
# files <- list.files(".../R", pattern = "\\.[Rr]$", full.names = TRUE)
# for (f in sort(list.files("R", pattern = "\\.R$", full.names = TRUE))) source(f)

# Folder path of this file to save figures
#folder.path <- dirname(rstudioapi::getActiveDocumentContext()$path) 

# Load the three result data sets for each knockout effect scenario and S=6
# Store the paths in the following vector and load results
# filenames_num_t_1 <- c(
#   ".../..._strong_effect.rds",
#   ".../..._weak_effect.rds",
#   ".../..._no_effect.rds")
# 
# list_results_num_t_1 <- lapply(filenames_num_t_1, function(file) {
#   readRDS(file)[["results"]]
# })
# names(list_results_num_t_1) <- c("strong", "weak", "no")

# Design approaches
# methods_of_interest <- c(
#   "results_standard",
#   "results_even",
#   "results_fim_lambda1_delta_x2",
#   "results_fim_delta_x2",
#   "results_fim_delta",
#   "results_pl_lambda1_delta_x2",
#   "results_pl_delta_x2",
#   "results_pl_delta",
#   "results_vpl")


################################################################################
############################### Evluation ######################################
################################################################################


######################## Output measurement times ##############################

### Extract output measurement times for all scenarios and all design approaches
# Store all time points in one data stet
rows <- list()
row_id <- 0L

# Loop through the three knockout effect scenarios
for (effect in names(list_results_num_t_1)) {
  experiments <- list_results_num_t_1[[effect]]
  
  # Loop through the 100 simulated sequential experiments
  for (experiment_id in seq_along(experiments)) {
    experiment <- experiments[[experiment_id]]
    methods <- intersect(methods_of_interest, names(experiment))
    
    # Loop through data sets available after the last sequential step for each 
    # design approach
    for (method in methods) {
      step <- experiment[[method]][["step_6"]]
      
      if (is.null(step) || is.null(step[["data"]])) {
        next
      }
      
      dat <- step[["data"]]
      
      # Keep output measurements from the six additional mice
      keep <- !is.na(dat$mouse) & !is.na(dat$time) &
        dat$mouse %in% 5:10 & dat$time != 0
      
      selected <- dat[keep, c("mouse", "time"), drop = FALSE]
      
      if (nrow(selected) == 0L) {
        next
      }
      
      row_id <- row_id + 1L
      rows[[row_id]] <- data.frame(
        effect = effect,
        experiment = experiment_id,
        method = sub("^results_", "", method),
        mouse = selected$mouse,
        time = selected$time
      )
    }
  }
}

time_points_num_t_1 <- do.call(rbind, rows)
rownames(time_points_num_t_1) <- NULL
time_points_num_t_1$n_opt <- 1


### Prepare data set of all measurement time points for heat map
time_points <- time_points_num_t_1

# Round time points to next integer (only for method "even" relevant)
time_points$time <- round(time_points$time)
time_points <- time_points %>%
  mutate(effect = recode(
    effect, "strong" = "Strong effect", "weak" = "Weak effect", "no" = "No effect"))

# Summarize data to get counts for each day, method, and effect
summary_time_points <- time_points %>%
  group_by(n_opt, effect, method, time) %>%
  summarize(count = n(), .groups = 'drop') %>%
  group_by(n_opt, effect, method) %>% # Calculate percentage within each method, effect, and dataset
  mutate(percentage = count / sum(count) * 100)

# Change order of methods and effects
summary_time_points$method <- factor(
  summary_time_points$method, 
  levels = c("vpl", "pl_delta", "pl_delta_x2", "pl_lambda1_delta_x2", "fim_delta", 
             "fim_delta_x2", "fim_lambda1_delta_x2", "even", "standard"))

# Re-name the effects
summary_time_points$effect <- factor(
  summary_time_points$effect, levels = c("Strong effect", "Weak effect", "No effect"))

# Convert n_opt to S
summary_time_points$n_opt <- factor(
  summary_time_points$n_opt,
  levels = c(1),
  labels = c("S == 6"))

# Custom labeller function
custom_labeller <- labeller(
  n_opt = label_parsed,
  effect = label_value)


### Create heat map
heat_map <- ggplot(summary_time_points, aes(x = time, y = method, fill = percentage)) +
  geom_tile() +
  facet_grid(~ effect, labeller = custom_labeller) + 
  scale_fill_gradient(low = "#E0F3F8", high = "#132B43", name = "Frequency (in %)") +
  labs(
    x = "Day", y = "Approach") +
  scale_y_discrete(labels = c(
    "vpl" = expression(paste("VPL-based")),
    "pl_delta" = expression(paste("PL-based with ", delta)),
    "pl_delta_x2" = expression(paste("PL-based with ", delta, ", ", x[2](0))),
    "pl_lambda1_delta_x2" = expression(paste("PL-based with ", lambda[1], ", ", delta, ", ", x[2](0))),
    "fim_delta" = expression(paste("D-optimal with ", delta)),
    "fim_delta_x2" = expression(paste("D-optimal with ", delta, ", ", x[2](0))),
    "fim_lambda1_delta_x2" = expression(paste("D-optimal with ", lambda[1], ", ", delta, ", ", x[2](0))),
    "even" = expression(paste("Even sampling")),
    "standard" = expression(paste("Late sampling")))) +
  scale_x_continuous(
    limits = c(0.5, 40.5),
    breaks = c(1, seq(10, 40, by = 10)),
    minor_breaks = NULL,
    expand = expansion(mult = 0)) +
  theme_minimal() +
  theme(axis.text.x = element_text(angle = 90, vjust = 0.5, hjust=1), legend.position = "bottom")

heat_map

# Save plot
# file_path <- paste0(folder.path, ".../...", ".pdf")
# ggsave(file_path, plot = heat_map, width = 9, height = 5)


############################ Mean CI lengths ###################################

# Function with specifications for the design approaches
ci_method_scale <- function() {
  colours <- c(
    results_vpl                  = "#882E72",
    results_pl_delta             = "#005A8D",
    results_pl_delta_x2          = "#0072B2",
    results_pl_lambda1_delta_x2  = "#56B4E9",
    results_fim_delta            = "#A64500",
    results_fim_delta_x2         = "#D55E00",
    results_fim_lambda1_delta_x2 = "#E69F00",
    results_even                 = "#595959",
    results_standard             = "#007A5E")
  
  ggplot2::scale_colour_manual(
    name = "Approach",
    values = colours,
    labels = c(
      "results_vpl" = expression(paste("VPL-based")),
      "results_pl_delta" = expression(paste("PL-based with ", delta)),
      "results_pl_delta_x2" = expression(paste("PL-based with ", delta, ", ", x[2](0))),
      "results_pl_lambda1_delta_x2" = expression(paste("PL-based with ", lambda[1], ", ", delta, ", ", x[2](0))),
      "results_fim_delta" = expression(paste("D-optimal with ", delta)),
      "results_fim_delta_x2" = expression(paste("D-optimal with ", delta, ", ", x[2](0))),
      "results_fim_lambda1_delta_x2" = expression(paste("D-optimal with ", lambda[1], ", ", delta, ", ", x[2](0))),
      "results_even" = expression(paste("Even sampling")),
      "results_standard" = expression(paste("Late sampling"))),
    breaks = c(
      "results_standard",
      "results_even",
      "results_fim_lambda1_delta_x2",
      "results_fim_delta_x2",
      "results_fim_delta",
      "results_pl_lambda1_delta_x2",
      "results_pl_delta_x2",
      "results_pl_delta",
      "results_vpl"),
    guide = ggplot2::guide_legend(nrow = 3, byrow = TRUE)
  )
}

### Preparations
# Initialise a list to store CI lengths for each method, and effect
ci_length_data_num_t_1 <- list()

# Iterate over the knockout effects
for (effect in c("strong", "weak", "no")) {
  # Iterate over experiments
  for (i in 1:100) {
    # Access results for n_opt = 1
    results_n1 <- list_results_num_t_1[[effect]][[i]]
    
    # Iterate over methods
    for (method in methods_of_interest) {
      # Initial CI lengths (step 0)
      ci_list_initial <- results_n1[["results_initial"]][["ci_0.99255_list"]]
      
      # Calculate CI lengths for each parameter initially
      ci_initial_lengths <- sapply(ci_list_initial, function(ci) {
        return(sum(sapply(ci, function(x) x[2] - x[1])))
      })
      
      # Transform and calculate length for sigma initially
      ci_initial_lengths["sigma"] <- sum(sapply(ci_list_initial$sigma, function(x) exp(x[2]) - exp(x[1])))
      
      # Transform and calculate mean length for x2 initially
      ci_x2_initial_lengths <- sapply(ci_list_initial[grep("^x2_", names(ci_list_initial))], function(ci) {
        sum(sapply(ci, function(x) exp(x[2]) - exp(x[1])))
      })
      ci_initial_lengths["x2"] <- mean(ci_x2_initial_lengths)
      
      # Store initial results in a data frame
      ci_length_data_num_t_1[[length(ci_length_data_num_t_1) + 1]] <- data.frame(
        effect = effect,
        n_opt = 1,
        experiment = i,
        step = 0,  
        method = method,
        parameter = names(ci_initial_lengths),
        ci_length = ci_initial_lengths)
      
      # Iterate over each sequential step
      for (step in seq_along(results_n1[[method]])) {
        ci_list <- results_n1[[method]][[paste0("step_", step)]]$ci_0.99255_list
        
        # Calculate CI lengths for each parameter
        ci_lengths <- sapply(ci_list, function(ci) {
          return(sum(sapply(ci, function(x) x[2] - x[1])))
        })
        
        # Transform and calculate length for sigma
        ci_lengths["sigma"] <- sum(sapply(ci_list$sigma, function(x) exp(x[2]) - exp(x[1])))
        
        # Transform and calculate mean length for x2
        ci_x2_lengths <- sapply(ci_list[grep("^x2_", names(ci_list))], function(ci) {
          sum(sapply(ci, function(x) exp(x[2]) - exp(x[1])))
        })
        ci_lengths["x2"] <- mean(ci_x2_lengths)
        
        # Store results in a data frame
        ci_length_data_num_t_1[[length(ci_length_data_num_t_1) + 1]] <- data.frame(
          effect = effect,
          n_opt = 1,
          experiment = i,
          step = step,
          method = method,
          parameter = names(ci_lengths),
          ci_length = ci_lengths)
      }
    }
  }
}

# Combine all data frames into one
ci_length_data_num_t_1_df <- do.call(rbind, ci_length_data_num_t_1)
rownames(ci_length_data_num_t_1_df) <- NULL

# Calculate mean CI lengths, excluding cases with >5 infinite lengths
mean_ci_length_df <- ci_length_data_num_t_1_df %>%
  group_by(effect, n_opt, step, method, parameter) %>%
  summarize(
    inf_count = sum(is.infinite(ci_length)),
    mean_ci_length = ifelse(
      inf_count > 5, NA, mean(ci_length[!is.infinite(ci_length)], na.rm = TRUE)),
    .groups = 'drop')

# Convert variable effect
ci_plot_data <- mean_ci_length_df %>%
  filter(parameter %in% c("delta", "lambda1", "x2", "sigma")) %>%
  mutate(
    effect = factor(
      effect,
      levels = c("strong", "weak", "no"),
      labels = c("Strong effect", "Weak effect", "No effect")
    )
  )

### Create figure
plot_ci_parameter <- function(parameter_id, title) {
  dat <- ci_plot_data %>%
    filter(parameter == parameter_id)
  
  empty_panels <- dat %>%
    group_by(effect) %>%
    summarise(empty = all(!is.finite(mean_ci_length)), .groups = "drop") %>%
    filter(empty) %>%
    mutate(x = 3)
  
  empty_effects <- as.character(empty_panels$effect)
  
  p <- ggplot(dat, aes(x = step, y = mean_ci_length, colour = method)) +
    geom_line(na.rm = TRUE) +
    geom_point(shape = 19, na.rm = TRUE) +
    facet_wrap(~ effect, nrow = 1, scales = "free") +
    scale_x_continuous(
      limits = c(0, 6),
      breaks = 0:6,
      minor_breaks = NULL
    ) +
    ci_method_scale() +
    labs(
      title = title,
      x = "Sequential step",
      y = "Mean interval length"
    ) +
    theme_minimal() +
    theme(legend.position = "bottom")
  
  if (nrow(empty_panels) > 0L) {
    p <- p + geom_text(
      data = empty_panels,
      aes(x = x, y = 0, label = "Mean lengths not reported"),
      inherit.aes = FALSE,
      colour = "grey35",
      size = 3.3)
    
    p <- p + ggh4x::facetted_pos_scales(
      x = list(
        effect %in% empty_effects ~ scale_x_continuous(
          limits = c(0, 6),
          breaks = NULL,
          minor_breaks = NULL
        )
      ),
      y = list(
        effect %in% empty_effects ~ scale_y_continuous(
          breaks = NULL,
          minor_breaks = NULL
        )
      )
    )
  }
  
  return(p)
}

ci_delta   <- plot_ci_parameter("delta",   expression(delta))
ci_lambda1 <- plot_ci_parameter("lambda1", expression(lambda[1]))
ci_x2      <- plot_ci_parameter("x2",      expression(x[2](0)))
ci_sigma   <- plot_ci_parameter("sigma",   expression(sigma))

hide_effect_headings <- theme(
  strip.text.x = element_blank(),
  strip.background.x = element_blank()
)

hide_step_labels <- theme(axis.text.x = element_blank())

plots <- list(
  ci_delta   + labs(x = NULL) + hide_step_labels,
  ci_lambda1 + labs(x = NULL) + hide_step_labels + hide_effect_headings,
  ci_x2      + labs(x = NULL) + hide_step_labels + hide_effect_headings,
  ci_sigma   + hide_effect_headings
)

shared_legend <- cowplot::get_legend(ci_delta)

panels <- lapply(plots, function(p) {
  p + theme(legend.position = "none")
})

panel_grid <- cowplot::plot_grid(plotlist = panels, ncol = 1)

ci_all_parameters <- cowplot::plot_grid(
  panel_grid, shared_legend,
  ncol = 1,
  rel_heights = c(1, 0.18)
)

# Save plot
# file_path <- paste0(folder.path, ".../...", ".pdf")
# ggsave(file_path, plot = ci_all_parameters, width = 9, height = 11)


########### Effect detection using Pocock-inspired boundaries ##################

### specification of Cantelli-adapted threshold for Pocock boundary
pocock_design <- gsDesign(
  k = 7,
  test.type = 2, 
  alpha = 0.05/2,
  sfu = "Pocock")

pocock_z <- unique(pocock_design$upper$bound)
alpha_nominal <- 2 * pnorm(- pocock_z)
cantelli_threshold <- 1 + sqrt((2 - 2*alpha_nominal)/alpha_nominal)
cantelli_alpha <- pchisq(cantelli_threshold, 1)


### Experimental evaluation: Applying stopping rule at each sequential step
# Note: Some upper boundaries of the CIs for delta are NA (due to larger
# confidence thresholds based on the adapted Pocock boundaries), which is not 
# relevant for the experimental evaluation. The lower boundaries are crucial.

# Initialize a list to store lower boundary of CI for delta
ci_delta_lower_num_t_1 <- list()

# Iterate over the knockout effects
for (effect in c("strong", "weak", "no")) {

  # Iterate over experiments
  for (i in 1:100) {
    # Access results for n_opt = 1
    results_n1 <- list_results_num_t_1[[effect]][[i]]
    
    # Iterate over methods
    for (method in methods_of_interest) {
      # Initial lower boundary of CI of delta (step 0)
      profiles <- results_n1[["results_initial"]]$profiles
      obj_value <- results_n1[["results_initial"]]$obj_value
      ci_confint <- confint(profiles, val.column = "data", level = cantelli_alpha)
      ci_list <- ci_extraction(ci_confint, profiles, obj_value, cantelli_alpha)
      ci_list_delta <- ci_list$delta
      
      withCallingHandlers(
        {
          if (is.null(ci_list_delta)) {
            if (is.na(ci_confint["delta", "lower"])) {
              ci_delta_lower  <- NA
            } else {
              ci_delta_lower  <- ci_confint["delta", "lower"]
            }
          } else {
            bounds <- unlist(ci_list_delta)
            ci_delta_lower <- if (length(bounds) == 0L || anyNA(bounds)) {
              NA_real_
            } else {
              min(bounds)
            }
          }
        },
        warning = function(w) {
          if (grepl(
            "no non-missing arguments",
            conditionMessage(w)
          )) {
            message("Warning: effect = ", effect, ", i = ", i, 
                    ", method = ", method, ", step = initial")
          }
        }
      )
      
      # Store initial results in a data frame
      ci_delta_lower_num_t_1[[length(ci_delta_lower_num_t_1) + 1]] <- data.frame(
        effect = effect,
        n_opt = 1,
        experiment = i,
        step = 0,  # Indicate initial step
        method = method,
        ci_delta_lower = ci_delta_lower)
      
      
      # Iterate over each sequential step
      for (step in seq_along(results_n1[[method]])) {
        profiles <- results_n1[[method]][[paste0("step_", step)]]$profiles
        obj_value <- results_n1[[method]][[paste0("step_", step)]]$obj_value
        ci_confint <- confint(profiles, val.column = "data", level = cantelli_alpha)
        ci_list <- ci_extraction(ci_confint, profiles, obj_value, cantelli_alpha)
        ci_list_delta <- ci_list$delta
        
        withCallingHandlers(
          {
            if (is.null(ci_list_delta)) {
              if (is.na(ci_confint["delta", "lower"])) {
                ci_delta_lower  <- NA
              } else {
                ci_delta_lower  <- ci_confint["delta", "lower"]
              }
            } else {
              bounds <- unlist(ci_list_delta)
              ci_delta_lower <- if (length(bounds) == 0L || anyNA(bounds)) {
                NA_real_
              } else {
                min(bounds)
              }
            }
          },
          warning = function(w) {
            if (grepl(
              "no non-missing arguments",
              conditionMessage(w)
            )) {
              message("Warning: effect = ", effect, ", i = ", i, 
                      ", method = ", method, ", step = ", step)
            }
          }
        )
        
        # Store results in a data frame
        ci_delta_lower_num_t_1[[length(ci_delta_lower_num_t_1) + 1]] <- data.frame(
          effect = effect,
          n_opt = 1,
          experiment = i,
          step = step,
          method = method,
          ci_delta_lower = ci_delta_lower)
      }
    }
  }
}

# Combine all data frames into one
ci_delta_lower_num_t_1_df <- do.call(rbind, ci_delta_lower_num_t_1)
rownames(ci_delta_lower_num_t_1_df) <- NULL

# Count how often the lower boundary of the CI of delta is larger than 0
ci_delta_lower_counts_num_t_1 <- ci_delta_lower_num_t_1_df %>%
  group_by(effect, n_opt, method, step) %>%
  summarize(
    n_runs = n(),
    n_positive = sum(is.finite(ci_delta_lower) & ci_delta_lower > 0),
    n_missing = sum(is.na(ci_delta_lower)),
    n_pos_inf = sum(ci_delta_lower == Inf, na.rm = TRUE),
    .groups = "drop")

# Combine the results for both sequential schemes and count positive bounds.
ci_delta_plot_data <- bind_rows(
  ci_delta_lower_num_t_1_df) %>%
  group_by(n_opt, effect, method, step) %>%
  summarise(
    n_runs = n(),
    n_positive = sum(is.finite(ci_delta_lower) & ci_delta_lower > 0),
    n_unavailable = sum(is.na(ci_delta_lower) | ci_delta_lower == Inf),
    .groups = "drop") %>%
  mutate(
    effect = factor(
      effect,
      levels = c("strong", "weak", "no"),
      labels = c("Strong effect", "Weak effect", "No effect")))

# Plot preparation
method_breaks <- c(
  "results_standard",
  "results_even",
  "results_fim_lambda1_delta_x2",
  "results_fim_delta_x2",
  "results_fim_delta",
  "results_pl_lambda1_delta_x2",
  "results_pl_delta_x2",
  "results_pl_delta",
  "results_vpl")

method_labels <- c(
  "results_vpl" = expression(paste("VPL-based")),
  "results_pl_delta" = expression(paste("PL-based with ", delta)),
  "results_pl_delta_x2" = expression(paste("PL-based with ", delta, ", ", x[2](0))),
  "results_pl_lambda1_delta_x2" = expression(paste("PL-based with ", lambda[1], ", ", delta, ", ", x[2](0))),
  "results_fim_delta" = expression(paste("D-optimal with ", delta)),
  "results_fim_delta_x2" = expression(paste("D-optimal with ", delta, ", ", x[2](0))),
  "results_fim_lambda1_delta_x2" = expression(paste("D-optimal with ", lambda[1], ", ", delta, ", ", x[2](0))),
  "results_even" = expression(paste("Even sampling")),
  "results_standard" = expression(paste("Late sampling")))

# Plot
ci_delta_positive_plot <- ggplot(
  ci_delta_plot_data,
  aes(x = step, y = n_positive, colour = method)) +
  geom_line() +
  geom_point(shape = 19) +
  ggh4x::facet_grid2(
    ~ effect,
    scales = "free_x",
    independent = "x",
    axes = "x",
    labeller = labeller(
      n_opt = as_labeller(
        c("1" = "S == 6"),
        default = label_parsed))) +
  scale_y_continuous(
    limits = c(0, 100),
    breaks = seq(0, 100, by = 25),
    minor_breaks = NULL) +
  scale_colour_manual(
    values = c(
      "results_vpl"                  = "#882E72",
      "results_pl_delta"             = "#005A8D",
      "results_pl_delta_x2"          = "#0072B2", 
      "results_pl_lambda1_delta_x2"  = "#56B4E9", 
      "results_fim_delta"            = "#A64500",
      "results_fim_delta_x2"         = "#D55E00", 
      "results_fim_lambda1_delta_x2" = "#E69F00", 
      "results_even"                 = "#595959",
      "results_standard"             = "#007A5E"),
    labels = method_labels,
    breaks = method_breaks,
    name = "Approach",
    guide = guide_legend(nrow = 3, byrow = TRUE)) +
  labs(
    x = "Sequential step",
    y = "Number of experiments with detected effect") +
  theme_minimal() +
  theme(legend.position = "bottom")

ci_delta_positive_plot

# Save plot
# file_path <- paste0(folder.path, ".../...", ".pdf")
# ggsave(file_path, plot = ci_delta_positive_plot, width = 9, height = 5)




