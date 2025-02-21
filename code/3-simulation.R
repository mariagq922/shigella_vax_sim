pacman::p_load(future.apply,
               Rcpp)

# parameters
source(here::here("code","1-parameters.R"))
params <- f.param(ve_infection = 0.10,
                  ve_disease = 0.40,
                  ve_severity = 0.15,
                  ve_ct = 0.10)
diarrhea_ir2 <- params[["diarrhea_ir"]]
shigella_sub2 <- params[["shigella_sub"]]
severity2 <- params[["severity"]]
shigella_ct2 <- params[["shigella_ct"]]

# functions
sourceCpp(here::here("code","2-functions.cpp"))

# set number of children and simulations
n_simulations <- 100  # Define the number of simulations
n_children <- 1000

# Run one simulation ----
one_sim_cpp <- simulate_trial(n_children, n_months, countries,
                          diarrhea_ir2, shigella_sub2, other_sub,
                          severity2, shigella_ct2, other_ct)

# parallelizing runs ----

# Define multiple VE parameter sets
ve_params_list <- list(
  list(ve_infection = 0.10, ve_disease = 0.40, ve_severity = 0.15, ve_ct = 0.10),
  list(ve_infection = 0.00, ve_disease = 0.40, ve_severity = 0.15, ve_ct = 0.10),
  list(ve_infection = 0.20, ve_disease = 0.40, ve_severity = 0.15, ve_ct = 0.10),
  list(ve_infection = 0.10, ve_disease = 0.30, ve_severity = 0.15, ve_ct = 0.10),
  list(ve_infection = 0.10, ve_disease = 0.50, ve_severity = 0.15, ve_ct = 0.10),
  list(ve_infection = 0.10, ve_disease = 0.40, ve_severity = 0.00, ve_ct = 0.10),
  list(ve_infection = 0.10, ve_disease = 0.40, ve_severity = 0.30, ve_ct = 0.10),
  list(ve_infection = 0.10, ve_disease = 0.40, ve_severity = 0.15, ve_ct = 0.00),
  list(ve_infection = 0.10, ve_disease = 0.40, ve_severity = 0.15, ve_ct = 0.20)
)

# Set number of children and simulations
n_simulations <- 100
n_children <- 1000

# Load Rcpp functions
sourceCpp(here::here("code", "2-functions.cpp"))

# Loop through VE parameter sets
for (i in seq_along(ve_params_list)) {
  
  # Extract current parameter set
  params <- f.param(
    ve_infection = ve_params_list[[i]]$ve_infection,
    ve_disease = ve_params_list[[i]]$ve_disease,
    ve_severity = ve_params_list[[i]]$ve_severity,
    ve_ct = ve_params_list[[i]]$ve_ct
  )
  
  diarrhea_ir2 <- params[["diarrhea_ir"]]
  shigella_sub2 <- params[["shigella_sub"]]
  severity2 <- params[["severity"]]
  shigella_ct2 <- params[["shigella_ct"]]
  
  # Set up multicore parallelization
  plan(multisession)
  set.seed(2024)
  
  # Run simulations in parallel
  simulations <- future_lapply(1:n_simulations, future.seed = TRUE, function(x) {
    Rcpp::sourceCpp(here::here("code","2-functions.cpp"))
    simulate_trial(n_children, n_months, countries,
                   diarrhea_ir2, shigella_sub2, other_sub,
                   severity2, shigella_ct2, other_ct)
  })
  
  # Combine results into one data frame
  combined_df <- bind_rows(simulations, .id = "sim")
  
  # Clean and add endpoints
  df <- combined_df %>%
    mutate(
      sim = as.numeric(sim),
      diarrhea = ifelse(shigella_diarrhea == 1 | other_diarrhea == 1, 1, 0),
      shigella_ct = ifelse(is.na(shigella_ct), 35, shigella_ct),
      other_ct = ifelse(is.na(other_ct), 35, other_ct),
      shigella_score = ifelse(is.na(shigella_score), 0, shigella_score),
      other_score = ifelse(is.na(other_score), 0, other_score),
      shigella_gemsmsd = ifelse(is.na(shigella_gemsmsd), 0, shigella_gemsmsd),
      other_gemsmsd = ifelse(is.na(other_gemsmsd), 0, other_gemsmsd),
      sev.score.diarrhea = ifelse(diarrhea == 1 & 
                                    (shigella_score >= 6 | other_score >= 6), 1, 0),
      sev.gems.diarrhea = ifelse(diarrhea == 1 & 
                                   (shigella_gemsmsd == 1 | other_gemsmsd == 1), 1, 0),
      sev.score.shigella_diarrhea = ifelse(shigella_diarrhea == 1 & shigella_score >= 6, 1, 0),
      sev.gems.shigella_diarrhea = ifelse(shigella_diarrhea == 1 & shigella_gemsmsd == 1, 1, 0)
    ) %>%
    mutate(
      endpt1 = ifelse(diarrhea == 1 & shigella_ct < 35, 1, 0),
      endpt2.1 = ifelse(diarrhea == 1 & shigella_ct < 28.8, 1, 0),
      endpt2.2 = ifelse(diarrhea == 1 & shigella_ct < 30.4, 1, 0),
      endpt3 = ifelse(diarrhea == 1 & shigella_ct < 35 & other_inf == 0, 1, 0),
      sev1.endpt1 = ifelse(sev.score.diarrhea == 1 & shigella_ct < 35, 1, 0),
      sev1.endpt2.1 = ifelse(sev.score.diarrhea == 1 & shigella_ct < 28.8, 1, 0),
      sev1.endpt2.2 = ifelse(sev.score.diarrhea == 1 & shigella_ct < 30.4, 1, 0),
      sev1.endpt3 = ifelse(sev.score.diarrhea == 1 & shigella_ct < 35 & other_inf == 0, 1, 0),
      sev2.endpt1 = ifelse(sev.gems.diarrhea == 1 & shigella_ct < 35, 1, 0),
      sev2.endpt2.1 = ifelse(sev.gems.diarrhea == 1 & shigella_ct < 28.8, 1, 0),
      sev2.endpt2.2 = ifelse(sev.gems.diarrhea == 1 & shigella_ct < 30.4, 1, 0),
      sev2.endpt3 = ifelse(sev.gems.diarrhea == 1 & shigella_ct < 35 & other_inf == 0, 1, 0)
    )
  
  # Construct a filename with the VE parameters
  filename <- paste0("sim_results_ve_", 
                     ve_params_list[[i]]$ve_infection, "_",
                     ve_params_list[[i]]$ve_disease, "_",
                     ve_params_list[[i]]$ve_severity, "_",
                     ve_params_list[[i]]$ve_ct, ".RDS")
  
  # Save results
  saveRDS(df, here::here("sim data", filename))
  
  print(paste("Saved results for VE set", i, "as", filename))
}
