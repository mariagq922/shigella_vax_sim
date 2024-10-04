pacman::p_load(future.apply)

# parameters
source(here::here("code","1-parameters.R"))

# functions
source(here::here("code","2-functions.R"))

# Run one simulation ----
simulation_results <- simulate_trial(n_children, n_months, countries,
                                     diarrhea_ir, 
                                     shigella_sub, other_sub,
                                     severity,
                                     shigella_ct, other_ct)

# Summary of results
pacman::p_load(gtsummary)

simulation_results %>% 
  group_by(country_id) %>% 
  tbl_summary(by = vax,
              include = c(agegrp,starts_with("shigella"),starts_with("other")))

# parallelizing runs ----

# Set up multicore parallelization
plan(multisession)  

# Running simulations in parallel
n_simulations <- 10  # Define the number of simulations

simulations <- future_lapply(1:n_simulations, function(x) {
  simulate_trial(n_children, n_months, countries,
                 diarrhea_ir, 
                 shigella_sub, other_sub,
                 severity,
                 shigella_ct, other_ct)
})
