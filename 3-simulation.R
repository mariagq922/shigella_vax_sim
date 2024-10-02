# parameters
source(here::here("code","1-parameters.R"))

# functions
source(here::here("code","2-functions.R"))

# Run the simulation
simulation_results <- simulate_trial(n_children, shigella_ir, other_ir, ve_disease, ve_infection)

# Summary of results
summary(simulation_results)

# Sensitivity and specificity calculations
true_shigella <- sum(simulation_results$shigella_diarrhea > 0)
observed_shigella <- sum(simulation_results$subclinical_shigella > 0)
sensitivity <- observed_shigella / true_shigella
specificity <- (n_children - observed_shigella) / (n_children - true_shigella)

cat("Sensitivity:", sensitivity, "\n")
cat("Specificity:", specificity, "\n")