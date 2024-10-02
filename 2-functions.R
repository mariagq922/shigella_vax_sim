# Function to simulate time until next event (Poisson process using exponential distribution)
sim_event_time <- function(lambda) {
  rexp(1, lambda)
}

# Simulation for each child
simulate_trial <- function(n_children, shigella_ir, other_ir, ve_disease, ve_infection) {
  
  results <- data.frame(
    child = 1:n_children,
    site = sample(sites, n_children, replace = TRUE),
    age_group = sample(age_groups, n_children, replace = TRUE),
    vaccinated = rbinom(n_children, 1, 0.5),
    shigella_diarrhea = 0,
    other_diarrhea = 0,
    subclinical_shigella = 0
  )
  
  for (i in 1:n_children) {
    site <- results$site[i]
    age_group <- results$age_group[i]
    vaccinated <- results$vaccinated[i]
    
    # Adjust IR for Shigella diarrhea based on vaccination status
    ir_shigella <- ifelse(vaccinated == 1, (1 - ve_disease) * shigella_ir[site, age_group], shigella_ir[site, age_group])
    ir_other <- other_ir[site, age_group]
    
    # Simulate Shigella diarrhea and other diarrhea
    for (month in 1:n_months) {
      shigella_time <- sim_event_time(ir_shigella)
      other_time <- sim_event_time(ir_other)
      
      if (shigella_time <= 1) {
        results$shigella_diarrhea[i] <- results$shigella_diarrhea[i] + 1
      }
      
      if (other_time <= 1) {
        results$other_diarrhea[i] <- results$other_diarrhea[i] + 1
      }
      
      # Simulate subclinical Shigella based on binomial probability
      subclinical_prob <- runif(1, 0, 1)
      detection_prob <- ifelse(vaccinated == 1, (0.10 + (ir_shigella - shigella_ir[site, age_group])) * (1 - ve_infection), 0.10)
      
      if (subclinical_prob < detection_prob) {
        results$subclinical_shigella[i] <- results$subclinical_shigella[i] + 1
      }
    }
  }
  
  return(results)
}