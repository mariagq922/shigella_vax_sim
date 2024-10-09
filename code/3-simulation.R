pacman::p_load(future.apply)

# parameters
source(here::here("code","1-parameters.R"))

# functions
source(here::here("code","2-functions.R"))

# set number of children and simulations
n_simulations <- 100  # Define the number of simulations
n_children <- 1000

# Run one simulation ----
one_sim <- simulate_trial(n_children, n_months, countries,
                          diarrhea_ir, shigella_sub, other_sub,
                          severity, shigella_ct, other_ct)

# parallelizing runs ----

# Set up multicore parallelization
plan(multisession)  
set.seed(2024)
# Running simulations in parallel


simulations <- future_lapply(1:n_simulations, future.seed = TRUE, function(x) {
  simulate_trial(n_children, n_months, countries,
                 diarrhea_ir, 
                 shigella_sub, other_sub,
                 severity,
                 shigella_ct, other_ct)
})

# combine into one dataframe ----
combined_df <- bind_rows(simulations,.id = "sim")

# clean and add endpoints ----
df <- combined_df %>% 
  select(-lambdas,-prev.diarrhea) %>% 
  mutate(sim = as.numeric(sim),
         diarrhea = ifelse(shigella_diarrhea == 1 | other_diarrhea == 1,1,0),
         shigella_ct = ifelse(is.na(shigella_ct),35,shigella_ct),
         other_ct = ifelse(is.na(other_ct),35,other_ct),
         shigella_score = ifelse(is.na(shigella_score),0,shigella_score),
         other_score = ifelse(is.na(other_score),0,other_score),
         shigella_severity = ifelse(is.na(shigella_severity),"None",shigella_severity),
         other_severity = ifelse(is.na(other_severity),"None",other_severity),
         sev.diarrhea = ifelse(diarrhea == 1 & 
                                 (shigella_severity == "Severe" | other_severity == "Severe"),1,0),
         sev.shigella_diarrhea = ifelse(shigella_diarrhea == 1 &
                                          shigella_severity == "Severe",1,0)) %>% 
  mutate(endpt1 = ifelse(diarrhea == 1 & shigella_ct < 35,1,0),
         endpt2.1 = ifelse(diarrhea == 1 & shigella_ct < 28.8,1,0),
         endpt2.2 = ifelse(diarrhea == 1 & shigella_ct < 30.4,1,0),
         endpt3 = ifelse(diarrhea == 1 & shigella_ct < 35 & other_inf == 0,1,0),
         sev.endpt1 = ifelse(sev.diarrhea == 1 & shigella_ct < 35,1,0),
         sev.endpt2.1 = ifelse(sev.diarrhea == 1 & shigella_ct < 28.8,1,0),
         sev.endpt2.2 = ifelse(sev.diarrhea == 1 & shigella_ct < 30.4,1,0),
         sev.endpt3 = ifelse(sev.diarrhea == 1 & shigella_ct < 35 & other_inf == 0,1,0)) 

# save data ----
saveRDS(df,here::here("sim data","sim_results_10082024.RDS"))
