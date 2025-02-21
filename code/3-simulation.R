pacman::p_load(future.apply,
               Rcpp)

# parameters
source(here::here("code","1-parameters.R"))

# functions
# source(here::here("code","2-functions.R"))
sourceCpp(here::here("code","2-functions.cpp"))

# set number of children and simulations
n_simulations <- 100  # Define the number of simulations
n_children <- 1000

# Run one simulation ----
set.seed(2024)
one_sim_cpp <- simulate_trial(n_children, n_months, countries,
                          diarrhea_ir, shigella_sub, other_sub,
                          severity, shigella_ct, other_ct)

# parallelizing runs ----

# Set up multicore parallelization
plan(multisession)  
set.seed(2024)
# Running simulations in parallel


simulations <- future_lapply(1:n_simulations, future.seed = TRUE, function(x) {
  Rcpp::sourceCpp(here::here("code","2-functions.cpp"))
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
  mutate(sim = as.numeric(sim),
         diarrhea = ifelse(shigella_diarrhea == 1 | other_diarrhea == 1,1,0),
         shigella_ct = ifelse(is.na(shigella_ct),35,shigella_ct),
         other_ct = ifelse(is.na(other_ct),35,other_ct),
         shigella_score = ifelse(is.na(shigella_score),0,shigella_score),
         other_score = ifelse(is.na(other_score),0,other_score),
         shigella_gemsmsd = ifelse(is.na(shigella_gemsmsd),0,shigella_gemsmsd),
         other_gemsmsd = ifelse(is.na(other_gemsmsd),0,other_gemsmsd),
         sev.score.diarrhea = ifelse(diarrhea == 1 & 
                                 (shigella_score >=6 | other_score >= 6),1,0),
         sev.gems.diarrhea = ifelse(diarrhea == 1 & 
                                       (shigella_gemsmsd == 1 | other_gemsmsd == 1),1,0),
         sev.score.shigella_diarrhea = ifelse(shigella_diarrhea == 1 &
                                                shigella_score >=6,1,0),
         sev.gems.shigella_diarrhea = ifelse(shigella_diarrhea == 1 &
                                               shigella_gemsmsd == 1,1,0)) %>% 
  mutate(endpt1 = ifelse(diarrhea == 1 & shigella_ct < 35,1,0),
         endpt2.1 = ifelse(diarrhea == 1 & shigella_ct < 28.8,1,0),
         endpt2.2 = ifelse(diarrhea == 1 & shigella_ct < 30.4,1,0),
         endpt3 = ifelse(diarrhea == 1 & shigella_ct < 35 & other_inf == 0,1,0),
         sev1.endpt1 = ifelse(sev.score.diarrhea == 1 & shigella_ct < 35,1,0),
         sev1.endpt2.1 = ifelse(sev.score.diarrhea == 1 & shigella_ct < 28.8,1,0),
         sev1.endpt2.2 = ifelse(sev.score.diarrhea == 1 & shigella_ct < 30.4,1,0),
         sev1.endpt3 = ifelse(sev.score.diarrhea == 1 & shigella_ct < 35 & other_inf == 0,1,0),
         sev2.endpt1 = ifelse(sev.gems.diarrhea == 1 & shigella_ct < 35,1,0),
         sev2.endpt2.1 = ifelse(sev.gems.diarrhea == 1 & shigella_ct < 28.8,1,0),
         sev2.endpt2.2 = ifelse(sev.gems.diarrhea == 1 & shigella_ct < 30.4,1,0),
         sev2.endpt3 = ifelse(sev.gems.diarrhea == 1 & shigella_ct < 35 & other_inf == 0,1,0)) 

# save data ----
saveRDS(df,here::here("sim data","sim_results_02212025.RDS"))
