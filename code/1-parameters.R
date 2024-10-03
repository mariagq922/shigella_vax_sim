pacman::p_load(dplyr)

# Simulation settings ----
n_sim <- 10 # number of simulation runs
init_seed <- 2024 # starting seed for reproducibility
months_recruitment <- 12 #recruitment period for study

# Trial structure parameters ----
n_children <- 100  # Number of children in the trial
n_months <- 12  # Trial duration in months
age_groups <- c("12-17 months", "18-24 months")
countries <- c("BG", "PE", "PK", "IN")

# for seasonality
transmission_info <- data.frame(calendar_init = 1, # add more than one interval if including seasonality
                                month_start = 1,
                                month_end = 12)

# MAL-ED parameters ----
## IR of shigella and other diarrhea per child month
diarrhea_ir <- readRDS(here::here("sim param data","diarrhea_incidence.RDS"))
## Probability of shigella subclinical infection per child month
shigella_sub <- readRDS(here::here("sim param data","shigella_subclinical_prob.RDS"))
## Probability of other pathogen infection per child month
other_sub <- readRDS(here::here("sim param data","other_subclinical_prob.RDS"))
## Mean and SD of severity score for shigella and other diarrhea
severity <- readRDS(here::here("sim param data","severity.RDS"))
## Mean and SD of CT for shigella diarrhea and subclincial infections
shigella_ct <- readRDS(here::here("sim param data","shigella_ct.RDS"))
## Mean and SD of CT for other infections 
other_ct <- readRDS(here::here("sim param data","other_ct.RDS"))

# Vaccine efficacy assumptions ----
ve_infection <- 0.10  # 10% VE against infection
ve_disease <- 0.40  # 40% VE against disease
ve_severe_dis <- 0.60 # 60% VE against severe disease
ve_severity <- 1-((1-ve_severe_dis)/((1-ve_infection)*(1-ve_disease))) # VE against severe symptoms, given diarrhea (from Avnika)
ve_ct <- 0.10  # reduction in pathogen quantity among breakthrough cases

# Vaccinated parameters ----
diarrhea_ir <- diarrhea_ir %>% 
  mutate(vax_IR_shigella = IR_shigella * (1-ve_disease))
shigella_sub <- shigella_sub %>% 
  left_join(diarrhea_ir,by=c("country_id","agegrp")) %>% 
  mutate(vax_predicted_prob = (predicted_prob + (IR_shigella - vax_IR_shigella)) * (1-ve_infection))
severity <- severity %>% 
  mutate(vax_mean_sev = ifelse(type == "Shigella",
                               mean_sev * (1-ve_severity),
                               mean_sev))
shigella_ct <- shigella_ct %>% 
  mutate(vax_mean_ct = mean_ct * (1+ve_ct)) %>% # does this make sense???
  mutate(vax_mean_ct = ifelse(vax_mean_ct > 35, 34.9,vax_mean_ct))
