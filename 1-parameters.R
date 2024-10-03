pacman::p_load(dplyr)

set.seed(2024)  # For reproducibility

# Trial structure parameters
n_children <- 1000  # Number of children in the trial
n_months <- 12  # Trial duration in months
age_groups <- c("12-17 months", "18-24 months")
countries <- c("BG", "PE", "PK", "IN")

# MAL-ED parameters
## IR of shigella diarrhea per child month
shigella_ir <- readRDS(here::here("sim param data","shigella_incidence.RDS"))
## IR of other diarrhea per child month
other_ir <- readRDS(here::here("sim param data","other_incidence.RDS"))
## Probability of shigella subclinical infection per child month
shigella_sub <- readRDS(here::here("sim param data","shigella_subclinical_prob.RDS"))
## Probability of other pathogen infection per child month
other_sub <- readRDS(here::here("sim param data","other_subclinical_prob.RDS"))
## Mean and SD of severity score for shigella diarrhea
shigella_sev <- readRDS(here::here("sim param data","shigella_severity.RDS"))
## Mean and SD of severity score for other diarrhea
other_sev <- readRDS(here::here("sim param data","other_severity.RDS"))
## Mean and SD of CT for shigella diarrhea and subclincial infections
shigella_ct <- readRDS(here::here("sim param data","shigella_ct.RDS"))
## Mean and SD of CT for other infections 
other_ct <- readRDS(here::here("sim param data","other_ct.RDS"))

# Vaccine efficacy assumptions
ve_infection <- 0.10  # 10% vaccine efficacy against infection
ve_disease <- 0.40  # 40% vaccine efficacy against disease
ve_severity <- 0.50 # reduction in severity score among breakthough cases
ve_ct <- 0.10  # reduction in pathogen quantity among breakthrough cases

# Vaccinated parameters
shigella_ir <- shigella_ir %>% 
  mutate(vax_IR_shigella = IR_shigella * (1-ve_disease))
shigella_sub <- shigella_sub %>% 
  left_join(shigella_ir,by=c("country_id","agegrp")) %>% 
  mutate(vax_predicted_prob = (predicted_prob + (IR_shigella - vax_IR_shigella)) * (1-ve_infection))
shigella_sev <- shigella_sev %>% 
  mutate(vax_mean_sev = mean_sev * (1-ve_severity))
shigella_ct <- shigella_ct %>% 
  mutate(vax_mean_ct = mean_ct * (1+ve_ct)) %>% # does this make sense???
  mutate(vax_mean_ct = ifelse(vax_mean_ct > 35, 34.9,vax_mean_ct))
