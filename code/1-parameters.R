pacman::p_load(dplyr)

# Simulation settings ----
months_recruitment <- 12 #recruitment period for study

# Trial structure parameters ----
n_months <- 12  # Trial duration in months
age_groups <- c("12-17 months", "18-24 months")
countries <- c("BG", "PE", "PK", "IN")

# MAL-ED parameters ----
## IR of shigella and other diarrhea per child month
diarrhea_ir <- readRDS(here::here("sim param data","diarrhea_incidence.RDS"))
## Probability of shigella subclinical infection per child month
shigella_sub <- readRDS(here::here("sim param data","shigella_subclinical_prob.RDS"))
## Probability of culture positivity given subclinical (PCR-detected) shigella
shigella_sub_culture <- readRDS(here::here("sim param data","shigella_subclinical_culture_prob.RDS"))
## Probability of other pathogen infection per child month
other_sub <- readRDS(here::here("sim param data","other_subclinical_prob.RDS"))
## Shigella severity: score mean/SD table + GLM coefs for gemsdef and culture
sev_params <- readRDS(here::here("sim param data","shigella_severity.RDS"))
## Other diarrhea severity: score mean/SD table + GLM coefs for gemsdef
other_sev_params <- readRDS(here::here("sim param data","other_severity.RDS"))
## Mean and SD of CT for shigella diarrhea and subclinical infections
shigella_ct <- readRDS(here::here("sim param data","shigella_ct.RDS"))
## Mean and SD of CT for other infections 
other_ct <- readRDS(here::here("sim param data","other_ct.RDS"))

# Vaccine efficacy assumptions ----
ve_infection <- 0.10  # 10% VE against infection
ve_disease   <- 0.40  # 40% VE against disease
ve_severity  <- 0.15  # 15% VE against severity (shifts mean score down)
ve_ct        <- 0.10  # reduction in pathogen quantity among breakthrough cases

f.param <- function(ve_infection,
                    ve_disease,
                    ve_severity,
                    ve_ct) {
  
  # Diarrhea incidence: apply VE against disease to shigella IR
  diarrhea_ir_out <- diarrhea_ir %>% 
    mutate(vax_IR_shigella = IR_shigella * (1 - ve_disease))
  
  # Subclinical probability: apply VE against infection
  shigella_sub_out <- shigella_sub %>% 
    left_join(diarrhea_ir_out, by = c("country_id", "agegrp")) %>% 
    mutate(vax_predicted_prob = (predicted_prob + (IR_shigella - vax_IR_shigella)) * (1 - ve_infection))
  
  # Culture positivity given subclinical detection: no VE effect assumed —
  # this reflects pathogen carriage/quantity among already-infected children,
  # not the vaccine's effect on acquiring infection
  shigella_sub_culture_out <- shigella_sub_culture
  
  # Shigella severity: shift mean score down by ve_severity for vaccinated
  # gemsdef and culture GLM coefs are unchanged — VE on severity operates
  # through the lower simulated score feeding into the gemsdef GLM
  score_params_out <- sev_params$score_params %>% 
    mutate(vax_mean_score = mean_score * (1 - ve_severity))
  
  sev_params_out <- sev_params
  sev_params_out$score_params <- score_params_out
  
  # Other severity: same shift for other diarrhea score (no vax effect assumed)
  other_sev_params_out <- other_sev_params  # no VE applied to other diarrhea
  
  # Shigella Ct: vaccinated cases have higher (weaker) Ct values
  shigella_ct_out <- shigella_ct %>% 
    mutate(vax_mean_ct = mean_ct * (1 + ve_ct)) %>%
    mutate(vax_mean_ct = ifelse(vax_mean_ct > 35, 34.9, vax_mean_ct))
  
  return(list(
    diarrhea_ir          = diarrhea_ir_out,
    shigella_sub         = shigella_sub_out,
    shigella_sub_culture = shigella_sub_culture_out,
    sev_params           = sev_params_out,
    other_sev_params     = other_sev_params_out,
    shigella_ct          = shigella_ct_out
  ))
}