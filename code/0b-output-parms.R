pacman::p_load(dplyr,
               tidyr)

# Trial structure parameters ----
n_months <- 12  # Trial duration in months
age_groups <- c("12-17 months", "18-24 months")
countries <- c("BG", "PE", "PK", "IN")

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

# incidence rates ----
ir.tbl <- diarrhea_ir %>% 
  # filter(agegrp %in% age_groups & country_id %in% countries) %>% 
  pivot_longer(cols = c("IR_other","IR_shigella"),
               names_to = "parm",values_to = "val") %>% 
  mutate(parm = ifelse(parm == "IR_shigella",
                       "Incidence rate of Shigella diarrhea",
                       "Incidence rate of other diarrhea"),
         val = sprintf("%.3f",val))

# shigella subclin ----
shig.sub.tbl <- shigella_sub %>% 
  mutate(parm = ifelse(prev.diarrhea == 1,
                       "Probability of detection of subclinical Shigella per month, diarrhea in prior month",
                       "Probability of detection of subclinical Shigella per month, no diarrhea in prior"),
         val = sprintf("%.3f",predicted_prob)) %>% 
  select(country_id,agegrp,parm,val)

# other subclin ----
other.sub.tbl <- other_sub %>% 
  mutate(parm = "Probability of detection of non-Shigella pathogen per month") %>% 
  mutate(val = sprintf("%.3f",predicted_prob)) %>% 
  select(-predicted_prob)

# severity ----
sev.tbl <- severity %>% 
  mutate(score = paste0(sprintf("%.2f",mean_sev),
                        " (",sprintf("%.2f",sd_sev),")"),
         gems = sprintf("%.3f",p_gems)) %>% 
  select(country_id,agegrp,type,gems,score) %>% 
  pivot_longer(cols = c("gems","score"),names_to = "sev",values_to = "val") %>% 
  mutate(parm = paste0(type," ",sev),
         parm = case_when(parm == "Shigella gems" ~ "Probability of Shigella diarrhea meeting GEMS MSD criteria",
                          parm == "Other gems" ~ "Probability of other diarrhea meeting GEMS MSD criteria",
                          parm == "Shigella score" ~ "Modified Vesikari score of Shigella diarrhea (mean, sd)",
                          parm == "Other score" ~ "Modified Vesikari score of other diarrhea (mean, sd)")) %>% 
  select(-type,-sev)

# shigella ct ---- 
shig.ct.tbl <- shigella_ct %>% 
  mutate(parm = case_when(shigella_type == "Subclinical" ~ "Subclinical Shigella Ct (mean, sd)",
                          severity == "Mild" ~ "Mild Shigella diarrhea Ct (mean, sd)",
                          severity == "Severe" ~ "Severe Shigella diarrhea Ct (mean, sd)"),
         parm = factor(parm,levels = c("Subclinical Shigella Ct (mean, sd)",
                                       "Mild Shigella diarrhea Ct (mean, sd)",
                                       "Severe Shigella diarrhea Ct (mean, sd)")),
         val = paste0(sprintf("%.2f",mean_ct),
                     " (",sprintf("%.2f",sd_ct),")")) %>% 
  arrange(country_id,agegrp,parm) %>% 
  select(country_id,agegrp,parm,val)

# other ct ----
other.ct.tbl <- other_ct %>% 
  mutate(parm = ifelse(diarrhea == 1,"Other pathogen Ct, during diarrha (mean, sd)",
                       "Other pathgen Ct, not during diarrhea (mean, sd)"),
         val = paste0(sprintf("%.2f",mean_ct),
                       " (",sprintf("%.2f",sd_ct),")")) %>% 
  select(country_id,agegrp,parm,val)

# join all ---
all.parms <- ir.tbl %>% 
  add_row(shig.sub.tbl) %>% 
  add_row(other.sub.tbl) %>% 
  add_row(sev.tbl) %>% 
  add_row(shig.ct.tbl) %>% 
  add_row(other.ct.tbl) %>% 
  filter(agegrp %in% age_groups & country_id %in% countries) %>% 
  arrange(country_id,agegrp) %>% 
  pivot_wider(names_from = c("country_id","agegrp"),values_from = "val")

# save ----
write.csv(all.parms,file = here::here("tables","parms.csv"),row.names = FALSE)
