# libraries ----
pacman::p_load(readr,
               dplyr,
               tidyr,
               zoo,
               lme4)

# data -----
tac <- read_csv(here::here("maled data/Tac_Sep2018.csv"))
load(here::here("maled data","shigella_specimen.RData")) 
load(here::here("maled data","new_shigella_cause.RData"))

# countries and age groups for simulation ----
countries <- c("BG","PE","PK","IN")
agegroups <- c("12-17 months","18-24 months")

# formatted data to estimate incidence of shigella & other diarrhea ----
inc.df <- tac %>% 
  select(country_id,pid,sid,date,agedays,stooltype,shigella_eiec,shigella_micro) %>% 
  mutate(date = as.Date(date, format = "%m/%d/%Y")) %>% 
  mutate(diarrhea = ifelse(stooltype == "D1",1,0)) %>% 
  left_join(shig.cause,by = "sid") %>% 
  mutate(month_year = as.yearmon(date),
         shig.diar = ifelse(grepl("Shigella",diarrhea.cause) | (diarrhea == 1 & shigella_micro == 1),1,0),
         shig.diar = ifelse(is.na(shig.diar) & diarrhea == 1,0,shig.diar)) %>% 
  mutate(other.diar = ifelse(diarrhea == 1 & shig.diar == 0,1,0)) %>% 
  group_by(country_id,pid,month_year) %>% 
  mutate(agemonth = mean(agedays/30.5)) %>% 
  mutate(agegrp = case_when(agedays<6*30.5 ~ "0-5 months",
                            agedays>=6*30.5 & agedays<12*30.5 ~ "6-11 months",
                            agedays>=12*30.5 & agedays<18*30.5 ~ "12-17 months",
                            agedays>=18*30.5 ~ "18-24 months")) %>% 
  group_by(country_id,agegrp,pid) %>% 
  summarise(shig.diar = sum(shig.diar),
            other.diar = sum(other.diar)) %>% 
  mutate(obs_months = 6) %>% 
  mutate(monthly.shigella = shig.diar/obs_months,
         monthly.other = other.diar/obs_months)

# incidence poisson models ----

# Shigella diarrhea
m1 <- glm(shig.diar ~ country_id * agegrp + offset(log(obs_months)), 
          data = inc.df, 
          family = poisson())

summary(m1)

inc.df$pred.shig <- exp(predict(m1, type = "link"))

# Other diarrhea
m2 <- glm(other.diar ~ country_id * agegrp + offset(log(obs_months)), 
          data = inc.df, 
          family = poisson())

summary(m2)

inc.df$pred.other <- exp(predict(m2, type = "link"))

# Predicted monthly counts of shigella & other diarrhea ----
est.df <- expand.grid(
  country_id = unique(inc.df$country_id),
  agegrp = unique(inc.df$agegrp),
  obs_months = 1  # Set to 1 for incidence rate calculation
)

est.df$log_count_shigella <- predict(m1, newdata = est.df, type = "link")
est.df$count_shigella <- exp(est.df$log_count_shigella)
est.df <- est.df %>%
  mutate(IR_shigella = count_shigella / obs_months)  # obs_months is 1 here

est.df$log_count_other <- predict(m2, newdata = est.df, type = "link")
est.df$count_other <- exp(est.df$log_count_other)
est.df <- est.df %>%
  mutate(IR_other = count_other / obs_months)  # obs_months is 1 here

saveRDS(est.df %>%
          filter(country_id %in% countries,
                 agegrp %in% agegroups) %>%
          select(country_id,agegrp,IR_other,IR_shigella),here::here("sim param data","diarrhea_incidence.RDS"))

# Probability of subclinical shigella ----
shig.sub <- tac %>% 
  select(country_id,pid,sid,agedays,stooltype,shigella_eiec,shigella_micro) %>% 
  left_join(shig.cause,by = "sid") %>% 
  mutate(agemonths = floor(agedays/30.5),
         agegrp = case_when(agemonths<6 ~ "0-5 months",
                            agemonths>=6 & agemonths<12 ~ "6-11 months",
                            agemonths>=12 & agemonths<18 ~ "12-17 months",
                            agemonths>=18 ~ "18-24 months"),
         shigella.diarrhea = ifelse(grepl("Shigella",diarrhea.cause) | (stooltype == "D1" & shigella_micro == 1),1,0),
         shigella.subclin = ifelse(shigella_eiec < 35 & shigella.diarrhea == 0, 1, 0))

shig.sub2 <- shig.sub %>% 
  group_by(country_id,pid,agegrp,agemonths) %>% 
  summarise(shigella.diarrhea = sum(shigella.diarrhea),
            shigella.subclin = sum(shigella.subclin)) %>% 
  mutate(shigella.diarrhea = ifelse(shigella.diarrhea>1,1,0),
         shigella.subclin = ifelse(shigella.subclin>1,1,0)) %>% 
  ungroup() %>% 
  arrange(pid,agemonths) %>% 
  group_by(pid) %>% 
  mutate(prev.diarrhea = ifelse(lag(shigella.diarrhea, default = 0) == 1 |
                                  shigella.diarrhea == 1,1,0) ) 

m3 <- glm(shigella.subclin ~ country_id * agegrp + prev.diarrhea,
             data = shig.sub2, family = binomial)
summary(m3)

# Predicted monthly probability for subclinical shigella ----
est.df2 <- expand.grid(
  country_id = unique(shig.sub2$country_id),
  agegrp = unique(shig.sub2$agegrp),
  prev.diarrhea = c(0, 1)
)

est.df2$predicted_log_odds <- predict(m3, est.df2, type = "link")
est.df2$predicted_prob <- exp(est.df2$predicted_log_odds) / (1 + exp(est.df2$predicted_log_odds))

saveRDS(est.df2 %>% 
          filter(country_id %in% countries,
                 agegrp %in% agegroups) %>% 
          select(country_id,agegrp,prev.diarrhea,predicted_prob),
        here::here("sim param data","shigella_subclinical_prob.RDS"))

# Probability of culture positivity given subclinical (PCR-detected) Shigella ----
# Among specimens where shigella.subclin == 1 (PCR detected, no diarrhea),
# what proportion are also culture positive (shigella_micro == 1)?
shig.sub.culture <- shig.sub %>%
  filter(shigella.subclin == 1) %>%
  select(country_id, agegrp, shigella_micro) %>%
  mutate(agegrp = relevel(factor(agegrp), ref = "12-17 months")) |> 
  na.omit()

# check cell sizes before fitting — sparse cells will need a simpler model
shig.sub.culture %>%
  group_by(agegrp) %>%
  summarise(n = n(), n_culture = sum(shigella_micro), .groups = "drop") |> 
  mutate(p_culture = n_culture/n)

# by age group only, not enough data to also do by country
m3b <- glm(shigella_micro ~ agegrp,
           data = shig.sub.culture, family = binomial)
summary(m3b)

# Predicted probability of culture positivity given subclinical detection ----
est.df2b <- expand.grid(
  agegrp     = unique(shig.sub.culture$agegrp)
)

est.df2b$predicted_log_odds <- predict(m3b, est.df2b, type = "link")
est.df2b$predicted_prob <- exp(est.df2b$predicted_log_odds) / (1 + exp(est.df2b$predicted_log_odds))

saveRDS(est.df2b %>%
          filter(agegrp %in% agegroups) %>%
          select(agegrp, predicted_prob),
        here::here("sim param data","shigella_subclinical_culture_prob.RDS"))

# Probability of other pathogen detections ----
other.det <- tac %>% 
  select(country_id,pid,sid,agedays,adenovirus_40_41,
         astrovirus,campylobacter_jejuni_coli,cryptosporidium,
         ST_ETEC,norovirus_gii,rotavirus,sapovirus,tEPEC) %>% 
  pivot_longer(cols = adenovirus_40_41:tEPEC,
               names_to = "pathogen",
               values_to = "ct") %>% 
  na.omit(.) %>% 
  group_by(sid) %>% 
  mutate(det = ifelse(any(ct <35),1,0)) %>% 
  select(country_id,pid,sid,agedays,det) %>% 
  distinct() %>% 
  mutate(agemonths = floor(agedays/30.5),
         agegrp = case_when(agemonths<6 ~ "0-5 months",
                            agemonths>=6 & agemonths<12 ~ "6-11 months",
                            agemonths>=12 & agemonths<18 ~ "12-17 months",
                            agemonths>=18 ~ "18-24 months")) %>% 
  group_by(country_id,pid,agegrp,agemonths) %>% 
  summarise(det = max(det))

m4 <- glm(det ~ country_id * agegrp,
          data = other.det, family = binomial)
summary(m4)

# Predicted monthly probability for other detections ----
est.df3 <- expand.grid(
  country_id = unique(other.det$country_id),
  agegrp = unique(other.det$agegrp)
)

est.df3$predicted_log_odds <- predict(m4, est.df3, type = "link")
est.df3$predicted_prob <- exp(est.df3$predicted_log_odds) / (1 + exp(est.df3$predicted_log_odds))

saveRDS(est.df3 %>% 
          filter(country_id %in% countries,
                 agegrp %in% agegroups) %>% 
          select(country_id,agegrp,predicted_prob),
        here::here("sim param data","other_subclinical_prob.RDS"))

# Shigella severity and culture probability ----
sev.df <- tac %>% 
  select(country_id,pid,sid,agedays,stooltype,score,gemsdef,shigella_eiec,shigella_micro) %>% 
  mutate(diarrhea = ifelse(stooltype == "D1",1,0)) %>% 
  left_join(shig.cause,by = "sid") %>% 
  mutate(shig.diar = ifelse(grepl("Shigella",diarrhea.cause) | (diarrhea == 1 & shigella_micro == 1),1,0),
         other.diar = ifelse(diarrhea == 1 & shig.diar == 0,1,0),
         agegrp = case_when(agedays<6*30.5 ~ "0-5 months",
                            agedays>=6*30.5 & agedays<12*30.5 ~ "6-11 months",
                            agedays>=12*30.5 & agedays<18*30.5 ~ "12-17 months",
                            agedays>=18*30.5 ~ "18-24 months")) |> 
  mutate(agegrp = relevel(factor(agegrp), ref = "12-17 months"),
          country_id = relevel(factor(country_id), ref = "BG")) 

# 1. Score distribution: observed mean/SD by country x agegrp
score_params <- sev.df %>%
  filter(shig.diar == 1,
         country_id %in% countries,
        agegrp %in% agegroups) %>%
  group_by(country_id, agegrp) %>%
  summarise(
    mean_score = mean(score),
    sd_score   = sd(score),
    n          = n(),
    .groups    = "drop"
  )

# 2. P(gemsdef): logistic regression with continuous score
glm_gems <- glm(gemsdef ~ agegrp + country_id + score,
                data = sev.df %>% filter(shig.diar == 1),
                family = binomial)
# also tried fitting with score as factor, with restricted cubic spline, and as log(score) and linear was the best fit

gems_params <- list(
  coefs = coef(glm_gems),
  vcov  = vcov(glm_gems)
)

# 3. P(culture+): observed proportion by country x agegrp x gemsdef
glm_culture <- glm(shigella_micro ~ agegrp + country_id + gemsdef,
                data = sev.df %>% filter(shig.diar == 1),
                family = binomial)

culture_params <- list(
  coefs = coef(glm_culture),
  vcov  = vcov(glm_culture)
)

# save severity and culture parameters
sev_params <- list(
  score_params   = score_params,
  gems_params    = gems_params,
  culture_params = culture_params,
  ref_agegrp     = levels(sev.df$agegrp)[1],
  ref_country    = levels(sev.df$country_id)[1]
)

saveRDS(sev_params, here::here("sim param data","shigella_severity.RDS"))

# Other diarrhea severity ----

# 1. Score distribution: observed mean/SD by country x agegrp
other_score_params <- sev.df %>%
  filter(other.diar == 1,
         country_id %in% countries,
        agegrp %in% agegroups) %>%
  group_by(country_id, agegrp) %>%
  summarise(
    mean_score = mean(score),
    sd_score   = sd(score),
    n          = n(),
    .groups    = "drop"
  )

# 2. P(gemsdef): logistic regression with continuous score
glm_gems_other <- glm(gemsdef ~ agegrp + country_id + score,
                data = sev.df %>% filter(other.diar == 1),
                family = binomial)
# also tried fitting with score as factor, with restricted cubic spline, and as log(score) and linear was the best fit

other_gems_params <- list(
  coefs = coef(glm_gems_other),
  vcov  = vcov(glm_gems_other)
)

# save severity and culture parameters
other_sev_params <- list(
  score_params   = other_score_params,
  gems_params    = other_gems_params,
  ref_agegrp     = levels(sev.df$agegrp)[1],
  ref_country    = levels(sev.df$country_id)[1]
)

saveRDS(other_sev_params, here::here("sim param data","other_severity.RDS"))

# Shigella Ct distribution ----

ct.df <- sev.df %>% 
  filter(shigella_eiec < 35) %>% 
  mutate(
    shigella_type = ifelse(shig.diar == 1, "Diarrhea", "Subclinical"),
    severity = case_when(
      shig.diar == 1 & (score >= 6 | gemsdef == 1) ~ "Severe",
      shig.diar == 1  ~ "Mild",
      TRUE ~ "Subclinical"
    )
  )

# Fit a linear mixed model
ct_model <- lmer(shigella_eiec ~ country_id + agegrp + severity + (1 | country_id:agegrp), 
                 data = ct.df)

# Get predictions for mean Ct values
pred_df <- ct.df %>%
  distinct(country_id, agegrp, severity) %>%
  mutate(mean_ct = predict(ct_model, newdata = ., re.form = NA))  # Exclude random effects for fixed estimates

# Estimate standard deviation (residual variability)
sd_resid <- sigma(ct_model)  # Residual standard deviation

# Merge with dataset
ct.dist <- pred_df %>%
  mutate(sd_ct = sd_resid) %>%  # Assume same residual SD across groups
  left_join(ct.df %>% count(country_id, agegrp, severity), by = c("country_id", "agegrp", "severity"))

# Display results
ct.dist

saveRDS(ct.dist %>%
          filter(country_id %in% countries,
                 agegrp %in% agegroups) %>%
          mutate(shigella_type = ifelse(severity == "Subclinical",
                                        "Subclinical","Diarrhea")) %>% 
          select(country_id,agegrp,shigella_type,severity,mean_ct,sd_ct,n),
        here::here("sim param data","shigella_ct.RDS"))

# Other Ct distribution ----

other.ct.dist2 <- tac %>% 
  mutate(diarrhea = ifelse(stooltype == "D1",1,0)) %>% 
  select(country_id,pid,sid,agedays,diarrhea,adenovirus_40_41,
         astrovirus,campylobacter_jejuni_coli,cryptosporidium,
         ST_ETEC,norovirus_gii,rotavirus,sapovirus,tEPEC) %>% 
  pivot_longer(cols = adenovirus_40_41:tEPEC,
               names_to = "pathogen",
               values_to = "ct") %>% 
  na.omit(.) %>% 
  group_by(sid) %>% 
  filter(ct == min(ct)) %>% 
  select(-pathogen) %>% 
  distinct() %>% 
  ungroup() %>% 
  mutate(agemonths = floor(agedays/30.5),
         agegrp = case_when(agemonths<6 ~ "0-5 months",
                            agemonths>=6 & agemonths<12 ~ "6-11 months",
                            agemonths>=12 & agemonths<18 ~ "12-17 months",
                            agemonths>=18 ~ "18-24 months")) %>% 
  group_by(country_id,agegrp,diarrhea) %>% 
  summarise(mean_ct = mean(ct),
            sd_ct = sd(ct),
            n = n())

pathogens <- c("adenovirus_40_41", "astrovirus", "campylobacter_jejuni_coli", 
               "cryptosporidium", "ST_ETEC", "norovirus_gii", "rotavirus", 
               "sapovirus", "tEPEC")

other.ct.dist <- tac %>% 
  mutate(diarrhea = ifelse(stooltype == "D1", 1, 0)) %>% 
  select(country_id, pid, sid, agedays, diarrhea, all_of(pathogens)) %>% 
  pivot_longer(cols = all_of(pathogens), 
               names_to = "pathogen", 
               values_to = "ct") %>% 
  na.omit() %>%  # Remove missing Ct values
  group_by(sid) %>% 
  filter(ct == min(ct)) %>%  # Keep the lowest Ct value per sample
  select(-pathogen) %>% 
  distinct() %>% 
  ungroup() %>% 
  mutate(
    agemonths = floor(agedays / 30.5),
    agegrp = case_when(
      agemonths < 6 ~ "0-5 months",
      agemonths >= 6 & agemonths < 12 ~ "6-11 months",
      agemonths >= 12 & agemonths < 18 ~ "12-17 months",
      agemonths >= 18 ~ "18-24 months"
    )
  )

# Fit a linear mixed-effects model (LMM)
lmm_ct <- lmer(ct ~ agegrp * diarrhea + (1 | country_id), data = other.ct.dist)

# Generate predictions for each row before summarizing
other.ct.dist <- other.ct.dist %>%
  mutate(mean_ct = predict(lmm_ct, newdata = ., type = "response"))

# Now summarize by country, age group, and diarrhea status
ct_estimates <- other.ct.dist %>%
  group_by(country_id, agegrp, diarrhea) %>%
  summarise(
    mean_ct = mean(mean_ct),  # Average predicted Ct
    sd_ct = sd(ct),           # Standard deviation of observed Ct values
    n = n(),                  # Sample size
    .groups = "drop"
  )

# View results
ct_estimates

saveRDS(ct_estimates %>%
          filter(country_id %in% countries,
                 agegrp %in% agegroups) %>%
          select(country_id,agegrp,diarrhea,mean_ct,sd_ct,n),
        here::here("sim param data","other_ct.RDS"))
