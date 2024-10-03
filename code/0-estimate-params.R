# libraries ----
pacman::p_load(readr,
               dplyr,
               tidyr,
               zoo)

# data -----
tac <- read_csv(here::here("maled data/Tac_Sep2018.csv"))
load(here::here("maled data","shigella_specimen.RData")) 
load(here::here("maled data","new_shigella_cause.RData"))

# countries and age groups for simulation ----
countries <- c("BG","PE","PK","IN")
agegroups <- c("12-17 months","18-24 months")

# formatted data to estimate incidence of shigella & other diarrhea ----
inc.df <- tac %>% 
  select(country_id,pid,sid,date,agedays,stooltype) %>% 
  mutate(date = as.Date(date, format = "%m/%d/%Y")) %>% 
  mutate(diarrhea = ifelse(stooltype == "D1",1,0)) %>% 
  left_join(shig.cause,by = "sid") %>% 
  mutate(month_year = as.yearmon(date),
         shig.diar = ifelse(grepl("Shigella",diarrhea.cause),1,0)) %>% 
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

# saveRDS(est.df %>% 
#           filter(country_id %in% countries,
#                  agegrp %in% agegroups) %>% 
#           select(country_id,agegrp,IR_shigella),here::here("sim param data","shigella_incidence.RDS"))
# 
# saveRDS(est.df %>% 
#           filter(country_id %in% countries,
#                  agegrp %in% agegroups) %>% 
#           select(country_id,agegrp,IR_other),here::here("sim param data","other_incidence.RDS"))

# Probability of subclinical shigella ----
shig.sub <- ds %>% 
  select(country_id,pid,sid,agedays,shigella_eiec) %>% 
  left_join(shig.cause,by = "sid") %>% 
  mutate(agemonths = floor(agedays/30.5),
         agegrp = case_when(agemonths<6 ~ "0-5 months",
                            agemonths>=6 & agemonths<12 ~ "6-11 months",
                            agemonths>=12 & agemonths<18 ~ "12-17 months",
                            agemonths>=18 ~ "18-24 months"),
         shigella.diarrhea = ifelse(grepl("Shigella",diarrhea.cause),1,0),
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

# saveRDS(est.df2 %>% 
#           filter(country_id %in% countries,
#                  agegrp %in% agegroups) %>% 
#           select(country_id,agegrp,prev.diarrhea,predicted_prob),
#         here::here("sim param data","shigella_subclinical_prob.RDS"))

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

# Predicted monthly probability for subclinical shigella ----
est.df3 <- expand.grid(
  country_id = unique(other.det$country_id),
  agegrp = unique(other.det$agegrp)
)

est.df3$predicted_log_odds <- predict(m4, est.df3, type = "link")
est.df3$predicted_prob <- exp(est.df3$predicted_log_odds) / (1 + exp(est.df3$predicted_log_odds))

# saveRDS(est.df3 %>% 
#           filter(country_id %in% countries,
#                  agegrp %in% agegroups) %>% 
#           select(country_id,agegrp,predicted_prob),
#         here::here("sim param data","other_subclinical_prob.RDS"))

# Severity score distribution ----
sev.df <- tac %>% 
  select(country_id,pid,sid,agedays,stooltype,score,shigella_eiec) %>% 
  mutate(diarrhea = ifelse(stooltype == "D1",1,0)) %>% 
  left_join(shig.cause,by = "sid") %>% 
  mutate(shig.diar = ifelse(grepl("Shigella",diarrhea.cause),1,0),
         other.diar = ifelse(diarrhea == 1 & shig.diar == 0,1,0),
         agegrp = case_when(agedays<6*30.5 ~ "0-5 months",
                            agedays>=6*30.5 & agedays<12*30.5 ~ "6-11 months",
                            agedays>=12*30.5 & agedays<18*30.5 ~ "12-17 months",
                            agedays>=18*30.5 ~ "18-24 months"))

shig.sev <- sev.df %>% 
  filter(shig.diar == 1) %>% 
  select(country_id,pid,sid,agegrp,score) %>% 
  group_by(country_id,agegrp) %>% 
  summarise(mean_sev = mean(score),
            sd_sev = sd(score),
            n = n())

# saveRDS(shig.sev %>% 
#           filter(country_id %in% countries,
#                  agegrp %in% agegroups) %>% 
#           select(country_id,agegrp,mean_sev,sd_sev,n),
#         here::here("sim param data","shigella_severity.RDS"))

other.sev <- sev.df %>% 
  filter(other.diar == 1) %>% 
  select(country_id,pid,sid,agegrp,score) %>% 
  group_by(country_id,agegrp) %>% 
  summarise(mean_sev = mean(score),
            sd_sev = sd(score),
            n = n())

# saveRDS(other.sev %>% 
#           filter(country_id %in% countries,
#                  agegrp %in% agegroups) %>% 
#           select(country_id,agegrp,mean_sev,sd_sev,n),
#         here::here("sim param data","other_severity.RDS"))

# Shigella Ct distribution ----

ct.dist <- sev.df %>% 
  filter(shigella_eiec<35) %>% 
  mutate(shigella_type = ifelse(shig.diar == 1,"Diarrhea","Subclinical"),
         severity = case_when(shig.diar == 1 & score >=6 ~ "Severe",
                              shig.diar == 1 & score <6 ~ "Mild",
                              TRUE ~ "Subclinical")) %>% 
  group_by(country_id,agegrp,shigella_type,severity) %>% 
  summarise(mean_ct = mean(shigella_eiec),
            sd_ct = sd(shigella_eiec),
            n = n())

# saveRDS(ct.dist %>% 
#           filter(country_id %in% countries,
#                  agegrp %in% agegroups) %>% 
#           select(country_id,agegrp,shigella_type,severity,mean_ct,sd_ct,n),
#         here::here("sim param data","shigella_ct.RDS"))

# Other Ct distribution ----

other.ct.dist <- tac %>% 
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

# saveRDS(other.ct.dist %>% 
#           filter(country_id %in% countries,
#                  agegrp %in% agegroups) %>% 
#           select(country_id,agegrp,diarrhea,mean_ct,sd_ct,n),
#         here::here("sim param data","other_ct.RDS"))



