# determine whether diarrhea occurs on a given month
diarrhea_event <- function(lambda) {
  if (rexp(1, lambda) <= 1) {
    return(1)
  } else {
    return(0)
  }
}

# pull the corresponding lambdas for shigella and other diarrhea
diarrhea_lambda <- function(data,
                            vax_status,
                            age_group,
                            country) {
  if (vax_status == 1) {
    ir_shigella <- data$vax_IR_shigella[data$country_id == country &
                                          data$agegrp == age_group]
  } else {
    ir_shigella <- data$IR_shigella[data$country_id == country &
                                      data$agegrp == age_group]
  }
  
  ir_other <- data$IR_other[data$country_id == country &
                              data$agegrp == age_group]
  
  return(c(ir_shigella = ir_shigella,
           ir_other = ir_other))
}

# assign severity score 
assign_severity <- function(data,
                            vax_status,
                            age_group,
                            country) {
  
  sdata <- subset(data,data$country_id == country &
                    data$agegrp == age_group &
                    data$type == "Shigella")
  
  odata <- subset(data,data$country_id == country &
                    data$agegrp == age_group &
                    data$type == "Other")
  
  if (vax_status == 1) {
    # using a discretized normal distribution
    shigella_score <- round(pmin(pmax(rnorm(1, sdata$vax_mean_sev, sdata$sd_sev), 1), 12))
    shigella_gemsmsd <- rbinom(1, 1, sdata$vax_p_gems)
    
  } else {
    shigella_score <- round(pmin(pmax(rnorm(1, sdata$mean_sev, sdata$sd_sev), 1), 12))
    shigella_gemsmsd <- rbinom(1, 1, sdata$p_gems)
  }
  
  other_score <- round(pmin(pmax(rnorm(1, odata$mean_sev, odata$sd_sev), 1), 12))
  other_gemsmsd <- rbinom(1, 1, odata$p_gems)
  
  return(c(shigella_score = shigella_score,
           shigella_gemsmsd = shigella_gemsmsd,
           other_score = other_score,
           other_gemsmsd = other_gemsmsd))
}

# assign Ct value to shigella infection
assign_shig_ct <- function(data,
                           vax_status,
                           age_group,
                           country,
                           type,
                           severity) {
  
  data <- subset(data,
                 data$country_id == country &
                   data$agegrp == age_group & 
                   data$shigella_type == type & 
                   data$severity == severity)
  
  if (vax_status == 1) {
    ct <- pmin(pmax(rnorm(1, data$vax_mean_ct, data$sd_ct), 1), 34.999)
  } else {
    ct <- pmin(pmax(rnorm(1, data$mean_ct, data$sd_ct), 1), 34.999)
  }
  
  return(ct)
}

# assign Ct value to other infection
assign_other_ct <- function(data,
                           age_group,
                           country,
                           diarrhea) {
  
  data <- subset(data,
                 data$country_id == country &
                   data$agegrp == age_group & 
                   data$diarrhea == diarrhea)
  
  ct <- pmin(pmax(rnorm(1, data$mean_ct, data$sd_ct), 1), 34.999)
  
  return(ct)
}

# detecting subclinical shigella
shigella_det <- function(data,
                         vax_status,
                         age_group,
                         country,
                         prev.diarrhea) {
  data <- subset(data,
                 data$country_id == country &
                   data$agegrp == age_group & 
                   data$prev.diarrhea == prev.diarrhea)
  
  if (vax_status == 1) {
    det <- rbinom(1,1,data$vax_predicted_prob)
  } else {
    det <- rbinom(1,1,data$predicted_prob)
  }
  
  return(det)
}

# detecting other subclinical infections
other_det <- function(data,
                      age_group,
                      country) {
  
  data <- subset(data,
                 data$country_id == country &
                   data$agegrp == age_group)
  
  det <- rbinom(1,1,data$predicted_prob)
  
  return(det)
}

# simulate trial
simulate_trial <- function(n_children, n_months, countries,
                           diarrhea_ir, 
                           shigella_sub, other_sub,
                           severity,
                           shigella_ct, other_ct) {

  # Generate the trial data frame 
  trial <- data.frame(
    country_id = rep(countries, each = n_months * n_children),
    child = rep(1:n_children, each = n_months),
    month = rep(1:n_months, times = n_children * length(countries))
  ) %>%
    mutate(agegrp = ifelse(month <= 6, "12-17 months", "18-24 months")) %>%
    group_by(country_id, child) %>%
    mutate(vax = rbinom(1, 1, 0.5)) %>%
    ungroup()
  
  # Determine diarrhea events
  trial <- trial %>%
    rowwise() %>%
    mutate(lambdas = list(diarrhea_lambda(diarrhea_ir, vax, agegrp, country_id)),
           shigella_diarrhea = diarrhea_event(lambdas[1]),
           other_diarrhea = diarrhea_event(lambdas[2])) %>%
    ungroup()
  
  # Assign severity scores
  trial <- trial %>% 
    rowwise() %>% 
    mutate(shigella_score = ifelse(shigella_diarrhea == 1,
                                   assign_severity(severity,
                                                   vax,agegrp,country_id)["shigella_score"],
                                   NA),
           shigella_severity = ifelse(shigella_score >= 6,"Severe","Mild"),
           shigella_gemsmsd = ifelse(shigella_diarrhea == 1,
                                     assign_severity(severity,
                                                     vax,agegrp,country_id)["shigella_gemsmsd"],
                                       NA),
           shigella_any_severity = ifelse(shigella_severity == "Severe" |
                                            shigella_gemsmsd == 1, "Severe", "Mild"),
           other_score = ifelse(other_diarrhea == 1,
                                assign_severity(severity,
                                                vax,agegrp,country_id)["other_score"],
                                NA),
           other_severity = ifelse(other_score >= 6, "Severe","Mild"),
           other_gemsmsd = ifelse(other_diarrhea == 1,
                                     assign_severity(severity,
                                                     vax,agegrp,country_id)["other_gemsmsd"],
                                     NA),
           other_any_severity = ifelse(other_severity == "Severe" |
                                         other_gemsmsd == 1, "Severe", "Mild")) %>% 
    ungroup()
  
  # Determine shigella subclinical infections
  trial <- trial %>% 
    group_by(country_id,child) %>% 
    mutate(prev.diarrhea = ifelse(lag(shigella_diarrhea,default = 0) == 1,1,0)) %>% 
    ungroup() %>% 
    rowwise() %>% 
    mutate(shigella_sub = shigella_det(shigella_sub,
                                       vax,agegrp,country_id,prev.diarrhea))
  
  # Assign Ct for Shigella diarrhea
  trial <- trial %>% 
    rowwise() %>% 
    mutate(shigella_ct = case_when(shigella_diarrhea == 1 ~ assign_shig_ct(shigella_ct,
                                                                           vax,agegrp,country_id,
                                                                           "Diarrhea",shigella_any_severity),
                                   shigella_sub == 1 ~ assign_shig_ct(shigella_ct,
                                                                      vax,agegrp,country_id,
                                                                      "Subclinical","Subclinical"))) %>% 
    ungroup()
  
  # Determine other pathogen subclinical infections
  trial <- trial %>% 
    rowwise() %>% 
    mutate(other_inf = other_det(other_sub,agegrp,country_id),
           other_ct = ifelse(other_inf == 1,
                             assign_other_ct(other_ct,
                                             agegrp,country_id,other_diarrhea),
                             NA)) %>% 
    ungroup()
    
  
  return(trial)
}
