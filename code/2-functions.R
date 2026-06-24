# determine whether diarrhea occurs on a given month
diarrhea_event <- function(lambda) {
  if (rexp(1, lambda) <= 1) return(1) else return(0)
}

# pull the corresponding lambdas for shigella and other diarrhea
diarrhea_lambda <- function(data, vax_status, age_group, country) {
  row <- data[data$country_id == country & data$agegrp == age_group, ]
  ir_shigella <- if (vax_status == 1) row$vax_IR_shigella else row$IR_shigella
  c(ir_shigella = ir_shigella, ir_other = row$IR_other)
}

# apply severity-dependent VE shrinkage to a drawn score for vaccinated
# children. Linear ramp: no effect at score = 1, maximal effect (ve_max)
# at score = 12. ve_max is calibrated in 1-parameters.R (calibrate_ve_max())
# so the resulting VE against GEMS MSD matches the target ve_severity.
shrink_score <- function(score, ve_max) {
  ve_at_score <- ve_max * (score - 1) / 11
  round(pmin(pmax(score * (1 - ve_at_score), 1), 12))
}

# simulate severity score from observed mean/SD table, then apply
# severity-dependent shrinkage for vaccinated children. The draw itself is
# identical for vax/unvax — the VE effect is applied after, conditional on
# the realized score.
simulate_score <- function(score_params, vax_status, age_group, country, ve_max) {
  row <- score_params[score_params$country_id == country &
                        score_params$agegrp == age_group, ]
  drawn_score <- round(pmin(pmax(rnorm(1, row$mean_score, row$sd_score), 1), 12))
  if (vax_status == 1) shrink_score(drawn_score, ve_max) else drawn_score
}

# simulate gemsdef from logistic regression GLM coefs
simulate_gemsdef <- function(gems_params, score, age_group, country) {
  lp <- logodds_from_coefs(gems_params$coefs, age_group, country,
                            extra_name = "score", extra_predictor = score)
  rbinom(1, 1, plogis(lp))
}

# simulate culture positive from logistic regression GLM coefs
simulate_culture <- function(culture_params, gemsdef, age_group, country) {
  lp <- logodds_from_coefs(culture_params$coefs, age_group, country,
                            extra_name = "gemsdef", extra_predictor = gemsdef)
  rbinom(1, 1, plogis(lp))
}

# simulate other-diarrhea score (no vax effect)
simulate_other_score <- function(score_params, age_group, country) {
  row <- score_params[score_params$country_id == country &
                        score_params$agegrp == age_group, ]
  round(pmin(pmax(rnorm(1, row$mean_score, row$sd_score), 1), 12))
}

# simulate other-diarrhea gemsdef (no vax effect)
simulate_other_gemsdef <- function(gems_params, score, age_group, country) {
  lp <- logodds_from_coefs(gems_params$coefs, age_group, country,
                            extra_name = "score", extra_predictor = score)
  rbinom(1, 1, plogis(lp))
}

# shared helper: build log-odds from a named GLM coef vector.
# Looks up all terms by name so it is robust to any number of coefficients,
# any reference level, and any coefficient ordering.
# extra_name: name of the continuous predictor ("score" or "gemsdef")
logodds_from_coefs <- function(coefs, age_group, country,
                                extra_name, extra_predictor) {
  lp <- coefs["(Intercept)"]

  # age group dummy — construct key from value, add only if present in model
  age_key <- paste0("agegrp", age_group)
  if (age_key %in% names(coefs)) lp <- lp + coefs[age_key]

  # country dummy — construct key from value, add only if present in model
  country_key <- paste0("country_id", country)
  if (country_key %in% names(coefs)) lp <- lp + coefs[country_key]

  # continuous predictor — looked up by explicit name, not position
  lp <- lp + coefs[extra_name] * extra_predictor

  unname(lp)
}

# assign Ct value to shigella infection
assign_shig_ct <- function(data, vax_status, age_group, country, type, severity) {
  row <- data[data$country_id == country & data$agegrp == age_group &
                data$shigella_type == type & data$severity == severity, ]
  mu  <- if (vax_status == 1) row$vax_mean_ct else row$mean_ct
  pmin(pmax(rnorm(1, mu, row$sd_ct), 1), 34.999)
}

# assign Ct value to other pathogen infection
assign_other_ct <- function(data, age_group, country, diarrhea) {
  row <- data[data$country_id == country & data$agegrp == age_group &
                data$diarrhea == diarrhea, ]
  pmin(pmax(rnorm(1, row$mean_ct, row$sd_ct), 1), 34.999)
}

# detecting subclinical shigella
shigella_det <- function(data, vax_status, age_group, country, prev.diarrhea) {
  row  <- data[data$country_id == country & data$agegrp == age_group &
                 data$prev.diarrhea == prev.diarrhea, ]
  prob <- if (vax_status == 1) row$vax_predicted_prob else row$predicted_prob
  rbinom(1, 1, prob)
}

# simulate whether a subclinical (PCR-detected) shigella infection is also
# culture positive — estimated by agegrp only (insufficient data for a
# country-specific estimate), no vax effect assumed
simulate_subclin_culture <- function(data, age_group) {
  row <- data[data$agegrp == age_group, ]
  rbinom(1, 1, row$predicted_prob)
}

# detecting other subclinical infections
other_det <- function(data, age_group, country) {
  row <- data[data$country_id == country & data$agegrp == age_group, ]
  rbinom(1, 1, row$predicted_prob)
}

# simulate trial
simulate_trial <- function(n_children, n_months, countries,
                           diarrhea_ir,
                           shigella_sub, shigella_sub_culture, other_sub,
                           sev_params,
                           other_sev_params,
                           shigella_ct, other_ct) {

  # unpack severity parameter objects
  shig_score_params  <- sev_params$score_params
  gems_params        <- sev_params$gems_params
  culture_params     <- sev_params$culture_params
  other_score_params <- other_sev_params$score_params
  other_gems_params  <- other_sev_params$gems_params

  # calibrated severity-dependent VE shrinkage parameter (single scalar,
  # computed once per scenario in f.param() / calibrate_ve_max()).
  # Defaults to 0 (no shrinkage) if not present.
  ve_max <- if (!is.null(sev_params$ve_max)) sev_params$ve_max else 0

  # base trial structure
  trial <- data.frame(
    country_id = rep(countries, each = n_months * n_children),
    child      = rep(1:n_children, each = n_months),
    month      = rep(1:n_months, times = n_children * length(countries))
  ) %>%
    mutate(agegrp = ifelse(month <= 6, "12-17 months", "18-24 months")) %>%
    group_by(country_id, child) %>%
    mutate(vax = rbinom(1, 1, 0.5)) %>%
    ungroup()

  # diarrhea events
  trial <- trial %>%
    rowwise() %>%
    mutate(
      lambdas           = list(diarrhea_lambda(diarrhea_ir, vax, agegrp, country_id)),
      shigella_diarrhea = diarrhea_event(lambdas[[1]]["ir_shigella"]),
      other_diarrhea    = diarrhea_event(lambdas[[1]]["ir_other"])
    ) %>%
    ungroup()

  # shigella severity chain: score -> gemsdef -> culture
  trial <- trial %>%
    rowwise() %>%
    mutate(
      shigella_score = if (shigella_diarrhea == 1)
        simulate_score(shig_score_params, vax, agegrp, country_id, ve_max)
      else NA_real_,

      shigella_gemsmsd = if (shigella_diarrhea == 1)
        simulate_gemsdef(gems_params, shigella_score, agegrp, country_id)
      else NA_integer_,

      shigella_culture = if (shigella_diarrhea == 1)
        simulate_culture(culture_params, shigella_gemsmsd, agegrp, country_id)
      else NA_integer_,

      shigella_any_severity = if (shigella_diarrhea == 1)
        ifelse(shigella_score >= 6 | shigella_gemsmsd == 1, "Severe", "Mild")
      else NA_character_
    ) %>%
    ungroup()

  # other diarrhea severity: score -> gemsdef (no culture)
  trial <- trial %>%
    rowwise() %>%
    mutate(
      other_score = if (other_diarrhea == 1)
        simulate_other_score(other_score_params, agegrp, country_id)
      else NA_real_,

      other_gemsmsd = if (other_diarrhea == 1)
        simulate_other_gemsdef(other_gems_params, other_score, agegrp, country_id)
      else NA_integer_,

      other_any_severity = if (other_diarrhea == 1)
        ifelse(other_score >= 6 | other_gemsmsd == 1, "Severe", "Mild")
      else NA_character_
    ) %>%
    ungroup()

  # subclinical shigella detection
  trial <- trial %>%
    group_by(country_id, child) %>%
    mutate(prev.diarrhea = ifelse(lag(shigella_diarrhea, default = 0) == 1, 1, 0)) %>%
    ungroup() %>%
    rowwise() %>%
    mutate(shigella_sub = shigella_det(shigella_sub, vax, agegrp, country_id,
                                       prev.diarrhea)) %>%
    ungroup()

  # culture status for subclinical detections — only overwrite shigella_culture
  # when the episode is NOT already a clinical Shigella diarrhea case (which
  # already has its own simulated culture status from the severity chain above)
  trial <- trial %>%
    rowwise() %>%
    mutate(
      shigella_culture = if (shigella_diarrhea != 1 && shigella_sub == 1)
        simulate_subclin_culture(shigella_sub_culture, agegrp)
      else shigella_culture
    ) %>%
    ungroup()

  # shigella Ct
  trial <- trial %>%
    rowwise() %>%
    mutate(shigella_ct = case_when(
      shigella_diarrhea == 1 ~ assign_shig_ct(shigella_ct, vax, agegrp, country_id,
                                               "Diarrhea", shigella_any_severity),
      shigella_sub      == 1 ~ assign_shig_ct(shigella_ct, vax, agegrp, country_id,
                                               "Subclinical", "Subclinical"),
      TRUE                   ~ NA_real_
    )) %>%
    ungroup()

  # other pathogen detection and Ct
  trial <- trial %>%
    rowwise() %>%
    mutate(
      other_inf = other_det(other_sub, agegrp, country_id),
      other_ct  = if (!is.na(other_inf) && other_inf == 1)
        assign_other_ct(other_ct, agegrp, country_id, other_diarrhea)
      else NA_real_
    ) %>%
    ungroup()

  return(trial)
}