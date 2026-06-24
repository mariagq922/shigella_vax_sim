pacman::p_load(dplyr, tidyr)

# Trial structure parameters ----
n_months   <- 12
age_groups <- c("12-17 months", "18-24 months")
countries  <- c("BG", "PE", "PK", "IN")

# MAL-ED parameters ----
diarrhea_ir  <- readRDS(here::here("sim param data", "diarrhea_incidence.RDS"))
shigella_sub <- readRDS(here::here("sim param data", "shigella_subclinical_prob.RDS"))
shigella_sub_culture <- readRDS(here::here("sim param data", "shigella_subclinical_culture_prob.RDS"))
other_sub    <- readRDS(here::here("sim param data", "other_subclinical_prob.RDS"))
sev_params       <- readRDS(here::here("sim param data", "shigella_severity.RDS"))
other_sev_params <- readRDS(here::here("sim param data", "other_severity.RDS"))
shigella_ct  <- readRDS(here::here("sim param data", "shigella_ct.RDS"))
other_ct     <- readRDS(here::here("sim param data", "other_ct.RDS"))

# incidence rates ----
ir.tbl <- diarrhea_ir %>%
  pivot_longer(cols = c("IR_other", "IR_shigella"),
               names_to = "parm", values_to = "val") %>%
  mutate(parm = ifelse(parm == "IR_shigella",
                       "Incidence rate of Shigella diarrhea",
                       "Incidence rate of other diarrhea"),
         val = sprintf("%.3f", val))

# shigella subclinical ----
shig.sub.tbl <- shigella_sub %>%
  mutate(parm = ifelse(prev.diarrhea == 1,
                       "Probability of detection of subclinical Shigella per month, diarrhea in prior month",
                       "Probability of detection of subclinical Shigella per month, no diarrhea in prior"),
         val = sprintf("%.3f", predicted_prob)) %>%
  select(country_id, agegrp, parm, val)

# other subclinical ----
other.sub.tbl <- other_sub %>%
  mutate(parm = "Probability of detection of non-Shigella pathogen per month",
         val  = sprintf("%.3f", predicted_prob)) %>%
  select(country_id, agegrp, parm, val)

# shigella subclinical culture probability ----
# Estimated by agegrp only (insufficient data for country-specific estimates),
# so the same value is broadcast across all countries for the wide table below.
shig.sub.culture.tbl <- shigella_sub_culture %>%
  tidyr::crossing(country_id = countries) %>%
  mutate(parm = "Probability of culture positivity given subclinical (PCR-detected) Shigella, by age group only",
         val  = sprintf("%.3f", predicted_prob)) %>%
  select(country_id, agegrp, parm, val)

# severity: score mean/SD from lookup table ----
shig.score.tbl <- sev_params$score_params %>%
  mutate(parm = "Modified Vesikari score of Shigella diarrhea (mean, sd)",
         val  = paste0(sprintf("%.2f", mean_score),
                       " (", sprintf("%.2f", sd_score), ")")) %>%
  select(country_id, agegrp, parm, val)

other.score.tbl <- other_sev_params$score_params %>%
  mutate(parm = "Modified Vesikari score of other diarrhea (mean, sd)",
         val  = paste0(sprintf("%.2f", mean_score),
                       " (", sprintf("%.2f", sd_score), ")")) %>%
  select(country_id, agegrp, parm, val)

# gemsdef and culture: predicted probabilities from GLM coefs
# computed at each country x agegrp combination using plogis()
# helper: get predicted probability from a coef vector for a given cell.
# Uses named lookup (robust to coefficient order / reference levels),
# matching the fix applied in 2-functions.R / 2-functions.cpp.
glm_pred <- function(coefs, age_group, country, extra_name = NULL, extra_predictor = 0) {
  lp <- coefs["(Intercept)"]

  age_key <- paste0("agegrp", age_group)
  if (age_key %in% names(coefs)) lp <- lp + coefs[age_key]

  country_key <- paste0("country_id", country)
  if (country_key %in% names(coefs)) lp <- lp + coefs[country_key]

  if (!is.null(extra_name) && extra_name %in% names(coefs))
    lp <- lp + coefs[extra_name] * extra_predictor

  unname(plogis(lp))
}

# P(gemsdef) at mean score for each cell
shig.gems.tbl <- sev_params$score_params %>%
  rowwise() %>%
  mutate(
    parm = "Probability of Shigella diarrhea meeting GEMS MSD criteria (at mean score)",
    val  = sprintf("%.3f",
                   glm_pred(sev_params$gems_params$coefs,
                            agegrp, as.character(country_id),
                            extra_name = "score", extra_predictor = mean_score))
  ) %>%
  ungroup() %>%
  select(country_id, agegrp, parm, val)

other.gems.tbl <- other_sev_params$score_params %>%
  rowwise() %>%
  mutate(
    parm = "Probability of other diarrhea meeting GEMS MSD criteria (at mean score)",
    val  = sprintf("%.3f",
                   glm_pred(other_sev_params$gems_params$coefs,
                            agegrp, as.character(country_id),
                            extra_name = "score", extra_predictor = mean_score))
  ) %>%
  ungroup() %>%
  select(country_id, agegrp, parm, val)

# P(culture+) at gemsdef = 0 and gemsdef = 1 separately
culture.tbl <- expand.grid(
  country_id = countries,
  agegrp     = age_groups,
  gemsdef    = c(0, 1),
  stringsAsFactors = FALSE
) %>%
  rowwise() %>%
  mutate(
    parm = ifelse(gemsdef == 1,
                  "Probability of positive culture, GEMS MSD case",
                  "Probability of positive culture, non-GEMS MSD case"),
    val  = sprintf("%.3f",
                   glm_pred(sev_params$culture_params$coefs,
                            agegrp, country_id,
                            extra_name = "gemsdef", extra_predictor = gemsdef))
  ) %>%
  ungroup() %>%
  select(country_id, agegrp, parm, val)

# shigella Ct ----
shig.ct.tbl <- shigella_ct %>%
  mutate(parm = case_when(
           shigella_type == "Subclinical" ~ "Subclinical Shigella Ct (mean, sd)",
           severity == "Mild"             ~ "Mild Shigella diarrhea Ct (mean, sd)",
           severity == "Severe"           ~ "Severe Shigella diarrhea Ct (mean, sd)"),
         parm = factor(parm, levels = c("Subclinical Shigella Ct (mean, sd)",
                                        "Mild Shigella diarrhea Ct (mean, sd)",
                                        "Severe Shigella diarrhea Ct (mean, sd)")),
         val  = paste0(sprintf("%.2f", mean_ct),
                       " (", sprintf("%.2f", sd_ct), ")")) %>%
  arrange(country_id, agegrp, parm) %>%
  select(country_id, agegrp, parm, val)

# other Ct ----
other.ct.tbl <- other_ct %>%
  mutate(parm = ifelse(diarrhea == 1,
                       "Other pathogen Ct, during diarrhea (mean, sd)",
                       "Other pathogen Ct, not during diarrhea (mean, sd)"),
         val  = paste0(sprintf("%.2f", mean_ct),
                       " (", sprintf("%.2f", sd_ct), ")")) %>%
  select(country_id, agegrp, parm, val)

# join all ----
all.parms <- ir.tbl %>%
  add_row(shig.sub.tbl) %>%
  add_row(shig.sub.culture.tbl) %>%
  add_row(other.sub.tbl) %>%
  add_row(shig.score.tbl) %>%
  add_row(other.score.tbl) %>%
  add_row(shig.gems.tbl) %>%
  add_row(other.gems.tbl) %>%
  add_row(culture.tbl) %>%
  add_row(shig.ct.tbl) %>%
  add_row(other.ct.tbl) %>%
  filter(agegrp %in% age_groups & country_id %in% countries) %>%
  arrange(country_id, agegrp) %>%
  pivot_wider(names_from = c("country_id", "agegrp"), values_from = "val")

# save ----
write.csv(all.parms, file = here::here("tables", "parms.csv"), row.names = FALSE)