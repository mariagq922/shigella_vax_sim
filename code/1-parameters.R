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
## Probability of other pathogen infection per child month
other_sub <- readRDS(here::here("sim param data","other_subclinical_prob.RDS"))
## Shigella severity: score mean/SD table + GLM coefs for gemsdef and culture
sev_params <- readRDS(here::here("sim param data","shigella_severity.RDS"))
## Other diarrhea severity: score mean/SD table + GLM coefs for gemsdef
other_sev_params <- readRDS(here::here("sim param data","other_severity.RDS"))
## Shigella pathogen quantity: Gamma GLM (log link) fit on country x agegrp
## x severity (Subclinical/Mild/Severe), with a constant shape parameter
## (quantity is simulated directly, then converted to Ct only where Ct is
## needed, e.g. as a predictor in the culture model — see quantity_to_ct()
## in 2-functions.cpp/2-functions.R for the conversion formula)
shigella_quantity <- readRDS(here::here("sim param data","shigella_quantity.RDS"))
## Other pathogen quantity: same Gamma GLM structure as Shigella, fit on
## country x agegrp x severity (Subclinical/Mild/Severe)
## (quantity is simulated directly, then converted to Ct for output —
## see quantity_to_ct() conversion formula in 2-functions.cpp/2-functions.R)
other_quantity <- readRDS(here::here("sim param data","other_quantity.RDS"))

# Vaccine efficacy assumptions ----
ve_infection <- 0.10  # 10% VE against infection
ve_disease   <- 0.40  # 40% VE against disease
ve_severity  <- 0.60  # target VE against "score >= 6" (severe) diarrhea,
                       # achieved via a severity-dependent score shrinkage
                       # calibrated below
ve_ct        <- 0.10  # reduction in pathogen quantity among breakthrough cases

# ---------------------------------------------------------------
# Severity-dependent VE on score
#
# Rather than shifting the mean of the whole score distribution uniformly,
# the vaccine's effect on severity scales linearly with how severe the score
# would have been: no effect at score = 1, maximal effect (ve_max) at
# score = 12. This is applied AFTER the score is drawn (the shrinkage factor
# depends on the realized draw), not before, so there is no vax_mean_score
# lookup anymore — vax_status is decided downstream of the random draw.
#
#   ve_at_score(s) = ve_max * (s - 1) / 11
#   vax_score      = round(clamp(s * (1 - ve_at_score(s)), 1, 12))
#
# ve_max is NOT the same as the target VE against score >= 6 (ve_severity)
# because the shrinkage acts proportionally on the score, not as a flat
# probability shift. We calibrate ve_max numerically so that the resulting
# VE against "score >= 6" diarrhea, averaged across country/agegrp cells
# weighted by Shigella diarrhea incidence, equals the target ve_severity.
#
# Calibrating against score >= 6 directly (rather than GEMS MSD) avoids a
# ceiling problem: GEMS MSD is a GLM with its own intercept/country/age
# effects that score shrinkage can't touch, so high VE targets could be
# mathematically unreachable. "score >= 6" is fully determined by the
# (post-shrinkage) score, so VE can in principle reach close to 100%.
#
# Known limitation — score >= 6 VE bias (all sites; worst for Pakistan)
# -----------------------------------------------------------------------
# With ve_max calibrated to ~0.39, integer rounding means only one score
# value crosses the threshold: score 6 → vax_score 5. Scores 7–12 all
# shrink but remain >= 6:
#
#   score  vax_score (ve_max ≈ 0.39)   crosses threshold?
#   6      5                             YES
#   7      6                             no
#   8      6                             no
#   9–12   6–7                           no
#
# This applies to ALL sites identically (ve_max is a single scalar). The
# consequence is that the true VE against score >= 6 reduces to an identity:
#
#   VE ≈ P(score = 6) / P(score >= 6)  =  "frac_rescuable"
#
# i.e., the fraction of above-threshold cases sitting exactly at score = 6.
# That fraction — and therefore the achievable VE — varies considerably
# across sites based on how far each score distribution extends above 6:
#
#   site          mean_score  frac_rescuable  true VE vs score >= 6
#   BG 12-17mo    3.67        ~67%            ~66%
#   BG 18-24mo    3.42        ~70%            ~70%
#   IN 12-17mo    4.58        ~42%            ~42%   <- also notably low
#   IN 18-24mo    2.87        ~69%            ~69%
#   PE 12-17mo    3.72        ~60%            ~60%
#   PE 18-24mo    3.77        ~52%            ~52%
#   PK 12-17mo    6.27        ~25%            ~25%   <- worst affected
#   PK 18-24mo    4.98        ~35%            ~34%
#
# Pakistan is the most affected because its score distributions are centered
# near or above the threshold (mean 6.27 at 12-17mo, 4.98 at 18-24mo) —
# about 75% of its score >= 6 cases have scores 7–12 and cannot be rescued.
# India (12-17mo) is also notably low at ~42%. Bangladesh achieves the
# highest rescue rates (~67–70%) because its low mean scores (~3.4–3.7)
# concentrate above-threshold cases right at score = 6.
#
# The VE bias seen in output reflects this: f.aggregate_ve() uses the grand
# mean ve_sim_true across all four countries as the benchmark for severity
# endpoints (to avoid circularity with country-specific true VEs that differ
# by design). Sites with low frac_rescuable (PK, IN 12-17mo) show negative
# VE bias for the score >= 6 family; sites with high frac_rescuable (BG)
# show positive VE bias. This is a structural modeling constraint, NOT trial
# inefficiency or diagnostic misclassification. Switching to equal site
# weights in the calibration does not resolve it: there is no single ve_max
# that brings all sites near 60%, because raising ve_max enough for Pakistan
# (~0.55–0.60) would push Bangladesh, Peru, and India to ~100% VE.
#
# The GEMS MSD endpoint is less affected at all sites because GEMS MSD is a
# continuous logit: any score reduction (even one that keeps score >= 6)
# lowers the predicted GEMS MSD probability, so the vaccine's effect
# accumulates across the full score distribution rather than only at the
# 6→5 boundary.
# ---------------------------------------------------------------

# Apply the linear severity-dependent shrinkage to a vector of scores
shrink_score <- function(score, ve_max) {
  ve_at_score <- ve_max * (score - 1) / 11
  round(pmin(pmax(score * (1 - ve_at_score), 1), 12))
}

# Simulate the score -> shrink chain (vectorized, no full trial needed) to
# estimate VE against "score >= 6" diarrhea for a candidate ve_max, for one
# country/agegrp cell. This targets the score threshold directly, rather
# than going through the gemsdef GLM — score >= 6 is fully determined by
# the (post-shrinkage) score itself, so there's no GLM-intercept floor
# limiting how high the achievable VE can go (unlike the GEMS MSD target).
simulate_score_ve_cell <- function(ve_max, mean_score, sd_score, n_draws = 200000) {

  unvax_score <- round(pmin(pmax(rnorm(n_draws, mean_score, sd_score), 1), 12))
  vax_score   <- shrink_score(unvax_score, ve_max)

  p_unvax <- mean(unvax_score >= 6)
  p_vax   <- mean(vax_score   >= 6)

  list(p_unvax = p_unvax, p_vax = p_vax)
}

# Calibrate ve_max so that the incidence-weighted average VE against
# "score >= 6" diarrhea across all country x agegrp cells equals the
# target ve_severity.
calibrate_ve_max <- function(target_ve_severity, score_params,
                             diarrhea_ir, n_draws = 200000) {

  weights <- score_params %>%
    left_join(diarrhea_ir, by = c("country_id", "agegrp")) %>%
    mutate(weight = IR_shigella / sum(IR_shigella))

  ve_objective <- function(ve_max) {
    cell_results <- weights %>%
      rowwise() %>%
      mutate(
        res     = list(simulate_score_ve_cell(ve_max, mean_score, sd_score, n_draws)),
        p_unvax = res$p_unvax,
        p_vax   = res$p_vax
      ) %>%
      ungroup()

    weighted_p_unvax <- sum(cell_results$p_unvax * cell_results$weight)
    weighted_p_vax   <- sum(cell_results$p_vax   * cell_results$weight)
    achieved_ve      <- 1 - (weighted_p_vax / weighted_p_unvax)

    achieved_ve - target_ve_severity
  }

  # Sanity-check the achievable range before calling uniroot. Unlike the
  # GEMS MSD target, "score >= 6" has no GLM-intercept floor — at
  # ve_max = 1, every score is shrunk toward 1, so P(score >= 6 | vax)
  # should approach 0 and VE should approach 100%. This check is kept as
  # a safeguard in case score distributions are unusual in some cell.
  ve_at_0    <- ve_objective(0)     + target_ve_severity
  ve_at_ceil <- ve_objective(0.999) + target_ve_severity

  if (ve_at_ceil < target_ve_severity) {
    stop(sprintf(
      paste0(
        "Target VE against score >= 6 diarrhea (%.1f%%) is unreachable.\n",
        "  Achieved VE at ve_max = 0     : %.1f%%\n",
        "  Achieved VE at ve_max = 0.999 : %.1f%%  <-- ceiling for this mechanism\n",
        "Lower ve_severity below %.1f%%."
      ),
      target_ve_severity * 100, ve_at_0 * 100, ve_at_ceil * 100, ve_at_ceil * 100
    ))
  }

  uniroot(ve_objective, interval = c(0, 0.999), tol = 0.005)$root
}

# ---------------------------------------------------------------
# Cache for calibrated ve_max values, keyed by target ve_severity.
#
# calibrate_ve_max() involves Monte Carlo draws (rnorm/rbinom with no fixed
# seed) inside uniroot()'s root-finding, so two independent calls with the
# same target_ve_severity will converge to slightly different ve_max values
# due to sampling noise. Scenarios that share the same ve_severity target
# (e.g. "Main", "VE.inf0.0", "VE.dis0.3", etc. all use ve_severity = 0.60)
# should use an IDENTICAL ve_max so that comparisons across those scenarios
# isolate the effect of the parameter that actually differs between them.
# Caching by ve_severity guarantees this and also avoids re-running the
# (relatively expensive) calibration search for repeated targets.
# ---------------------------------------------------------------
.ve_max_cache <- new.env(parent = emptyenv())

get_calibrated_ve_max <- function(ve_severity, score_params,
                                  diarrhea_ir, n_draws = 200000) {
  cache_key <- as.character(ve_severity)

  if (!exists(cache_key, envir = .ve_max_cache, inherits = FALSE)) {
    message(sprintf("Calibrating ve_max for target VE against score >= 6 = %.2f...",
                    ve_severity))
    calibrated <- calibrate_ve_max(
      target_ve_severity = ve_severity,
      score_params        = score_params,
      diarrhea_ir         = diarrhea_ir,
      n_draws             = n_draws
    )
    assign(cache_key, calibrated, envir = .ve_max_cache)
    message(sprintf("  -> calibrated ve_max = %.4f (cached for ve_severity = %s)",
                    calibrated, cache_key))
  } else {
    message(sprintf("Using cached ve_max for ve_severity = %s -> ve_max = %.4f",
                    cache_key, get(cache_key, envir = .ve_max_cache)))
  }

  get(cache_key, envir = .ve_max_cache, inherits = FALSE)
}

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
  
  # Shigella severity: calibrate the linear severity-dependent shrinkage
  # parameter (ve_max) so the resulting VE against "score >= 6" diarrhea
  # equals ve_severity. The score draw itself is unaffected by vax status —
  # shrinkage is applied post-draw inside simulate_trial. Cached so that
  # scenarios sharing the same ve_severity target get an identical ve_max.
  ve_max_calibrated <- get_calibrated_ve_max(
    ve_severity   = ve_severity,
    score_params  = sev_params$score_params,
    diarrhea_ir   = diarrhea_ir
  )
  
  sev_params_out <- sev_params
  sev_params_out$ve_max <- ve_max_calibrated
  
  # Other severity: no vax effect assumed
  other_sev_params_out <- other_sev_params
  
  # Shigella pathogen quantity: vaccinated breakthrough cases have lower
  # quantity (i.e. weaker infections). No upper-bound workaround needed
  # here (unlike the old Ct-based approach, which needed an artificial
  # cap at 34.9 to avoid exceeding the Ct=35 detection ceiling) — quantity
  # has a natural lower bound at 0 enforced at simulation time instead.
  # shape_quantity (the Gamma shape parameter) is left unchanged: scaling
  # the mean while holding shape fixed already implies a proportionally
  # smaller variance for breakthrough cases (Var = mean^2 / shape).
  shigella_quantity_out <- shigella_quantity %>% 
    mutate(vax_mean_quantity = mean_quantity * (1 - ve_ct))
  
  return(list(
    diarrhea_ir          = diarrhea_ir_out,
    shigella_sub         = shigella_sub_out,
    sev_params           = sev_params_out,
    other_sev_params     = other_sev_params_out,
    shigella_quantity    = shigella_quantity_out,
    other_quantity       = other_quantity
  ))
}