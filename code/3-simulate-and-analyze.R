pacman::p_load(future.apply, Rcpp, dplyr, tidyr, purrr)

options(future.globals.maxSize = 2 * 1024^3)

# Parameters and analysis functions ----
source(here::here("code", "1-parameters.R"))
source(here::here("code", "4a-sens-spec-analysis.R"))  # defines endpoints, label_endpoints, sens_spec_fun

# Compile C++ once in main process ----
message("Compiling simulation functions...")
sourceCpp(here::here("code", "2-functions.cpp"))
message("Compiling person-time functions...")
sourceCpp(here::here("code", "functions", "person-time.cpp"))
message("Done.\n")

# chunk_size controls how many sims run before workers are recycled ----
# reduce if memory is still tight; increase to reduce worker startup overhead
n_simulations <- 1000
n_children    <- 20000
chunk_size    <- 100
message(sprintf("Settings: %d sims x %d children, chunk size %d.\n",
                n_simulations, n_children, chunk_size))

# ---------------------------------------------------------------
# within_sim_summarise()
#
# Called inside each parallel worker. Takes the raw simulate_trial
# output for ONE simulation run and returns two small summaries:
#
#   $ss  — TP/FN/TN/FP per (country_id, endpoint)   [~4 countries x 21 endpoints]
#   $pt  — person-time per (country_id, child, endpoint, vax)
#          [~n_children x 21 endpoints x 4 countries]
#
# The raw row-level data is never returned to the main process.
# ---------------------------------------------------------------
within_sim_summarise <- function(raw, sim_id) {

  # derived here so they're always available regardless of calling environment
  all_endpoints <- c(endpoints, sevscore_endpoints, sevgems_endpoints)
  truth_cols    <- c(rep("shigella_diarrhea",           length(endpoints)),
                     rep("sev.score.shigella_diarrhea", length(sevscore_endpoints)),
                     rep("sev.gems.shigella_diarrhea",  length(sevgems_endpoints)))

  # --- derive endpoint columns ---
  df <- raw %>%
    mutate(
      sim              = sim_id,
      diarrhea         = ifelse(shigella_diarrhea == 1 | other_diarrhea == 1, 1, 0),
      shigella_ct      = ifelse(is.na(shigella_ct),      35, shigella_ct),
      other_ct         = ifelse(is.na(other_ct),         35, other_ct),
      shigella_score   = ifelse(is.na(shigella_score),    0, shigella_score),
      other_score      = ifelse(is.na(other_score),       0, other_score),
      shigella_gemsmsd = ifelse(is.na(shigella_gemsmsd),  0, shigella_gemsmsd),
      other_gemsmsd    = ifelse(is.na(other_gemsmsd),     0, other_gemsmsd),
      shigella_culture = ifelse(is.na(shigella_culture),  0, shigella_culture),
      sev.score.diarrhea          = ifelse(diarrhea == 1 &
                                             (shigella_score >= 6 | other_score >= 6), 1, 0),
      sev.gems.diarrhea           = ifelse(diarrhea == 1 &
                                             (shigella_gemsmsd == 1 | other_gemsmsd == 1), 1, 0),
      sev.score.shigella_diarrhea = ifelse(shigella_diarrhea == 1 & shigella_score >= 6, 1, 0),
      sev.gems.shigella_diarrhea  = ifelse(shigella_diarrhea == 1 & shigella_gemsmsd == 1, 1, 0),
      endpt1             = ifelse(diarrhea == 1 & shigella_ct < 35, 1, 0),
      endpt2.1           = ifelse(diarrhea == 1 & shigella_ct < 28.8, 1, 0),
      endpt2.2           = ifelse(diarrhea == 1 & shigella_ct < 30.4, 1, 0),
      endpt3             = ifelse(diarrhea == 1 & shigella_ct < 35 & other_inf == 0, 1, 0),
      endpt4.1           = ifelse(diarrhea == 1 & shigella_ct < 28.8 & other_ct >= 30, 1, 0),
      endpt4.2           = ifelse(diarrhea == 1 & shigella_ct < 30.4 & other_ct >= 30, 1, 0),
      endpt.culture      = ifelse(diarrhea == 1 & shigella_culture == 1, 1, 0),
      sev1.endpt1        = ifelse(sev.score.diarrhea == 1 & shigella_ct < 35, 1, 0),
      sev1.endpt2.1      = ifelse(sev.score.diarrhea == 1 & shigella_ct < 28.8, 1, 0),
      sev1.endpt2.2      = ifelse(sev.score.diarrhea == 1 & shigella_ct < 30.4, 1, 0),
      sev1.endpt3        = ifelse(sev.score.diarrhea == 1 & shigella_ct < 35 & other_inf == 0, 1, 0),
      sev1.endpt4.1      = ifelse(sev.score.diarrhea == 1 & shigella_ct < 28.8 & other_ct >= 30, 1, 0),
      sev1.endpt4.2      = ifelse(sev.score.diarrhea == 1 & shigella_ct < 30.4 & other_ct >= 30, 1, 0),
      sev2.endpt1        = ifelse(sev.gems.diarrhea == 1 & shigella_ct < 35, 1, 0),
      sev2.endpt2.1      = ifelse(sev.gems.diarrhea == 1 & shigella_ct < 28.8, 1, 0),
      sev2.endpt2.2      = ifelse(sev.gems.diarrhea == 1 & shigella_ct < 30.4, 1, 0),
      sev2.endpt3        = ifelse(sev.gems.diarrhea == 1 & shigella_ct < 35 & other_inf == 0, 1, 0),
      sev2.endpt4.1      = ifelse(sev.gems.diarrhea == 1 & shigella_ct < 28.8 & other_ct >= 30, 1, 0),
      sev2.endpt4.2      = ifelse(sev.gems.diarrhea == 1 & shigella_ct < 30.4 & other_ct >= 30, 1, 0),
      sev1.endpt.culture = ifelse(sev.score.diarrhea == 1 & shigella_culture == 1, 1, 0),
      sev2.endpt.culture = ifelse(sev.gems.diarrhea  == 1 & shigella_culture == 1, 1, 0)
    )

  # --- sens/spec summary: TP/FN/TN/FP per (country_id, endpoint) ---
  df_diar           <- df %>% filter(diarrhea == 1)
  df_sev_score_diar <- df_diar %>% filter(sev.score.diarrhea == 1)
  df_sev_gems_diar  <- df_diar %>% filter(sev.gems.diarrhea  == 1)

  ss <- bind_rows(
    map(endpoints,          ~ sens_spec_fun(df_diar,           "shigella_diarrhea",           .x)),
    map(sevscore_endpoints, ~ sens_spec_fun(df_sev_score_diar, "sev.score.shigella_diarrhea", .x)),
    map(sevgems_endpoints,  ~ sens_spec_fun(df_sev_gems_diar,  "sev.gems.shigella_diarrhea",  .x))
  ) %>%
    mutate(sim = sim_id) %>%
    select(sim, country_id, endpoint, TP, FN, TN, FP, sensitivity, specificity)

  # --- per-sim incidence summary: aggregate to country x vax x endpoint ---
  # calculate_person_time_all_cpp returns one row per child x country x endpoint.
  # We immediately reduce to 168 rows (4 countries x 2 vax x 21 endpoints)
  # so that only this tiny summary is returned to the main process.
  pt <- calculate_person_time_all_cpp(df, truth_cols, all_endpoints) %>%
    left_join(df %>% select(sim, country_id, child, vax) %>% distinct(),
              by = c("sim", "country_id", "child")) %>%
    group_by(sim, country_id, vax, endpoint) %>%
    summarise(
      risk_true      = mean(true_event),
      risk_obs       = mean(obs_event),
      incidence_true = sum(true_event)  / sum(person_time_true),
      incidence_obs  = sum(obs_event)   / sum(person_time_obs),
      incidence_bias = incidence_obs - incidence_true,
      .groups = "drop"
    )

  list(ss = ss, pt = pt)
}

# ---------------------------------------------------------------
# f.aggregate_ss()  — final sens/spec CI from list of per-sim ss summaries
# ---------------------------------------------------------------
f.aggregate_ss <- function(ss_list) {
  bind_rows(ss_list) %>%
    group_by(country_id, endpoint) %>%
    summarise(
      sens_mean  = mean(sensitivity, na.rm = TRUE),
      sens_lower = quantile(sensitivity, 0.025, na.rm = TRUE),
      sens_upper = quantile(sensitivity, 0.975, na.rm = TRUE),
      spec_mean  = mean(specificity,  na.rm = TRUE),
      spec_lower = quantile(specificity, 0.025, na.rm = TRUE),
      spec_upper = quantile(specificity, 0.975, na.rm = TRUE),
      .groups = "drop"
    ) %>%
    label_endpoints() %>%
    pivot_longer(c(starts_with("sens_"), starts_with("spec_")),
                 names_to  = c("measure_raw", ".value"),
                 names_sep = "_") %>%
    mutate(measure = ifelse(measure_raw == "sens", "Sensitivity", "Specificity")) %>%
    select(-measure_raw) %>%
    rename(mean = mean, lower = lower, upper = upper) %>%
    mutate(country_id = factor(country_id,
                               levels = c("BG", "IN", "PE", "PK"),
                               labels = c("Bangladesh", "India", "Peru", "Pakistan")))
}

# ---------------------------------------------------------------
# f.aggregate_ve()  — final incidence/risk/VE from list of per-sim pt summaries
# (mirrors f.proc.ve but accepts already-computed person-time rows)
# ---------------------------------------------------------------
f.aggregate_ve <- function(pt_list, super_true_ve) {

  # pt_list entries are already aggregated to (sim x country x vax x endpoint)
  # inside within_sim_summarise — just bind them
  incidence_by_country_sim <- bind_rows(pt_list)

  # CI summary
  incidence_by_country_ci <- incidence_by_country_sim %>%
    group_by(country_id, vax, endpoint) %>%
    summarise(
      true_risk_mean       = mean(risk_true),
      true_risk_lower      = quantile(risk_true, 0.025),
      true_risk_upper      = quantile(risk_true, 0.975),
      obs_risk_mean        = mean(risk_obs),
      obs_risk_lower       = quantile(risk_obs, 0.025),
      obs_risk_upper       = quantile(risk_obs, 0.975),
      true_incidence_mean  = mean(incidence_true),
      true_incidence_lower = quantile(incidence_true, 0.025),
      true_incidence_upper = quantile(incidence_true, 0.975),
      obs_incidence_mean   = mean(incidence_obs),
      obs_incidence_lower  = quantile(incidence_obs, 0.025),
      obs_incidence_upper  = quantile(incidence_obs, 0.975),
      bias_incidence_mean  = mean(incidence_bias),
      bias_incidence_lower = quantile(incidence_bias, 0.025),
      bias_incidence_upper = quantile(incidence_bias, 0.975),
      .groups = "drop"
    ) %>%
    label_endpoints()

  # Format incidence
  inc_df <- bind_rows(
    incidence_by_country_ci %>%
      select(-starts_with("obs_"), -starts_with("bias_")) %>%
      mutate(measure = "True",
             mean  = true_incidence_mean  * 12 * 100,
             lower = true_incidence_lower * 12 * 100,
             upper = true_incidence_upper * 12 * 100) %>%
      select(-starts_with("true_")),
    incidence_by_country_ci %>%
      select(-starts_with("true_"), -starts_with("bias_")) %>%
      mutate(measure = "Observed",
             mean  = obs_incidence_mean  * 12 * 100,
             lower = obs_incidence_lower * 12 * 100,
             upper = obs_incidence_upper * 12 * 100) %>%
      select(-starts_with("obs_")),
    incidence_by_country_ci %>%
      select(-starts_with("true_"), -starts_with("obs_")) %>%
      mutate(measure = "Bias",
             mean  = bias_incidence_mean  * 12 * 100,
             lower = bias_incidence_lower * 12 * 100,
             upper = bias_incidence_upper * 12 * 100) %>%
      select(-starts_with("bias_"))
  ) %>%
    mutate(country_id = factor(country_id,
                               levels = c("BG", "IN", "PE", "PK"),
                               labels = c("Bangladesh", "India", "Peru", "Pakistan")))

  # Format risk
  risk_df <- bind_rows(
    incidence_by_country_ci %>%
      select(-starts_with("obs_"), -starts_with("bias_")) %>%
      mutate(measure = "True",
             mean = true_risk_mean, lower = true_risk_lower, upper = true_risk_upper) %>%
      select(-starts_with("true_")),
    incidence_by_country_ci %>%
      select(-starts_with("true_"), -starts_with("bias_")) %>%
      mutate(measure = "Observed",
             mean = obs_risk_mean, lower = obs_risk_lower, upper = obs_risk_upper) %>%
      select(-starts_with("obs_"))
  ) %>%
    mutate(country_id = factor(country_id,
                               levels = c("BG", "IN", "PE", "PK"),
                               labels = c("Bangladesh", "India", "Peru", "Pakistan")))

  # VE
  ve_df <- incidence_by_country_sim %>%
    select(sim, country_id, vax, endpoint, incidence_true, incidence_obs) %>%
    mutate(incidence_true = ifelse(incidence_true == 0, 1e-20, incidence_true),
           incidence_obs  = ifelse(incidence_obs  == 0, 1e-20, incidence_obs)) %>%
    pivot_wider(names_from  = vax,
                values_from = c(incidence_true, incidence_obs),
                names_glue  = "{.value}_{vax}") %>%
    mutate(
      ve_sim_true = pmax(0, 1 - (incidence_true_1 / incidence_true_0)),
      ve_obs      = pmax(0, 1 - (incidence_obs_1  / incidence_obs_0)),
      ve_sim_bias = ve_obs - ve_sim_true
    ) %>%
    group_by(endpoint) %>%
    mutate(
      ve_true = ifelse(grepl("sev", endpoint), mean(ve_sim_true), as.numeric(super_true_ve)),
      ve_bias = ve_obs - ve_true
    ) %>%
    ungroup() %>%
    group_by(country_id, endpoint) %>%
    summarise(
      true_ve           = mean(ve_true),
      true_ve_sim_mean  = mean(ve_sim_true),
      true_ve_sim_lower = quantile(ve_sim_true, 0.025),
      true_ve_sim_upper = quantile(ve_sim_true, 0.975),
      obs_ve_mean       = mean(ve_obs),
      obs_ve_lower      = quantile(ve_obs, 0.025),
      obs_ve_upper      = quantile(ve_obs, 0.975),
      bias_ve_sim_mean  = mean(ve_sim_bias),
      bias_ve_sim_lower = quantile(ve_sim_bias, 0.025),
      bias_ve_sim_upper = quantile(ve_sim_bias, 0.975),
      bias_ve_mean      = mean(ve_bias),
      bias_ve_lower     = quantile(ve_bias, 0.025),
      bias_ve_upper     = quantile(ve_bias, 0.975),
      .groups = "drop"
    ) %>%
    label_endpoints()

  ve_out <- bind_rows(
    ve_df %>% select(country_id, endpoint, severity, true_ve) %>%
      mutate(measure = "True VE", mean = true_ve, lower = true_ve, upper = true_ve) %>%
      select(-true_ve),
    ve_df %>% select(country_id, endpoint, severity, starts_with("true_ve_sim_")) %>%
      mutate(measure = "True VE (sim)") %>%
      rename(mean = true_ve_sim_mean, lower = true_ve_sim_lower, upper = true_ve_sim_upper),
    ve_df %>% select(country_id, endpoint, severity, starts_with("obs_ve_")) %>%
      mutate(measure = "Observed VE") %>%
      rename(mean = obs_ve_mean, lower = obs_ve_lower, upper = obs_ve_upper),
    ve_df %>% select(country_id, endpoint, severity, bias_ve_mean, bias_ve_lower, bias_ve_upper) %>%
      mutate(measure = "VE Bias") %>%
      rename(mean = bias_ve_mean, lower = bias_ve_lower, upper = bias_ve_upper),
    ve_df %>% select(country_id, endpoint, severity, starts_with("bias_ve_sim_")) %>%
      mutate(measure = "VE Bias (sim)") %>%
      rename(mean = bias_ve_sim_mean, lower = bias_ve_sim_lower, upper = bias_ve_sim_upper)
  ) %>%
    mutate(country_id = factor(country_id,
                               levels = c("BG", "IN", "PE", "PK"),
                               labels = c("Bangladesh", "India", "Peru", "Pakistan")))

  list(incidence = inc_df, risk = risk_df, ve = ve_out)
}

# ---------------------------------------------------------------
# VE scenario definitions
# ---------------------------------------------------------------
ve_params_list <- list(
  list(ve_infection = 0.10, ve_disease = 0.40, ve_severity = 0.15, ve_ct = 0.10),
  list(ve_infection = 0.00, ve_disease = 0.40, ve_severity = 0.15, ve_ct = 0.10),
  list(ve_infection = 0.20, ve_disease = 0.40, ve_severity = 0.15, ve_ct = 0.10),
  list(ve_infection = 0.10, ve_disease = 0.30, ve_severity = 0.15, ve_ct = 0.10),
  list(ve_infection = 0.10, ve_disease = 0.50, ve_severity = 0.15, ve_ct = 0.10),
  list(ve_infection = 0.10, ve_disease = 0.40, ve_severity = 0.00, ve_ct = 0.10),
  list(ve_infection = 0.10, ve_disease = 0.40, ve_severity = 0.30, ve_ct = 0.10),
  list(ve_infection = 0.10, ve_disease = 0.40, ve_severity = 0.15, ve_ct = 0.00),
  list(ve_infection = 0.10, ve_disease = 0.40, ve_severity = 0.15, ve_ct = 0.20)
)

dataset_names <- c(
  "Main", "VE.inf0.0", "VE.inf0.2", "VE.dis0.3", "VE.dis0.5",
  "VE.sev0.0", "VE.sev0.3", "VE.ct0.0", "VE.ct0.2"
)

n_scenarios  <- length(ve_params_list)
total_start  <- proc.time()

# Accumulators for cross-scenario outputs
ss_all   <- list()
inc_all  <- list()
risk_all <- list()
ve_all   <- list()

# ---------------------------------------------------------------
# Main scenario loop
# ---------------------------------------------------------------
for (i in seq_along(ve_params_list)) {

  ve       <- ve_params_list[[i]]
  scenario <- dataset_names[i]
  tag      <- sprintf("VEinf=%.2f / VEdis=%.2f / VEsev=%.2f / VEct=%.2f",
                      ve$ve_infection, ve$ve_disease, ve$ve_severity, ve$ve_ct)

  message(sprintf("[%d/%d] %s", i, n_scenarios, tag))
  scenario_start <- proc.time()

  params <- f.param(ve_infection = ve$ve_infection, ve_disease = ve$ve_disease,
                    ve_severity  = ve$ve_severity,  ve_ct      = ve$ve_ct)

  diarrhea_ir2          <- params[["diarrhea_ir"]]
  shigella_sub2         <- params[["shigella_sub"]]
  shigella_sub_culture2 <- params[["shigella_sub_culture"]]
  sev_params2           <- params[["sev_params"]]
  other_sev_params2     <- params[["other_sev_params"]]
  shigella_ct2          <- params[["shigella_ct"]]

  super_true_ve <- as.character(ve$ve_disease)

  # --- chunked simulation ---
  # Run n_simulations in chunks of chunk_size. Each chunk is completed and
  # its raw summaries discarded before the next chunk starts, so memory
  # never accumulates beyond one chunk at a time.
  # Only the tiny per-sim intermediate rows (~1 row per sim x country x vax
  # x endpoint) are kept across chunks for the final quantile step.
  chunks   <- split(seq_len(n_simulations),
                    ceiling(seq_len(n_simulations) / chunk_size))
  n_chunks <- length(chunks)

  ss_rows <- vector("list", n_simulations)
  pt_rows <- vector("list", n_simulations)

  for (ch in seq_along(chunks)) {
    sim_ids     <- chunks[[ch]]
    chunk_start <- proc.time()
    message(sprintf("  Chunk %d/%d (sims %d-%d)...",
                    ch, n_chunks, min(sim_ids), max(sim_ids)))

    # Recycle workers at the start of every chunk: kills old worker processes
    # and spawns fresh ones so worker-held memory is fully released.
    plan(sequential); gc(); plan(multisession)

    chunk_summaries <- future_lapply(
      sim_ids,
      future.seed = 2024L,
      function(x) {
        Rcpp::sourceCpp(here::here("code", "2-functions.cpp"),              rebuild = FALSE)
        Rcpp::sourceCpp(here::here("code", "functions", "person-time.cpp"), rebuild = FALSE)
        source(here::here("code", "4a-sens-spec-analysis.R"))
        raw <- simulate_trial(n_children, n_months, countries,
                              diarrhea_ir2, shigella_sub2, shigella_sub_culture2, other_sub,
                              sev_params2, other_sev_params2,
                              shigella_ct2, other_ct)
        within_sim_summarise(raw, sim_id = x)
      }
    )

    for (j in seq_along(sim_ids)) {
      sid            <- sim_ids[j]
      ss_rows[[sid]] <- chunk_summaries[[j]]$ss
      pt_rows[[sid]] <- chunk_summaries[[j]]$pt
    }
    # Kill workers immediately after extracting results
    rm(chunk_summaries); plan(sequential); gc()

    n_stored <- sum(!sapply(pt_rows, is.null))
    message(sprintf("    Done (%.1f sec). Stored %d/%d sim summaries.",
                    (proc.time() - chunk_start)[["elapsed"]],
                    n_stored, n_simulations))
  }

  sim_elapsed <- (proc.time() - scenario_start)[["elapsed"]]
  message(sprintf("  All chunks complete (%.1f sec). Aggregating...", sim_elapsed))

  # Final aggregation across all sims
  ss_result <- f.aggregate_ss(ss_rows) %>% mutate(scenario = scenario)
  ss_all[[scenario]] <- ss_result

  ve_result <- f.aggregate_ve(pt_rows, super_true_ve)
  ve_result <- map(ve_result, ~ mutate(.x, scenario = scenario))

  saveRDS(ve_result, here::here("clean data", "scenario ve results",
                                paste0(scenario, "_v2.rds")))

  inc_all[[scenario]]  <- ve_result$incidence
  risk_all[[scenario]] <- ve_result$risk
  ve_all[[scenario]]   <- ve_result$ve

  rm(ss_rows, pt_rows, ss_result, ve_result); gc()

  total_elapsed   <- (proc.time() - scenario_start)[["elapsed"]]
  overall_elapsed <- (proc.time() - total_start)[["elapsed"]]
  remaining       <- (overall_elapsed / i) * (n_scenarios - i)

  message(sprintf("  Scenario time: %.1f sec (sim: %.1f, aggregate: %.1f)",
                  total_elapsed, sim_elapsed, total_elapsed - sim_elapsed))
  message(sprintf("  %d/%d complete — est. %.1f min remaining.\n",
                  i, n_scenarios, remaining / 60))
}

# Save combined outputs ----
saveRDS(bind_rows(ss_all),   here::here("clean data", "sens_spec_results.RDS"))
saveRDS(bind_rows(inc_all),  here::here("clean data", "inc_results3.RDS"))
saveRDS(bind_rows(risk_all), here::here("clean data", "risk_results3.RDS"))
saveRDS(bind_rows(ve_all),   here::here("clean data", "ve_results3.RDS"))

total_time <- (proc.time() - total_start)[["elapsed"]]
message(sprintf("\nAll %d scenarios complete. Total time: %.1f min.",
                n_scenarios, total_time / 60))