pacman::p_load(future.apply, Rcpp, dplyr, tidyr, purrr)

options(future.globals.maxSize = 2 * 1024^3)

# Parameters and analysis functions ----
source(here::here("code", "1-parameters.R"))
source(here::here("code", "functions", "sens-spec-analysis.R"))     # defines endpoints, label_endpoints, sens_spec_fun
source(here::here("code", "functions", "sim-analysis-functions.R"))    # defines within_sim_summarise, f.aggregate_ss, f.aggregate_ve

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
        source(here::here("code", "functions", "sens-spec-analysis.R"))
        source(here::here("code", "functions", "sim-analysis-functions.R"))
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