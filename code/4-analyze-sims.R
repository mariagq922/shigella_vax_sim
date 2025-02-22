# libraries ----
pacman::p_load(dplyr,
               tidyr,
               future,
               furrr,
               purrr,
               scales,
               pbapply)

options(future.globals.maxSize = 3 * 1024^3)  # 2 GiB

# List of endpoints to evaluate ----
endpoints <- c("endpt1", "endpt2.1", "endpt2.2", "endpt3")
sevscore_endpoints <- c("sev1.endpt1", "sev1.endpt2.1", "sev1.endpt2.2", "sev1.endpt3")
sevgems_endpoints <- c("sev2.endpt1", "sev2.endpt2.1", "sev2.endpt2.2", "sev2.endpt3")

# Functions ----
source(here::here("code","4a-sens-spec-analysis.R"))
source(here::here("code","4b-ve-analysis.R"))

# load data ----
# df.main        <- readRDS(here::here("sim data","sim_results_ve_0.1_0.4_0.15_0.1.RDS"))
# df.ve.inf0.0   <- readRDS(here::here("sim data","sim_results_ve_0_0.4_0.15_0.1.RDS"))
# df.ve.inf0.2   <- readRDS(here::here("sim data","sim_results_ve_0.2_0.4_0.15_0.1.RDS"))
# df.ve.dis0.3   <- readRDS(here::here("sim data","sim_results_ve_0.1_0.3_0.15_0.1.RDS"))
# df.ve.dis0.5   <- readRDS(here::here("sim data","sim_results_ve_0.1_0.5_0.15_0.1.RDS"))
# df.ve.sev0.0   <- readRDS(here::here("sim data","sim_results_ve_0.1_0.4_0_0.1.RDS"))
# df.ve.sev0.3   <- readRDS(here::here("sim data","sim_results_ve_0.1_0.4_0.3_0.1.RDS"))
# df.ve.ct0.0    <- readRDS(here::here("sim data","sim_results_ve_0.1_0.4_0.15_0.RDS"))
# df.ve.ct0.2    <- readRDS(here::here("sim data","sim_results_ve_0.1_0.4_0.15_0.2.RDS"))

datasets <- list(
  "Main"      = readRDS(here::here("sim data", "sim_results_ve_0.1_0.4_0.15_0.1.RDS")),
  "VE.inf0.0" = readRDS(here::here("sim data", "sim_results_ve_0_0.4_0.15_0.1.RDS")),
  "VE.inf0.2" = readRDS(here::here("sim data", "sim_results_ve_0.2_0.4_0.15_0.1.RDS")),
  "VE.dis0.3" = readRDS(here::here("sim data", "sim_results_ve_0.1_0.3_0.15_0.1.RDS")),
  "VE.dis0.5" = readRDS(here::here("sim data", "sim_results_ve_0.1_0.5_0.15_0.1.RDS")),
  "VE.sev0.0" = readRDS(here::here("sim data", "sim_results_ve_0.1_0.4_0_0.1.RDS")),
  "VE.sev0.3" = readRDS(here::here("sim data", "sim_results_ve_0.1_0.4_0.3_0.1.RDS")),
  "VE.ct0.0"  = readRDS(here::here("sim data", "sim_results_ve_0.1_0.4_0.15_0.RDS")),
  "VE.ct0.2"  = readRDS(here::here("sim data", "sim_results_ve_0.1_0.4_0.15_0.2.RDS"))
)

# estimate sensitivity and specificity ----
ss_combined <- map_dfr(names(datasets), function(scenario) {
  f.proc.ss(datasets[[scenario]]) %>%
    mutate(scenario = scenario)
})

saveRDS(ss_combined,here::here("clean data","sens_spec_results.RDS"))

# estimate incidence, risk, and ve ----
# Apply f.proc.ve() with a progress bar
ve_results <- pblapply(names(datasets), function(scenario) {
  result <- f.proc.ve(datasets[[scenario]])
  result <- map(result, ~ mutate(.x, scenario = scenario))  # Add scenario column
  return(result)
})

# Convert back to a named list for consistency
names(ve_results) <- names(datasets)

# Extract & combine each type of data frame
inc_df  <- map(ve_results, "incidence") %>% list_rbind()
risk_df <- map(ve_results, "risk") %>% list_rbind()
ve_df   <- map(ve_results, "ve") %>% list_rbind()

saveRDS(inc_df,here::here("clean data","inc_results.RDS"))
saveRDS(risk_df,here::here("clean data","risk_results.RDS"))
saveRDS(ve_df,here::here("clean data","ve_results.RDS"))
