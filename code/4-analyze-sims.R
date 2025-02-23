# libraries ----
pacman::p_load(dplyr,
               tidyr,
               future,
               furrr,
               purrr,
               scales)

options(future.globals.maxSize = 3 * 1024^3)  # 2 GiB

# List of endpoints to evaluate ----
endpoints <- c("endpt1", "endpt2.1", "endpt2.2", "endpt3")
sevscore_endpoints <- c("sev1.endpt1", "sev1.endpt2.1", "sev1.endpt2.2", "sev1.endpt3")
sevgems_endpoints <- c("sev2.endpt1", "sev2.endpt2.1", "sev2.endpt2.2", "sev2.endpt3")

# Functions ----
source(here::here("code","4a-sens-spec-analysis.R"))
source(here::here("code","4b-ve-analysis.R"))
################################################################################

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

for (scenario in names(datasets)) {
  result <- f.proc.ve(datasets[[scenario]])
  result <- map(result, ~ mutate(.x, scenario = scenario))  # Add scenario column
  saveRDS(result, file = here::here("clean data","scenario ve results",paste0(scenario, ".rds")))
}

# Load results when needed
ve_results <- map(names(datasets), ~ readRDS(here::here("clean data","scenario ve results",paste0(.x, ".rds"))))
names(ve_results) <- names(datasets)

# Extract & combine each type of data frame
inc_df  <- bind_rows(map(ve_results, "incidence"))
risk_df <- bind_rows(map(ve_results, "risk"))
ve_df   <- bind_rows(map(ve_results, "ve"))

saveRDS(inc_df,here::here("clean data","inc_results.RDS"))
saveRDS(risk_df,here::here("clean data","risk_results.RDS"))
saveRDS(ve_df,here::here("clean data","ve_results.RDS"))

################################################################################
# Define dataset names and file paths ----
dataset_names <- c(
  "Main", "VE.inf0.0", "VE.inf0.2", "VE.dis0.3", "VE.dis0.5", 
  "VE.sev0.0", "VE.sev0.3", "VE.ct0.0", "VE.ct0.2"
)

dataset_paths <- paste0("sim data/sim_results_", 
                        c("ve_0.1_0.4_0.15_0.1", "ve_0_0.4_0.15_0.1", "ve_0.2_0.4_0.15_0.1",
                          "ve_0.1_0.3_0.15_0.1", "ve_0.1_0.5_0.15_0.1", "ve_0.1_0.4_0_0.1",
                          "ve_0.1_0.4_0.3_0.1", "ve_0.1_0.4_0.15_0", "ve_0.1_0.4_0.15_0.2"),
                        ".RDS")

### Step 1: Estimate Sensitivity & Specificity ----
sens_spec_results <- list()

for (i in seq_along(dataset_names)) {
  scenario <- dataset_names[i]
  dataset_path <- here::here(dataset_paths[i])
  
  # Load dataset
  data <- readRDS(dataset_path)
  
  # Process sensitivity & specificity
  ss_result <- f.proc.ss(data) %>% mutate(scenario = scenario)
  
  # Store results
  sens_spec_results[[scenario]] <- ss_result
  
  # Clean up memory
  rm(data, ss_result)
  gc()
}

# Combine & save sensitivity/specificity results
ss_combined <- bind_rows(sens_spec_results)
saveRDS(ss_combined, here::here("clean data", "sens_spec_results.RDS"))

rm(sens_spec_results,ss_combined)

### Step 2: Estimate Incidence, Risk, and VE ----
inc_results <- list()
risk_results <- list()
ve_results <- list()

for (i in seq_along(dataset_names)) {
  scenario <- dataset_names[i]
  dataset_path <- here::here(dataset_paths[i])
  
  # Load dataset
  data <- readRDS(dataset_path)
  
  # Process VE-related estimates
  ve_result <- f.proc.ve(data)
  ve_result <- map(ve_result, ~ mutate(.x, scenario = scenario))
  
  # Save individual VE results
  saveRDS(ve_result, here::here("clean data", "scenario ve results", paste0(scenario, ".rds")))
  
  # Store results in lists
  inc_results[[scenario]]  <- ve_result$incidence
  risk_results[[scenario]] <- ve_result$risk
  ve_results[[scenario]]   <- ve_result$ve
  
  # Clean up memory
  rm(data, ve_result)
  gc()
}

# Combine & save incidence, risk, and VE results
inc_df  <- bind_rows(inc_results)
risk_df <- bind_rows(risk_results)
ve_df   <- bind_rows(ve_results)

saveRDS(inc_df, here::here("clean data", "inc_results.RDS"))
saveRDS(risk_df, here::here("clean data", "risk_results.RDS"))
saveRDS(ve_df, here::here("clean data", "ve_results.RDS"))