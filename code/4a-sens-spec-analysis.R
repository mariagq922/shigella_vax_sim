# libraries ----
pacman::p_load(dplyr,
               tidyr,
               purrr,
               ggplot2)

# data ----
df <- readRDS(here::here("sim data","sim_results_10042024.RDS"))

# List of endpoints to evaluate ----
endpoints <- c("endpt1", "endpt2.1", "endpt2.2", "endpt3")
sev_endpoints <- c("sev.endpt1", "sev.endpt2.1", "sev.endpt2.2", "sev.endpt3")

# Function to calculate sensitivity and specificity for each endpoint -----
sens_spec_fun <- function(df, truth, endpoint) {
  df %>%
    group_by(country_id, sim) %>%
    summarise(
      TP = sum(!!sym(truth) == 1 & !!sym(endpoint) == 1),
      FN = sum(!!sym(truth) == 1 & !!sym(endpoint) == 0),
      TN = sum(!!sym(truth) == 0 & !!sym(endpoint) == 0),
      FP = sum(!!sym(truth) == 0 & !!sym(endpoint) == 1)
    ) %>%
    mutate(
      sensitivity = TP / (TP + FN),
      specificity = TN / (TN + FP),
      endpoint = endpoint  # Add a column for the current endpoint
    ) %>% 
    ungroup()
}

# Loop through all endpoints and bind the results ----
sens_spec_by_sim <- map_dfr(endpoints, function(endpoint) {
  sens_spec_fun(df, "shigella_diarrhea", endpoint)
}) 

sev_sens_spec_by_sim  <- map_dfr(sev_endpoints, function(endpoint) {
  sens_spec_fun(df, "sev.shigella_diarrhea", endpoint)
})

# Calculate CIs by country and endpoint for sensitivity and specificity ----
metrics_by_country_ci <- sens_spec_by_sim %>%
  add_row(sev_sens_spec_by_sim) %>% 
  group_by(country_id, endpoint) %>%
  summarise(
    sens_mean = mean(sensitivity, na.rm = TRUE),
    sens_lower = quantile(sensitivity, 0.025, na.rm = TRUE),
    sens_upper = quantile(sensitivity, 0.975, na.rm = TRUE),
    spec_mean = mean(specificity, na.rm = TRUE),
    spec_lower = quantile(specificity, 0.025, na.rm = TRUE),
    spec_upper = quantile(specificity, 0.975, na.rm = TRUE)
  ) %>%
  ungroup()

# Print or view the final data frame
print(metrics_by_country_ci)