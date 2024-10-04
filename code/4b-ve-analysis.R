# libraries ----
pacman::p_load(dplyr,
               tidyr,
               ggplot2)

# data ----
df <- readRDS(here::here("sim data","sim_results_10042024.RDS"))

# Function to calculate person-time and first episode per child ----
calculate_person_time <- function(data, truth, endpoint) {
  # Group by simulation and child to get first episode and person-time
  data %>%
    group_by(sim, country_id, child) %>%
    summarise(
      first_true_month = min(month[!!sym(truth) == 1], na.rm = TRUE),
      first_obs_month = min(month[!!sym(endpoint) == 1], na.rm = TRUE),
      person_time_true = ifelse(is.infinite(first_true_month), max(month), first_true_month),
      person_time_obs = ifelse(is.infinite(first_obs_month), max(month), first_obs_month),
      true_event = ifelse(is.infinite(first_true_month), 0, 1),
      obs_event = ifelse(is.infinite(first_obs_month), 0, 1)
    )
}

# Function to calculate incidence based on person-time ----
calculate_incidence <- function(data, event_col, time_col) {
  data %>%
    summarise(
      total_events = sum(!!sym(event_col), na.rm = TRUE),
      total_person_time = sum(!!sym(time_col), na.rm = TRUE),
      incidence = total_events / total_person_time
    )
}

# Step 1: Calculate person-time and incidence for each simulation ----
person_time_data <- calculate_person_time(data, "shigella_diarrhea", "endpt1")

# Step 2: Calculate incidence for each simulation ----
incidence_by_sim <- person_time_data %>%
  group_by(sim) %>%
  summarise(
    incidence_true = sum(true_event) / sum(person_time_true),
    incidence_obs = sum(obs_event) / sum(person_time_obs)
  )

# Step 3: Calculate confidence intervals from the simulation results ----
calculate_ci <- function(metric_df, metric_name) {
  quantiles <- quantile(metric_df[[metric_name]], probs = c(0.025, 0.975))
  mean_metric <- mean(metric_df[[metric_name]])
  
  return(list(mean = mean_metric, lower = quantiles[1], upper = quantiles[2]))
}

# Confidence intervals for incidence overall ----
true_incidence_ci <- calculate_ci(incidence_by_sim, "incidence_true")
obs_incidence_ci <- calculate_ci(incidence_by_sim, "incidence_obs")

# By country
incidence_by_country_sim <- person_time_data %>%
  group_by(sim, country_id) %>%
  summarise(
    incidence_true = sum(true_event) / sum(person_time_true),
    incidence_obs = sum(obs_event) / sum(person_time_obs)
  )

# Calculate CIs by country for incidence
incidence_by_country_ci <- incidence_by_country_sim %>%
  group_by(country_id) %>%
  summarise(
    true_incidence_mean = mean(incidence_true),
    true_incidence_lower = quantile(incidence_true, 0.025),
    true_incidence_upper = quantile(incidence_true, 0.975),
    obs_incidence_mean = mean(incidence_obs),
    obs_incidence_lower = quantile(incidence_obs, 0.025),
    obs_incidence_upper = quantile(incidence_obs, 0.975)
  )