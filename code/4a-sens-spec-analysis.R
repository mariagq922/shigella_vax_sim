# libraries ----
pacman::p_load(dplyr,
               tidyr,
               purrr,
               ggplot2,
               scales)

# data ----
df <- readRDS(here::here("sim data","sim_results_ve_0.1_0.4_0.15_0.1.RDS"))
df.diar <- df %>% 
  filter(diarrhea == 1)
df.sev.score.diar <- df.diar %>% 
  filter(sev.score.diarrhea == 1)
df.sev.gems.diar <- df.diar %>% 
  filter(sev.gems.diarrhea == 1)

# List of endpoints to evaluate ----
endpoints <- c("endpt1", "endpt2.1", "endpt2.2", "endpt3")
sevscore_endpoints <- c("sev1.endpt1", "sev1.endpt2.1", "sev1.endpt2.2", "sev1.endpt3")
sevgems_endpoints <- c("sev2.endpt1", "sev2.endpt2.1", "sev2.endpt2.2", "sev2.endpt3")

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
sens_spec_by_sim <- map(endpoints, function(endpoint) {
  sens_spec_fun(df.diar, "shigella_diarrhea", endpoint)
}) %>% 
  list_rbind()

sevscore_sens_spec_by_sim  <- map(sevscore_endpoints, function(endpoint) {
  sens_spec_fun(df.sev.score.diar, "sev.score.shigella_diarrhea", endpoint)
}) %>% 
  list_rbind()

sevgems_sens_spec_by_sim  <- map(sevgems_endpoints, function(endpoint) {
  sens_spec_fun(df.sev.gems.diar, "sev.gems.shigella_diarrhea", endpoint)
}) %>% 
  list_rbind()

# Calculate CIs by country and endpoint for sensitivity and specificity ----
metrics_by_country_ci <- sens_spec_by_sim %>%
  add_row(sevscore_sens_spec_by_sim) %>% 
  add_row(sevgems_sens_spec_by_sim) %>% 
  group_by(country_id, endpoint) %>%
  summarise(
    sens_mean = mean(sensitivity, na.rm = TRUE),
    sens_lower = quantile(sensitivity, 0.025, na.rm = TRUE),
    sens_upper = quantile(sensitivity, 0.975, na.rm = TRUE),
    spec_mean = mean(specificity, na.rm = TRUE),
    spec_lower = quantile(specificity, 0.025, na.rm = TRUE),
    spec_upper = quantile(specificity, 0.975, na.rm = TRUE)
  ) %>%
  ungroup() %>% 
  mutate(severity = case_when(grepl("sev1.",endpoint) ~ "MAL-ED Score >=6",
                              grepl("sev2.",endpoint) ~ "GEMS MSD",
                              TRUE ~ "All diarrhea"),
         endpoint = ifelse(grepl("sev1.",endpoint) | grepl("sev2.",endpoint),
                           substr(endpoint,6,20),endpoint)) %>% 
  mutate(endpoint = factor(endpoint,
                           levels = c("endpt1","endpt2.1","endpt2.2","endpt3"),
                           labels = c("Endpoint 1:\nAny Shigella",
                                      "Endpoint 2A:\nShigella Ct<28.8",
                                      "Endpoint 2B:\nShigella Ct<30.4",
                                      "Endpoint 3:\nAny Shigella +\nno other pathogen")))

# Format data ----

sens <- metrics_by_country_ci %>%
  select(-starts_with("spec")) %>% 
  mutate(measure = "Sensitivity") %>% 
  rename(mean = sens_mean,
         lower = sens_lower,
         upper = sens_upper)

spec <- metrics_by_country_ci %>%
  select(-starts_with("sens")) %>% 
  mutate(measure = "Specificity") %>% 
  rename(mean = spec_mean,
         lower = spec_lower,
         upper = spec_upper)

df_long <- sens %>% 
  add_row(spec) %>% 
  mutate(country_id = factor(country_id,
                             levels = c("BG","IN","PE","PK"),
                             labels = c("Bangladesh","India","Peru","Pakistan")))

# saveRDS(df_long,here::here("clean data","sens_spec_results.RDS"))
df_long <- readRDS(here::here("clean data","sens_spec_results.RDS"))

# Figure ----
ggplot(df_long, aes(x = country_id, y = mean, color = country_id, shape = severity)) +
  geom_point(position = position_dodge(width = 0.5), size = 2) +  
  geom_errorbar(aes(ymin = lower, ymax = upper), 
                position = position_dodge(width = 0.5), width = 0.2) + 
  facet_grid(measure ~ endpoint, scales = "free", switch = "y") +  
  labs(x = "Country", y = NULL, 
       shape = "Severity", color = "Country") +
  scale_y_continuous(labels = percent_format(scale = 100)) + 
  scale_color_brewer(palette = "Dark2") +  
  theme_minimal() + 
  theme(legend.position = "right",
        axis.text.x = element_text(angle = 45, hjust = 1),
        strip.placement = "outside") 

ggsave(here::here("figures","sens_spec.jpg"),width = 10, height = 6)
