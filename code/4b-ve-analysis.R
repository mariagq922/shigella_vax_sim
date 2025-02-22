# libraries ----
pacman::p_load(dplyr,
               tidyr,
               ggplot2,
               future,
               furrr,
               purrr,
               scales)

options(future.globals.maxSize = 2 * 1024^3)  # 2 GiB

# simulation data ----
df <- readRDS(here::here("sim data","sim_results_ve_0.1_0.4_0.15_0.1.RDS"))

# List of endpoints to evaluate ----
endpoints <- c("endpt1", "endpt2.1", "endpt2.2", "endpt3")
sevscore_endpoints <- c("sev1.endpt1", "sev1.endpt2.1", "sev1.endpt2.2", "sev1.endpt3")
sevgems_endpoints <- c("sev2.endpt1", "sev2.endpt2.1", "sev2.endpt2.2", "sev2.endpt3")

# Function to calculate person-time and first episode per child ----
# Set up the parallel plan (e.g., using multicore processing)
plan(multisession, workers = parallel::detectCores() - 1)

calculate_person_time <- function(data, truth, endpoint) {
  future_map(
    .x = split(data, list(data$sim, data$country_id)),  # Split data by simulation and country for parallelization
    .f = ~ .x |>
      group_by(sim, country_id, child) |>
      summarise(
        first_true_month = min(month[!!sym(truth) == 1], na.rm = TRUE),
        first_obs_month = min(month[!!sym(endpoint) == 1], na.rm = TRUE),
        person_time_true = ifelse(is.infinite(first_true_month), max(month), first_true_month),
        person_time_obs = ifelse(is.infinite(first_obs_month), max(month), first_obs_month),
        true_event = ifelse(is.infinite(first_true_month), 0, 1),
        obs_event = ifelse(is.infinite(first_obs_month), 0, 1),
        .groups = "drop"
      ) |>
      mutate(endpoint = endpoint) 
  ) |>
    bind_rows()  # Combine the results from all parallel tasks
}

# Function to calculate incidence based on person-time ----
calculate_incidence <- function(data, event_col, time_col) {
  data |>
    summarise(
      total_events = sum(!!sym(event_col), na.rm = TRUE),
      total_person_time = sum(!!sym(time_col), na.rm = TRUE),
      incidence = total_events / total_person_time
    )
}

# Calculate person-time and incidence for each simulation ----
# person_time_data <- calculate_person_time(df, "shigella_diarrhea", "endpt1")
person_time_data <- future_map(endpoints, function(endpoint) {
  calculate_person_time(df, "shigella_diarrhea", endpoint)
}) |> 
  list_rbind()

sevscore_person_time_data  <- future_map(sevscore_endpoints, function(endpoint) {
  calculate_person_time(df, "sev.score.shigella_diarrhea", endpoint)
}) %>% 
  list_rbind()

sevgems_person_time_data  <- future_map(sevgems_endpoints, function(endpoint) {
  calculate_person_time(df, "sev.gems.shigella_diarrhea", endpoint)
}) %>% 
  list_rbind()

# Calculate incidence by country ----
incidence_by_country_sim <- person_time_data |>
  add_row(sevscore_person_time_data) |>
  add_row(sevgems_person_time_data) |>
  left_join(df |>
              select(sim,country_id,child,vax) |>
              distinct(), by = c("sim","country_id","child")) |>
  group_by(sim, country_id, vax, endpoint) |>
  summarise(
    risk_true = mean(true_event),
    risk_obs = mean(obs_event),
    incidence_true = sum(true_event) / sum(person_time_true),
    incidence_obs = sum(obs_event) / sum(person_time_obs),
    incidence_bias = incidence_obs-incidence_true
  )

# Calculate CIs by country for incidence
incidence_by_country_ci <- incidence_by_country_sim |>
  group_by(country_id, vax, endpoint) |>
  summarise(
    true_risk_mean = mean(risk_true),
    true_risk_lower = quantile(risk_true, 0.025),
    true_risk_upper = quantile(risk_true, 0.975),
    obs_risk_mean = mean(risk_obs),
    obs_risk_lower = quantile(risk_obs, 0.025),
    obs_risk_upper = quantile(risk_obs, 0.975),
    true_incidence_mean = mean(incidence_true),
    true_incidence_lower = quantile(incidence_true, 0.025),
    true_incidence_upper = quantile(incidence_true, 0.975),
    obs_incidence_mean = mean(incidence_obs),
    obs_incidence_lower = quantile(incidence_obs, 0.025),
    obs_incidence_upper = quantile(incidence_obs, 0.975),
    bias_incidence_mean = mean(incidence_bias),
    bias_incidence_lower = quantile(incidence_bias, 0.025),
    bias_incidence_upper = quantile(incidence_bias, 0.975)
  ) |>
  ungroup() |>
  mutate(severity = case_when(grepl("sev1.",endpoint) ~ "MAL-ED Score >=6",
                              grepl("sev2.",endpoint) ~ "GEMS MSD",
                              TRUE ~ "All diarrhea"),
         endpoint = ifelse(grepl("sev1.",endpoint) | grepl("sev2.",endpoint),
                           substr(endpoint,6,20),endpoint)) |>
  mutate(endpoint = factor(endpoint,
                           levels = c("endpt1","endpt2.1","endpt2.2","endpt3"),
                           labels = c("Endpoint 1:\nAny Shigella",
                                      "Endpoint 2A:\nShigella Ct<28.8",
                                      "Endpoint 2B:\nShigella Ct<30.4",
                                      "Endpoint 3:\nAny Shigella +\nno other pathogen")),
         vax = factor(vax,
                      levels = c(0,1),
                      labels = c("Placebo","Vaccine")))

# Format incidence data ----
true_df <- incidence_by_country_ci %>% 
  select(-starts_with("obs_"),-starts_with("bias_")) %>% 
  mutate(measure = "True") %>% 
  mutate(mean = true_incidence_mean*12*100, # to go from 1 child-month to 100 child-years
         lower = true_incidence_lower*12*100,
         upper = true_incidence_upper*12*100) %>% 
  select(-starts_with("true_"))

obs_df <- incidence_by_country_ci %>% 
  select(-starts_with("true_"),-starts_with("bias_")) %>% 
  mutate(measure = "Observed") %>% 
  mutate(mean = obs_incidence_mean*12*100,
         lower = obs_incidence_lower*12*100,
         upper = obs_incidence_upper*12*100) %>% 
  select(-starts_with("obs_"))

bias_df <- incidence_by_country_ci %>% 
  select(-starts_with("true_"),-starts_with("obs_")) %>% 
  mutate(measure = "Bias") %>% 
  mutate(mean = bias_incidence_mean*12*100,
         lower = bias_incidence_lower*12*100,
         upper = bias_incidence_upper*12*100) %>% 
  select(-starts_with("bias_"))

inc_df <- true_df %>% 
  add_row(obs_df) %>% 
  add_row(bias_df) %>% 
  mutate(country_id = factor(country_id,
                             levels = c("BG","IN","PE","PK"),
                             labels = c("Bangladesh","India","Peru","Pakistan")))

# saveRDS(inc_df,here::here("sim data","inc_results.RDS"))
inc_df <- readRDS(here::here("sim data","inc_results.RDS"))

# Format risk data ----
true_risk_df <- incidence_by_country_ci %>% 
  select(-starts_with("obs_"),-starts_with("bias_")) %>% 
  mutate(measure = "True") %>% 
  mutate(mean = true_risk_mean, 
         lower = true_risk_lower,
         upper = true_risk_upper) %>% 
  select(-starts_with("true_"))

obs_risk_df <- incidence_by_country_ci %>% 
  select(-starts_with("true_"),-starts_with("bias_")) %>% 
  mutate(measure = "Observed") %>% 
  mutate(mean = obs_risk_mean,
         lower = obs_risk_lower,
         upper = obs_risk_upper) %>% 
  select(-starts_with("obs_"))

risk_df <- true_risk_df %>% 
  add_row(obs_risk_df) %>% 
  mutate(country_id = factor(country_id,
                             levels = c("BG","IN","PE","PK"),
                             labels = c("Bangladesh","India","Peru","Pakistan")))

# saveRDS(risk_df,here::here("sim data","risk_results.RDS"))
risk_df <- readRDS(here::here("sim data","risk_results.RDS"))

# Figure: All diarrhea incidence ----

ggplot(inc_df |> filter(severity == "All diarrhea",
                        measure %in% c("True","Observed")), 
       aes(x = country_id, y = mean, color = country_id, shape = measure)) +
  geom_point(position = position_dodge(width = 0.5), size = 2) +  
  geom_errorbar(aes(ymin = lower, ymax = upper), 
                position = position_dodge(width = 0.5), width = 0.2) + 
  facet_grid(vax ~ endpoint, switch = "y") +  
  labs(x = "Country", y = "Incidence per 100 child-years", 
       shape = NULL, color = "Country") +
  scale_color_brewer(palette = "Dark2") +  
  theme_minimal() + 
  theme(legend.position = "right",
        axis.text.x = element_text(angle = 45, hjust = 1),
        strip.placement = "outside") 

ggsave(here::here("figures","inc_all_diarrhea.jpg"),width = 8, height = 5)

# Figure: Severe diarrhea (MAL-ED Score >=6) incidence ----

ggplot(inc_df |> filter(severity == "MAL-ED Score >=6",
                        measure %in% c("True","Observed")), 
       aes(x = country_id, y = mean, color = country_id, shape = measure)) +
  geom_point(position = position_dodge(width = 0.5), size = 2) +  
  geom_errorbar(aes(ymin = lower, ymax = upper), 
                position = position_dodge(width = 0.5), width = 0.2) + 
  facet_grid(vax ~ endpoint, switch = "y") +  
  labs(x = "Country", y = "Incidence per 100 child-years", 
       shape = NULL, color = "Country") +
  scale_color_brewer(palette = "Dark2") +  
  theme_minimal() + 
  theme(legend.position = "right",
        axis.text.x = element_text(angle = 45, hjust = 1),
        strip.placement = "outside") 

ggsave(here::here("figures","inc_sev_score_diarrhea.jpg"),width = 8, height = 5)

# Figure: Severe diarrhea (GEMS MSD) incidence ----

ggplot(inc_df |> filter(severity == "GEMS MSD",
                        measure %in% c("True","Observed")), 
       aes(x = country_id, y = mean, color = country_id, shape = measure)) +
  geom_point(position = position_dodge(width = 0.5), size = 2) +  
  geom_errorbar(aes(ymin = lower, ymax = upper), 
                position = position_dodge(width = 0.5), width = 0.2) + 
  facet_grid(vax ~ endpoint, switch = "y") +  
  labs(x = "Country", y = "Incidence per 100 child-years", 
       shape = NULL, color = "Country") +
  scale_color_brewer(palette = "Dark2") +  
  theme_minimal() + 
  theme(legend.position = "right",
        axis.text.x = element_text(angle = 45, hjust = 1),
        strip.placement = "outside") 

ggsave(here::here("figures","inc_sev_gems_diarrhea.jpg"),width = 8, height = 5)

# VE data ----

ve_df <- incidence_by_country_sim |>
  select(-incidence_bias) |>
  mutate(incidence_true = ifelse(incidence_true == 0, 1e-20, incidence_true),
         incidence_obs = ifelse(incidence_obs == 0, 1e-20, incidence_obs)) |>
  pivot_wider(
    names_from = vax, 
    values_from = c(incidence_true, incidence_obs),
    names_glue = "{.value}_{vax}"
  ) |>
  mutate(
    ve_true = pmax(0, 1 - (incidence_true_1 / incidence_true_0)),
    ve_obs  = pmax(0, 1 - (incidence_obs_1  / incidence_obs_0)),
    ve_bias = ve_obs - ve_true
  ) |>
  group_by(country_id, endpoint) |>
  summarise(
    true_ve_mean = mean(ve_true),
    true_ve_lower = quantile(ve_true, 0.025),
    true_ve_upper = quantile(ve_true, 0.975),
    obs_ve_mean = mean(ve_obs),
    obs_ve_lower = quantile(ve_obs, 0.025),
    obs_ve_upper = quantile(ve_obs, 0.975),
    bias_ve_mean = mean(ve_bias),
    bias_ve_lower = quantile(ve_bias, 0.025),
    bias_ve_upper = quantile(ve_bias, 0.975)
  ) |>
  ungroup() |>
  mutate(severity = case_when(grepl("sev1.",endpoint) ~ "MAL-ED Score >=6",
                              grepl("sev2.",endpoint) ~ "GEMS MSD",
                              TRUE ~ "All diarrhea"),
         endpoint = ifelse(grepl("sev.",endpoint),substr(endpoint,6,20),endpoint)) |>
  mutate(endpoint = factor(endpoint,
                           levels = c("endpt1","endpt2.1","endpt2.2","endpt3"),
                           labels = c("Endpoint 1:\nAny Shigella",
                                      "Endpoint 2A:\nShigella Ct<28.8",
                                      "Endpoint 2B:\nShigella Ct<30.4",
                                      "Endpoint 3:\nAny Shigella +\nno other pathogen")))

true_ve_df <- ve_df |>
  select(-starts_with("obs"),-starts_with("bias")) |>
  mutate(measure = "True VE") |>
  rename(mean = true_ve_mean,
         lower = true_ve_lower,
         upper = true_ve_upper)

obs_ve_df <- ve_df |>
  select(-starts_with("true"),-starts_with("bias")) |>
  mutate(measure = "Observed VE") |>
  rename(mean = obs_ve_mean,
         lower = obs_ve_lower,
         upper = obs_ve_upper)

bias_ve_df <- ve_df |>
  select(-starts_with("obs"),-starts_with("true")) |>
  mutate(measure = "VE Bias") |>
  rename(mean = bias_ve_mean,
         lower = bias_ve_lower,
         upper = bias_ve_upper)

ve_df <- true_ve_df |>
  add_row(obs_ve_df) |> 
  add_row(bias_ve_df) |>
  mutate(country_id = factor(country_id,
                             levels = c("BG","IN","PE","PK"),
                             labels = c("Bangladesh","India","Peru","Pakistan")))

# saveRDS(ve_df,here::here("clean data","ve_results.RDS"))
ve_df <- readRDS(here::here("clean data","ve_results.RDS"))

# Figure: VE ----

ggplot(ve_df |>
         filter(measure %in% c("True VE","Observed VE")) |>
         mutate(lower = ifelse(lower < 0,0,lower)), 
       aes(x = country_id, y = mean, color = country_id, shape = measure)) +
  geom_point(position = position_dodge(width = 0.5), size = 2) +  
  geom_errorbar(aes(ymin = lower, ymax = upper), 
                position = position_dodge(width = 0.5), width = 0.2) + 
  facet_grid(severity ~ endpoint, switch = "y") +  
  labs(x = "Country", y = "Vaccine Efficacy (VE)", 
       shape = NULL, color = "Country") +
  scale_y_continuous(labels = percent_format(scale = 100),limits = c(0,1),
                     breaks = c(0,0.2,0.4,0.6,0.8,1)) + 
  scale_color_brewer(palette = "Dark2") +  
  theme_minimal() + 
  theme(legend.position = "right",
        axis.text.x = element_text(angle = 45, hjust = 1),
        strip.placement = "outside") 

ggsave(here::here("figures","ve_obs_true.jpg"),width = 8, height = 8)


# Figure VE bias ----
ggplot(ve_df |> 
         filter(measure == "VE Bias"), 
       aes(x = country_id, y = mean, color = country_id, shape = severity)) +
  geom_hline(yintercept = 0, linetype = "dashed", color = "grey", size = 0.8) +
  geom_point(position = position_dodge(width = 0.5), size = 2) +  
  geom_errorbar(aes(ymin = lower, ymax = upper), 
                position = position_dodge(width = 0.5), width = 0.2) + 
  facet_grid(. ~ endpoint) +  
  scale_y_continuous(labels = scales::percent_format(scale = 100), 
                     limits = c(-1, 1),
                     breaks = c(-0.8, -0.6, -0.4, -0.2, 0, 0.2, 0.4, 0.6, 0.8)) + 
  labs(x = "Country", y = "Bias in observed VE",
       shape = NULL) +
  scale_color_brewer(palette = "Dark2") +  
  theme_minimal() + 
  theme(legend.position = "bottom",
        axis.text.x = element_text(angle = 45, hjust = 1),
        strip.placement = "outside") +
  guides(color = "none") # Hide the legend for color

ggsave(here::here("figures","ve_bias.jpg"),width = 10, height = 5)

