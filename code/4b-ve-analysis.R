library(Rcpp)
cppFunction("
#include <Rcpp.h>
#include <unordered_map>
#include <tuple>
#include <vector>
#include <limits>

using namespace Rcpp;
using KeyType = std::tuple<int, std::string, int>; // Tuple type for hashing

// Custom hash function for std::tuple<int, std::string, int>
struct TupleHash {
  std::size_t operator()(const KeyType& key) const {
    return std::hash<int>()(std::get<0>(key)) ^
           std::hash<std::string>()(std::get<1>(key)) ^
           std::hash<int>()(std::get<2>(key));
  }
};

// [[Rcpp::export]]
DataFrame calculate_person_time_cpp(DataFrame data, std::string truth, std::string endpoint) {
  IntegerVector sim = data[\"sim\"];
  CharacterVector country_id = data[\"country_id\"];  // Keep as CharacterVector
  IntegerVector child = data[\"child\"];
  IntegerVector month = data[\"month\"];
  LogicalVector truth_col = as<LogicalVector>(data[truth]); // Convert to LogicalVector
  LogicalVector endpoint_col = as<LogicalVector>(data[endpoint]); // Convert to LogicalVector
  
  int n = sim.size();
  IntegerVector first_true_month(n, NA_INTEGER);
  IntegerVector first_obs_month(n, NA_INTEGER);
  IntegerVector person_time_true(n);
  IntegerVector person_time_obs(n);
  IntegerVector true_event(n);
  IntegerVector obs_event(n);

  // Use an unordered_map with custom hash function
  std::unordered_map<KeyType, std::vector<int>, TupleHash> grouped_data;

  // Group data by (sim, country_id, child)
  for (int i = 0; i < n; i++) {
    KeyType key = std::make_tuple(sim[i], std::string(country_id[i]), child[i]);
    grouped_data[key].push_back(i);
  }

  // Process each group
  for (auto& entry : grouped_data) {
    auto& indices = entry.second;
    int min_true = std::numeric_limits<int>::max();
    int min_obs = std::numeric_limits<int>::max();
    int max_month = 0;

    // Compute first true and observed months
    for (int idx : indices) {
      if (truth_col[idx]) min_true = std::min(min_true, month[idx]);
      if (endpoint_col[idx]) min_obs = std::min(min_obs, month[idx]);
      max_month = std::max(max_month, month[idx]);
    }

    bool true_found = (min_true != std::numeric_limits<int>::max());
    bool obs_found = (min_obs != std::numeric_limits<int>::max());

    for (int idx : indices) {
      first_true_month[idx] = true_found ? min_true : NA_INTEGER;
      first_obs_month[idx] = obs_found ? min_obs : NA_INTEGER;
      person_time_true[idx] = true_found ? min_true : max_month;
      person_time_obs[idx] = obs_found ? min_obs : max_month;
      true_event[idx] = true_found ? 1 : 0;
      obs_event[idx] = obs_found ? 1 : 0;
    }
  }

  return DataFrame::create(
    _[\"sim\"] = sim,
    _[\"country_id\"] = country_id,  // Ensure country_id remains character
    _[\"child\"] = child,
    _[\"first_true_month\"] = first_true_month,
    _[\"first_obs_month\"] = first_obs_month,
    _[\"person_time_true\"] = person_time_true,
    _[\"person_time_obs\"] = person_time_obs,
    _[\"true_event\"] = true_event,
    _[\"obs_event\"] = obs_event,
    _[\"endpoint\"] = CharacterVector(n, endpoint)  // Repeat endpoint value n times
  );
}
")

# Function to calculate person-time and first episode per child ----

# calculate_person_time <- function(data, truth, endpoint) {
#   data %>%
#     group_by(sim, country_id, child) %>%
#     summarise(
#       first_true_month = min(month[!!sym(truth) == 1], na.rm = TRUE),
#       first_obs_month = min(month[!!sym(endpoint) == 1], na.rm = TRUE),
#       person_time_true = ifelse(is.infinite(first_true_month), max(month), first_true_month),
#       person_time_obs = ifelse(is.infinite(first_obs_month), max(month), first_obs_month),
#       true_event = as.integer(!is.infinite(first_true_month)),  # More direct way
#       obs_event = as.integer(!is.infinite(first_obs_month)),
#       .groups = "drop"
#     ) %>%
#     mutate(endpoint = endpoint)
# }

# Function to process incidence and VE ----

f.proc.ve <- function(df,super_true_ve) {
  
  # Calculate person-time and incidence for each simulation ----
  # person_time_data <- calculate_person_time(df, "shigella_diarrhea", "endpt1")
  # Efficiently process all endpoints in a single step
  person_time_data <- bind_rows(lapply(endpoints, function(endpoint) {
    calculate_person_time_cpp(df, "shigella_diarrhea", endpoint) %>%
      distinct()
  }))

  sevscore_person_time_data <- bind_rows(lapply(sevscore_endpoints, function(endpoint) {
    calculate_person_time_cpp(df, "sev.score.shigella_diarrhea", endpoint) %>%
      distinct()
  }))

  sevgems_person_time_data <- bind_rows(lapply(sevgems_endpoints, function(endpoint) {
    calculate_person_time_cpp(df, "sev.gems.shigella_diarrhea", endpoint) %>%
      distinct()
  }))

  # Calculate incidence by country ----
  incidence_by_country_sim <- bind_rows(
    person_time_data,
    sevscore_person_time_data,
    sevgems_person_time_data
  ) |>
    left_join(df |> 
                select(sim, country_id, child, vax) |> 
                distinct(), by = c("sim", "country_id", "child")) |>
    group_by(sim, country_id, vax, endpoint) |>
    summarise(
      risk_true = mean(true_event),
      risk_obs = mean(obs_event),
      incidence_true = sum(true_event) / sum(person_time_true),
      incidence_obs = sum(obs_event) / sum(person_time_obs),
      incidence_bias = incidence_obs - incidence_true,
      .groups = "drop"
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
      bias_incidence_upper = quantile(incidence_bias, 0.975),
      .groups = "drop"
    ) |>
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
  
  # VE data ----
  ve_df <- incidence_by_country_sim |>
    select(sim,country_id,vax,endpoint,incidence_true,incidence_obs) |>
    mutate(incidence_true = ifelse(incidence_true == 0, 1e-20, incidence_true),
           incidence_obs = ifelse(incidence_obs == 0, 1e-20, incidence_obs)) |>
    pivot_wider(
      names_from = vax, 
      values_from = c(incidence_true, incidence_obs),
      names_glue = "{.value}_{vax}"
    ) |>
    mutate(
      ve_sim_true = pmax(0, 1 - (incidence_true_1 / incidence_true_0)),
      ve_obs  = pmax(0, 1 - (incidence_obs_1  / incidence_obs_0)),
      ve_sim_bias = ve_obs - ve_sim_true
    ) |>
    group_by(endpoint) |>
    mutate(
      ve_true = ifelse(grepl("sev",endpoint),mean(ve_sim_true),as.numeric(super_true_ve)),
      ve_bias = ve_obs - ve_true
    ) |>
    ungroup() |>
    group_by(country_id, endpoint) |>
    summarise(
      true_ve = mean(ve_true),
      true_ve_sim_mean = mean(ve_sim_true),
      true_ve_sim_lower = quantile(ve_sim_true, 0.025),
      true_ve_sim_upper = quantile(ve_sim_true, 0.975),
      obs_ve_mean = mean(ve_obs),
      obs_ve_lower = quantile(ve_obs, 0.025),
      obs_ve_upper = quantile(ve_obs, 0.975),
      bias_ve_sim_mean = mean(ve_sim_bias),
      bias_ve_sim_lower = quantile(ve_sim_bias, 0.025),
      bias_ve_sim_upper = quantile(ve_sim_bias, 0.975),
      bias_ve_mean = mean(ve_bias),
      bias_ve_lower = quantile(ve_bias, 0.025),
      bias_ve_upper = quantile(ve_bias, 0.975),
      .groups = "drop"
    ) |>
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
    select(country_id,endpoint,severity,
           true_ve) |>
    mutate(measure = "True VE",
           mean = true_ve,
           lower = true_ve,
           upper = true_ve) |>
    select(-true_ve)
  
  true_ve_sim_df <- ve_df |>
    select(country_id,endpoint,severity,
           starts_with("true_ve_sim_")) |>
    mutate(measure = "True VE (sim)") |>
    rename(mean = true_ve_sim_mean,
           lower = true_ve_sim_lower,
           upper = true_ve_sim_upper)
  
  obs_ve_df <- ve_df |>
    select(country_id,endpoint,severity,
           starts_with("obs_ve_")) |>
    mutate(measure = "Observed VE") |>
    rename(mean = obs_ve_mean,
           lower = obs_ve_lower,
           upper = obs_ve_upper)
  
  bias_ve_df <- ve_df |>
    select(country_id,endpoint,severity,
           bias_ve_mean,bias_ve_lower,bias_ve_upper) |>
    mutate(measure = "VE Bias") |>
    rename(mean = bias_ve_mean,
           lower = bias_ve_lower,
           upper = bias_ve_upper)
  
  bias_ve_sim_df <- ve_df |>
    select(country_id,endpoint,severity,
           starts_with("bias_ve_sim_")) |>
    mutate(measure = "VE Bias (sim)") |>
    rename(mean = bias_ve_sim_mean,
           lower = bias_ve_sim_lower,
           upper = bias_ve_sim_upper)
  
  ve_df <- true_ve_df |>
    add_row(true_ve_sim_df) |>
    add_row(obs_ve_df) |> 
    add_row(bias_ve_df) |>
    add_row(bias_ve_sim_df) |>
    mutate(country_id = factor(country_id,
                               levels = c("BG","IN","PE","PK"),
                               labels = c("Bangladesh","India","Peru","Pakistan")))
  
  return(list(incidence = inc_df,risk = risk_df,ve = ve_df))
  
}

