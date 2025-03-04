## 2 arm trial power calculation, simulation

# Load necessary libraries
library(dplyr,tidyr)

################################################################################
######## feeding in specific risks ######################################################
################################################################################

# Set parameters
nsim <- 1000   # Number of simulations
p1 <- 0.014709091    # Proportion for group 1
p2 <- 0.008627000    # Proportion for group 2
alpha <- 0.05  # Significance level
target_power <- 0.80  # Desired power

# Function to perform a single simulation
simulate_trial <- function(n1) {
  n2 <- n1  # Sample size for group 2 (same as group 1)
  group1 <- rbinom(n1, 1, p1)
  group2 <- rbinom(n2, 1, p2)
  
  data <- data.frame(
    group = factor(rep(1:2, c(n1, n2))),
    response = c(group1, group2)
  )
  
  # Perform chi-square test
  chisq_test <- chisq.test(table(data$group, data$response))
  
  return(chisq_test$p.value)
}

# Start with a reasonable sample size range
n1_start <- 100
n1_step <- 50

# Initialize loop variables
power_reached <- FALSE
results <- data.frame(n1 = integer(), power = numeric(), ntotal = integer())

# Find the minimum n1 that achieves the target power
while (!power_reached) {
  p_values <- replicate(nsim, simulate_trial(n1_start))
  power_estimate <- mean(p_values < alpha)
  
  # Store results
  results <- rbind(results, data.frame(n1 = n1_start, power = power_estimate, ntotal = n1_start * 2))
  
  if (power_estimate >= target_power) {
    power_reached <- TRUE
  } else {
    n1_start <- n1_start + n1_step
  }
}

# Print final result
print(results)

# Minimum required sample size per group
cat("\nMinimum n1 needed to reach", target_power * 100, "% power:", n1_start, "\n")
cat("Total sample size needed:", n1_start * 2, "\n")

################################################################################
######## looping thorugh risk data, using R function ######################################################
################################################################################

obs.risk <- readRDS(here::here("clean data","risk_results3.RDS")) %>% 
  filter(measure == "Observed")

# Function to perform a single simulation for a given sample size
simulate_trial <- function(n1, p1, p2) {
  n2 <- n1  # Ensure equal group sizes
  group1 <- rbinom(n1, 1, p1)
  group2 <- rbinom(n2, 1, p2)
  
  data <- data.frame(
    group = factor(rep(1:2, c(n1, n2))),
    response = c(group1, group2)
  )
  
  contingency_table <- table(data$group, data$response)
  
  # Check if expected counts are small
  if (any(chisq.test(contingency_table)$expected < 5)) {
    test_result <- fisher.test(contingency_table)  # Use Fisher's Exact Test
  } else {
    test_result <- chisq.test(contingency_table)  # Use Chi-squared test
  }
  
  return(test_result$p.value)
}

# Function to find the minimum n1 that achieves the target power
find_sample_size <- function(p1, p2, nsim = 1000, alpha = 0.05, target_power = 0.80) {
  n1_start <- 100  # Initial sample size for group 1
  n1_step <- 50    # Step increment for sample size
  power_reached <- FALSE
  results <- data.frame(n1 = integer(), power = numeric(), ntotal = integer())
  
  while (!power_reached) {
    p_values <- replicate(nsim, simulate_trial(n1_start, p1, p2))
    power_estimate <- mean(p_values < alpha)
    
    # Store results
    results <- rbind(results, data.frame(n1 = n1_start, power = power_estimate, ntotal = n1_start * 2))
    
    if (power_estimate >= target_power) {
      power_reached <- TRUE
    } else {
      n1_start <- n1_start + n1_step
    }
  }
  
  return(results %>% filter(power >= target_power) %>% slice(1))  # Return first row where power is met
}

# Loop through dataset and calculate sample size for each unique combination
sample_size_results <- obs.risk %>%
  filter(country_id == "Peru" & severity == "GEMS MSD" & scenario == "Main") %>% 
  group_by(country_id, endpoint, severity, scenario) %>%
  summarise(
    p1 = mean[which(vax == "Placebo")],  # Extract risk for Placebo group
    p2 = mean[which(vax == "Vaccine")],  # Extract risk for Vaccine group
    .groups = "drop"
  ) %>%
  rowwise() %>%
  mutate(sample_size = list(find_sample_size(p1, p2))) %>%
  unnest(sample_size)  # Expand results

# View the results
print(sample_size_results)

################################################################################
######## looping through data, using C++ function ######################################################
################################################################################

obs.risk <- readRDS(here::here("clean data","risk_results3.RDS")) %>% 
  filter(measure == "Observed")

library(Rcpp)
sourceCpp(here::here("code","functions","power-calc-funcs.cpp"))  # Compiles the C++ file

# Loop through dataset and calculate sample size for each unique combination
sample_size_results <- obs.risk %>%
  # filter(country_id == "Peru" & severity == "GEMS MSD" & scenario == "Main") %>% 
  group_by(country_id, endpoint, severity, scenario) %>%
  summarise(
    p1 = mean[which(vax == "Placebo")],  # Extract risk for Placebo group
    p2 = mean[which(vax == "Vaccine")],  # Extract risk for Vaccine group
    .groups = "drop"
  ) %>%
  rowwise() %>%
  mutate(sample_size = list(find_sample_size_cpp(p1, p2))) %>%
  tidyr::unnest(sample_size)  %>% # Expand results
  filter(power >= 0.8)

saveRDS(sample_size_results,here::here("clean data","sample_sizes3.RDS"))
