## 2-arm trial power calculation, simulation-based

pacman::p_load(dplyr, tidyr, Rcpp)

sourceCpp(here::here("code", "functions", "power-calc-funcs.cpp"))

################################################################################
# Quick single-scenario check ----
################################################################################

p1           <- 0.014709091
p2           <- 0.008627000
nsim         <- 1000
alpha        <- 0.05
target_power <- 0.80

results <- find_sample_size_cpp(p1, p2, nsim, alpha, target_power)
print(results)

min_n1 <- results$n1[nrow(results)]
cat(sprintf("\nMinimum n per arm: %d  |  Total: %d\n", min_n1, min_n1 * 2))

################################################################################
# Loop through simulated risk data ----
################################################################################

obs.risk <- readRDS(here::here("clean data", "risk_results3.RDS")) %>%
  filter(measure == "Observed")

# extract p1/p2 per cell
risk_cells <- obs.risk %>%
  group_by(country_id, endpoint, severity, scenario) %>%
  summarise(
    p1 = mean[vax == 0], # placebo
    p2 = mean[vax == 1], # vaccine
    .groups = "drop"
  )

# run C++ power search for every cell (rowwise, no rbind accumulation)
sample_size_results <- risk_cells %>%
  rowwise() %>%
  mutate(sample_size = list(find_sample_size_cpp(p1, p2, nsim, alpha, target_power))) %>%
  unnest(sample_size) %>%
  filter(power >= target_power)

saveRDS(sample_size_results, here::here("clean data", "sample_sizes3.RDS"))
