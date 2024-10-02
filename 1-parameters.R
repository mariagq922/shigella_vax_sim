set.seed(123)  # For reproducibility

# Parameters
n_children <- 1000  # Number of children in the trial
n_months <- 12  # Trial duration in months
age_groups <- c("12-17 months", "18-23 months")
# starting with one site for now
# sites <- c("Bangladesh", "Peru", "Pakistan", "India")

# Simulated parameters
shigella_ir <- matrix(runif(4*2, 0.05, 0.2), nrow=4, dimnames = list(sites, age_groups))
other_ir <- matrix(runif(4*2, 0.1, 0.3), nrow=4, dimnames = list(sites, age_groups))

# Vaccine efficacy assumptions
ve_disease <- 0.40  # 40% vaccine efficacy against disease
ve_infection <- 0.10  # 10% vaccine efficacy against infection




