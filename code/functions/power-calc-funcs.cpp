#include <Rcpp.h>
#include <unordered_map>
#include <vector>

using namespace Rcpp;

// [[Rcpp::export]]
double simulate_trial_cpp(int n1, double p1, double p2) {
  int n2 = n1;
  IntegerVector group1 = as<IntegerVector>(rbinom(n1, 1, p1));
  IntegerVector group2 = as<IntegerVector>(rbinom(n2, 1, p2));
  
  int success1 = sum(group1);
  int success2 = sum(group2);
  int failure1 = n1 - success1;
  int failure2 = n2 - success2;
  
  NumericMatrix contingency(2, 2);
  contingency(0, 0) = success1;
  contingency(0, 1) = failure1;
  contingency(1, 0) = success2;
  contingency(1, 1) = failure2;
  
  // Expected counts for chi-square approximation
  NumericVector row_sums = rowSums(contingency);
  NumericVector col_sums = colSums(contingency);
  double total = sum(row_sums);
  NumericMatrix expected(2, 2);
  
  for (int i = 0; i < 2; i++) {
    for (int j = 0; j < 2; j++) {
      expected(i, j) = (row_sums[i] * col_sums[j]) / total;
    }
  }
  
  // Call Fisher's Exact Test from R if expected values are too small
  if (expected(0, 0) < 5 || expected(0, 1) < 5 || expected(1, 0) < 5 || expected(1, 1) < 5) {
    Function fisher_test("fisher.test");  // Get R's fisher.test function
    List fisher_result = fisher_test(contingency);
    return as<double>(fisher_result["p.value"]);  // Extract p-value
  } else {
    Function chisq_test("chisq.test");  // Get R's chisq.test function
    List chisq_result = chisq_test(contingency);
    return as<double>(chisq_result["p.value"]);  // Extract p-value
  }
}

// [[Rcpp::export]]
DataFrame find_sample_size_cpp(double p1, double p2, int nsim = 1000, double alpha = 0.05, double target_power = 0.80) {
  int n1_start = 100;
  int n1_step = 50;
  bool power_reached = false;
  std::vector<int> n1_vec;
  std::vector<double> power_vec;
  std::vector<int> ntotal_vec;
  
  while (!power_reached) {
    NumericVector p_values(nsim);
    for (int i = 0; i < nsim; i++) {
      p_values[i] = simulate_trial_cpp(n1_start, p1, p2);
    }
    
    double power_estimate = mean(p_values < alpha);
    n1_vec.push_back(n1_start);
    power_vec.push_back(power_estimate);
    ntotal_vec.push_back(n1_start * 2);
    
    if (power_estimate >= target_power) {
      power_reached = true;
    } else {
      n1_start += n1_step;
    }
  }
  
  return DataFrame::create(
    _["n1"] = n1_vec,
    _["power"] = power_vec,
    _["ntotal"] = ntotal_vec
  );
}