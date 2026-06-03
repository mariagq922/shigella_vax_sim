#include <Rcpp.h>
#include <vector>
#include <cmath>
using namespace Rcpp;

// ---------------------------------------------------------------
// Native chi-square test (no R callback).
// Returns p-value from chi-square distribution with 1 df.
// Falls back to a continuity-corrected version (Yates) when any
// expected cell count is < 5, which is accurate enough for the
// sample sizes used in power calculations and avoids the overhead
// of calling back into R's fisher.test.
// ---------------------------------------------------------------
inline double chisq_pvalue(int s1, int f1, int s2, int f2) {
  double n = s1 + f1 + s2 + f2;
  double row1 = s1 + f1, row2 = s2 + f2;
  double col1 = s1 + s2, col2 = f1 + f2;

  // Expected counts
  double e11 = row1 * col1 / n;
  double e12 = row1 * col2 / n;
  double e21 = row2 * col1 / n;
  double e22 = row2 * col2 / n;

  double chi2;
  if (e11 < 5 || e12 < 5 || e21 < 5 || e22 < 5) {
    // Yates continuity correction
    double yates = n / 2.0;
    double d = std::abs(s1 * f2 - s2 * f1) - yates;
    if (d < 0) d = 0;
    chi2 = (n * d * d) / (row1 * row2 * col1 * col2);
  } else {
    chi2 = (s1 - e11) * (s1 - e11) / e11 +
           (f1 - e12) * (f1 - e12) / e12 +
           (s2 - e21) * (s2 - e21) / e21 +
           (f2 - e22) * (f2 - e22) / e22;
  }

  // p-value from chi-square(1): use R::pchisq (header-only, no callback)
  return R::pchisq(chi2, 1.0, false, false);
}

// [[Rcpp::export]]
double simulate_trial_cpp(int n1, double p1, double p2) {
  int s1 = static_cast<int>(R::rbinom(n1, p1));
  int s2 = static_cast<int>(R::rbinom(n1, p2));
  return chisq_pvalue(s1, n1 - s1, s2, n1 - s2);
}

// [[Rcpp::export]]
DataFrame find_sample_size_cpp(double p1, double p2,
                                int nsim         = 1000,
                                double alpha     = 0.05,
                                double target_power = 0.80) {
  int n1        = 100;
  int n1_step   = 50;

  // Pre-allocate result vectors (avoids repeated reallocation)
  std::vector<int>    n1_vec;
  std::vector<double> power_vec;
  std::vector<int>    ntotal_vec;
  n1_vec.reserve(50);
  power_vec.reserve(50);
  ntotal_vec.reserve(50);

  while (true) {
    int rejections = 0;
    for (int i = 0; i < nsim; i++) {
      int s1 = static_cast<int>(R::rbinom(n1, p1));
      int s2 = static_cast<int>(R::rbinom(n1, p2));
      if (chisq_pvalue(s1, n1 - s1, s2, n1 - s2) < alpha)
        rejections++;
    }

    double power_estimate = static_cast<double>(rejections) / nsim;
    n1_vec.push_back(n1);
    power_vec.push_back(power_estimate);
    ntotal_vec.push_back(n1 * 2);

    if (power_estimate >= target_power) break;
    n1 += n1_step;
  }

  return DataFrame::create(
    _["n1"]     = n1_vec,
    _["power"]  = power_vec,
    _["ntotal"] = ntotal_vec
  );
}
