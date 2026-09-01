#include <Rcpp.h>
#include <unordered_map>
#include <tuple>
#include <vector>
#include <limits>
using namespace Rcpp;

// Key: (sim, country_id, child)
using KeyType = std::tuple<int, std::string, int>;

struct TupleHash {
  std::size_t operator()(const KeyType& k) const {
    return std::hash<int>()(std::get<0>(k)) ^
          (std::hash<std::string>()(std::get<1>(k)) << 1) ^
          (std::hash<int>()(std::get<2>(k)) << 2);
  }
};

// ---------------------------------------------------------------
// calculate_person_time_all_cpp
//
// Processes ALL endpoints in a single pass over the data.
// Previously called 21 times (once per endpoint); now called once.
//
// truth_cols  : character vector, one truth column name per endpoint
// endpoint_cols: character vector of endpoint column names (same length)
//
// Returns a long-format DataFrame with one row per (sim x country x child
// x endpoint), ready to bind_rows and join directly.
// ---------------------------------------------------------------
// [[Rcpp::export]]
DataFrame calculate_person_time_all_cpp(DataFrame data,
                                         CharacterVector truth_cols,
                                         CharacterVector endpoint_cols) {

  int n          = data.nrows();
  int n_ep       = endpoint_cols.size();

  // Extract fixed columns once
  IntegerVector   sim_col     = data["sim"];
  CharacterVector country_col = data["country_id"];
  IntegerVector   child_col   = data["child"];
  IntegerVector   month_col   = data["month"];

  // Build person-group index once (shared across all endpoints)
  std::unordered_map<KeyType, std::vector<int>, TupleHash> groups;
  groups.reserve(n);
  for (int i = 0; i < n; i++) {
    KeyType key{sim_col[i], std::string(country_col[i]), child_col[i]};
    groups[key].push_back(i);
  }

  // Total output rows = n_groups * n_endpoints
  int n_groups  = groups.size();
  int out_rows  = n_groups * n_ep;

  // Output vectors (pre-allocated)
  IntegerVector   out_sim(out_rows);
  CharacterVector out_country(out_rows);
  IntegerVector   out_child(out_rows);
  IntegerVector   out_pt_true(out_rows);
  IntegerVector   out_pt_obs(out_rows);
  IntegerVector   out_true_event(out_rows);
  IntegerVector   out_obs_event(out_rows);
  CharacterVector out_endpoint(out_rows);

  int out_idx = 0;

  for (int ep = 0; ep < n_ep; ep++) {
    std::string truth_name    = as<std::string>(truth_cols[ep]);
    std::string endpoint_name = as<std::string>(endpoint_cols[ep]);

    LogicalVector truth_col_ep    = as<LogicalVector>(data[truth_name]);
    LogicalVector endpoint_col_ep = as<LogicalVector>(data[endpoint_name]);

    for (auto& entry : groups) {
      const auto& key     = entry.first;
      const auto& indices = entry.second;

      int min_true  = std::numeric_limits<int>::max();
      int min_obs   = std::numeric_limits<int>::max();
      int max_month = 0;

      for (int idx : indices) {
        int m = month_col[idx];
        if (truth_col_ep[idx])    min_true  = std::min(min_true,  m);
        if (endpoint_col_ep[idx]) min_obs   = std::min(min_obs,   m);
        if (m > max_month)        max_month = m;
      }

      bool true_found = (min_true != std::numeric_limits<int>::max());
      bool obs_found  = (min_obs  != std::numeric_limits<int>::max());

      out_sim[out_idx]        = std::get<0>(key);
      out_country[out_idx]    = std::get<1>(key);
      out_child[out_idx]      = std::get<2>(key);
      out_pt_true[out_idx]    = true_found ? min_true : max_month;
      out_pt_obs[out_idx]     = obs_found  ? min_obs  : max_month;
      out_true_event[out_idx] = true_found ? 1 : 0;
      out_obs_event[out_idx]  = obs_found  ? 1 : 0;
      out_endpoint[out_idx]   = endpoint_name;

      out_idx++;
    }
  }

  return DataFrame::create(
    Named("sim")              = out_sim,
    Named("country_id")       = out_country,
    Named("child")            = out_child,
    Named("person_time_true") = out_pt_true,
    Named("person_time_obs")  = out_pt_obs,
    Named("true_event")       = out_true_event,
    Named("obs_event")        = out_obs_event,
    Named("endpoint")         = out_endpoint
  );
}
