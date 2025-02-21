#include <Rcpp.h>
using namespace Rcpp;

// Function Prototypes (Declare before usage)
int diarrhea_event(double lambda);
NumericVector diarrhea_lambda(DataFrame data, int vax_status, std::string age_group, std::string country);
NumericVector assign_severity(DataFrame data, int vax_status, std::string age_group, std::string country);
double assign_shig_ct(DataFrame data, int vax_status, std::string age_group, std::string country, std::string type, std::string severity);
double assign_other_ct(DataFrame data, std::string age_group, std::string country, int diarrhea);
int shigella_det(DataFrame data, int vax_status, std::string age_group, std::string country, int prev_diarrhea);
int other_det(DataFrame data, std::string age_group, std::string country);

// determine whether diarrhea occurs on a given month
// [[Rcpp::export]]
int diarrhea_event(double lambda) {
  if (R::rexp(1 / lambda) <= 1) {
    return 1;
  } else {
    return 0;
  }
}

// pull the corresponding lambdas for shigella and other diarrhea
// [[Rcpp::export]]
NumericVector diarrhea_lambda(DataFrame data, int vax_status, std::string age_group, std::string country) {
  CharacterVector country_ids = data["country_id"];
  CharacterVector agegrps = data["agegrp"];
  
  NumericVector ir_shigella = data["IR_shigella"];
  NumericVector ir_other = data["IR_other"];
  NumericVector vax_ir_shigella = data["vax_IR_shigella"];
  
  for (int i = 0; i < country_ids.size(); i++) {
    if (as<std::string>(country_ids[i]) == country && as<std::string>(agegrps[i]) == age_group) {
      double ir_shig = (vax_status == 1) ? vax_ir_shigella[i] : ir_shigella[i];
      return NumericVector::create(Named("ir_shigella") = ir_shig, Named("ir_other") = ir_other[i]);
    }
  }
  
  // Return NA if no match is found
  return NumericVector::create(Named("ir_shigella") = NA_REAL, Named("ir_other") = NA_REAL);
}

// assign severity 
// [[Rcpp::export]]
NumericVector assign_severity(DataFrame data, int vax_status, std::string age_group, std::string country) {
  CharacterVector country_ids = data["country_id"];
  CharacterVector agegrps = data["agegrp"];
  CharacterVector types = data["type"];
  
  NumericVector mean_sev = data["mean_sev"];
  NumericVector sd_sev = data["sd_sev"];
  NumericVector vax_mean_sev = data["vax_mean_sev"];
  NumericVector vax_p_gems = data["vax_p_gems"];
  NumericVector p_gems = data["p_gems"];
  
  double shigella_score = NA_REAL, shigella_gemsmsd = NA_REAL;
  double other_score = NA_REAL, other_gemsmsd = NA_REAL;
  
  for (int i = 0; i < country_ids.size(); i++) {
    if (as<std::string>(country_ids[i]) == country && as<std::string>(agegrps[i]) == age_group) {
      if (types[i] == "Shigella") {
        // Calculate Shigella severity
        double mean_val = (vax_status == 1) ? vax_mean_sev[i] : mean_sev[i];
        double sd_val = sd_sev[i];
        double p_gems_val = (vax_status == 1) ? vax_p_gems[i] : p_gems[i];
        
        shigella_score = std::round(std::min(std::max(R::rnorm(mean_val, sd_val), 1.0), 12.0));
        shigella_gemsmsd = R::rbinom(1, p_gems_val);
      }
      if (types[i] == "Other") {
        // Calculate Other severity
        other_score = std::round(std::min(std::max(R::rnorm(mean_sev[i], sd_sev[i]), 1.0), 12.0));
        other_gemsmsd = R::rbinom(1, p_gems[i]);
      }
    }
  }
  
  return NumericVector::create(
    Named("shigella_score") = shigella_score,
    Named("shigella_gemsmsd") = shigella_gemsmsd,
    Named("other_score") = other_score,
    Named("other_gemsmsd") = other_gemsmsd
  );
}

// assign Ct value to shigella infection
// [[Rcpp::export]]
double assign_shig_ct(DataFrame data, int vax_status, 
                      std::string age_group, std::string country, 
                      std::string type, std::string severity) {
  
  CharacterVector country_ids = data["country_id"];
  CharacterVector agegrps = data["agegrp"];
  CharacterVector shigella_types = data["shigella_type"];
  CharacterVector severities = data["severity"];
  
  NumericVector mean_ct = data["mean_ct"];
  NumericVector sd_ct = data["sd_ct"];
  NumericVector vax_mean_ct = data["vax_mean_ct"];
  
  double ct = NA_REAL; // Default to NA if no match is found
  
  for (int i = 0; i < country_ids.size(); i++) {
    if (as<std::string>(country_ids[i]) == country &&
        as<std::string>(agegrps[i]) == age_group &&
        as<std::string>(shigella_types[i]) == type &&
        as<std::string>(severities[i]) == severity) {
      
      double mean_val = (vax_status == 1) ? vax_mean_ct[i] : mean_ct[i];
      double sd_val = sd_ct[i];
      
      // Generate a normally distributed Ct value and clamp to [1, 34.999]
      ct = std::max(1.0, std::min(R::rnorm(mean_val, sd_val), 34.999));
      break; // Stop loop after finding the first valid match
    }
  }
  
  return ct;
}

// assign Ct value to other infection
// [[Rcpp::export]]
double assign_other_ct(DataFrame data, std::string age_group, 
                       std::string country, int diarrhea) {
  
  CharacterVector country_ids = data["country_id"];
  CharacterVector agegrps = data["agegrp"];
  IntegerVector diarrhea_vec = data["diarrhea"];
  
  NumericVector mean_ct = data["mean_ct"];
  NumericVector sd_ct = data["sd_ct"];
  
  double ct = NA_REAL; // Default to NA if no match is found
  
  for (int i = 0; i < country_ids.size(); i++) {
    if (as<std::string>(country_ids[i]) == country &&
        as<std::string>(agegrps[i]) == age_group &&
        diarrhea_vec[i] == diarrhea) {
      
      double mean_val = mean_ct[i];
      double sd_val = sd_ct[i];
      
      // Generate normally distributed Ct value and clamp to [1, 34.999]
      ct = std::max(1.0, std::min(R::rnorm(mean_val, sd_val), 34.999));
      break; // Stop loop after finding the first valid match
    }
  }
  
  return ct;
}

// detecting subclinical shigella
// [[Rcpp::export]]
int shigella_det(DataFrame data, int vax_status, std::string age_group, 
                 std::string country, int prev_diarrhea) {
  
  CharacterVector country_ids = data["country_id"];
  CharacterVector agegrps = data["agegrp"];
  IntegerVector prev_diarrhea_vec = data["prev.diarrhea"];
  
  NumericVector vax_pred_prob = data["vax_predicted_prob"];
  NumericVector pred_prob = data["predicted_prob"];
  
  double prob = NA_REAL; // Default to NA if no match is found
  
  // Iterate through data to find matching row
  for (int i = 0; i < country_ids.size(); i++) {
    if (as<std::string>(country_ids[i]) == country &&
        as<std::string>(agegrps[i]) == age_group &&
        prev_diarrhea_vec[i] == prev_diarrhea) {
      
      prob = (vax_status == 1) ? vax_pred_prob[i] : pred_prob[i];
      break; // Stop after the first valid match
    }
  }
  
  // Check if prob is valid
  if (NumericVector::is_na(prob) || prob < 0 || prob > 1) {
    return NA_INTEGER; // Return NA if prob is invalid
  }
  
  // Correct binomial sampling
  return static_cast<int>(R::rbinom(1, prob)); 
}

// detecting other subclinical infections
// [[Rcpp::export]]
int other_det(DataFrame data, std::string age_group, std::string country) {
  
  // Extract columns
  CharacterVector country_ids = data["country_id"];
  CharacterVector agegrps = data["agegrp"];
  NumericVector pred_prob = data["predicted_prob"];
  
  double prob = NA_REAL; // Default to NA if no match is found
  
  // Loop through data to find matching row
  for (int i = 0; i < country_ids.size(); i++) {
    if (as<std::string>(country_ids[i]) == country &&
        as<std::string>(agegrps[i]) == age_group) {
      
      prob = pred_prob[i];
      break; // Stop after the first valid match
    }
  }
  
  if (NumericVector::is_na(prob)) {
    return NA_INTEGER; // Return NA if no valid probability is found
  }
  
  return R::rbinom(1, prob); // Perform binomial sampling
}


// [[Rcpp::export]]
DataFrame simulate_trial(int n_children, int n_months, CharacterVector countries,
                         DataFrame diarrhea_ir, DataFrame shigella_sub, DataFrame other_sub,
                         DataFrame severity, DataFrame shigella_ct, DataFrame other_ct) {
  
  int n_rows = n_children * n_months * countries.size();
  
  CharacterVector country_id(n_rows);
  IntegerVector child(n_rows);
  IntegerVector month(n_rows);
  CharacterVector agegrp(n_rows);
  IntegerVector vax(n_rows);
  IntegerVector shigella_diarrhea(n_rows);
  IntegerVector other_diarrhea(n_rows);
  IntegerVector shigella_score(n_rows);
  IntegerVector shigella_gemsmsd(n_rows);
  CharacterVector shigella_any_severity(n_rows);
  IntegerVector other_score(n_rows);
  IntegerVector other_gemsmsd(n_rows);
  CharacterVector other_any_severity(n_rows);
  IntegerVector shigella_subclin(n_rows);
  DoubleVector shig_ct(n_rows);
  IntegerVector other_inf(n_rows);
  DoubleVector oth_ct(n_rows);
  
  int index = 0;
  
  for (int c = 0; c < countries.size(); c++) {
    std::string country = as<std::string>(countries[c]);
    
    for (int ch = 1; ch <= n_children; ch++) {
      int vax_status = R::rbinom(1, 0.5);  // Randomly assign vaccination status
      
      for (int m = 1; m <= n_months; m++) {
        
        if (index >= n_rows) {  // 🔥 Prevent out-of-bounds access
          Rcpp::stop("Index out of bounds: " + std::to_string(index) + " exceeds max " + std::to_string(n_rows - 1));
        }
        
        country_id[index] = country;
        child[index] = ch;
        month[index] = m;
        agegrp[index] = (m <= 6) ? "12-17 months" : "18-24 months";
        vax[index] = vax_status;
        
        // Get lambda values
        NumericVector lambdas = diarrhea_lambda(diarrhea_ir, vax_status, as<std::string>(agegrp[index]), country);
        
        // Simulate diarrhea events
        shigella_diarrhea[index] = diarrhea_event(lambdas[0]);
        other_diarrhea[index] = diarrhea_event(lambdas[1]);
        
        // Assign severity
        NumericVector shigella_sev = assign_severity(severity, vax_status, as<std::string>(agegrp[index]), country);
        shigella_score[index] = shigella_diarrhea[index] ? shigella_sev[0] : NA_INTEGER;
        shigella_gemsmsd[index] = shigella_diarrhea[index] ? shigella_sev[1] : NA_INTEGER;
        
        // Check if either shigella_score or shigella_gemsmsd is missing
        if (IntegerVector::is_na(shigella_score[index]) || IntegerVector::is_na(shigella_gemsmsd[index])) {
          shigella_any_severity[index] = NA_STRING;
        } else {
          shigella_any_severity[index] = (shigella_score[index] >= 6 || shigella_gemsmsd[index] == 1) ? "Severe" : "Mild";
        }
        
        NumericVector other_sev = assign_severity(severity, 0, as<std::string>(agegrp[index]), country);
        other_score[index] = other_diarrhea[index] ? other_sev[2] : NA_INTEGER;
        other_gemsmsd[index] = other_diarrhea[index] ? other_sev[3] : NA_INTEGER;
        
        // Check if either other_score or other_gemsmsd is missing
        if (IntegerVector::is_na(other_score[index]) || IntegerVector::is_na(other_gemsmsd[index])) {
          other_any_severity[index] = NA_STRING;
        } else {
          other_any_severity[index] = (other_score[index] >= 6 || other_gemsmsd[index] == 1) ? "Severe" : "Mild";
        }
        
        // Ensure prev_diarrhea is only set for m > 1 and is not NA
        int prev_diarrhea = 0;
        if (m > 1 && !IntegerVector::is_na(shigella_diarrhea[index - 1]) && shigella_diarrhea[index - 1] == 1) {
          prev_diarrhea = 1;
        }
        
        // Ensure shigella_det() doesn't return NA
        int detected = shigella_det(shigella_sub, vax_status, as<std::string>(agegrp[index]), country, prev_diarrhea);
        
        shigella_subclin[index] = IntegerVector::is_na(detected) ? 0 : detected;
        
        // Assign Ct values safely
        shig_ct[index] = NA_REAL;
        
        // Assign Shigella Ct for diarrhea cases
        if (shigella_diarrhea[index] == 1 && !CharacterVector::is_na(shigella_any_severity[index])) {  
          shig_ct[index] = assign_shig_ct(
            shigella_ct, vax_status, 
            as<std::string>(agegrp[index]), 
            country, 
            "Diarrhea", 
            as<std::string>(shigella_any_severity[index]) // Ensure this is a valid string
          );
        } 
        // Assign Shigella Ct for subclinical cases
        else if (!IntegerVector::is_na(shigella_subclin[index]) && shigella_subclin[index] == 1) {  
          shig_ct[index] = assign_shig_ct(
            shigella_ct, vax_status, 
            as<std::string>(agegrp[index]), 
            country, 
            "Subclinical", 
            "Subclinical"
          );
        }
        
        // Determine other pathogen subclinical infections
        other_inf[index] = NA_REAL;
        other_inf[index] = other_det(other_sub, as<std::string>(agegrp[index]), country);
        
        // Assign Ct for Other pathogens
        oth_ct[index] = NA_REAL;
        if (other_inf[index] == 1 && !IntegerVector::is_na(other_diarrhea[index])) {
          oth_ct[index] = assign_other_ct(other_ct, as<std::string>(agegrp[index]), country, other_diarrhea[index]);
        }
        
        index++;
      }
    }
  }
  
  return DataFrame::create(
    Named("country_id") = country_id,
    Named("child") = child,
    Named("month") = month,
    Named("agegrp") = agegrp,
    Named("vax") = vax,
    Named("shigella_diarrhea") = shigella_diarrhea,
    Named("other_diarrhea") = other_diarrhea,
    Named("shigella_score") = shigella_score,
    Named("shigella_gemsmsd") = shigella_gemsmsd,
    Named("shigella_any_severity") = shigella_any_severity,
    Named("other_score") = other_score,
    Named("other_gemsmsd") = other_gemsmsd,
    Named("other_any_severity") = other_any_severity,
    Named("shigella_sub") = shigella_subclin,
    Named("shigella_ct") = shig_ct,
    Named("other_inf") = other_inf,
    Named("other_ct") = oth_ct
  );
}
