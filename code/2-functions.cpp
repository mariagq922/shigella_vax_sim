#include <Rcpp.h>
using namespace Rcpp;

// Function Prototypes
int diarrhea_event(double lambda);
NumericVector diarrhea_lambda(DataFrame data, int vax_status, std::string age_group, std::string country);
double simulate_score(DataFrame score_params, int vax_status, std::string age_group, std::string country);
int simulate_gemsdef(List gems_params, double score, std::string age_group, std::string country);
int simulate_culture(List culture_params, int gemsdef, std::string age_group, std::string country);
double simulate_other_score(DataFrame score_params, std::string age_group, std::string country);
int simulate_other_gemsdef(List gems_params, double score, std::string age_group, std::string country);
double assign_shig_ct(DataFrame data, int vax_status, std::string age_group, std::string country, std::string type, std::string severity);
double assign_other_ct(DataFrame data, std::string age_group, std::string country, int diarrhea);
int shigella_det(DataFrame data, int vax_status, std::string age_group, std::string country, int prev_diarrhea);
int other_det(DataFrame data, std::string age_group, std::string country);

// ---------------------------------------------------------------
// Determine whether diarrhea occurs in a given month
// [[Rcpp::export]]
int diarrhea_event(double lambda) {
  if (R::rexp(1 / lambda) <= 1) {
    return 1;
  } else {
    return 0;
  }
}

// ---------------------------------------------------------------
// Pull incidence rate lambdas for shigella and other diarrhea
// [[Rcpp::export]]
NumericVector diarrhea_lambda(DataFrame data, int vax_status, std::string age_group, std::string country) {
  CharacterVector country_ids = data["country_id"];
  CharacterVector agegrps     = data["agegrp"];
  NumericVector ir_shigella     = data["IR_shigella"];
  NumericVector ir_other        = data["IR_other"];
  NumericVector vax_ir_shigella = data["vax_IR_shigella"];

  for (int i = 0; i < country_ids.size(); i++) {
    if (as<std::string>(country_ids[i]) == country &&
        as<std::string>(agegrps[i])     == age_group) {
      double ir_shig = (vax_status == 1) ? vax_ir_shigella[i] : ir_shigella[i];
      return NumericVector::create(Named("ir_shigella") = ir_shig,
                                   Named("ir_other")    = ir_other[i]);
    }
  }
  return NumericVector::create(Named("ir_shigella") = NA_REAL,
                               Named("ir_other")    = NA_REAL);
}

// ---------------------------------------------------------------
// Simulate a severity score from the observed mean/SD table.
// Vaccinated children use vax_mean_score; unvaccinated use mean_score.
// Score is rounded and clamped to [1, 12].
// [[Rcpp::export]]
double simulate_score(DataFrame score_params, int vax_status,
                      std::string age_group, std::string country) {
  CharacterVector country_ids  = score_params["country_id"];
  CharacterVector agegrps      = score_params["agegrp"];
  NumericVector mean_score     = score_params["mean_score"];
  NumericVector sd_score       = score_params["sd_score"];
  NumericVector vax_mean_score = score_params["vax_mean_score"];

  for (int i = 0; i < country_ids.size(); i++) {
    if (as<std::string>(country_ids[i]) == country &&
        as<std::string>(agegrps[i])     == age_group) {
      double mu = (vax_status == 1) ? vax_mean_score[i] : mean_score[i];
      double s  = sd_score[i];
      double raw = R::rnorm(mu, s);
      return std::round(std::min(std::max(raw, 1.0), 12.0));
    }
  }
  return NA_REAL;
}

// ---------------------------------------------------------------
// Helper: build the log-odds for gemsdef or culture from GLM coefs.
// Coef vector order (matching R glm dummy coding):
//   [0] Intercept
//   [1] agegrp=18-24 months   (ref = 12-17 months)
//   [2] country_id=IN         (ref = BG)
//   [3] country_id=PE
//   [4] country_id=PK
// For gemsdef model an additional term:
//   [5] score
// For culture model an additional term:
//   [5] gemsdef
// ---------------------------------------------------------------
double logodds_from_coefs(NumericVector coefs,
                          std::string age_group,
                          std::string country,
                          double extra_predictor) {
  double lp = coefs[0]; // intercept

  // age group dummy (ref = 12-17 months)
  if (age_group == "18-24 months") lp += coefs[1];

  // country dummies (ref = BG)
  if      (country == "IN") lp += coefs[2];
  else if (country == "PE") lp += coefs[3];
  else if (country == "PK") lp += coefs[4];

  // continuous predictor (score for gemsdef model; gemsdef for culture model)
  lp += coefs[5] * extra_predictor;

  return lp;
}

// ---------------------------------------------------------------
// Simulate gemsdef (GEMS-defining case) from logistic regression.
// gems_params is a named list with element "coefs" (NumericVector).
// [[Rcpp::export]]
int simulate_gemsdef(List gems_params, double score,
                     std::string age_group, std::string country) {
  NumericVector coefs = gems_params["coefs"];
  double lp = logodds_from_coefs(coefs, age_group, country, score);
  double p  = 1.0 / (1.0 + std::exp(-lp));
  return static_cast<int>(R::rbinom(1, p));
}

// ---------------------------------------------------------------
// Simulate culture positive (shigella_micro) from logistic regression.
// culture_params is a named list with element "coefs" (NumericVector).
// [[Rcpp::export]]
int simulate_culture(List culture_params, int gemsdef,
                     std::string age_group, std::string country) {
  NumericVector coefs = culture_params["coefs"];
  double lp = logodds_from_coefs(coefs, age_group, country,
                                 static_cast<double>(gemsdef));
  double p  = 1.0 / (1.0 + std::exp(-lp));
  return static_cast<int>(R::rbinom(1, p));
}

// ---------------------------------------------------------------
// Simulate other-diarrhea score (no vax effect)
// [[Rcpp::export]]
double simulate_other_score(DataFrame score_params,
                            std::string age_group, std::string country) {
  CharacterVector country_ids = score_params["country_id"];
  CharacterVector agegrps     = score_params["agegrp"];
  NumericVector mean_score    = score_params["mean_score"];
  NumericVector sd_score      = score_params["sd_score"];

  for (int i = 0; i < country_ids.size(); i++) {
    if (as<std::string>(country_ids[i]) == country &&
        as<std::string>(agegrps[i])     == age_group) {
      double raw = R::rnorm(mean_score[i], sd_score[i]);
      return std::round(std::min(std::max(raw, 1.0), 12.0));
    }
  }
  return NA_REAL;
}

// ---------------------------------------------------------------
// Simulate other-diarrhea gemsdef (no vax effect)
// [[Rcpp::export]]
int simulate_other_gemsdef(List gems_params, double score,
                           std::string age_group, std::string country) {
  NumericVector coefs = gems_params["coefs"];
  double lp = logodds_from_coefs(coefs, age_group, country, score);
  double p  = 1.0 / (1.0 + std::exp(-lp));
  return static_cast<int>(R::rbinom(1, p));
}

// ---------------------------------------------------------------
// Assign Ct value to a shigella infection
// [[Rcpp::export]]
double assign_shig_ct(DataFrame data, int vax_status,
                      std::string age_group, std::string country,
                      std::string type, std::string severity) {
  CharacterVector country_ids    = data["country_id"];
  CharacterVector agegrps        = data["agegrp"];
  CharacterVector shigella_types = data["shigella_type"];
  CharacterVector severities     = data["severity"];
  NumericVector mean_ct          = data["mean_ct"];
  NumericVector sd_ct            = data["sd_ct"];
  NumericVector vax_mean_ct      = data["vax_mean_ct"];

  for (int i = 0; i < country_ids.size(); i++) {
    if (as<std::string>(country_ids[i])    == country    &&
        as<std::string>(agegrps[i])        == age_group  &&
        as<std::string>(shigella_types[i]) == type       &&
        as<std::string>(severities[i])     == severity) {
      double mu = (vax_status == 1) ? vax_mean_ct[i] : mean_ct[i];
      return std::max(1.0, std::min(R::rnorm(mu, sd_ct[i]), 34.999));
    }
  }
  return NA_REAL;
}

// ---------------------------------------------------------------
// Assign Ct value to other pathogen infection
// [[Rcpp::export]]
double assign_other_ct(DataFrame data, std::string age_group,
                       std::string country, int diarrhea) {
  CharacterVector country_ids  = data["country_id"];
  CharacterVector agegrps      = data["agegrp"];
  IntegerVector diarrhea_vec   = data["diarrhea"];
  NumericVector mean_ct        = data["mean_ct"];
  NumericVector sd_ct          = data["sd_ct"];

  for (int i = 0; i < country_ids.size(); i++) {
    if (as<std::string>(country_ids[i]) == country     &&
        as<std::string>(agegrps[i])     == age_group   &&
        diarrhea_vec[i]                 == diarrhea) {
      return std::max(1.0, std::min(R::rnorm(mean_ct[i], sd_ct[i]), 34.999));
    }
  }
  return NA_REAL;
}

// ---------------------------------------------------------------
// Probability of detecting subclinical shigella
// [[Rcpp::export]]
int shigella_det(DataFrame data, int vax_status, std::string age_group,
                 std::string country, int prev_diarrhea) {
  CharacterVector country_ids    = data["country_id"];
  CharacterVector agegrps        = data["agegrp"];
  IntegerVector prev_diarrhea_v  = data["prev.diarrhea"];
  NumericVector vax_pred_prob    = data["vax_predicted_prob"];
  NumericVector pred_prob        = data["predicted_prob"];

  for (int i = 0; i < country_ids.size(); i++) {
    if (as<std::string>(country_ids[i]) == country    &&
        as<std::string>(agegrps[i])     == age_group  &&
        prev_diarrhea_v[i]              == prev_diarrhea) {
      double prob = (vax_status == 1) ? vax_pred_prob[i] : pred_prob[i];
      if (NumericVector::is_na(prob) || prob < 0 || prob > 1) return NA_INTEGER;
      return static_cast<int>(R::rbinom(1, prob));
    }
  }
  return NA_INTEGER;
}

// ---------------------------------------------------------------
// Probability of detecting other subclinical pathogen
// [[Rcpp::export]]
int other_det(DataFrame data, std::string age_group, std::string country) {
  CharacterVector country_ids = data["country_id"];
  CharacterVector agegrps     = data["agegrp"];
  NumericVector pred_prob     = data["predicted_prob"];

  for (int i = 0; i < country_ids.size(); i++) {
    if (as<std::string>(country_ids[i]) == country   &&
        as<std::string>(agegrps[i])     == age_group) {
      double prob = pred_prob[i];
      if (NumericVector::is_na(prob)) return NA_INTEGER;
      return static_cast<int>(R::rbinom(1, prob));
    }
  }
  return NA_INTEGER;
}

// ---------------------------------------------------------------
// Main simulation function
//
// sev_params       : R list with $score_params (DataFrame), $gems_params (list),
//                    $culture_params (list)
// other_sev_params : R list with $score_params (DataFrame), $gems_params (list)
// [[Rcpp::export]]
DataFrame simulate_trial(int n_children, int n_months, CharacterVector countries,
                         DataFrame diarrhea_ir,
                         DataFrame shigella_sub,
                         DataFrame other_sub,
                         List sev_params,
                         List other_sev_params,
                         DataFrame shigella_ct,
                         DataFrame other_ct) {

  // Unpack severity parameter objects
  DataFrame shig_score_params  = as<DataFrame>(sev_params["score_params"]);
  List      gems_params        = as<List>(sev_params["gems_params"]);
  List      culture_params     = as<List>(sev_params["culture_params"]);

  DataFrame other_score_params = as<DataFrame>(other_sev_params["score_params"]);
  List      other_gems_params  = as<List>(other_sev_params["gems_params"]);

  int n_rows = n_children * n_months * countries.size();

  // Output columns
  CharacterVector country_id(n_rows);
  IntegerVector   child(n_rows);
  IntegerVector   month(n_rows);
  CharacterVector agegrp(n_rows);
  IntegerVector   vax(n_rows);
  IntegerVector   shigella_diarrhea(n_rows);
  IntegerVector   other_diarrhea(n_rows);
  IntegerVector   shigella_score(n_rows);
  IntegerVector   shigella_gemsmsd(n_rows);
  IntegerVector   shigella_culture(n_rows);     // NEW
  CharacterVector shigella_any_severity(n_rows);
  IntegerVector   other_score(n_rows);
  IntegerVector   other_gemsmsd(n_rows);
  CharacterVector other_any_severity(n_rows);
  IntegerVector   shigella_subclin(n_rows);
  DoubleVector    shig_ct(n_rows);
  IntegerVector   other_inf(n_rows);
  DoubleVector    oth_ct(n_rows);

  int index = 0;

  for (int c = 0; c < countries.size(); c++) {
    std::string country = as<std::string>(countries[c]);

    for (int ch = 1; ch <= n_children; ch++) {
      int vax_status = R::rbinom(1, 0.5);

      for (int m = 1; m <= n_months; m++) {

        if (index >= n_rows)
          Rcpp::stop("Index out of bounds: " + std::to_string(index));

        country_id[index] = country;
        child[index]      = ch;
        month[index]      = m;
        agegrp[index]     = (m <= 6) ? "12-17 months" : "18-24 months";
        vax[index]        = vax_status;

        std::string ag = as<std::string>(agegrp[index]);

        // --- Diarrhea events ---
        NumericVector lambdas    = diarrhea_lambda(diarrhea_ir, vax_status, ag, country);
        shigella_diarrhea[index] = diarrhea_event(lambdas[0]);
        other_diarrhea[index]    = diarrhea_event(lambdas[1]);

        // --- Shigella severity chain: score -> gemsdef -> culture ---
        if (shigella_diarrhea[index] == 1) {
          double s_score = simulate_score(shig_score_params, vax_status, ag, country);
          shigella_score[index]   = static_cast<int>(s_score);

          int s_gems = simulate_gemsdef(gems_params, s_score, ag, country);
          shigella_gemsmsd[index] = s_gems;

          int s_culture = simulate_culture(culture_params, s_gems, ag, country);
          shigella_culture[index] = s_culture;

          shigella_any_severity[index] =
            (s_score >= 6 || s_gems == 1) ? "Severe" : "Mild";
        } else {
          shigella_score[index]        = NA_INTEGER;
          shigella_gemsmsd[index]      = NA_INTEGER;
          shigella_culture[index]      = NA_INTEGER;
          shigella_any_severity[index] = NA_STRING;
        }

        // --- Other diarrhea severity: score -> gemsdef (no culture) ---
        if (other_diarrhea[index] == 1) {
          double o_score = simulate_other_score(other_score_params, ag, country);
          other_score[index]   = static_cast<int>(o_score);

          int o_gems = simulate_other_gemsdef(other_gems_params, o_score, ag, country);
          other_gemsmsd[index] = o_gems;

          other_any_severity[index] =
            (o_score >= 6 || o_gems == 1) ? "Severe" : "Mild";
        } else {
          other_score[index]        = NA_INTEGER;
          other_gemsmsd[index]      = NA_INTEGER;
          other_any_severity[index] = NA_STRING;
        }

        // --- Subclinical shigella detection ---
        int prev_diarrhea = 0;
        if (m > 1 && !IntegerVector::is_na(shigella_diarrhea[index - 1]) &&
            shigella_diarrhea[index - 1] == 1) {
          prev_diarrhea = 1;
        }
        int detected = shigella_det(shigella_sub, vax_status, ag, country, prev_diarrhea);
        shigella_subclin[index] = IntegerVector::is_na(detected) ? 0 : detected;

        // --- Shigella Ct ---
        shig_ct[index] = NA_REAL;
        if (shigella_diarrhea[index] == 1 &&
            !CharacterVector::is_na(shigella_any_severity[index])) {
          shig_ct[index] = assign_shig_ct(
            shigella_ct, vax_status, ag, country,
            "Diarrhea", as<std::string>(shigella_any_severity[index]));
        } else if (!IntegerVector::is_na(shigella_subclin[index]) &&
                   shigella_subclin[index] == 1) {
          shig_ct[index] = assign_shig_ct(
            shigella_ct, vax_status, ag, country,
            "Subclinical", "Subclinical");
        }

        // --- Other pathogen detection and Ct ---
        other_inf[index] = other_det(other_sub, ag, country);
        oth_ct[index]    = NA_REAL;
        if (!IntegerVector::is_na(other_inf[index]) && other_inf[index] == 1 &&
            !IntegerVector::is_na(other_diarrhea[index])) {
          oth_ct[index] = assign_other_ct(other_ct, ag, country, other_diarrhea[index]);
        }

        index++;
      }
    }
  }

  return DataFrame::create(
    Named("country_id")            = country_id,
    Named("child")                 = child,
    Named("month")                 = month,
    Named("agegrp")                = agegrp,
    Named("vax")                   = vax,
    Named("shigella_diarrhea")     = shigella_diarrhea,
    Named("other_diarrhea")        = other_diarrhea,
    Named("shigella_score")        = shigella_score,
    Named("shigella_gemsmsd")      = shigella_gemsmsd,
    Named("shigella_culture")      = shigella_culture,
    Named("shigella_any_severity") = shigella_any_severity,
    Named("other_score")           = other_score,
    Named("other_gemsmsd")         = other_gemsmsd,
    Named("other_any_severity")    = other_any_severity,
    Named("shigella_sub")          = shigella_subclin,
    Named("shigella_ct")           = shig_ct,
    Named("other_inf")             = other_inf,
    Named("other_ct")              = oth_ct
  );
}