// The functions that the package's R code calls. Each turns R's values into
// the engine's, calls the engine's function of the same name (core_functions.h)
// or one of its own headers, and turns what comes back into R's: nothing else
// is done here, so that another language needs only this file written again.
// (The functions that run an algorithm are still in algorithm_interface.cpp.)

#include <RcppArmadillo.h>
#include "builtin_registry.h"
#include "core_functions.h"
#include "gaussian_mcmc_adaptor.h"
#include "ilike_language.h"
#include "ilike_spectral.h"
#include "pareto_smoothing.h"
#include "recipe_from_r.h"
#include "utils.h"

using ilike::recipe_from_R;
using ilike::recipe_to_R;
using ilike::RecipeValue;

// ---- before a run

// [[Rcpp::export]]
void reset_informs()
{
  ilike::reset_informs();
}

// [[Rcpp::export]]
size_t ilike_rdtsc()
{
  return ilike::rdtsc();
}

// ---- the language and the built-in functions

// The syntax tree of a file in the ilike language (dev/ilike-language.md,
// I3a), for inspection and tests: as an R list, or as JSON.
// [[Rcpp::export]]
SEXP ilike_language_syntax_tree(const std::string &text, const std::string &file_name, bool json)
{
  const RecipeValue tree = ilike::parse_ilike_language(text, file_name);
  return json ? Rcpp::wrap(tree.to_json()) : recipe_to_R(tree);
}

// [[Rcpp::export]]
bool is_ilike_language_text(const std::string &text)
{
  return ilike::is_ilike_language(text);
}

// [[Rcpp::export]]
SEXP ilike_language_lower(const std::vector<std::string> &texts, const std::vector<std::string> &file_names,
                          SEXP constant_values = R_NilValue)
{
  return recipe_to_R(ilike::ilike_language_lower(texts, file_names, recipe_from_R(constant_values)));
}

// [[Rcpp::export]]
std::string ilike_find_cpp_function_signature(const std::string &code, const std::string &name)
{
  return ilike::find_cpp_function_signature(code, name);
}

// The registry of built-ins (dev/plan.md 3.14, I2), for builtin_table().
// [[Rcpp::export]]
SEXP builtin_registry_table()
{
  return recipe_to_R(ilike::builtin_table());
}

// ---- what a recipe holds, for write_algorithm() and the tests

// [[Rcpp::export]]
std::string recipe_json(SEXP recipe)
{
  return ilike::value_from_R(recipe).to_json();
}

// A call to a built-in with its arguments bound.
// [[Rcpp::export]]
SEXP bound_builtin_call(SEXP node, const std::string &role, SEXP constants, const std::string &proposal_type, bool barker)
{
  return recipe_to_R(ilike::bound_builtin(recipe_from_R(node), role, recipe_from_R(constants), proposal_type, barker));
}

// [[Rcpp::export]]
Rcpp::NumericVector recipe_function_numbers(SEXP compiled)
{
  return Rcpp::wrap(ilike::recipe_function_numbers(recipe_from_R(compiled)));
}

// [[Rcpp::export]]
Rcpp::NumericVector smc_schedule(SEXP sequences, SEXP constants)
{
  return Rcpp::wrap(ilike::smc_schedule(recipe_from_R(sequences), recipe_from_R(constants)));
}

// [[Rcpp::export]]
Rcpp::List ssm_time_index(SEXP recipe, SEXP constants)
{
  return recipe_to_R(ilike::ssm_time_index(recipe_from_R(recipe), recipe_from_R(constants)));
}

// [[Rcpp::export]]
SEXP generated_function_value(SEXP f, bool string, bool takes_parameters)
{
  return recipe_to_R(ilike::generated_function_value(recipe_from_R(f), string, takes_parameters));
}

// [[Rcpp::export]]
Rcpp::List mfds_moments(SEXP recipe, SEXP constants)
{
  return recipe_to_R(ilike::mfds_moments(recipe_from_R(recipe), recipe_from_R(constants)));
}

// The target acceptance rate of a mirror proposal in d dimensions, unless given.
// [[Rcpp::export]]
double mirror_default_target(int d)
{
  return ilike::mirror_default_target_acceptance(size_t(d));
}

// ---- MFDS for a hierarchical model (mfds_groups.cpp)

// working: a named list, each variable's mean and sd. start: a named list of
// starting values, converted only in the runs that read them, so that a value
// of the wrong type is refused in those runs only.
// [[Rcpp::export]]
Rcpp::List do_mfds_groups(const Rcpp::List &model_R, const Rcpp::List &parameters_R, size_t number_of_ensemble_members,
                          size_t number_of_iterations, double delta_t, double tolerance, size_t points, double df,
                          double prior_weight, const Rcpp::List &working, const Rcpp::List &start, size_t seed)
{
  RecipeValue working_values = RecipeValue::list();
  if (working.size() > 0)
  {
    const std::vector<std::string> names = Rcpp::as<std::vector<std::string>>(working.names());
    for (size_t w = 0; w < names.size(); ++w)
      working_values.push_back(Rcpp::as<std::vector<double>>(working[w]), names[w]);
  }
  return recipe_to_R(ilike::do_mfds_groups(recipe_from_R(model_R), recipe_from_R(parameters_R), number_of_ensemble_members,
                                           number_of_iterations, delta_t, tolerance, points, df, prior_weight, working_values,
                                           start.size() > 0, [&]() { return ilike::list_to_parameters(start); }, seed));
}

// The log target of the second stage, as a likelihood function of a recipe.
// [[Rcpp::export]]
SEXP do_mfds_groups_target()
{
  return Rcpp::XPtr<ilike::EvaluateLogLikelihoodPtr>(new ilike::EvaluateLogLikelihoodPtr(ilike::do_mfds_groups_target()));
}

// And its gradient (NULL when a prior's term has none).
// [[Rcpp::export]]
SEXP do_mfds_groups_target_gradient()
{
  const ilike::EvaluateGradientLogLikelihoodPtr gradient = ilike::do_mfds_groups_target_gradient();
  if (gradient == NULL)
    return R_NilValue;
  return Rcpp::XPtr<ilike::EvaluateGradientLogLikelihoodPtr>(new ilike::EvaluateGradientLogLikelihoodPtr(gradient));
}

// [[Rcpp::export]]
arma::colvec do_mfds_groups_gradient_at(const Rcpp::List &phi)
{
  return ilike::do_mfds_groups_gradient_at(ilike::list_to_parameters(phi));
}

// [[Rcpp::export]]
arma::colvec do_mfds_groups_log_target(const std::vector<std::string> &names, const arma::mat &phi)
{
  return ilike::do_mfds_groups_log_target(names, phi);
}

// [[Rcpp::export]]
Rcpp::List do_mfds_groups_start(const Rcpp::List &model_R, const Rcpp::List &parameters_R, size_t n, size_t seed)
{
  return recipe_to_R(ilike::do_mfds_groups_start(recipe_from_R(model_R), recipe_from_R(parameters_R), n, seed));
}

// [[Rcpp::export]]
Rcpp::List do_mfds_groups_theta(const std::vector<std::string> &names, const arma::mat &phi, size_t seed)
{
  return recipe_to_R(ilike::do_mfds_groups_theta(names, phi, seed));
}

// ---- helpers

// (P7) load_smc_output's ParetoK column, and the tests
// [[Rcpp::export]]
double do_pareto_k_hat(const arma::colvec &log_weights)
{
  return ilike::pareto_k_hat(log_weights);
}

// (P7 stage 3) for the tests: the smoothed log weights
// [[Rcpp::export]]
arma::colvec do_pareto_smooth_log_weights(arma::colvec log_weights)
{
  ilike::pareto_smooth_log_weights(log_weights);
  return log_weights;
}

// (P7 stage 2) for the tests: the weighted fit the target role of khat(c) uses
// [[Rcpp::export]]
double do_weighted_pareto_k_hat(const arma::colvec &log_values, const arma::colvec &log_particle_weights)
{
  return ilike::weighted_pareto_k_hat(log_values, log_particle_weights);
}

// (WH stage 3, dev/algorithms/state-space.md Q13) the spectral density of a
// sampled linear SDE for R's sde_spectrum() (the same code as the Whittle
// likelihood's, ilike_spectral.h)
// [[Rcpp::export]]
arma::colvec sampled_sde_spectrum_cpp(const arma::colvec &omega, const arma::mat &A, const arma::mat &Sigma,
                                      const arma::mat &H, const arma::mat &R, double h)
{
  return ilike::sampled_sde_spectrum(omega, A, Sigma, H, R, h);
}

// [[Rcpp::export]]
arma::cx_cube sampled_sde_spectrum_matrix_cpp(const arma::colvec &omega, const arma::mat &A, const arma::mat &Sigma,
                                              const arma::mat &H, const arma::mat &R, double h)
{
  return ilike::sampled_sde_spectrum_matrix(omega, A, Sigma, H, R, h);
}

// ---- checks for the tests

// [[Rcpp::export]]
Rcpp::List covariance_tools_check(const arma::mat &points, const arma::colvec &weights, int block_size)
{
  return recipe_to_R(ilike::covariance_tools_check(points, weights, block_size));
}

// [[Rcpp::export]]
Rcpp::List path_tree_check(const arma::mat &nodes, const arma::rowvec &root, const arma::mat &V, size_t neighbours,
                           const arma::mat &queries)
{
  return recipe_to_R(ilike::path_tree_check(nodes, root, V, neighbours, queries));
}

// [[Rcpp::export]]
Rcpp::List sample_store_check()
{
  return recipe_to_R(ilike::sample_store_check());
}
