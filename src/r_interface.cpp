// The functions that the package's R code calls. Each turns R's values into
// the engine's, calls the engine's function of the same name (core_functions.h)
// or one of its own headers, and turns what comes back into R's: nothing else
// is done here, so that another language needs only this file written again.
// (The functions that evaluate, check or fit are still in algorithm_interface.cpp.)

#include <RcppArmadillo.h>
#include "builtin_registry.h"
#include "core_functions.h"
#include "gaussian_mcmc_adaptor.h"
#include "ilike_language.h"
#include "ilike_spectral.h"
#include "pareto_smoothing.h"
#include "recipe_from_r.h"
#include "smc_mcmc_move.h"
#include "utils.h"
#include <map>
#include <memory>

using ilike::recipe_from_R;
using ilike::recipe_to_R;
using ilike::RecipeValue;
using ilike::result_to_R;
using ilike::table_to_R;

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

// ---- the runs (algorithm_interface.cpp). Each argument is converted here, in the
// order of the function's arguments, but for those that only some runs read.

// [[Rcpp::export]]
Rcpp::NumericVector do_importance_sampler(const Rcpp::List &model_R, const Rcpp::List &parameters_R,
                             const Rcpp::List &algorithm_parameter_list_R,
                             size_t number_of_importance_points,
                             bool parallel_in, size_t grain_size_in,
                             const std::string &results_name_in, size_t seed)
{
  const RecipeValue model = recipe_from_R(model_R);
  const RecipeValue parameters = recipe_from_R(parameters_R);
  const Parameters algorithm_parameters = ilike::list_to_parameters(algorithm_parameter_list_R);
  return result_to_R(ilike::do_importance_sampler(
      model, parameters, algorithm_parameters, number_of_importance_points, parallel_in, grain_size_in,
      results_name_in, seed), {"components"});
}

// [[Rcpp::export]]
Rcpp::NumericVector do_importance_sampler_with_fixed_params(
    const Rcpp::List &model_R, const Rcpp::List &parameters_R,
    const Rcpp::List &algorithm_parameter_list_R, const Rcpp::List &fixed_parameter_list,
    size_t number_of_importance_points, bool parallel_in, size_t grain_size_in,
    const std::string &results_name_in, size_t seed)
{
  const RecipeValue model = recipe_from_R(model_R);
  const RecipeValue parameters = recipe_from_R(parameters_R);
  const Parameters algorithm_parameters = ilike::list_to_parameters(algorithm_parameter_list_R);
  return result_to_R(ilike::do_importance_sampler_with_fixed_params(
      model, parameters, algorithm_parameters, [&]() { return ilike::list_to_parameters(fixed_parameter_list); },
      number_of_importance_points, parallel_in, grain_size_in, results_name_in, seed), {"components"});
}

// [[Rcpp::export]]
void do_mcmc(const Rcpp::List &model_R, const Rcpp::List &parameters_R,
             const Rcpp::List &algorithm_parameter_list_R, const Rcpp::List &initial_values,
             const Rcpp::List &mcmc_termination_method_R,
             const Rcpp::List &mcmc_weights_method_R, size_t number_of_chains,
             bool parallel_in, size_t grain_size_in,
             const std::string &results_name_in, size_t seed)
{
  const RecipeValue model = recipe_from_R(model_R);
  const RecipeValue parameters = recipe_from_R(parameters_R);
  const Parameters algorithm_parameters = ilike::list_to_parameters(algorithm_parameter_list_R);
  const RecipeValue mcmc_termination_method = recipe_from_R(mcmc_termination_method_R);
  const RecipeValue mcmc_weights_method = recipe_from_R(mcmc_weights_method_R);
  ilike::do_mcmc(
      model, parameters, algorithm_parameters, initial_values.size() > 0,
      [&]() { return ilike::make_initial_points(initial_values); }, mcmc_termination_method, mcmc_weights_method,
      number_of_chains, parallel_in, grain_size_in, results_name_in, seed);
}

// [[Rcpp::export]]
Rcpp::IntegerVector do_unbiased_mcmc(const Rcpp::List &model_R, const Rcpp::List &parameters_R,
                                     const Rcpp::List &algorithm_parameter_list_R, const Rcpp::List &initial_values,
                                     const Rcpp::List &mcmc_termination_method_R,
                                     const Rcpp::List &mcmc_weights_method_R, size_t number_of_pairs,
                                     size_t length, size_t lag,
                                     const std::vector<std::string> &unmoved_variables,
                                     size_t cap,
                                     bool parallel_in, size_t grain_size_in,
                                     const std::string &results_name_in, size_t seed)
{
  const RecipeValue model = recipe_from_R(model_R);
  const RecipeValue parameters = recipe_from_R(parameters_R);
  const Parameters algorithm_parameters = ilike::list_to_parameters(algorithm_parameter_list_R);
  const RecipeValue mcmc_termination_method = recipe_from_R(mcmc_termination_method_R);
  const RecipeValue mcmc_weights_method = recipe_from_R(mcmc_weights_method_R);
  return Rcpp::wrap(ilike::do_unbiased_mcmc(
      model, parameters, algorithm_parameters, initial_values.size() > 0,
      [&]() { return ilike::make_initial_points(initial_values); }, mcmc_termination_method, mcmc_weights_method,
      number_of_pairs, length, lag, unmoved_variables, cap, parallel_in, grain_size_in, results_name_in, seed));
}

// The populations that this run's adaptors were given are an object of the engine
// that R holds for the next round, and frees.
// [[Rcpp::export]]
Rcpp::NumericVector do_smc_mcmc_move(
    const Rcpp::List &model_R, const Rcpp::List &parameters_R,
    const Rcpp::List &algorithm_parameter_list_R, size_t number_of_particles,
    const Rcpp::List &mcmc_termination_method_R, const Rcpp::List &mcmc_weights_method_R,
    const Rcpp::List &smc_sequencer_method_R, const Rcpp::List &adaptive_target_method_R,
    const Rcpp::List &smc_termination_method_R, size_t smc_iterations_to_store,
    bool write_to_file_at_each_iteration, bool parallel_in,
    size_t grain_size_in, const std::string &results_name_in, size_t seed)
{
  const RecipeValue model = recipe_from_R(model_R);
  const RecipeValue parameters = recipe_from_R(parameters_R);
  const Parameters algorithm_parameters = ilike::list_to_parameters(algorithm_parameter_list_R);
  const RecipeValue mcmc_termination_method = recipe_from_R(mcmc_termination_method_R);
  const RecipeValue mcmc_weights_method = recipe_from_R(mcmc_weights_method_R);
  const RecipeValue smc_sequencer_method = recipe_from_R(smc_sequencer_method_R);
  const RecipeValue adaptive_target_method = recipe_from_R(adaptive_target_method_R);
  const RecipeValue smc_termination_method = recipe_from_R(smc_termination_method_R);
  std::unique_ptr<ilike::AdaptationRecord> adaptation_record;
  const RecipeValue result = ilike::do_smc_mcmc_move(
      model, parameters, algorithm_parameters, number_of_particles, mcmc_termination_method, mcmc_weights_method,
      smc_sequencer_method, adaptive_target_method, smc_termination_method, smc_iterations_to_store,
      write_to_file_at_each_iteration, parallel_in, grain_size_in, results_name_in, seed,
      [&](const std::string &kind) { return ilike::list_to_parameters(Rcpp::as<Rcpp::List>(Rcpp::as<Rcpp::List>(model_R[kind])["start"])); },
      [&]() { return ilike::make_initial_points(Rcpp::List(model_R["continue_particles"])); }, adaptation_record);
  std::map<std::string, Rcpp::RObject> made;
  if (adaptation_record)
    made["adaptation_record"] = Rcpp::XPtr<ilike::AdaptationRecord>(adaptation_record.release(), true);
  if (result.contains("restored_shifts")) // (numbers with names)
  {
    const RecipeValue &shifts = result["restored_shifts"];
    Rcpp::NumericVector numbers(shifts.size());
    for (size_t i = 0; i < shifts.size(); ++i)
      numbers[i] = shifts[i].as_double();
    numbers.attr("names") = Rcpp::wrap(shifts.names());
    made["restored_shifts"] = numbers;
  }
  return result_to_R(result, {"components", "models"}, made);
}

// [[Rcpp::export]]
Rcpp::NumericVector do_smc_marginal(
    const Rcpp::List &model_R, const Rcpp::List &parameters_R,
    const Rcpp::List &algorithm_parameter_list_R, size_t number_of_particles,
    const Rcpp::List &smc_sequencer_method_R, const Rcpp::List &adaptive_target_method_R,
    const Rcpp::List &smc_termination_method_R, size_t smc_iterations_to_store,
    bool write_to_file_at_each_iteration, const std::string &results_name_in, size_t seed,
    const std::string &weighting,
    const Rcpp::List &mcmc_termination_method_R, const Rcpp::List &mcmc_weights_method_R)
{
  const RecipeValue model = recipe_from_R(model_R);
  const RecipeValue parameters = recipe_from_R(parameters_R);
  const Parameters algorithm_parameters = ilike::list_to_parameters(algorithm_parameter_list_R);
  const RecipeValue smc_sequencer_method = recipe_from_R(smc_sequencer_method_R);
  const RecipeValue adaptive_target_method = recipe_from_R(adaptive_target_method_R);
  const RecipeValue smc_termination_method = recipe_from_R(smc_termination_method_R);
  const RecipeValue mcmc_termination_method = recipe_from_R(mcmc_termination_method_R);
  const RecipeValue mcmc_weights_method = recipe_from_R(mcmc_weights_method_R);
  return result_to_R(ilike::do_smc_marginal(
      model, parameters, algorithm_parameters, number_of_particles, smc_sequencer_method, adaptive_target_method,
      smc_termination_method, smc_iterations_to_store, write_to_file_at_each_iteration, results_name_in, seed,
      weighting, mcmc_termination_method, mcmc_weights_method), {"components"});
}

// [[Rcpp::export]]
Rcpp::NumericVector do_dc_smc(
    const Rcpp::List &model_R, const Rcpp::List &parameters_R,
    const Rcpp::List &algorithm_parameter_list_R, size_t number_of_particles,
    const Rcpp::List &mcmc_termination_method_R, const Rcpp::List &mcmc_weights_method_R,
    const Rcpp::List &smc_sequencer_method_R, const Rcpp::List &adaptive_target_method_R,
    size_t smc_iterations_to_store, bool parallel_in, size_t grain_size_in,
    const std::string &results_name_in, size_t seed)
{
  const RecipeValue model = recipe_from_R(model_R);
  const RecipeValue parameters = recipe_from_R(parameters_R);
  const Parameters algorithm_parameters = ilike::list_to_parameters(algorithm_parameter_list_R);
  const RecipeValue mcmc_termination_method = recipe_from_R(mcmc_termination_method_R);
  const RecipeValue mcmc_weights_method = recipe_from_R(mcmc_weights_method_R);
  const RecipeValue smc_sequencer_method = recipe_from_R(smc_sequencer_method_R);
  const RecipeValue adaptive_target_method = recipe_from_R(adaptive_target_method_R);
  return result_to_R(ilike::do_dc_smc(
      model, parameters, algorithm_parameters, number_of_particles, mcmc_termination_method, mcmc_weights_method,
      smc_sequencer_method, adaptive_target_method, smc_iterations_to_store, parallel_in, grain_size_in,
      results_name_in, seed), {"nodes"});
}

// [[Rcpp::export]]
Rcpp::DataFrame do_dc_tree(const Rcpp::List &model_R, const Rcpp::List &parameters_R, size_t seed)
{
  const RecipeValue model = recipe_from_R(model_R);
  const RecipeValue parameters = recipe_from_R(parameters_R);
  return table_to_R(ilike::do_dc_tree(model, parameters, seed));
}

// [[Rcpp::export]]
Rcpp::DataFrame do_dc_tree_given(const Rcpp::List &model_R, const Rcpp::List &parameters_R, const Rcpp::List &given_R, size_t seed)
{
  const RecipeValue model = recipe_from_R(model_R);
  const RecipeValue parameters = recipe_from_R(parameters_R);
  const Parameters given = ilike::list_to_parameters(given_R);
  return table_to_R(ilike::do_dc_tree_given(model, parameters, given, seed));
}

// [[Rcpp::export]]
double
do_enki(const Rcpp::List &model_R, const Rcpp::List &parameters_R,
        const Rcpp::List &algorithm_parameter_list_R, size_t number_of_ensemble_members,
        const Rcpp::List &mcmc_termination_method_R, const Rcpp::List &mcmc_weights_method_R,
        const Rcpp::List &enk_sequencer_method_R, const Rcpp::List &adaptive_target_method_R,
        const Rcpp::List &enk_termination_method_R, size_t enk_iterations_to_store,
        bool write_to_file_at_each_iteration, bool parallel_in,
        size_t grain_size_in, const std::string &results_name_in, size_t seed)
{
  const RecipeValue model = recipe_from_R(model_R);
  const RecipeValue parameters = recipe_from_R(parameters_R);
  const Parameters algorithm_parameters = ilike::list_to_parameters(algorithm_parameter_list_R);
  const RecipeValue mcmc_termination_method = recipe_from_R(mcmc_termination_method_R);
  const RecipeValue mcmc_weights_method = recipe_from_R(mcmc_weights_method_R);
  const RecipeValue enk_sequencer_method = recipe_from_R(enk_sequencer_method_R);
  const RecipeValue adaptive_target_method = recipe_from_R(adaptive_target_method_R);
  const RecipeValue enk_termination_method = recipe_from_R(enk_termination_method_R);
  return ilike::do_enki(
      model, parameters, algorithm_parameters, number_of_ensemble_members, mcmc_termination_method,
      mcmc_weights_method, enk_sequencer_method, adaptive_target_method, enk_termination_method,
      enk_iterations_to_store, write_to_file_at_each_iteration, parallel_in, grain_size_in, results_name_in, seed);
}

// [[Rcpp::export]]
void do_enkmfds(const Rcpp::List &model_R, const Rcpp::List &parameters_R,
                size_t number_of_ensemble_members, size_t number_of_iterations,
                double delta_t, size_t iterations_to_store,
                const std::string &results_name_in, size_t seed,
                bool parallel_in, size_t grain_size_in,
                const std::string &noise, double tolerance, bool tolerance_given)
{
  const RecipeValue model = recipe_from_R(model_R);
  const RecipeValue parameters = recipe_from_R(parameters_R);
  ilike::do_enkmfds(
      model, parameters, number_of_ensemble_members, number_of_iterations, delta_t, iterations_to_store,
      results_name_in, seed, parallel_in, grain_size_in, noise, tolerance, tolerance_given);
}

// [[Rcpp::export]]
double do_kalman_filter(const Rcpp::List &model_R, const Rcpp::List &parameters_R,
                        const Rcpp::List &algorithm_parameter_list_R,
                        size_t kf_iterations_to_store,
                        bool write_to_file_at_each_iteration,
                        const std::string &results_name_in,
                        double steady_state)
{
  const RecipeValue model = recipe_from_R(model_R);
  const RecipeValue parameters = recipe_from_R(parameters_R);
  const Parameters algorithm_parameters = ilike::list_to_parameters(algorithm_parameter_list_R);
  return ilike::do_kalman_filter(
      model, parameters, algorithm_parameters, kf_iterations_to_store, write_to_file_at_each_iteration,
      results_name_in, steady_state);
}

// The smoothed members are written straight into R's memory.
// [[Rcpp::export]]
Rcpp::NumericVector do_ensemble_kalman_filter(const Rcpp::List &model_R, const Rcpp::List &parameters_R,
                                 const Rcpp::List &algorithm_parameter_list_R,
                                 size_t number_of_ensemble_members,
                                 size_t enk_iterations_to_store,
                                 bool write_to_file_at_each_iteration,
                                 bool parallel_in, size_t grain_size_in,
                                 const std::string &results_name_in, size_t seed)
{
  const RecipeValue model = recipe_from_R(model_R);
  const RecipeValue parameters = recipe_from_R(parameters_R);
  const Parameters algorithm_parameters = ilike::list_to_parameters(algorithm_parameter_list_R);
  Rcpp::RObject smoothed;
  Rcpp::NumericVector result = Rcpp::NumericVector::create(ilike::do_ensemble_kalman_filter(
      model, parameters, algorithm_parameters, number_of_ensemble_members, enk_iterations_to_store,
      write_to_file_at_each_iteration, parallel_in, grain_size_in, results_name_in, seed,
      [&](const std::vector<size_t> &sizes, const std::vector<std::string> &names) {
        Rcpp::NumericVector members(sizes[0]*sizes[1]*sizes[2]);
        smoothed = members;
        members.attr("dim") = Rcpp::IntegerVector::create(int(sizes[0]), int(sizes[1]), int(sizes[2]));
        members.attr("dimnames") = Rcpp::List::create(R_NilValue, R_NilValue, Rcpp::wrap(names));
        return members.begin();
      }));
  if (!smoothed.isNULL())
    result.attr("smoothed") = smoothed;
  return result;
}

// [[Rcpp::export]]
Rcpp::NumericVector do_particle_filter(const Rcpp::List &model_R, const Rcpp::List &parameters_R,
                          const Rcpp::List &algorithm_parameter_list_R,
                          size_t number_of_particles,
                          size_t smc_iterations_to_store,
                          bool write_to_file_at_each_iteration,
                          bool parallel_in, size_t grain_size_in,
                          const std::string &results_name_in, size_t seed)
{
  const RecipeValue model = recipe_from_R(model_R);
  const RecipeValue parameters = recipe_from_R(parameters_R);
  const Parameters algorithm_parameters = ilike::list_to_parameters(algorithm_parameter_list_R);
  return result_to_R(ilike::do_particle_filter(
      model, parameters, algorithm_parameters, number_of_particles, smc_iterations_to_store,
      write_to_file_at_each_iteration, parallel_in, grain_size_in, results_name_in, seed));
}

// [[Rcpp::export]]
double do_particle_filter_with_policy(const Rcpp::List &model_R, const Rcpp::List &parameters_R,
                                      const Rcpp::List &algorithm_parameter_list_R,
                                      size_t number_of_particles,
                                      const Rcpp::List &A_R, const Rcpp::List &b_R,
                                      const Rcpp::NumericVector &c_R,
                                      size_t seed)
{
  const RecipeValue model = recipe_from_R(model_R);
  const RecipeValue parameters = recipe_from_R(parameters_R);
  const Parameters algorithm_parameters = ilike::list_to_parameters(algorithm_parameter_list_R);
  return ilike::do_particle_filter_with_policy(
      model, parameters, algorithm_parameters, number_of_particles,
      {size_t(A_R.size()), size_t(b_R.size()), size_t(c_R.size())},
      [&](size_t k, arma::mat &A, arma::colvec &b, double &c) {
        A = Rcpp::as<arma::mat>(A_R[k]);
        b = Rcpp::as<arma::colvec>(b_R[k]);
        c = c_R[k];
      }, seed);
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
