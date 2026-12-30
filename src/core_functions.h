#ifndef CORE_FUNCTIONS_H
#define CORE_FUNCTIONS_H

// What a front end calls. In R each is called by the exported function of the
// same name (r_interface.cpp), which turns R's values into those below and the
// result into R's. Nothing here names anything of R.
//
// A recipe, constants and a method's settings are RecipeValues; values of
// variables are Parameters. A result with several parts is a named list; one
// that is a number with details beside it is a list whose first entry is
// "value"; a table is a list of its columns. The definitions are in the files
// named above each group.
//
// (The functions of algorithm_interface.cpp that evaluate, check or fit are still
// to come: they take R's types themselves until then.)

#include "linear_algebra.h"
#include "ilike_header.h"
#include "recipe_value.h"
#include <functional>
#include <memory>
#include <string>
#include <vector>

namespace ilike
{

struct AdaptationRecord;

// A large array that the front end makes in its own memory, so that it is not copied:
// given the sizes and the names of the last dimension's entries, where to write it
// (stored by columns).
typedef std::function<double *(const std::vector<size_t> &sizes, const std::vector<std::string> &names)> ArrayMaker;

// recipe_utilities.cpp: a new run starts, so its notes are given again
void reset_informs();

// recipe_inspection.cpp: what a recipe holds, for the description of a run
std::vector<double> recipe_function_numbers(const RecipeValue &compiled);
std::vector<double> smc_schedule(const RecipeValue &sequences, const RecipeValue &constants);
RecipeValue ssm_time_index(const RecipeValue &model, const RecipeValue &constants);
RecipeValue generated_function_value(const RecipeValue &compiled, bool string, bool takes_parameters);
RecipeValue mfds_moments(const RecipeValue &model, const RecipeValue &constants);
RecipeValue ilike_language_lower(const std::vector<std::string> &texts, const std::vector<std::string> &file_names,
                                 const RecipeValue &constant_values);

// algorithm_interface.cpp: the runs. Values that are converted only in some runs, or
// late in one, are given by functions, so that a value of the wrong type is refused
// where it is needed and nowhere else.
RecipeValue do_importance_sampler(const RecipeValue &model, const RecipeValue &parameters,
                                  const Parameters &algorithm_parameters, size_t number_of_importance_points,
                                  bool parallel_in, size_t grain_size_in, const std::string &results_name_in,
                                  size_t seed);
// fixed_parameters: values held for the whole run
RecipeValue do_importance_sampler_with_fixed_params(const RecipeValue &model, const RecipeValue &parameters,
                                                    const Parameters &algorithm_parameters,
                                                    const std::function<Parameters()> &fixed_parameters,
                                                    size_t number_of_importance_points, bool parallel_in,
                                                    size_t grain_size_in, const std::string &results_name_in,
                                                    size_t seed);
// initial_values: one point for each chain (initial_values_given: whether there are any)
void do_mcmc(const RecipeValue &model, const RecipeValue &parameters, const Parameters &algorithm_parameters,
             bool initial_values_given, const std::function<std::vector<Parameters>()> &initial_values,
             const RecipeValue &mcmc_termination_method, const RecipeValue &mcmc_weights_method,
             size_t number_of_chains, bool parallel_in, size_t grain_size_in, const std::string &results_name_in,
             size_t seed);
// the pairs' meeting times (missing_integer for a pair stopped at the cap)
std::vector<int> do_unbiased_mcmc(const RecipeValue &model, const RecipeValue &parameters,
                                  const Parameters &algorithm_parameters, bool initial_values_given,
                                  const std::function<std::vector<Parameters>()> &initial_values,
                                  const RecipeValue &mcmc_termination_method, const RecipeValue &mcmc_weights_method,
                                  size_t number_of_pairs, size_t length, size_t lag,
                                  const std::vector<std::string> &unmoved_variables, size_t cap, bool parallel_in,
                                  size_t grain_size_in, const std::string &results_name_in, size_t seed);
// starting_values: those of the held parameters of "saem" or "pgd". continue_particles:
// the points a continued run starts from. adaptation_record: set to the populations
// that the next round of the run needs, if it recorded them: the front end owns them
// and gives them back in the recipe ("adaptation_source")
RecipeValue do_smc_mcmc_move(const RecipeValue &model, const RecipeValue &parameters,
                             const Parameters &algorithm_parameters, size_t number_of_particles,
                             const RecipeValue &mcmc_termination_method, const RecipeValue &mcmc_weights_method,
                             const RecipeValue &smc_sequencer_method, const RecipeValue &adaptive_target_method,
                             const RecipeValue &smc_termination_method, size_t smc_iterations_to_store,
                             bool write_to_file_at_each_iteration, bool parallel_in, size_t grain_size_in,
                             const std::string &results_name_in, size_t seed,
                             const std::function<Parameters(const std::string &)> &starting_values,
                             const std::function<std::vector<Parameters>()> &continue_particles,
                             std::unique_ptr<AdaptationRecord> &adaptation_record);
RecipeValue do_smc_marginal(const RecipeValue &model, const RecipeValue &parameters,
                            const Parameters &algorithm_parameters, size_t number_of_particles,
                            const RecipeValue &smc_sequencer_method, const RecipeValue &adaptive_target_method,
                            const RecipeValue &smc_termination_method, size_t smc_iterations_to_store,
                            bool write_to_file_at_each_iteration, const std::string &results_name_in, size_t seed,
                            const std::string &weighting, const RecipeValue &mcmc_termination_method,
                            const RecipeValue &mcmc_weights_method);
// ("nodes" is a table; so are "components" and "models" in the results above)
RecipeValue do_dc_smc(const RecipeValue &model, const RecipeValue &parameters, const Parameters &algorithm_parameters,
                      size_t number_of_particles, const RecipeValue &mcmc_termination_method,
                      const RecipeValue &mcmc_weights_method, const RecipeValue &smc_sequencer_method,
                      const RecipeValue &adaptive_target_method, size_t smc_iterations_to_store, bool parallel_in,
                      size_t grain_size_in, const std::string &results_name_in, size_t seed);
// the tree alone, as a table
RecipeValue do_dc_tree(const RecipeValue &model, const RecipeValue &parameters, size_t seed);
RecipeValue do_dc_tree_given(const RecipeValue &model, const RecipeValue &parameters, const Parameters &given,
                             size_t seed);
double do_enki(const RecipeValue &model, const RecipeValue &parameters, const Parameters &algorithm_parameters,
               size_t number_of_ensemble_members, const RecipeValue &mcmc_termination_method,
               const RecipeValue &mcmc_weights_method, const RecipeValue &enk_sequencer_method,
               const RecipeValue &adaptive_target_method, const RecipeValue &enk_termination_method,
               size_t enk_iterations_to_store, bool write_to_file_at_each_iteration, bool parallel_in,
               size_t grain_size_in, const std::string &results_name_in, size_t seed);
void do_enkmfds(const RecipeValue &model, const RecipeValue &parameters, size_t number_of_ensemble_members,
                size_t number_of_iterations, double delta_t, size_t iterations_to_store,
                const std::string &results_name_in, size_t seed, bool parallel_in, size_t grain_size_in,
                const std::string &noise, double tolerance, bool tolerance_given);
double do_kalman_filter(const RecipeValue &model, const RecipeValue &parameters, const Parameters &algorithm_parameters,
                        size_t kf_iterations_to_store, bool write_to_file_at_each_iteration,
                        const std::string &results_name_in, double steady_state);
// smoothed_members: makes the array of the smoothed members, called only if they are kept
double do_ensemble_kalman_filter(const RecipeValue &model, const RecipeValue &parameters,
                                 const Parameters &algorithm_parameters, size_t number_of_ensemble_members,
                                 size_t enk_iterations_to_store, bool write_to_file_at_each_iteration, bool parallel_in,
                                 size_t grain_size_in, const std::string &results_name_in, size_t seed,
                                 const ArrayMaker &smoothed_members);
RecipeValue do_particle_filter(const RecipeValue &model, const RecipeValue &parameters,
                               const Parameters &algorithm_parameters, size_t number_of_particles,
                               size_t smc_iterations_to_store, bool write_to_file_at_each_iteration, bool parallel_in,
                               size_t grain_size_in, const std::string &results_name_in, size_t seed);
// for the tests: numbers_given, how many A, b and c there are; policy_step gives time k's
double do_particle_filter_with_policy(const RecipeValue &model, const RecipeValue &parameters,
                                      const Parameters &algorithm_parameters, size_t number_of_particles,
                                      const std::vector<size_t> &numbers_given,
                                      const std::function<void(size_t, arma::mat &, arma::colvec &, double &)> &policy_step,
                                      size_t seed);

// mfds_groups.cpp: the two stages of MFDS for a hierarchical model
// working: each variable's mean and sd. start: gives the starting values, and is
// called only in the runs that need them (start_given: whether there are any)
RecipeValue do_mfds_groups(const RecipeValue &model, const RecipeValue &constants, size_t number_of_ensemble_members,
                           size_t number_of_iterations, double delta_t, double tolerance, size_t points, double df,
                           double prior_weight, const RecipeValue &working, bool start_given,
                           const std::function<Parameters()> &start, size_t seed);
EvaluateLogLikelihoodPtr do_mfds_groups_target();
EvaluateGradientLogLikelihoodPtr do_mfds_groups_target_gradient(); // (NULL if there is none)
arma::colvec do_mfds_groups_gradient_at(const Parameters &phi);
arma::colvec do_mfds_groups_log_target(const std::vector<std::string> &names, const arma::mat &phi);
RecipeValue do_mfds_groups_start(const RecipeValue &model, const RecipeValue &constants, size_t n, size_t seed);
RecipeValue do_mfds_groups_theta(const std::vector<std::string> &names, const arma::mat &phi, size_t seed);

// for the tests: covariance_tools.cpp, path_graph.cpp, sample_store_check.cpp
RecipeValue covariance_tools_check(const arma::mat &points, const arma::colvec &weights, int block_size);
RecipeValue path_tree_check(const arma::mat &nodes, const arma::rowvec &root, const arma::mat &V, size_t neighbours,
                            const arma::mat &queries);
RecipeValue sample_store_check();

}

#endif
