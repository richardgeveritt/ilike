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
// (The functions of algorithm_interface.cpp are still to come: they take R's
// types themselves until then.)

#include "linear_algebra.h"
#include "ilike_header.h"
#include "recipe_value.h"
#include <functional>
#include <string>
#include <vector>

namespace ilike
{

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
