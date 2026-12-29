#include "complete_data_ssm_factor.h"
#include "hooks.h"
#include "exact_gradient_required.h"
#include <algorithm>
#include <cmath>
#include <limits>
#include "particle_filter.h"
#include "particle.h"
#include "smc_output.h"

void inform_once(const std::string &note); // (recipe_utilities.cpp)

namespace ilike
{

CompleteDataSSMFactor::CompleteDataSSMFactor()
:LikelihoodFactor()
{
}

CompleteDataSSMFactor::CompleteDataSSMFactor(ParticleFilter* filter_in, const std::vector<std::string> &path_variables_in)
:LikelihoodFactor()
{
  this->filter.reset(filter_in);
  this->path_variables = path_variables_in;
}

const std::string& CompleteDataSSMFactor::get_path_variable() const
{
  if (this->path_variables.size() != 1)
    ilike::stop("ssm(inner, path = " + this->label() + "): this step takes a path of one state variable.");
  return this->path_variables[0];
}

std::string CompleteDataSSMFactor::label() const
{
  if (this->path_variables.size() == 1)
    return this->path_variables[0];
  std::string out;
  for (const std::string &v : this->path_variables)
    out += (out.empty() ? "" : ", ") + v;
  return "[" + out + "]";
}

bool CompleteDataSSMFactor::has_missing(const Parameters &parameters) const
{
  for (const std::string &v : this->path_variables)
    if (parameters.find_vector(v) == NULL)
      return true;
  return false;
}

void CompleteDataSSMFactor::write_path(const SMCOutput &run, const std::vector<size_t> &chosen, Parameters &target, const std::string &who) const
{
  for (const std::string &v : this->path_variables)
    target.overwrite_variable(v, run.path_matrix(chosen, v, who));
}

CompleteDataSSMFactor::~CompleteDataSSMFactor()
{
}

CompleteDataSSMFactor::CompleteDataSSMFactor(const CompleteDataSSMFactor &another)
:LikelihoodFactor(another)
{
  this->make_copy(another);
}

void CompleteDataSSMFactor::operator=(const CompleteDataSSMFactor &another)
{
  if (this == &another)
    return;
  LikelihoodFactor::operator=(another);
  this->make_copy(another);
}

Factor* CompleteDataSSMFactor::duplicate() const
{
  return new CompleteDataSSMFactor(*this);
}

LikelihoodFactor* CompleteDataSSMFactor::likelihood_factor_duplicate() const
{
  return new CompleteDataSSMFactor(*this);
}

void CompleteDataSSMFactor::make_copy(const CompleteDataSSMFactor &another)
{
  if (another.filter != NULL)
    this->filter.reset(static_cast<ParticleFilter*>(another.filter->smc_duplicate()));
  else
    this->filter.reset();
  this->path_variables = another.path_variables;
  this->state_checked = another.state_checked;
  this->start_particles = another.start_particles;
  this->block_differences = another.block_differences;
  this->finite_states = another.finite_states;
}

double CompleteDataSSMFactor::draw_missing(RandomNumberGenerator &rng, Parameters &parameters, bool weighted) const
{
  const std::string who = "ssm(inner, path = " + this->label() + ")";
  for (const std::string &v : this->path_variables)
    if (parameters.find_vector(v) != NULL)
      ilike::stop(who + ": " + v + " has a value but the rest of the path does not: give all of " + this->label() +
                 " in initial_values, or none (a first path is then drawn).");
  if (this->start_particles == 0)
    ilike::stop(who + ": " + this->label() + " has no value: give it in initial_values, or give the number of particles of "
               "the filter that draws a first path (ssm(inner, path = " + this->label() + ", particles = N), or particles = N "
               "in the inner file's filter).");
  Parameters conditioned = this->conditioned_on(parameters);
  this->check_state_once(conditioned);
  // the filter as conditional_smc runs it (a copy, every generation kept), unconditionally
  std::unique_ptr<ParticleFilter> start(static_cast<ParticleFilter*>(this->filter->smc_duplicate()));
  start->set_number_of_particles(this->start_particles);
  start->set_compact_stored_output(false);
  start->set_lag(start->number_of_times() + 1);
  std::unique_ptr<SMCOutput> run(start->run(conditioned));
  if (run->number_of_stored_generations() != start->number_of_times())
    ilike::stop(who + ": the filter's run kept " + std::to_string(run->number_of_stored_generations()) + " generations, not " +
               std::to_string(start->number_of_times()) + ".");
  run->write_to_file_flag = false;
  this->write_path(*run, run->select_path(rng, false, conditioned), parameters, who);
  if (!weighted)
    return 0.0;
  // (C2900) A path chosen from the run by its final weights, with the run's
  // estimate Zhat of p(y | theta) as its weight, is properly weighted for
  // p(x, y | theta) (E[Zhat phi(x)] = int phi(x) p(x, y | theta) dx): as if x
  // had been drawn from the density p(x, y | theta)/Zhat
  return this->likelihood_evaluate(parameters) - run->log_likelihood;
}

std::vector<Parameters> CompleteDataSSMFactor::states_of(const Parameters &input) const
{
  const size_t T = this->filter->number_of_times();
  std::vector<Parameters> states(T);
  for (const std::string &v : this->path_variables)
  {
    const arma::mat* path = input.find_vector(v);
    if (path == NULL)
      ilike::stop("ssm(inner, path = " + this->label() + "): " + v + " has no value (give it in initial_values, or a number of particles to draw a first path).");
    if (path->n_rows != T)
      ilike::stop("ssm(…, path = " + this->label() + "): " + v + " has " + std::to_string(path->n_rows) +
                 " rows; the model has " + std::to_string(T) + " times (one row per time, one column per element of the state).");
    for (size_t t = 0; t < T; ++t)
      states[t][v] = arma::mat(path->row(t).t());
  }
  return states;
}

std::vector<Parameters> CompleteDataSSMFactor::states_of(const arma::mat &path) const
{
  Parameters input;
  input[this->get_path_variable()] = path;
  return this->states_of(input);
}

Parameters CompleteDataSSMFactor::conditioned_on(const Parameters &input) const
{
  Parameters output;
  for (auto i = input.vector_begin(); i != input.vector_end(); ++i)
    if (std::find(this->path_variables.begin(), this->path_variables.end(), i->first) == this->path_variables.end())
      output[i->first] = *i->second.first;
  return output;
}

void CompleteDataSSMFactor::check_state(const Parameters &conditioned) const
{
  std::vector<std::string> names = this->filter->state_variables(conditioned);
  std::vector<std::string> sorted_names = names, sorted_paths = this->path_variables;
  std::sort(sorted_names.begin(), sorted_names.end());
  std::sort(sorted_paths.begin(), sorted_paths.end());
  if (sorted_names != sorted_paths)
  {
    std::string list;
    for (const std::string &n : names)
      list += (list.empty() ? "" : ", ") + n;
    if (names.size() > 1)
      ilike::stop("ssm(inner, path = " + this->label() + "): the path takes the names of the inner file's state variables, which are " +
                 list + " (give path = [" + list + "]).");
    ilike::stop("ssm(inner, path = " + this->label() + "): the path takes the name of the inner file's state, which is " +
               (list.empty() ? std::string("not found") : list) + ".");
  }
  this->state_checked = true;
}

double CompleteDataSSMFactor::likelihood_evaluate(const Parameters &input) const
{
  Parameters conditioned = this->conditioned_on(input);
  this->check_state_once(conditioned);
  return this->filter->complete_data_log_density(conditioned, this->states_of(input));
}

// (dev/algorithms/conditional-smc.md E; C369, then C375 for (b)) the gradient
// of log p(x, y | theta) in a parameter theta, block by block (the state's
// prior, the measurements, the transition): exact where each block can give
// it. (C402) A block without one makes the gradient refused, unless
// differences were chosen explicitly (block_differences): then that block
// alone is differenced, which only shapes proposals (Metropolis-Hastings, HMC
// and NUTS stay exact, a note says so; an unadjusted move refuses it).
// Gradients in the path itself (HMC on x) are refused: the path moves by
// conditional SMC.
arma::mat CompleteDataSSMFactor::likelihood_evaluate_gradient(const std::string &variable, const Parameters &input) const
{
  if (std::find(this->path_variables.begin(), this->path_variables.end(), variable) != this->path_variables.end())
    ilike::stop("ssm(…, path = " + this->label() + "): gradients in the path " + variable +
               " are not available (move the path with conditional_smc(" + variable + ", …)).");
  Parameters conditioned = this->conditioned_on(input);
  this->check_state_once(conditioned);
  const std::vector<std::string> differenced = this->filter->complete_data_differenced_blocks(variable, conditioned);
  if (!differenced.empty())
  {
    std::string list;
    for (size_t k = 0; k < differenced.size(); ++k)
      list += (k == 0 ? "" : (k + 1 == differenced.size() ? " and " : ", ")) + differenced[k];
    if (!this->block_differences)
      ilike::stop("the gradient of ssm(…, path = " + this->label() + ") in " + variable + " is not available: in its inner model, " +
                 list + " " + (differenced.size() > 1 ? "have" : "has") + " no exact gradient. Give " +
                 (differenced.size() > 1 ? "them" : "it") + " one (in an inner file: for a transition, density(…, gradient = …) "
                 "or gradient = autodiff; Gaussian matrices written as expressions, or as C++ templates on the number type; "
                 "in model statements: a statement not reading a C++ node), or use moves without gradients on " + variable + ".");
    if (exact_gradient_required())
      ilike::stop("unadjusted moves need exact gradients, but the gradient of ssm(…, path = " + this->label() + ") in " + variable +
                 " is computed in part by finite differences (" + list + "); give those blocks gradients (for the transition, "
                 "density(…, gradient = …) or its functions written as templates on the number type), or use metropolis_hastings.");
    inform_once("The gradient of the complete-data density of ssm(…, path = " + this->label() + ") in " + variable +
                " is computed in part by finite differences (" + list + "), so it is approximate: metropolis_hastings, hmc and "
                "nuts moves using it stay exact.");
  }
  return this->filter->complete_data_gradient(variable, conditioned, this->states_of(input));
}

std::map<std::string, arma::mat> CompleteDataSSMFactor::draw_finite_state_path(RandomNumberGenerator &rng, const Parameters &input) const
{
  const std::string who = "ffbs(" + this->label() + ")";
  Parameters conditioned = this->conditioned_on(input);
  this->check_state_once(conditioned);
  const arma::colvec joint = this->filter->finite_state_draw_path(rng, conditioned, this->finite_states, who);
  const FiniteStateLayout layout = this->filter->finite_state_layout(conditioned, this->finite_states, who);
  return this->filter->finite_state_decode(layout, joint);
}

void CompleteDataSSMFactor::smooth_finite_state(const Parameters &input, bool pairwise, FiniteStateSmoothing &out) const
{
  Parameters conditioned = this->conditioned_on(input);
  this->check_state_once(conditioned);
  this->filter->finite_state_smooth(conditioned, this->finite_states, pairwise, out, "forward_backward");
}

void CompleteDataSSMFactor::specific_set_data()
{
}

}
