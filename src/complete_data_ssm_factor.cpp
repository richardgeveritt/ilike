#include "complete_data_ssm_factor.h"
#include "particle_filter.h"
#include "particle.h"
#include "smc_output.h"

namespace ilike
{

CompleteDataSSMFactor::CompleteDataSSMFactor()
:LikelihoodFactor()
{
}

CompleteDataSSMFactor::CompleteDataSSMFactor(ParticleFilter* filter_in, const std::string &path_variable_in,
                                             const std::string &state_variable_in)
:LikelihoodFactor()
{
  this->filter.reset(filter_in);
  this->path_variable = path_variable_in;
  this->state_variable = state_variable_in;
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
  this->path_variable = another.path_variable;
  this->state_variable = another.state_variable;
  this->state_checked = another.state_checked;
  this->start_particles = another.start_particles;
}

void CompleteDataSSMFactor::draw_missing(RandomNumberGenerator &rng, Parameters &parameters) const
{
  const std::string who = "ssm(inner, path = " + this->path_variable + ")";
  if (this->start_particles == 0)
    Rcpp::stop(who + ": " + this->path_variable + " has no value: give it in initial_values, or give the number of particles of "
               "the filter that draws a first path (ssm(inner, path = " + this->path_variable + ", particles = N), or particles = N "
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
    Rcpp::stop(who + ": the filter's run kept " + std::to_string(run->number_of_stored_generations()) + " generations, not " +
               std::to_string(start->number_of_times()) + ".");
  run->write_to_file_flag = false;
  arma::mat path = run->path_matrix(run->select_path(rng, false, conditioned), this->state_variable, who);
  parameters.overwrite_variable(this->path_variable, path);
}

std::vector<Parameters> CompleteDataSSMFactor::states_of(const arma::mat &path) const
{
  const size_t T = this->filter->number_of_times();
  if (path.n_rows != T)
    Rcpp::stop("ssm(…, path = " + this->path_variable + "): " + this->path_variable + " has " + std::to_string(path.n_rows) +
               " rows; the model has " + std::to_string(T) + " times (one row per time, one column per element of the state).");
  std::vector<Parameters> states(T);
  for (size_t t = 0; t < T; ++t)
    states[t][this->state_variable] = arma::mat(path.row(t).t());
  return states;
}

Parameters CompleteDataSSMFactor::conditioned_on(const Parameters &input) const
{
  Parameters output;
  for (auto i = input.vector_begin(); i != input.vector_end(); ++i)
    if (i->first != this->path_variable)
      output[i->first] = *i->second.first;
  return output;
}

void CompleteDataSSMFactor::check_state(const Parameters &conditioned) const
{
  std::vector<std::string> names = this->filter->state_variables(conditioned);
  if ((names.size() != 1) || (names[0] != this->state_variable))
  {
    std::string list;
    for (const std::string &n : names)
      list += (list.empty() ? "" : ", ") + n;
    Rcpp::stop("ssm(inner, path = " + this->path_variable + "): the path takes the name of the inner file's state, which is " +
               (list.empty() ? std::string("not found") : list) + (names.size() > 1 ? " (one state variable is needed)" : "") + ".");
  }
  this->state_checked = true;
}

double CompleteDataSSMFactor::likelihood_evaluate(const Parameters &input) const
{
  const arma::mat* path = input.find_vector(this->path_variable);
  if (path == NULL)
    Rcpp::stop("ssm(inner, path = " + this->path_variable + "): " + this->path_variable + " has no value (give it in initial_values).");
  Parameters conditioned = this->conditioned_on(input);
  this->check_state_once(conditioned);
  return this->filter->complete_data_log_density(conditioned, this->states_of(*path));
}

arma::mat CompleteDataSSMFactor::likelihood_evaluate_gradient(const std::string &variable, const Parameters &input) const
{
  Rcpp::stop("ssm(…, path = " + this->path_variable + "): gradients of the complete-data density are not available yet.");
}

void CompleteDataSSMFactor::specific_set_data()
{
}

}
