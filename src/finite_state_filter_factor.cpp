#include <limits>
#include "hooks.h"
#include "finite_state_filter_factor.h"
#include "particle_filter.h"
#include "caller_tempering.h"
#include <algorithm>
#include <sstream>

namespace ilike
{

FiniteStateFilterFactor::FiniteStateFilterFactor()
:LikelihoodFactor()
{
}

FiniteStateFilterFactor::FiniteStateFilterFactor(ParticleFilter* filter_in, size_t states_in)
:LikelihoodFactor()
{
  this->filter.reset(filter_in);
  this->states = states_in;
}

FiniteStateFilterFactor::~FiniteStateFilterFactor()
{
}

FiniteStateFilterFactor::FiniteStateFilterFactor(const FiniteStateFilterFactor &another)
:LikelihoodFactor(another)
{
  this->make_copy(another);
}

void FiniteStateFilterFactor::operator=(const FiniteStateFilterFactor &another)
{
  if (this == &another)
    return;
  LikelihoodFactor::operator=(another);
  this->make_copy(another);
}

Factor* FiniteStateFilterFactor::duplicate() const
{
  return new FiniteStateFilterFactor(*this);
}

LikelihoodFactor* FiniteStateFilterFactor::likelihood_factor_duplicate() const
{
  return new FiniteStateFilterFactor(*this);
}

void FiniteStateFilterFactor::make_copy(const FiniteStateFilterFactor &another)
{
  if (another.filter != NULL)
    this->filter.reset(static_cast<ParticleFilter*>(another.filter->smc_duplicate()));
  else
    this->filter.reset();
  this->states = another.states;
  this->path_variable = another.path_variable;
  this->followed_variable = another.followed_variable;
  this->followed_anneal = another.followed_anneal;
  this->sum = another.sum;
  this->sum_gradients = another.sum_gradients;
  this->sum_value_gradients = another.sum_value_gradients;
}

size_t FiniteStateFilterFactor::observations() const
{
  return this->filter->number_of_times();
}

std::vector<std::string> FiniteStateFilterFactor::path_variables() const
{
  std::vector<std::string> names;
  std::stringstream split(this->path_variable);
  std::string item;
  while (std::getline(split, item, ','))
    if (!item.empty())
      names.push_back(item);
  return names;
}

Parameters FiniteStateFilterFactor::conditioned_on(const Parameters &input) const
{
  if (this->path_variable.empty())
    return input;
  const std::vector<std::string> names = this->path_variables();
  Parameters output;
  for (auto i = input.vector_begin(); i != input.vector_end(); ++i)
    if (std::find(names.begin(), names.end(), i->first) == names.end())
      output[i->first] = *i->second.first;
  return output;
}

// (FS10) the caller's point: k observations and a share r of the next (every
// observation when no caller is followed)
void FiniteStateFilterFactor::caller_point(const Parameters &input, size_t &k, double &r) const
{
  k = std::numeric_limits<size_t>::max();
  r = 0.0;
  if (!this->followed_variable.empty())
    caller_tempering_point(input[this->followed_variable][0], this->filter->number_of_times(), this->followed_anneal, k, r);
}

double FiniteStateFilterFactor::likelihood_evaluate(const Parameters &input) const
{
  if (!this->followed_variable.empty())
  {
    size_t k = 0;
    double r = 0.0;
    this->caller_point(input, k, r);
    return this->filter->finite_state_log_likelihood(this->conditioned_on(input), this->states, NULL, NULL, "forward(inner)", NULL, k, r);
  }
  if (this->sum != NULL) // (C3060)
    return this->sum(input, *this->data);
  if (this->path_variable.empty())
    return this->filter->finite_state_log_likelihood(input, this->states);
  return this->filter->finite_state_log_likelihood(this->conditioned_on(input), this->states);
}

std::map<std::string, arma::mat> FiniteStateFilterFactor::draw_path(RandomNumberGenerator &rng, const Parameters &input) const
{
  const std::string who = "sample_path on forward(inner, path = " + this->path_variable + ")";
  const Parameters conditioned = this->conditioned_on(input);
  const arma::colvec joint = this->filter->finite_state_draw_path(rng, conditioned, this->states, who);
  const FiniteStateLayout layout = this->filter->finite_state_layout(conditioned, this->states, who);
  std::map<std::string, arma::mat> drawn = this->filter->finite_state_decode(layout, joint);
  for (const std::string &v : this->path_variables())
    if (!drawn.count(v))
      ilike::stop(who + ": " + v + " is not a variable of the inner file's state.");
  return drawn;
}

arma::mat FiniteStateFilterFactor::evaluate_second_gradient(const std::string &variable1, const std::string &variable2,
                                                           const Parameters &input) const
{
  const std::vector<std::string> names = this->path_variables();
  if ((std::find(names.begin(), names.end(), variable1) != names.end()) || (std::find(names.begin(), names.end(), variable2) != names.end()))
    return arma::mat(input[variable1].n_elem, input[variable2].n_elem, arma::fill::zeros);
  // (at the caller's point, as the value)
  size_t k = 0;
  double r = 0.0;
  this->caller_point(input, k, r);
  return this->filter->finite_state_hessian(variable1, variable2, this->conditioned_on(input), this->states, "forward(inner)", k, r);
}

void FiniteStateFilterFactor::smooth(const Parameters &input, bool pairwise, FiniteStateSmoothing &out) const
{
  this->filter->finite_state_smooth(this->conditioned_on(input), this->states, pairwise, out, "forward_backward");
}

bool FiniteStateFilterFactor::has_missing(const Parameters &parameters) const
{
  for (const std::string &v : this->path_variables())
    if (parameters.find_vector(v) == NULL)
      return true;
  return false;
}

double FiniteStateFilterFactor::draw_missing(RandomNumberGenerator &rng, Parameters &parameters, bool weighted) const
{
  const std::map<std::string, arma::mat> drawn = this->draw_path(rng, parameters);
  for (const std::string &v : this->path_variables())
    parameters[v] = drawn.at(v);
  return 0.0;
}

// (FS4) by Fisher's identity (ParticleFilter::finite_state_gradient); zero
// in the path, which the likelihood does not read
arma::mat FiniteStateFilterFactor::likelihood_evaluate_gradient(const std::string &variable, const Parameters &input) const
{
  const std::vector<std::string> names = this->path_variables();
  if (std::find(names.begin(), names.end(), variable) != names.end())
  {
    const arma::mat x = input[variable];
    return arma::mat(x.n_rows, x.n_cols, arma::fill::zeros);
  }
  std::vector<arma::mat> gradients;
  if (this->evaluate_with_gradients(std::vector<std::string>(1, variable), input, NULL, gradients)) // (C3060)
    return gradients[0];
  // (at the caller's point, as the value)
  size_t k = 0;
  double r = 0.0;
  this->caller_point(input, k, r);
  return this->filter->finite_state_gradient(variable, this->conditioned_on(input), this->states, "forward(inner)", k, r);
}

bool FiniteStateFilterFactor::evaluate_with_gradients(const std::vector<std::string> &variables, const Parameters &input,
                                                      double* value, std::vector<arma::mat> &gradients) const
{
  if ((this->sum_gradients == NULL) || (this->sum_value_gradients == NULL) || !this->followed_variable.empty())
    return false;
  // (zeros in the path, which it does not read)
  gradients.clear();
  if (value != NULL)
    *value = this->sum_value_gradients(variables, gradients, input, *this->data);
  else
    this->sum_gradients(variables, gradients, input, *this->data);
  return true;
}

void FiniteStateFilterFactor::specific_set_data()
{
}

}
