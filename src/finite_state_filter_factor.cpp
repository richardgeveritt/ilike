#include "finite_state_filter_factor.h"
#include "particle_filter.h"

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
}

Parameters FiniteStateFilterFactor::conditioned_on(const Parameters &input) const
{
  if (this->path_variable.empty())
    return input;
  Parameters output;
  for (auto i = input.vector_begin(); i != input.vector_end(); ++i)
    if (i->first != this->path_variable)
      output[i->first] = *i->second.first;
  return output;
}

double FiniteStateFilterFactor::likelihood_evaluate(const Parameters &input) const
{
  if (this->path_variable.empty())
    return this->filter->finite_state_log_likelihood(input, this->states);
  return this->filter->finite_state_log_likelihood(this->conditioned_on(input), this->states);
}

arma::colvec FiniteStateFilterFactor::draw_path(RandomNumberGenerator &rng, const Parameters &input) const
{
  const std::string who = "sample_path(" + this->path_variable + ") on forward(inner, path = " + this->path_variable + ")";
  return this->filter->finite_state_draw_path(rng, this->conditioned_on(input), this->states, who);
}

arma::mat FiniteStateFilterFactor::evaluate_second_gradient(const std::string &variable1, const std::string &variable2,
                                                           const Parameters &input) const
{
  if (!this->path_variable.empty() && ((variable1 == this->path_variable) || (variable2 == this->path_variable)))
    return arma::mat(input[variable1].n_elem, input[variable2].n_elem, arma::fill::zeros);
  return this->filter->finite_state_hessian(variable1, variable2, this->conditioned_on(input), this->states, "forward(inner)");
}

void FiniteStateFilterFactor::smooth(const Parameters &input, bool pairwise, FiniteStateSmoothing &out) const
{
  this->filter->finite_state_smooth(this->conditioned_on(input), this->states, pairwise, out, "forward_backward");
}

bool FiniteStateFilterFactor::has_missing(const Parameters &parameters) const
{
  return !this->path_variable.empty() && (parameters.find_vector(this->path_variable) == NULL);
}

void FiniteStateFilterFactor::draw_missing(RandomNumberGenerator &rng, Parameters &parameters) const
{
  parameters[this->path_variable] = arma::mat(this->draw_path(rng, parameters));
}

// (FS4) by Fisher's identity (ParticleFilter::finite_state_gradient); zero
// in the path, which the likelihood does not read
arma::mat FiniteStateFilterFactor::likelihood_evaluate_gradient(const std::string &variable, const Parameters &input) const
{
  if (!this->path_variable.empty() && (variable == this->path_variable))
  {
    const arma::mat x = input[variable];
    return arma::mat(x.n_rows, x.n_cols, arma::fill::zeros);
  }
  return this->filter->finite_state_gradient(variable, this->conditioned_on(input), this->states, "forward(inner)");
}

void FiniteStateFilterFactor::specific_set_data()
{
}

}
