#include "twisted_kernel.h"
#include "hooks.h"
#include "quadratic_policy.h"
#include "particle.h"
#include "distributions.h"
#include "normal_source.h"

namespace ilike
{

TwistedKernel::TwistedKernel()
:ProposalKernel()
{
}

TwistedKernel::~TwistedKernel()
{
}

TwistedKernel::TwistedKernel(ProposalKernel* base_in, std::shared_ptr<const QuadraticPolicy> policy_in)
:ProposalKernel(), base(base_in), policy(policy_in)
{
}

TwistedKernel::TwistedKernel(const TwistedKernel &another)
:ProposalKernel(another)
{
  this->make_copy(another);
}

void TwistedKernel::operator=(const TwistedKernel &another)
{
  if (this == &another)
    return;
  ProposalKernel::operator=(another);
  this->make_copy(another);
}

Kernel* TwistedKernel::duplicate() const
{
  return new TwistedKernel(*this);
}

ProposalKernel* TwistedKernel::proposal_kernel_duplicate() const
{
  return new TwistedKernel(*this);
}

void TwistedKernel::make_copy(const TwistedKernel &another)
{
  if (another.base != nullptr)
    this->base.reset(another.base->proposal_kernel_duplicate());
  else
    this->base.reset();
  this->policy = another.policy;
}

// the base kernel's moments from `from`, twisted by the step's psi
void TwistedKernel::moments(const Particle &from, arma::colvec &mean, arma::mat &covariance) const
{
  std::vector<std::string> variables;
  arma::colvec m;
  arma::mat S;
  if (!this->base->coordinate_moments(from, variables, m, S))
    ilike::stop("twisting needs a Gaussian transition model (linear_gaussian, nonlinear_gaussian, or an sde with scheme = lie_trotter() or euler_maruyama(); without a transform).");
  if (variables != this->policy->get_variables())
    ilike::stop("twisting: the transition's variables are not the policy's (internal error).");
  this->policy->twisted_moments(this->policy->step_of(from.parameters), m, S, mean, covariance);
}

void TwistedKernel::set_observation_step(bool observing)
{
  if (this->base != nullptr)
    this->base->set_observation_step(observing);
}

void TwistedKernel::set_observed_values(const Data* values)
{
  if (this->base != nullptr)
    this->base->set_observed_values(values);
}

bool TwistedKernel::gaussian_moments(const Particle &from, std::vector<std::string> &variables,
                                     arma::colvec &mean, arma::mat &covariance) const
{
  if ((this->base == nullptr) || (this->policy == nullptr))
    return false;
  arma::uvec fixed, free;
  arma::colvec y, m;
  arma::mat S;
  if (this->base->observed_step(from, fixed, free, y, m, S))
    return false; // (SD3b: the step is not Gaussian in the whole state)
  variables = this->policy->get_variables();
  this->moments(from, mean, covariance);
  return true;
}

Parameters TwistedKernel::simulate(RandomNumberGenerator &rng,
                                   const Particle &particle) const
{
  arma::colvec mean;
  arma::mat covariance;
  // (SD3b) a step to an exact observation: the fixed elements at the data,
  // the free ones from the conditioned step twisted by psi_k at the data
  arma::uvec fixed, free;
  arma::colvec y, m;
  arma::mat S;
  if (this->base->observed_step(particle, fixed, free, y, m, S))
  {
    arma::colvec x(fixed.n_elem + free.n_elem);
    x.elem(fixed) = y;
    if (free.n_elem > 0)
    {
      this->policy->twisted_moments_given(this->policy->step_of(particle.parameters), fixed, free, y, m, S, mean, covariance);
      x.elem(free) = source_rmvnorm_using_lower_chol(rng, mean, arma::chol(covariance, "lower"), 1.0);
    }
    // (FN1b) x holds the step's coordinates w; the state is to_state(w)
    return this->policy->unstack(this->base->to_state(x, particle.parameters), particle.parameters);
  }
  this->moments(particle, mean, covariance);
  arma::mat lower = arma::chol(covariance, "lower");
  arma::colvec w = source_rmvnorm_using_lower_chol(rng, mean, lower, 1.0);
  return this->policy->unstack(this->base->to_state(w, particle.parameters), particle.parameters);
}

double TwistedKernel::specific_evaluate_kernel(const Particle &proposed_particle,
                                               const Particle &old_particle) const
{
  arma::colvec mean;
  arma::mat covariance;
  arma::uvec fixed, free;
  arma::colvec y, m;
  arma::mat S;
  if (this->base->observed_step(old_particle, fixed, free, y, m, S))
  {
    // (FN1b) in the step's coordinates w (y holds the fixed ones' values there)
    const arma::colvec x = this->base->to_coordinates(this->policy->stack(proposed_particle.parameters), old_particle.parameters);
    if (arma::any(arma::abs(arma::colvec(x.elem(fixed)) - y) > 1e-10*(1.0 + arma::abs(y))))
      return -arma::datum::inf;
    if (free.n_elem == 0)
      return 0.0;
    this->policy->twisted_moments_given(this->policy->step_of(old_particle.parameters), fixed, free, y, m, S, mean, covariance);
    return dmvnorm(arma::colvec(x.elem(free)), mean, covariance) - this->base->coordinates_log_jacobian(x, old_particle.parameters, true);
  }
  this->moments(old_particle, mean, covariance);
  const arma::colvec w = this->base->to_coordinates(this->policy->stack(proposed_particle.parameters), old_particle.parameters);
  return dmvnorm(w, mean, covariance) - this->base->coordinates_log_jacobian(w, old_particle.parameters, false);
}

double TwistedKernel::specific_subsample_evaluate_kernel(const Particle &proposed_particle,
                                                         const Particle &old_particle) const
{
  return this->specific_evaluate_kernel(proposed_particle, old_particle);
}

Parameters TwistedKernel::subsample_simulate(RandomNumberGenerator &rng,
                                             const Particle &particle) const
{
  return this->simulate(rng, particle);
}

Parameters TwistedKernel::subsample_simulate(RandomNumberGenerator &rng,
                                             const std::string &variable,
                                             const Particle &particle) const
{
  ilike::stop("twisting: a twisted kernel draws the whole state, not one variable.");
}

arma::mat TwistedKernel::specific_gradient_of_log(const std::string &variable,
                                                  const Particle &proposed_particle,
                                                  const Particle &old_particle)
{
  ilike::stop("twisting: the gradient of a twisted kernel is not written.");
}

arma::mat TwistedKernel::specific_subsample_gradient_of_log(const std::string &variable,
                                                            const Particle &proposed_particle,
                                                            const Particle &old_particle)
{
  ilike::stop("twisting: the gradient of a twisted kernel is not written.");
}

void TwistedKernel::set_proposal_parameters(Parameters* proposal_parameters_in)
{
  if (this->base != nullptr)
    this->base->set_proposal_parameters(proposal_parameters_in);
}

GradientEstimatorOutput* TwistedKernel::simulate_gradient_estimator_output() const
{
  return NULL;
}

std::vector<const ProposalKernel*> TwistedKernel::get_proposals() const
{
  // (TW-S3) and the base kernel's, whose stores (a gradient, for langevin)
  // the particles need
  std::vector<const ProposalKernel*> output;
  output.push_back(this);
  if (this->base != nullptr)
    for (const ProposalKernel* p : this->base->get_proposals())
      output.push_back(p);
  return output;
}

void TwistedKernel::smc_adapt(SMCOutput* current_state)
{
  if (this->base != nullptr)
    this->base->smc_adapt(current_state);
}

void TwistedKernel::set_index(Index* index_in)
{
}

void TwistedKernel::set_index_if_null(Index* index_in)
{
}

bool TwistedKernel::can_be_evaluated() const
{
  return true;
}

void TwistedKernel::set_data(Data* data_in)
{
  if (this->base != nullptr)
    this->base->set_data(data_in);
}

void TwistedKernel::prepare_for_parameters(const Parameters &parameters)
{
  if (this->base != nullptr)
    this->base->prepare_for_parameters(parameters);
}

}
