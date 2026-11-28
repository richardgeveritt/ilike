#include "conditional_smc_mcmc.h"
#include "complete_data_ssm_factor.h"
#include "particle_filter.h"
#include "smc_output.h"
#include "particle.h"
#include "index.h"
#include "vector_factor_variables.h"
#include "likelihood_estimator_output.h"
#include "exact_likelihood_estimator.h"
#include "latent_candidates.h"

namespace ilike
{

ConditionalSMCMCMC::ConditionalSMCMCMC()
:MetropolisHastingsMCMC()
{
}

ConditionalSMCMCMC::ConditionalSMCMCMC(size_t number_of_iterations_in, ProposalKernel* proposal_in,
                                       size_t factor_in, size_t particles_in, bool backward_in)
:MetropolisHastingsMCMC(number_of_iterations_in, proposal_in), factor(factor_in), particles(particles_in), backward(backward_in)
{
}

ConditionalSMCMCMC::ConditionalSMCMCMC(MCMCTermination* termination_in, ProposalKernel* proposal_in,
                                       size_t factor_in, size_t particles_in, bool backward_in)
:MetropolisHastingsMCMC(termination_in, proposal_in), factor(factor_in), particles(particles_in), backward(backward_in)
{
}

ConditionalSMCMCMC::~ConditionalSMCMCMC()
{
}

ConditionalSMCMCMC::ConditionalSMCMCMC(const ConditionalSMCMCMC &another)
:MetropolisHastingsMCMC(another)
{
  this->make_copy(another);
}

void ConditionalSMCMCMC::operator=(const ConditionalSMCMCMC &another)
{
  if (this == &another)
    return;
  MetropolisHastingsMCMC::operator=(another);
  this->make_copy(another);
}

void ConditionalSMCMCMC::make_copy(const ConditionalSMCMCMC &another)
{
  this->factor = another.factor;
  this->particles = another.particles;
  this->backward = another.backward;
  if (another.filter != NULL)
    this->filter.reset(static_cast<ParticleFilter*>(another.filter->smc_duplicate()));
  else
    this->filter.reset();
}

Kernel* ConditionalSMCMCMC::duplicate() const
{
  return new ConditionalSMCMCMC(*this);
}

MCMC* ConditionalSMCMCMC::mcmc_duplicate() const
{
  return new ConditionalSMCMCMC(*this);
}

MetropolisHastingsMCMC* ConditionalSMCMCMC::metropolis_hastings_mcmc_duplicate() const
{
  return new ConditionalSMCMCMC(*this);
}

const CompleteDataSSMFactor* ConditionalSMCMCMC::find_factor(const Particle &particle) const
{
  const VectorFactorVariables* factor_variables = dynamic_cast<const VectorFactorVariables*>(particle.factor_variables.get());
  const LikelihoodEstimatorOutput* output = (factor_variables != NULL) ? factor_variables->get_output(this->factor) : NULL;
  const ExactLikelihoodEstimator* exact = (output != NULL) ? dynamic_cast<const ExactLikelihoodEstimator*>(output->get_likelihood_estimator()) : NULL;
  const CompleteDataSSMFactor* found = NULL;
  if (exact != NULL)
    for (size_t i = 0; (i < exact->number_of_likelihood_factors()) && (found == NULL); ++i)
      found = dynamic_cast<const CompleteDataSSMFactor*>(exact->get_likelihood_factor(i));
  if (found == NULL)
    Rcpp::stop("conditional_smc: factor " + std::to_string(this->factor + 1) + " is not ssm(inner, path = …).");
  return found;
}

// (the reference is cleared however the run ends)
namespace
{
struct ReferenceGuard
{
  ParticleFilter* filter;
  ~ReferenceGuard() { filter->clear_reference(); }
};
}

Particle ConditionalSMCMCMC::move(RandomNumberGenerator &rng,
                                  const Particle &particle) const
{
  const CompleteDataSSMFactor* ssm = this->find_factor(particle);
  const std::string who = "conditional_smc(" + ssm->get_path_variable() + ", …)";
  if (this->filter == NULL)
  {
    this->filter.reset(static_cast<ParticleFilter*>(ssm->get_filter()->smc_duplicate()));
    this->filter->check_conditional_run(who);
    this->filter->set_number_of_particles(this->particles);
    this->filter->set_compact_stored_output(false);
    this->filter->set_lag(this->filter->number_of_times() + 1);
    if (this->backward && !this->filter->has_backward_density())
      Rcpp::stop(who + ": path = backward needs the density of the transition model (evaluate_log_transition_model, or a "
                 "built-in transition); path = ancestral does not.");
  }
  const arma::mat &current = static_cast<const Parameters&>(particle.parameters)[ssm->get_path_variable()];
  this->filter->set_reference(ssm->states_of(current));
  ReferenceGuard guard{this->filter.get()};
  std::unique_ptr<SMCOutput> run(this->filter->run(ssm->conditioned_on(particle.parameters)));
  if (run->number_of_stored_generations() != this->filter->number_of_times())
    Rcpp::stop(who + ": the filter's run kept " + std::to_string(run->number_of_stored_generations()) + " generations, not " +
               std::to_string(this->filter->number_of_times()) + ".");
  arma::mat path = ssm->path_of(run->select_path(rng, this->backward));
  if ((path.n_rows != current.n_rows) || (path.n_cols != current.n_cols))
    Rcpp::stop(who + ": the filter's state has " + std::to_string(path.n_cols) + " elements, while " + ssm->get_path_variable() +
               " has " + std::to_string(current.n_cols) + " columns.");
  if (arma::approx_equal(path, current, "absdiff", 0.0))
  {
    Particle same = particle;
    same.set_acceptance(this->proposal.get(), false);
    return same;
  }
  Particle moved = particle;
  moved.parameters.overwrite_variable(ssm->get_path_variable(), path);
  moved.evaluate_likelihoods(this->index.get());
  LatentCandidates::remake_stores(moved);
  moved.set_acceptance(this->proposal.get(), true);
  this->refresh_cut_factors(moved);
  return moved;
}

void ConditionalSMCMCMC::move_in_place(RandomNumberGenerator &rng,
                                       Particle &particle) const
{
  particle = this->move(rng, particle);
}

void ConditionalSMCMCMC::move_in_place(RandomNumberGenerator &rng,
                                       Particle &particle,
                                       Particle &scratch) const
{
  particle = this->move(rng, particle);
}

void ConditionalSMCMCMC::adaptive_move_in_place(RandomNumberGenerator &rng,
                                                Particle &particle,
                                                Particle &scratch)
{
  particle = this->move(rng, particle);
}

Particle ConditionalSMCMCMC::subsample_move(RandomNumberGenerator &rng,
                                            const Particle &particle) const
{
  Rcpp::stop("conditional_smc with subsampling is not available.");
}

}
