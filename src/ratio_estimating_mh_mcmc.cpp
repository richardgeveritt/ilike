#include <typeinfo>
#include "hooks.h"
#include <cmath>
#include "ratio_estimating_mh_mcmc.h"
#include "zero_target.h"
#include "accept_step.h"
#include "distributions.h"
#include "particle_tuning.h"
#include "mcmc_adaptor.h"
#include "metropolis_hastings_standard_mcmc_output.h"
#include "proposal_kernel.h"

namespace ilike
{

RatioEstimatingMHMCMC::RatioEstimatingMHMCMC()
  :MetropolisHastingsMCMC()
{
}

RatioEstimatingMHMCMC::RatioEstimatingMHMCMC(size_t number_of_iterations_in,
                                         ProposalKernel* proposal_in,
                                         RatioStep* step_in)
  :MetropolisHastingsMCMC(number_of_iterations_in, proposal_in)
{
  this->ratio = EstimatedRatio(step_in);
  // (C542) a step that reads the move's proposal (multiple_try's)
  if (this->ratio.get_step() != NULL)
    this->ratio.get_step()->use_proposal(this->proposal.get());
}

RatioEstimatingMHMCMC::RatioEstimatingMHMCMC(MCMCTermination* termination_in,
                                         ProposalKernel* proposal_in,
                                         RatioStep* step_in)
  :MetropolisHastingsMCMC(termination_in, proposal_in)
{
  this->ratio = EstimatedRatio(step_in);
  // (C542) a step that reads the move's proposal (multiple_try's)
  if (this->ratio.get_step() != NULL)
    this->ratio.get_step()->use_proposal(this->proposal.get());
}

RatioEstimatingMHMCMC::~RatioEstimatingMHMCMC()
{
}

RatioEstimatingMHMCMC::RatioEstimatingMHMCMC(const RatioEstimatingMHMCMC &another)
  :MetropolisHastingsMCMC(another)
{
  this->make_copy(another);
}

void RatioEstimatingMHMCMC::operator=(const RatioEstimatingMHMCMC &another)
{
  if (this == &another)
    return;
  MetropolisHastingsMCMC::operator=(another);
  this->make_copy(another);
}

Kernel* RatioEstimatingMHMCMC::duplicate() const
{
  return new RatioEstimatingMHMCMC(*this);
}

MCMC* RatioEstimatingMHMCMC::mcmc_duplicate() const
{
  return new RatioEstimatingMHMCMC(*this);
}

MetropolisHastingsMCMC* RatioEstimatingMHMCMC::metropolis_hastings_mcmc_duplicate() const
{
  return new RatioEstimatingMHMCMC(*this);
}

void RatioEstimatingMHMCMC::make_copy(const RatioEstimatingMHMCMC &another)
{
  this->ratio = another.ratio;
  // (C542) the copy's step reads the copy's proposal
  if (this->ratio.get_step() != NULL)
    this->ratio.get_step()->use_proposal(this->proposal.get());
}

StandardMCMCOutput* RatioEstimatingMHMCMC::initialise_mcmc_output() const
{
  if (this->adapts())
    return new MetropolisHastingsStandardMCMCOutput(this->metropolis_hastings_mcmc_duplicate());
  return new MetropolisHastingsStandardMCMCOutput(const_cast<RatioEstimatingMHMCMC*>(this), false);
}

bool RatioEstimatingMHMCMC::decide(RandomNumberGenerator &rng,
                          AcceptUniforms &uniforms,
                          const Particle &particle,
                          Particle &proposed_particle,
                          double &acceptance_probability,
                          Particle* refreshed,
                          bool* refreshed_made,
                          size_t* loops) const
{
  const AcceptanceTest &test = this->acceptance;
  acceptance_probability = 0.0;
  if (this->ratio.changes_state())
  {
    double threshold = draw_threshold(test, uniforms);
    // (C311) a state step: it makes the new state and gives the target part
    // of the ratio; the proposal's densities added, the reverse one read
    // from the new state
    double target = this->ratio.state_log_term(rng, this->index.get(), particle, proposed_particle, refreshed, refreshed_made);
    if ((target == -arma::datum::inf) || std::isnan(target))
      return false;
    double log_ratio = this->ratio.includes_proposal_density() ? target
                       : target + this->proposal->evaluate_kernel(particle, proposed_particle) - this->proposal->evaluate_kernel(proposed_particle, particle);
    if (target == arma::datum::inf)
      log_ratio = arma::datum::inf; // (the step left a point of zero target: accepted whatever the proposal's densities)
    // (mcmc-kernels.md BA-5) a Bernoulli factory (or portkey) decides: the
    // step's ratio is the target's, with each coin's bound in place of its
    // likelihood, times terms without it; the coins are flipped at the two
    // states
    if ((this->factory != NULL) || test.is_portkey())
    {
      size_t made = 0;
      bool accepted = (log_ratio == arma::datum::inf) ||
                      factory_decides(test, uniforms, threshold, log_ratio, this->factory.get(), particle, proposed_particle, made);
      if (loops != NULL)
        *loops = made;
      acceptance_probability = accepted ? 1.0 : 0.0; // (only the decision is known)
      return accepted;
    }
    acceptance_probability = test.probability(log_ratio);
    return AcceptanceTest::passes(threshold, log_ratio);
  }
  // (BA-0) the factors' ratio, then the step's term (its random numbers drawn
  // after the uniform and only for a proposal in the support); no early
  // rejection
  AcceptOutcome outcome = decide_by_factors(test, uniforms, particle, proposed_particle, this->index.get(),
                                            [&](double numerator, double denominator)
                                            {
                                              double log_ratio = numerator - denominator +
                                                  this->proposal->evaluate_kernel(particle, proposed_particle) -
                                                  this->proposal->evaluate_kernel(proposed_particle, particle) +
                                                  this->ratio.log_term(rng, particle.parameters, proposed_particle.parameters);
                                              if (leaves_zero_target(numerator, denominator))
                                                log_ratio = arma::datum::inf; // (C364; the ratio's own random numbers drawn as before)
                                              return log_ratio;
                                            }, false, this->factory.get());
  acceptance_probability = outcome.acceptance_probability(test);
  if (loops != NULL)
    *loops = outcome.loops;
  return outcome.accepted;
}

bool RatioEstimatingMHMCMC::takes_acceptance_rule(const AcceptanceTest &test, std::string &why) const
{
  // the base move's own conditions (as for Barker's rule), then the step's
  if (!MetropolisHastingsMCMC::takes_acceptance_rule(AcceptanceTest(AcceptanceRule::barker), why))
    return false;
  if (test.is_portkey())
    return ratio_step_takes_coins(this->ratio.get_step(), why);
  return true;
}

void RatioEstimatingMHMCMC::diagnostic_names(std::vector<std::string> &names) const
{
  names.clear();
  if ((this->factory != NULL) || this->acceptance.is_portkey())
    names = {"factory_loops"};
}

void RatioEstimatingMHMCMC::diagnostic_move_in_place(RandomNumberGenerator &rng,
                                            Particle &particle,
                                            Particle &scratch,
                                            bool adapting,
                                            double* row)
{
  // as move_in_place(rng, particle, scratch), or adaptive_move_in_place when
  // adapting, recording the factory's loops
  if (adapting)
    this->proposal->prepare_mcmc_adaptation();
  this->proposal->move_into(rng,
                            particle,
                            this->get_new_outputs_index(this->index.get()),
                            scratch);
  AcceptUniforms uniforms(rng);
  double acceptance_probability;
  Particle refreshed;
  bool refreshed_made = false;
  size_t loops = 0;
  bool accepted = this->decide(rng, uniforms, particle, scratch, acceptance_probability,
                               this->ratio.refreshes() ? &refreshed : NULL, &refreshed_made, &loops);
  if (particle.tuning != NULL)
    observe_tuned_proposal(particle, scratch, this->proposal.get(), acceptance_probability);
  if (accepted)
  {
    this->accept(scratch);
    particle.swap(scratch);
  }
  else if (refreshed_made)
    particle = std::move(refreshed); // (C312)
  row[0] = double(loops);
  if (!adapting)
    return;
  AdaptationStep step;
  step.previous = accepted ? &scratch : &particle;
  step.proposed = accepted ? &particle : &scratch;
  step.current = &particle;
  step.acceptance_probability = acceptance_probability;
  this->proposal->mcmc_adapt(step);
}

void RatioEstimatingMHMCMC::accept(Particle &proposed_particle) const
{
  proposed_particle.set_acceptance(this->proposal.get(),true);
  this->refresh_cut_factors(proposed_particle);
  this->check_carried_over_factors(proposed_particle, this->index.get());
}

Particle RatioEstimatingMHMCMC::move(RandomNumberGenerator &rng,
                            const Particle &particle) const
{
  Particle proposed_particle = this->proposal->move(rng,
                                                    particle,
                                                    this->get_new_outputs_index(this->index.get()));
  AcceptUniforms uniforms(rng);
  double acceptance_probability;
  Particle refreshed;
  bool refreshed_made = false;
  bool accepted = this->decide(rng, uniforms, particle, proposed_particle, acceptance_probability,
                               this->ratio.refreshes() ? &refreshed : NULL, &refreshed_made);
  if (particle.tuning != NULL)
    observe_tuned_proposal(particle, proposed_particle, this->proposal.get(), acceptance_probability);
  if (accepted)
  {
    this->accept(proposed_particle);
    return proposed_particle;
  }
  // (C312) a rejection with a refreshed current state (MHAAR-RB)
  if (refreshed_made)
    return refreshed;
  return particle;
}

void RatioEstimatingMHMCMC::move_in_place(RandomNumberGenerator &rng,
                                 Particle &particle) const
{
  Particle proposed_particle = this->proposal->move(rng,
                                                    particle,
                                                    this->get_new_outputs_index(this->index.get()));
  AcceptUniforms uniforms(rng);
  double acceptance_probability;
  Particle refreshed;
  bool refreshed_made = false;
  bool accepted = this->decide(rng, uniforms, particle, proposed_particle, acceptance_probability,
                               this->ratio.refreshes() ? &refreshed : NULL, &refreshed_made);
  if (particle.tuning != NULL)
    observe_tuned_proposal(particle, proposed_particle, this->proposal.get(), acceptance_probability);
  if (accepted)
  {
    this->accept(proposed_particle);
    particle = std::move(proposed_particle);
  }
  else if (refreshed_made)
    particle = std::move(refreshed); // (C312)
}

void RatioEstimatingMHMCMC::move_in_place(RandomNumberGenerator &rng,
                                 Particle &particle,
                                 Particle &scratch) const
{
  this->proposal->move_into(rng,
                            particle,
                            this->get_new_outputs_index(this->index.get()),
                            scratch);
  AcceptUniforms uniforms(rng);
  double acceptance_probability;
  Particle refreshed;
  bool refreshed_made = false;
  bool accepted = this->decide(rng, uniforms, particle, scratch, acceptance_probability,
                               this->ratio.refreshes() ? &refreshed : NULL, &refreshed_made);
  if (particle.tuning != NULL)
    observe_tuned_proposal(particle, scratch, this->proposal.get(), acceptance_probability);
  if (accepted)
  {
    this->accept(scratch);
    particle.swap(scratch);
  }
  else if (refreshed_made)
    particle = std::move(refreshed); // (C312)
}

void RatioEstimatingMHMCMC::adaptive_move_in_place(RandomNumberGenerator &rng,
                                          Particle &particle,
                                          Particle &scratch)
{
  // as move_in_place(rng, particle, scratch), then the adaptation step
  this->proposal->prepare_mcmc_adaptation();
  this->proposal->move_into(rng,
                            particle,
                            this->get_new_outputs_index(this->index.get()),
                            scratch);
  AcceptUniforms uniforms(rng);
  double acceptance_probability;
  Particle refreshed;
  bool refreshed_made = false;
  bool accepted = this->decide(rng, uniforms, particle, scratch, acceptance_probability,
                               this->ratio.refreshes() ? &refreshed : NULL, &refreshed_made);
  if (particle.tuning != NULL)
    observe_tuned_proposal(particle, scratch, this->proposal.get(), acceptance_probability);
  if (accepted)
  {
    this->accept(scratch);
    particle.swap(scratch);
  }
  else if (refreshed_made)
    particle = std::move(refreshed); // (C312)
  // after an acceptance the previous state is in scratch
  AdaptationStep step;
  step.previous = accepted ? &scratch : &particle;
  step.proposed = accepted ? &particle : &scratch;
  step.current = &particle;
  step.acceptance_probability = acceptance_probability;
  this->proposal->mcmc_adapt(step);
}

Particle RatioEstimatingMHMCMC::subsample_move(RandomNumberGenerator &rng,
                                      const Particle &particle) const
{
  ilike::stop("Moves with estimated acceptance ratios (exchange) are not available with subsampling.");
}

}

namespace ilike
{

// (unbiased MCMC, dev/algorithms/unbiased-mcmc.md UM-8.4)

bool RatioEstimatingMHMCMC::can_couple(std::string &why) const
{
  if (typeid(*this) != typeid(RatioEstimatingMHMCMC))
    return MCMC::can_couple(why);
  if (this->ratio.changes_state())
  {
    why = "its step makes a new state (a latent variable, a jump or a choice among tries), which unbiased MCMC cannot couple yet";
    return false;
  }
  if (this->adapts())
  {
    why = "the move adapts as the chain runs; the kernel of a coupled pair must stay the same";
    return false;
  }
  // (UM-27.2) gcrn and gcrefl follow the target's gradient, which a ratio
  // estimated by auxiliary draws does not give
  if (this->coupling.maximal_accept)
  {
    why = "accept = maximal is not available for a move that estimates its ratio (exchange, averaged)";
    return false;
  }
  if ((this->coupling.kind == CouplingKind::gcrn) || (this->coupling.kind == CouplingKind::gcrefl))
  {
    why = "coupling = " + coupling_name(this->coupling.kind) + " follows the target's gradient, which a move that estimates its "
          "ratio (exchange, averaged) does not have; use reflection or maximal";
    return false;
  }
  return this->proposal->can_couple(this->coupling, why);
}

bool RatioEstimatingMHMCMC::can_meet() const
{
  const CouplingKind kind = this->proposal->resolved_coupling(this->coupling);
  return (kind != CouplingKind::common) && (kind != CouplingKind::none);
}

void RatioEstimatingMHMCMC::coupled_move_in_place(RandomNumberGenerator &rng,
                                                 Particle &x,
                                                 Particle &y,
                                                 Particle &scratch_x,
                                                 Particle &scratch_y) const
{
  this->coupled_step(rng, x, y, scratch_x, scratch_y, this->proposal.get(), this->get_new_outputs_index(this->index.get()),
                     [&](RandomNumberGenerator &stream, AcceptUniforms &uniforms, const Particle &current, Particle &proposed)
                     {
                       double acceptance_probability;
                       return this->decide(stream, uniforms, current, proposed, acceptance_probability);
                     },
                     [&](Particle &proposed) { this->accept(proposed); });
}

}

