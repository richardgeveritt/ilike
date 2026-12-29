#include "accept_step.h"
#include "hooks.h"
#include "factor_variables.h"
#include <cmath>
#include <typeinfo>
#include "distributions.h"
#include "utils.h"
#include "metropolis_mcmc.h"
#include "zero_target.h"
#include "particle_tuning.h"
#include "transform.h"
#include "mcmc_adaptor.h"
#include "symmetric_proposal_kernel.h"
#include "ensemble_kalman_output.h"
#include "metropolis_standard_mcmc_output.h"

namespace ilike
{
MetropolisMCMC::MetropolisMCMC()
:MCMC()
{
  this->index.reset();
  this->proposal.reset();
}

MetropolisMCMC::MetropolisMCMC(size_t number_of_iterations_in,
                               SymmetricProposalKernel* proposal_in)
:MCMC(number_of_iterations_in)
{
  this->proposal.reset(proposal_in);
  this->index.reset();
}

MetropolisMCMC::MetropolisMCMC(size_t number_of_iterations_in,
                               const std::vector<Parameters> &initial_points_in,
                               const Parameters &proposal_variances_in)
:MCMC(number_of_iterations_in)
{
  this->index.reset();
  this->proposal.reset();
  // default to Gaussian random walk
  //this->proposal.reset(ProposalKernel(EvaluateLogMCMCProposalPtr proposal_evaluate_in,
  //                                SimulateMCMCProposalPtr proposal_simulate_in,
  //                                proposal_variances_in));
}

MetropolisMCMC::MetropolisMCMC(MCMCTermination* termination_in,
                               SymmetricProposalKernel* proposal_in)
:MCMC(termination_in)
{
  this->proposal.reset(proposal_in);
  this->index.reset();
}

MetropolisMCMC::~MetropolisMCMC()
{
  this->proposal.reset();
  
  this->index.reset();
}

//Copy constructor for the MetropolisMCMC class.
MetropolisMCMC::MetropolisMCMC(const MetropolisMCMC &another)
:MCMC(another)
{
  this->make_copy(another);
}

void MetropolisMCMC::operator=(const MetropolisMCMC &another)
{
  if(this == &another){ //if a==a
    return;
  }
  
  this->proposal.reset();
  
  this->index.reset();
  
  MCMC::operator=(another);
  this->make_copy(another);
}

Kernel* MetropolisMCMC::duplicate() const
{
  return( new MetropolisMCMC(*this));
}

MCMC* MetropolisMCMC::mcmc_duplicate() const
{
  return( new MetropolisMCMC(*this));
}

MetropolisMCMC* MetropolisMCMC::metropolis_mcmc_duplicate() const
{
  MetropolisMCMC* result = new MetropolisMCMC(*this);
  return result;
}

void MetropolisMCMC::make_copy(const MetropolisMCMC &another)
{
  if (another.proposal!=NULL)
    this->proposal.reset(another.proposal->symmetric_proposal_kernel_duplicate());
  else
    this->proposal.reset();
  
  if (another.index!=NULL)
    this->index.reset(another.index->duplicate());
  else
    this->index.reset();
}

// the log acceptance ratio: for a proposal on a transformed scale (C209), the
// symmetric step is in z, so the ratio is that of the densities of z,
// pi(x) |dx/dz|, i.e. plus log|dz/dx| at the old point minus at the new
double MetropolisMCMC::log_ratio(double numerator,
                                 double denominator,
                                 const Particle &old_particle,
                                 const Particle &proposed_particle) const
{
  const Transform* transform = this->proposal->get_transform();
  if (transform == NULL)
    return numerator - denominator;
  return numerator - denominator + transform->log_abs_jacobian_determinant(old_particle.parameters) -
    transform->log_abs_jacobian_determinant(proposed_particle.parameters);
}

Particle MetropolisMCMC::move(RandomNumberGenerator &rng,
                              const Particle &particle) const
{
  // Only this move's factors get new outputs in the proposed particle; the
  // others are copied with their cached values. They either cancel in the
  // acceptance ratio or (cut factors) are refreshed after acceptance.
  Particle proposed_particle = this->proposal->move(rng,
                                                    particle,
                                                    this->get_new_outputs_index(this->index.get()));
  AcceptUniforms uniforms(rng);
  const AcceptanceTest &test = this->acceptance;
  AcceptOutcome outcome = decide_by_factors(test, uniforms, particle, proposed_particle, this->index.get(),
                                            [&](double numerator, double denominator) // (BA-0) the ratio given the factors' sums; (0, 0): the other terms
                                            { return leaves_zero_target(numerator, denominator) ? arma::datum::inf :
                                                     this->log_ratio(numerator, denominator, particle, proposed_particle); }, true, this->factory.get(), this->stages.get());
  if (particle.tuning != NULL)
    observe_tuned_proposal(particle, proposed_particle, this->proposal.get(), outcome.acceptance_probability(test)); // (the indicator after early rejection: the ratio is not always known)
  if (outcome.accepted)
  {
    proposed_particle.set_acceptance(this->proposal.get(),true);
    this->refresh_cut_factors(proposed_particle);
    this->check_carried_over_factors(proposed_particle, this->index.get());
    return proposed_particle;
  }
  return particle;
}

void MetropolisMCMC::move_in_place(RandomNumberGenerator &rng,
                                 Particle &particle) const
{
  // Same steps and random numbers as MetropolisMCMC::move; a rejection leaves
  // particle as it is instead of returning a copy of it.
  Particle proposed_particle = this->proposal->move(rng,
                                                    particle,
                                                    this->get_new_outputs_index(this->index.get()));
  AcceptUniforms uniforms(rng);
  const AcceptanceTest &test = this->acceptance;
  AcceptOutcome outcome = decide_by_factors(test, uniforms, particle, proposed_particle, this->index.get(),
                                            [&](double numerator, double denominator) // (BA-0) the ratio given the factors' sums; (0, 0): the other terms
                                            { return leaves_zero_target(numerator, denominator) ? arma::datum::inf :
                                                     this->log_ratio(numerator, denominator, particle, proposed_particle); }, true, this->factory.get(), this->stages.get());
  if (particle.tuning != NULL)
    observe_tuned_proposal(particle, proposed_particle, this->proposal.get(), outcome.acceptance_probability(test));
  if (outcome.accepted)
  {
    proposed_particle.set_acceptance(this->proposal.get(),true);
    this->refresh_cut_factors(proposed_particle);
    this->check_carried_over_factors(proposed_particle, this->index.get());
    particle = std::move(proposed_particle);
  }
}

Particle MetropolisMCMC::subsample_move(RandomNumberGenerator &rng,
                                        const Particle &particle) const
{
  if ((this->factory != NULL) || this->acceptance.is_portkey())
    ilike::stop("A move with bernoulli_factory factors or accept = portkey(…) cannot be run on subsamples.");
  if (this->stages != NULL)
    ilike::stop("A move with screen = […] cannot be run on subsamples.");
  // (C2300) as move: the other factors' values are carried over, and the
  // denominator is over this move's own factors (B6)
  Particle proposed_particle = this->proposal->subsample_move(rng, particle, this->get_new_outputs_index(this->index.get()));
  
  AcceptUniforms uniforms(rng);
  double threshold = draw_threshold(this->acceptance, uniforms);
  
  double numerator = proposed_particle.subsample_evaluate_likelihoods(this->index.get());
  double denominator = particle.subsample_get_cached_likelihoods(this->index.get());
  
  if (numerator==-arma::datum::inf)
  {
    return particle;
  }
  
  if (AcceptanceTest::passes(threshold, leaves_zero_target(numerator, denominator) ? arma::datum::inf : this->log_ratio(numerator, denominator, particle, proposed_particle)))
  {
    proposed_particle.set_acceptance(this->proposal.get(),true);
    this->subsample_refresh_cut_factors(proposed_particle);
    return proposed_particle;
  }
  else
  {
    return particle;
  }
  
}

void MetropolisMCMC::smc_adapt(SMCOutput* current_state)
{
  proposal->smc_adapt(current_state);
}

void MetropolisMCMC::ensemble_adapt(EnsembleKalmanOutput* current_state)
{
  this->proposal->ensemble_adapt(current_state);
}

void MetropolisMCMC::specific_mcmc_adapt(const Particle &current_particle,
                                         size_t iteration_counter)
{
  this->proposal->mcmc_adapt(current_particle,
                             iteration_counter);
}

// Ownership rule for indices: set_index and set_index_if_null never take
// ownership of index_in. This object keeps its own duplicate (deleted in the
// destructor), and the caller remains responsible for index_in. Previously the
// pointer itself was stored, so when one index was handed to several moves (e.g.
// the moves of a sweep) each destructor deleted it -> double free.
void MetropolisMCMC::set_index(Index* index_in)
{
  this->index.reset();
  this->index.reset((index_in!=NULL) ? index_in->duplicate() : NULL);
  if (this->proposal!=NULL)
    this->proposal->set_index(index_in);
  this->update_index_with_cut(this->index.get());
  this->apply_gradient_index();
}

// (DA4, abc.md DA4a) a trial proposal for pass(eps, A)'s pilot: made as a
// move's proposal, its first stage's factors evaluated (draws made), never
// accepted
bool MetropolisMCMC::screen_trial(RandomNumberGenerator &rng, const Particle &current, Particle &trial,
                                  double &log_proposal_terms) const
{
  const Index* first = this->first_stage_factors();
  if (first == NULL)
    return false;
  trial = this->proposal->move(rng, current, this->get_new_outputs_index(this->index.get()));
  if (trial.factor_variables != NULL)
    trial.factor_variables->evaluate_likelihoods(first);
  log_proposal_terms = this->log_ratio(0.0, 0.0, current, trial);
  return true;
}

// (DA4, pass(…, reuse = TRUE)) a trial from screen_trial decided as the
// move's proposal (its first stage's values already at the chosen tolerance)
bool MetropolisMCMC::move_from_trial(RandomNumberGenerator &rng, Particle &particle, Particle &trial) const
{
  if (this->stages == NULL)
    return false;
  AcceptUniforms uniforms(rng);
  const AcceptanceTest &test = this->acceptance;
  AcceptOutcome outcome = decide_by_factors(test, uniforms, particle, trial, this->index.get(),
                                            [&](double numerator, double denominator)
                                            { return leaves_zero_target(numerator, denominator) ? arma::datum::inf :
                                                     this->log_ratio(numerator, denominator, particle, trial); }, true, this->factory.get(), this->stages.get());
  if (outcome.accepted)
  {
    trial.set_acceptance(this->proposal.get(), true);
    this->refresh_cut_factors(trial);
    this->check_carried_over_factors(trial, this->index.get());
    particle.swap(trial);
  }
  return true;
}

// (DA2) gradient = [...]: the proposal's gradient from those factors
void MetropolisMCMC::apply_gradient_index()
{
  if ((this->proposal!=NULL) && (this->gradient_index!=NULL))
    this->proposal->set_index(this->gradient_index.get());
}

void MetropolisMCMC::set_index_if_null(Index* index_in)
{
  if ( (this->index==NULL) && (index_in!=NULL) )
    this->index.reset(index_in->duplicate());
  if (this->proposal!=NULL)
    this->proposal->set_index_if_null(index_in);
  this->update_index_with_cut(this->index.get());
}

void MetropolisMCMC::set_cut_index(const Index* cut_index_in)
{
  this->store_cut_index(cut_index_in);
  this->update_index_with_cut(this->index.get());
}

void MetropolisMCMC::set_proposal_parameters(Parameters* proposal_parameters_in)
{
  if (this->proposal!=NULL)
  {
    this->proposal->set_proposal_parameters(proposal_parameters_in);
  }
}

std::vector<const ProposalKernel*> MetropolisMCMC::get_proposals() const
{
  std::vector<const ProposalKernel*> proposals;
  if (this->proposal!=NULL)
  {
    proposals = this->proposal->get_proposals();
  }
  return proposals;
}

void MetropolisMCMC::move_in_place(RandomNumberGenerator &rng,
                                 Particle &particle,
                                 Particle &scratch) const
{
  // As move_in_place(rng, particle), with the proposal built in scratch.
  this->proposal->move_into(rng,
                            particle,
                            this->get_new_outputs_index(this->index.get()),
                            scratch);
  AcceptUniforms uniforms(rng);
  const AcceptanceTest &test = this->acceptance;
  AcceptOutcome outcome = decide_by_factors(test, uniforms, particle, scratch, this->index.get(),
                                            [&](double numerator, double denominator) // (BA-0) the ratio given the factors' sums; (0, 0): the other terms
                                            { return leaves_zero_target(numerator, denominator) ? arma::datum::inf :
                                                     this->log_ratio(numerator, denominator, particle, scratch); }, true, this->factory.get(), this->stages.get());
  if (particle.tuning != NULL)
    observe_tuned_proposal(particle, scratch, this->proposal.get(), outcome.acceptance_probability(test));
  if (outcome.accepted)
  {
    scratch.set_acceptance(this->proposal.get(),true);
    this->refresh_cut_factors(scratch);
    this->check_carried_over_factors(scratch, this->index.get());
    particle.swap(scratch);
  }
}

bool MetropolisMCMC::takes_acceptance_rule(const AcceptanceTest &test, std::string &why) const
{
  if (test.is_portkey() && (typeid(*this) != typeid(MetropolisMCMC)))
  {
    why = "this move's accept step is not a Metropolis move's own";
    return false;
  }
  return true;
}

bool MetropolisMCMC::takes_acceptance_stages(std::string &why) const
{
  if (typeid(*this) != typeid(MetropolisMCMC))
  {
    why = "this move's accept step is not a Metropolis move's own";
    return false;
  }
  return true;
}

bool MetropolisMCMC::adapts() const
{
  return this->proposal->has_mcmc_adaptor();
}

StandardMCMCOutput* MetropolisMCMC::initialise_mcmc_output() const
{
  // A move that adapts gives each chain its own copy of the kernel; otherwise
  // all the particles' outputs share this one (used read-only by the moves).
  if (this->adapts())
    return new MetropolisStandardMCMCOutput(this->metropolis_mcmc_duplicate());
  return new MetropolisStandardMCMCOutput(const_cast<MetropolisMCMC*>(this), false);
}

void MetropolisMCMC::adaptive_move_in_place(RandomNumberGenerator &rng,
                                Particle &particle,
                                Particle &scratch)
{
  // As move_in_place(rng, particle, scratch) (same random numbers), and then
  // the adaptation step (dev/plan.md 3.2): alpha = min(1, ratio), 0 when
  // either density is 0. (No early rejection: the adaptors need the ratio.)
  this->proposal->prepare_mcmc_adaptation();
  this->proposal->move_into(rng,
                            particle,
                            this->get_new_outputs_index(this->index.get()),
                            scratch);
  AcceptUniforms uniforms(rng);
  const AcceptanceTest &test = this->acceptance;
  AcceptOutcome outcome = decide_by_factors(test, uniforms, particle, scratch, this->index.get(),
                                            [&](double numerator, double denominator) // (BA-0) the ratio given the factors' sums; (0, 0): the other terms
                                            { return leaves_zero_target(numerator, denominator) ? arma::datum::inf :
                                                     this->log_ratio(numerator, denominator, particle, scratch); }, false, this->factory.get(), this->stages.get());
  double acceptance_probability = outcome.acceptance_probability(test);
  if (outcome.in_support && (particle.tuning != NULL))
    observe_tuned_proposal(particle, scratch, this->proposal.get(), acceptance_probability);
  if (outcome.accepted)
  {
    scratch.set_acceptance(this->proposal.get(),true);
    this->refresh_cut_factors(scratch);
    this->check_carried_over_factors(scratch, this->index.get());
    particle.swap(scratch);
  }
  // after an acceptance the previous state is in scratch
  AdaptationStep step;
  step.previous = outcome.accepted ? &scratch : &particle;
  step.proposed = outcome.accepted ? &particle : &scratch;
  step.current = &particle;
  step.acceptance_probability = acceptance_probability;
  this->proposal->mcmc_adapt(step);
}

void MetropolisMCMC::diagnostic_names(std::vector<std::string> &names) const
{
  if ((this->factory != NULL) || this->acceptance.is_portkey())
    names = {"factory_loops"};
  // (DA1) with screens: the number of stages each proposal passed
  if (this->stages != NULL)
    names = {"stages_passed"};
}

void MetropolisMCMC::diagnostic_move_in_place(RandomNumberGenerator &rng,
                                              Particle &particle,
                                              Particle &scratch,
                                              bool adapting,
                                              double* row)
{
  // as move_in_place(rng, particle, scratch), or adaptive_move_in_place when
  // adapting (the same random numbers: the factory uses no early rejection),
  // recording the factory's loops
  if (adapting)
    this->proposal->prepare_mcmc_adaptation();
  this->proposal->move_into(rng,
                            particle,
                            this->get_new_outputs_index(this->index.get()),
                            scratch);
  AcceptUniforms uniforms(rng);
  const AcceptanceTest &test = this->acceptance;
  AcceptOutcome outcome = decide_by_factors(test, uniforms, particle, scratch, this->index.get(),
                                            [&](double numerator, double denominator)
                                            { return leaves_zero_target(numerator, denominator) ? arma::datum::inf :
                                                     this->log_ratio(numerator, denominator, particle, scratch); }, false, this->factory.get(), this->stages.get());
  double acceptance_probability = outcome.acceptance_probability(test);
  if ((particle.tuning != NULL) && (outcome.in_support || !adapting))
    observe_tuned_proposal(particle, scratch, this->proposal.get(), acceptance_probability);
  if (outcome.accepted)
  {
    scratch.set_acceptance(this->proposal.get(),true);
    this->refresh_cut_factors(scratch);
    this->check_carried_over_factors(scratch, this->index.get());
    particle.swap(scratch);
  }
  row[0] = (this->stages != NULL) ? double(outcome.stages_passed) : double(outcome.loops);
  if (!adapting)
    return;
  AdaptationStep step;
  step.previous = outcome.accepted ? &scratch : &particle;
  step.proposed = outcome.accepted ? &particle : &scratch;
  step.current = &particle;
  step.acceptance_probability = acceptance_probability;
  this->proposal->mcmc_adapt(step);
}

void MetropolisMCMC::append_adaptation_state(std::vector<std::string> *names,
                                 std::vector<double> *values,
                                 bool final,
                                 const std::string &prefix) const
{
  this->proposal->append_adaptation_state(names, values, final, prefix);
}

}

namespace ilike
{

// (unbiased MCMC, dev/algorithms/unbiased-mcmc.md UM-2)

bool MetropolisMCMC::can_couple(std::string &why) const
{
  if (typeid(*this) != typeid(MetropolisMCMC))
    return MCMC::can_couple(why);
  if (this->adapts())
  {
    why = "the move adapts as the chain runs; the kernel of a coupled pair must stay the same";
    return false;
  }
  // (UM-27.2) accept = maximal maps the decision's one uniform: Metropolis's
  // rule, with no stages and no Bernoulli factory
  if (this->coupling.maximal_accept && (!this->acceptance.is_metropolis() || this->has_acceptance_stages() || (this->factory != NULL)))
  {
    why = "accept = maximal needs the Metropolis accept rule, with no stages (screen) and no bernoulli_factory factors";
    return false;
  }
  return this->proposal->can_couple(this->coupling, why);
}

bool MetropolisMCMC::can_meet() const
{
  const CouplingKind kind = this->proposal->resolved_coupling(this->coupling);
  return (kind != CouplingKind::common) && (kind != CouplingKind::none);
}

void MetropolisMCMC::coupled_move_in_place(RandomNumberGenerator &rng,
                                          Particle &x,
                                          Particle &y,
                                          Particle &scratch_x,
                                          Particle &scratch_y) const
{
  // (UM-8.4) the shared coupled step, with this move's decision (as in
  // move_in_place) and commit
  this->coupled_step(rng, x, y, scratch_x, scratch_y, this->proposal.get(), this->get_new_outputs_index(this->index.get()),
                     [&](RandomNumberGenerator &stream, AcceptUniforms &uniforms, const Particle &current, Particle &proposed)
                     {
                       return decide_by_factors(this->acceptance, uniforms, current, proposed, this->index.get(),
                                                [&](double numerator, double denominator)
                                                { return leaves_zero_target(numerator, denominator) ? arma::datum::inf :
                                                         this->log_ratio(numerator, denominator, current, proposed); },
                                                true, this->factory.get(), this->stages.get()).accepted;
                     },
                     [&](Particle &proposed)
                     {
                       proposed.set_acceptance(this->proposal.get(),true);
                       this->refresh_cut_factors(proposed);
                       this->check_carried_over_factors(proposed, this->index.get());
                     },
                     this->index.get());
}

}
