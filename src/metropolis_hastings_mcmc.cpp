#include "hmc_proposal_kernel.h"
#include "hooks.h"
#include "accept_step.h"
#include "factor_variables.h"
#include <cmath>
#include <typeinfo>
#include "distributions.h"
#include "utils.h"
#include "metropolis_hastings_mcmc.h"
#include "zero_target.h"
#include "independent_proposal_kernel.h"
#include "normal_block_proposal_kernel.h"
#include "particle_tuning.h"
#include "mcmc_adaptor.h"
#include "gaussian_random_walk_proposal_kernel.h"
#include "metropolis_hastings_standard_mcmc_output.h"

namespace ilike
{
MetropolisHastingsMCMC::MetropolisHastingsMCMC()
:MCMC()
{
  this->index.reset();
  this->proposal.reset();
}

MetropolisHastingsMCMC::MetropolisHastingsMCMC(size_t number_of_iterations_in,
                                               ProposalKernel* proposal_in)
:MCMC(number_of_iterations_in)
{
  this->proposal.reset(proposal_in);
  this->index.reset();
}

MetropolisHastingsMCMC::MetropolisHastingsMCMC(size_t number_of_iterations_in,
                                               const std::string &variable_name_in,
                                               const arma::mat &proposal_covariance_in)
:MCMC(number_of_iterations_in)
{
  this->index.reset();
  std::vector<std::string> variable_names_in;
  variable_names_in.push_back(variable_name_in);
  std::vector<arma::mat> proposal_covariances_in;
  proposal_covariances_in.push_back(proposal_covariance_in);
  this->proposal.reset(new GaussianRandomWalkProposalKernel(variable_names_in,
                                                        proposal_covariances_in));
}

MetropolisHastingsMCMC::MetropolisHastingsMCMC(size_t number_of_iterations_in,
                                               const std::vector<std::string> &variable_names_in,
                                               const std::vector<arma::mat> &proposal_covariances_in)
:MCMC(number_of_iterations_in)
{
  this->index.reset();
  this->proposal.reset(new GaussianRandomWalkProposalKernel(variable_names_in,
                                                        proposal_covariances_in));
  // default to Gaussian random walk
  //this->proposal.reset(ProposalKernel(EvaluateLogMCMCProposalPtr proposal_evaluate_in,
  //                                SimulateMCMCProposalPtr proposal_simulate_in,
  //                                proposal_variances_in));
}

MetropolisHastingsMCMC::MetropolisHastingsMCMC(MCMCTermination* termination_in,
                                               ProposalKernel* proposal_in)
:MCMC(termination_in)
{
  this->proposal.reset(proposal_in);
  this->index.reset();
}

MetropolisHastingsMCMC::~MetropolisHastingsMCMC()
{
  this->proposal.reset();
  
  this->index.reset();
}

//Copy constructor for the MetropolisHastingsMCMC class.
MetropolisHastingsMCMC::MetropolisHastingsMCMC(const MetropolisHastingsMCMC &another)
:MCMC(another)
{
  this->make_copy(another);
}

void MetropolisHastingsMCMC::operator=(const MetropolisHastingsMCMC &another)
{
  if(this == &another){ //if a==a
    return;
  }
  
  this->proposal.reset();
  
  this->index.reset();
  
  MCMC::operator=(another);
  this->make_copy(another);
}

Kernel* MetropolisHastingsMCMC::duplicate() const
{
  return( new MetropolisHastingsMCMC(*this));
}

MCMC* MetropolisHastingsMCMC::mcmc_duplicate() const
{
  return( new MetropolisHastingsMCMC(*this));
}

MetropolisHastingsMCMC* MetropolisHastingsMCMC::metropolis_hastings_mcmc_duplicate() const
{
  MetropolisHastingsMCMC* result = new MetropolisHastingsMCMC(*this);
  return result;
}

void MetropolisHastingsMCMC::make_copy(const MetropolisHastingsMCMC &another)
{
  if (another.proposal!=NULL)
    this->proposal.reset(another.proposal->proposal_kernel_duplicate());
  else
    this->proposal.reset();
  
  if (another.index!=NULL)
    this->index.reset(another.index->duplicate());
  else
    this->index.reset();
}

// (BA-0) this move's log ratio given its factors' two sums: the factors, then
// the proposal's densities (not evaluated when the current point has zero
// target, C364); with (0, 0) the proposal's terms alone, for early rejection
namespace
{
struct MHLogRatio
{
  const ProposalKernel* proposal;
  const Particle &from;
  const Particle &to;
  double operator()(double numerator, double denominator) const
  {
    return leaves_zero_target(numerator, denominator) ? arma::datum::inf :
      numerator - denominator +
      this->proposal->evaluate_kernel(this->from, this->to) -
      this->proposal->evaluate_kernel(this->to, this->from);
  }
};
}

Particle MetropolisHastingsMCMC::move(RandomNumberGenerator &rng,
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
                                            MHLogRatio{this->proposal.get(), particle, proposed_particle}, true, this->factory.get(), this->stages.get());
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

void MetropolisHastingsMCMC::move_in_place(RandomNumberGenerator &rng,
                                 Particle &particle) const
{
  // Same steps and random numbers as MetropolisHastingsMCMC::move; a rejection leaves
  // particle as it is instead of returning a copy of it.
  Particle proposed_particle = this->proposal->move(rng,
                                                    particle,
                                                    this->get_new_outputs_index(this->index.get()));
  AcceptUniforms uniforms(rng);
  const AcceptanceTest &test = this->acceptance;
  AcceptOutcome outcome = decide_by_factors(test, uniforms, particle, proposed_particle, this->index.get(),
                                            MHLogRatio{this->proposal.get(), particle, proposed_particle}, true, this->factory.get(), this->stages.get());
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

Particle MetropolisHastingsMCMC::subsample_move(RandomNumberGenerator &rng,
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
  
  if (AcceptanceTest::passes(threshold, leaves_zero_target(numerator, denominator) ? arma::datum::inf :
      numerator - denominator +
      this->proposal->subsample_evaluate_kernel(particle, proposed_particle) -
      this->proposal->subsample_evaluate_kernel(proposed_particle, particle)))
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

void MetropolisHastingsMCMC::smc_adapt(SMCOutput* current_state)
{
  this->proposal->smc_adapt(current_state);
}

void MetropolisHastingsMCMC::ensemble_adapt(EnsembleKalmanOutput* current_state)
{
  this->proposal->ensemble_adapt(current_state);
}

void MetropolisHastingsMCMC::specific_mcmc_adapt(const Particle &current_particle,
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
void MetropolisHastingsMCMC::set_index(Index* index_in)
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
bool MetropolisHastingsMCMC::screen_trial(RandomNumberGenerator &rng, const Particle &current, Particle &trial,
                                  double &log_proposal_terms) const
{
  const Index* first = this->first_stage_factors();
  if (first == NULL)
    return false;
  trial = this->proposal->move(rng, current, this->get_new_outputs_index(this->index.get()));
  if (trial.factor_variables != NULL)
    trial.factor_variables->evaluate_likelihoods(first);
  log_proposal_terms = this->proposal->evaluate_kernel(current, trial) - this->proposal->evaluate_kernel(trial, current);
  return true;
}

// (DA4, pass(…, reuse = TRUE)) a trial from screen_trial decided as the
// move's proposal (its first stage's values already at the chosen tolerance)
bool MetropolisHastingsMCMC::move_from_trial(RandomNumberGenerator &rng, Particle &particle, Particle &trial) const
{
  if (this->stages == NULL)
    return false;
  AcceptUniforms uniforms(rng);
  const AcceptanceTest &test = this->acceptance;
  AcceptOutcome outcome = decide_by_factors(test, uniforms, particle, trial, this->index.get(),
                                            MHLogRatio{this->proposal.get(), particle, trial}, true, this->factory.get(), this->stages.get());
  if (outcome.accepted)
  {
    trial.set_acceptance(this->proposal.get(), true);
    this->refresh_cut_factors(trial);
    this->check_carried_over_factors(trial, this->index.get());
    particle.swap(trial);
  }
  return true;
}

void MetropolisHastingsMCMC::factor_needs(std::vector<FactorNeed> &needs) const
{
  MCMC::factor_needs(needs);
  for (const ProposalKernel* proposal : this->get_proposals())
    if (const HMCProposalKernel* trajectory = dynamic_cast<const HMCProposalKernel*>(proposal))
      trajectory->trajectory_needs(needs);
}

// (DA2) gradient = [...]: the proposal's gradient from those factors
void MetropolisHastingsMCMC::apply_gradient_index()
{
  if ((this->proposal!=NULL) && (this->gradient_index!=NULL))
    this->proposal->set_index(this->gradient_index.get());
}

void MetropolisHastingsMCMC::set_index_if_null(Index* index_in)
{
  if ( (this->index==NULL) && (index_in!=NULL) )
    this->index.reset(index_in->duplicate());
  if (this->proposal!=NULL)
    this->proposal->set_index_if_null(index_in);
  this->update_index_with_cut(this->index.get());
}

void MetropolisHastingsMCMC::set_cut_index(const Index* cut_index_in)
{
  this->store_cut_index(cut_index_in);
  this->update_index_with_cut(this->index.get());
}

void MetropolisHastingsMCMC::set_proposal_parameters(Parameters* proposal_parameters_in)
{
  if (this->proposal!=NULL)
  {
    this->proposal->set_proposal_parameters(proposal_parameters_in);
  }
}

std::vector<const ProposalKernel*> MetropolisHastingsMCMC::get_proposals() const
{
  std::vector<const ProposalKernel*> proposals;
  if (this->proposal!=NULL)
  {
    proposals = this->proposal->get_proposals();
  }
  return proposals;
}

void MetropolisHastingsMCMC::move_in_place(RandomNumberGenerator &rng,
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
                                            MHLogRatio{this->proposal.get(), particle, scratch}, true, this->factory.get(), this->stages.get());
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

bool MetropolisHastingsMCMC::adapts() const
{
  return this->proposal->has_mcmc_adaptor();
}

StandardMCMCOutput* MetropolisHastingsMCMC::initialise_mcmc_output() const
{
  // A move that adapts gives each chain its own copy of the kernel; otherwise
  // all the particles' outputs share this one (used read-only by the moves).
  if (this->adapts())
    return new MetropolisHastingsStandardMCMCOutput(this->metropolis_hastings_mcmc_duplicate());
  return new MetropolisHastingsStandardMCMCOutput(const_cast<MetropolisHastingsMCMC*>(this), false);
}

void MetropolisHastingsMCMC::adaptive_move_in_place(RandomNumberGenerator &rng,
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
                                            MHLogRatio{this->proposal.get(), particle, scratch}, false, this->factory.get(), this->stages.get());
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
  step.rng = &rng;
  this->proposal->mcmc_adapt(step);
}

bool MetropolisHastingsMCMC::takes_acceptance_stages(std::string &why) const
{
  if (typeid(*this) != typeid(MetropolisHastingsMCMC))
  {
    why = "this move's accept step is not a Metropolis-Hastings move's own";
    return false;
  }
  const HMCProposalKernel* kernel = dynamic_cast<const HMCProposalKernel*>(this->proposal.get());
  if ((kernel != NULL) && kernel->decides_acceptance())
  {
    why = "extra chances (chances = c) and multinomial sampling (sampling = multinomial) decide inside the trajectory";
    return false;
  }
  return true;
}

bool MetropolisHastingsMCMC::takes_acceptance_rule(const AcceptanceTest &test, std::string &why) const
{
  const HMCProposalKernel* kernel = dynamic_cast<const HMCProposalKernel*>(this->proposal.get());
  if ((kernel != NULL) && kernel->decides_acceptance())
  {
    why = "extra chances (chances = c) and multinomial sampling (sampling = multinomial) decide inside the trajectory; "
          "write chances = 0 and sampling = end to use another rule";
    return false;
  }
  if (test.is_portkey() && (typeid(*this) != typeid(MetropolisHastingsMCMC)))
  {
    why = "this move's accept step is not a Metropolis-Hastings move's own";
    return false;
  }
  return true;
}

// (C226) hmc's diagnostics; not for gibbs on a vector, whose kernel is
// built on hmc's but makes no trajectory
static const HMCProposalKernel* diagnosed_hmc(const ProposalKernel* proposal)
{
  const HMCProposalKernel* kernel = dynamic_cast<const HMCProposalKernel*>(proposal);
  if ((kernel == NULL) || (dynamic_cast<const NormalBlockProposalKernel*>(proposal) != NULL))
    return NULL;
  return kernel;
}

void MetropolisHastingsMCMC::diagnostic_names(std::vector<std::string> &names) const
{
  if (diagnosed_hmc(this->proposal.get()) != NULL)
    names = {"leapfrog_steps", "accept_stat", "energy_error", "divergent"};
  // (BA-2) the Bernoulli factory's loops in each decision
  if ((this->factory != NULL) || this->acceptance.is_portkey())
    names.push_back("factory_loops");
  // (DA1) with screens: the number of stages each proposal passed
  if (this->stages != NULL)
    names.push_back("stages_passed");
}

bool MetropolisHastingsMCMC::warming_up() const
{
  return this->proposal->mcmc_warming_up();
}

void MetropolisHastingsMCMC::diagnostic_move_in_place(RandomNumberGenerator &rng,
                                                      Particle &particle,
                                                      Particle &scratch,
                                                      bool adapting,
                                                      double* row)
{
  // as move_in_place(rng, particle, scratch), or adaptive_move_in_place when
  // adapting (the same random numbers), recording one row
  const HMCProposalKernel* kernel = diagnosed_hmc(this->proposal.get());
  if (adapting)
    this->proposal->prepare_mcmc_adaptation();
  double steps = 0.0;
  if (kernel != NULL)
  {
    steps = double(kernel->get_steps());
    if (const double* tuning = kernel->tuning_values(particle))
      steps = std::max(1.0, std::round(tuning[1]));
  }
  this->proposal->move_into(rng,
                            particle,
                            this->get_new_outputs_index(this->index.get()),
                            scratch);
  AcceptUniforms uniforms(rng);
  const AcceptanceTest &test = this->acceptance;
  AcceptOutcome outcome = decide_by_factors(test, uniforms, particle, scratch, this->index.get(),
                                            MHLogRatio{this->proposal.get(), particle, scratch}, false, this->factory.get(), this->stages.get());
  double acceptance_probability = outcome.acceptance_probability(test);
  if (particle.tuning != NULL)
    observe_tuned_proposal(particle, scratch, this->proposal.get(), acceptance_probability);
  if (outcome.accepted)
  {
    scratch.set_acceptance(this->proposal.get(),true);
    this->refresh_cut_factors(scratch);
    this->check_carried_over_factors(scratch, this->index.get());
    particle.swap(scratch);
  }
  size_t column = 0;
  if (kernel != NULL)
  {
    // (DA1) with screens the ratio is not known (the stages decide)
    double energy_error = outcome.ratio_known ? -outcome.log_ratio : arma::datum::nan;
    row[0] = steps;
    row[1] = acceptance_probability;
    row[2] = energy_error;
    row[3] = outcome.ratio_known ? ((energy_error <= 1000.0) ? 0.0 : 1.0) : arma::datum::nan; // (above 1000, or not finite)
    column = 4;
  }
  if ((this->factory != NULL) || this->acceptance.is_portkey())
    row[column] = double(outcome.loops); // (BA-2)
  if (this->stages != NULL)
    row[column] = double(outcome.stages_passed); // (DA1)
  if (!adapting)
    return;
  AdaptationStep step;
  step.previous = outcome.accepted ? &scratch : &particle;
  step.proposed = outcome.accepted ? &particle : &scratch;
  step.current = &particle;
  step.acceptance_probability = acceptance_probability;
  step.rng = &rng;
  this->proposal->mcmc_adapt(step);
}

void MetropolisHastingsMCMC::append_adaptation_state(std::vector<std::string> *names,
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

bool MetropolisHastingsMCMC::can_couple(std::string &why) const
{
  // by exact class: the moves built on this one (ratio-estimating, NUTS,
  // conditional SMC, …) have other steps
  if (typeid(*this) != typeid(MetropolisHastingsMCMC))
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

bool MetropolisHastingsMCMC::can_meet() const
{
  const CouplingKind kind = this->proposal->resolved_coupling(this->coupling);
  // (UM-27.3) a Gibbs block's common draws meet once its conditionals agree
  if ((kind == CouplingKind::common) && this->proposal->common_can_meet())
    return true;
  return (kind != CouplingKind::common) && (kind != CouplingKind::none);
}

void MetropolisHastingsMCMC::coupled_move_in_place(RandomNumberGenerator &rng,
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
                                                MHLogRatio{this->proposal.get(), current, proposed}, true, this->factory.get(), this->stages.get()).accepted;
                     },
                     [&](Particle &proposed)
                     {
                       proposed.set_acceptance(this->proposal.get(),true);
                       this->refresh_cut_factors(proposed);
                       this->check_carried_over_factors(proposed, this->index.get());
                     },
                     this->index.get());
}


// (UM-38) X_0 and Y_0: independent draws from the independent proposal q,
// each built from the chain's given starting point (its other variables)
bool MetropolisHastingsMCMC::tau_one_starts(RandomNumberGenerator &rng, Particle &x, Particle &y, Particle &scratch_x,
                                            Particle &scratch_y, Parameters &drawn_y) const
{
  // an independent proposal: its draw does not depend on the chain's state, so
  // Y_0's draw is a draw of X's first proposal
  if (dynamic_cast<const IndependentProposalKernel*>(this->proposal.get()) == NULL)
    return false;
  const Index* new_outputs_index = this->get_new_outputs_index(this->index.get());
  // (each start's factors evaluated, as an accepted proposal's are by the
  // decision, so that its cached target is its own)
  CoupledProposals start;
  start.x_star = this->proposal->simulate(rng, x);
  this->proposal->build_coupled(start, false, x, new_outputs_index, scratch_x);
  scratch_x.evaluate_likelihoods(this->index.get());
  scratch_x.target_evaluated = scratch_x.get_cached_likelihoods(this->index.get());
  scratch_x.set_acceptance(this->proposal.get(), true);
  this->refresh_cut_factors(scratch_x);
  this->check_carried_over_factors(scratch_x, this->index.get());
  x.swap(scratch_x);
  drawn_y = this->proposal->simulate(rng, y);
  start.x_star = drawn_y;
  this->proposal->build_coupled(start, false, y, new_outputs_index, scratch_y);
  scratch_y.evaluate_likelihoods(this->index.get());
  scratch_y.target_evaluated = scratch_y.get_cached_likelihoods(this->index.get());
  scratch_y.set_acceptance(this->proposal.get(), true);
  this->refresh_cut_factors(scratch_y);
  this->check_carried_over_factors(scratch_y, this->index.get());
  y.swap(scratch_y);
  return true;
}

// (UM-38) X's first step, proposing Y_0's values (a draw from q, independent
// of X_0): the move's usual decision
void MetropolisHastingsMCMC::tau_one_first_step(RandomNumberGenerator &rng, Particle &x, const Particle &y,
                                                const Parameters &drawn_y, Particle &scratch_x) const
{
  const Index* new_outputs_index = this->get_new_outputs_index(this->index.get());
  CoupledProposals given;
  given.x_star = drawn_y;
  this->proposal->build_coupled(given, false, x, new_outputs_index, scratch_x);
  AcceptUniforms uniforms(rng);
  const bool accepted = decide_by_factors(this->acceptance, uniforms, x, scratch_x, this->index.get(),
                                          MHLogRatio{this->proposal.get(), x, scratch_x}, true, this->factory.get(),
                                          this->stages.get()).accepted;
  if (accepted)
  {
    scratch_x.set_acceptance(this->proposal.get(), true);
    this->refresh_cut_factors(scratch_x);
    this->check_carried_over_factors(scratch_x, this->index.get());
    x.swap(scratch_x);
  }
}

}
