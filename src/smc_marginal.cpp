#include <numeric>
#include "smc_marginal.h"
#include "smc_mcmc_move.h"
#include "smc_output.h"
#include "smc_criterion.h"
#include "smc_termination.h"
#include "utils.h"
#include "parameter_particle_simulator.h"
#include "sequential_smc_worker.h"
#include "move_output.h"
#include "single_point_move_output.h"
#include "vector_factors.h"
#include "factor_variables.h"
#include "independent_proposal_kernel.h"
#include "chunk_parallel.h"

namespace ilike
{
SMCMarginal::SMCMarginal()
:SMC()
{
}

SMCMarginal::SMCMarginal(RandomNumberGenerator* rng_in,
                         size_t* seed_in,
                         Data* data_in,
                         const Parameters &algorithm_parameters,
                         size_t number_of_particles_in,
                         size_t lag_in,
                         ProposalKernel* kernel_in,
                         SMCCriterion* adaptive_resampling_in,
                         SMCCriterion* adaptive_target_in,
                         size_t number_of_bisections_in,
                         SMCTermination* termination_in,
                         const std::vector<std::string> &sequence_variables_in,
                         const std::vector<std::vector<double>> &schedules_in,
                         const std::vector<LikelihoodEstimator*> &likelihood_estimators_in,
                         IndependentProposalKernel* proposal_in,
                         Index* without_cancelled_index,
                         const Index* full_index,
                         bool proposal_is_evaluated_in,
                         const std::string &results_name_in)
// the previous generation is read when the new one is weighted: at least two
// are kept (the lag), whatever is stored
:SMC(rng_in, seed_in, data_in, algorithm_parameters, number_of_particles_in, std::max<size_t>(lag_in, 2),
     std::max<size_t>(lag_in, 2), kernel_in->get_proposals(), adaptive_resampling_in, proposal_is_evaluated_in,
     true, true, false, results_name_in)
{
  kernel_in->set_proposal_parameters(&this->algorithm_parameters);
  proposal_in->set_proposal_parameters(&this->algorithm_parameters);

  this->index.reset(without_cancelled_index);
  this->cancelled_index.reset(make_cancelled_index(full_index, without_cancelled_index));
  this->all_index.reset(full_index->duplicate());

  this->factors.reset(new VectorFactors(likelihood_estimators_in));

  this->particle_simulator.reset(new ParameterParticleSimulator(proposal_in,
                                                            likelihood_estimators_in));

  this->parallel = false;
  this->the_worker.reset(new SequentialSMCWorker(this));

  this->sequencer = Sequencer(this->the_worker.get(),
                              schedules_in,
                              sequence_variables_in,
                              number_of_bisections_in,
                              adaptive_target_in,
                              termination_in);

  this->kernel.reset(kernel_in);
}

SMCMarginal::SMCMarginal(const SMCMarginal &another)
:SMC(another)
{
  this->make_copy(another);
}

SMCMarginal::~SMCMarginal(void)
{
}

void SMCMarginal::operator=(const SMCMarginal &another)
{
  if(this == &another)
    return;
  SMC::operator=(another);
  this->make_copy(another);
}

SMC* SMCMarginal::smc_duplicate() const
{
  return( new SMCMarginal(*this));
}

LikelihoodEstimator* SMCMarginal::duplicate() const
{
  return( new SMCMarginal(*this));
}

void SMCMarginal::make_copy(const SMCMarginal &another)
{
  if (another.kernel!=NULL)
    this->kernel.reset(another.kernel->proposal_kernel_duplicate());
  else
    this->kernel.reset();
  // (the lists SMC's copy made point into another's kernel)
  if (this->kernel!=NULL)
    this->use_own_proposals(this->kernel->get_proposals(), !another.proposals_to_transform_for.empty());

  if (another.index!=NULL)
    this->index.reset(another.index->duplicate());
  else
    this->index.reset();
  if (another.cancelled_index!=NULL)
    this->cancelled_index.reset(another.cancelled_index->duplicate());
  else
    this->cancelled_index.reset();
  if (another.all_index!=NULL)
    this->all_index.reset(another.all_index->duplicate());
  else
    this->all_index.reset();
  this->cancelled_values = another.cancelled_values;
}

SMCOutput* SMCMarginal::specific_run()
{
  SMCOutput* simulation = this->initialise_smc();
  this->simulate_smc(simulation);
  this->evaluate_smc(simulation);
  simulation->normalise_and_resample_weights();
  return simulation;
}

SMCOutput* SMCMarginal::specific_initialise_smc()
{
  return new SMCOutput(this, this->lag, this->lag_proposed, this->results_name);
}

double SMCMarginal::correct_to_previous_target(SMCOutput* current_state)
{
  Particles &current = current_state->back();
  Particles &previous = *(current_state->end()-2);
  const size_t n = current.size();
  // the mixture's weights: the previous generation's own normalised weights,
  // before its resampling (which only chose the ancestors)
  const arma::colvec &w = previous.normalised_log_weights;
  arma::colvec terms(previous.size());
  arma::colvec c(n);
  for (size_t i = 0; i < n; ++i)
  {
    Particle &particle = current[i]->back();
    // the factors that cancel in the sequence's weights (the prior): here
    // the particles come from the mixture, not the prior, so they are part
    // of π_{t−1}. Evaluated first, in evaluate_new_generation: outside the
    // prior's support the weight is 0 and nothing else is evaluated
    double cancelled = this->cancelled_values[i];
    if (cancelled == -arma::datum::inf)
    {
      particle.previous_target_evaluated = -arma::datum::inf;
      c[i] = -arma::datum::inf;
      continue;
    }
    // the others at the current (previous) target: the schedule holds ν_{t−1}
    double sequence_part = particle.evaluate_smcadaptive_part_given_smcfixed_likelihoods(this->index.get());
    particle.previous_target_evaluated = sequence_part;
    for (size_t j = 0; j < previous.size(); ++j)
      terms[j] = w[j] + this->kernel->evaluate_kernel(particle, previous[j]->back());
    c[i] = current.previous_normalised_log_weights[i] + cancelled + sequence_part - log_sum_exp(terms);
  }
  double log_estimate = log_sum_exp(c);
  if (log_estimate == -arma::datum::inf)
    Rcpp::stop("SMC_marginal: every particle has zero weight at the previous target after the move (the kernel's draws all fall where the target is zero).");
  current.previous_normalised_log_weights = c - log_estimate;
  return log_estimate;
}

void SMCMarginal::simulate_smc(SMCOutput* current_state)
{
  if (current_state->number_of_smc_iterations()==0)
  {
    // the first generation, from the prior (or the importance proposal)
    this->simulate_proposal(current_state);
    // (drawn from the prior: none outside its support)
    this->cancelled_values.reset();
    // (M1) factors set from the population (sav(at = adaptive)): from these
    // equally weighted draws, for the first reweighting
    this->factors->smc_adapt(current_state->back());
  }
  else
  {
    // K tuned from the weighted generation, which approximates the current
    // target (smc_adapt), before resampling chooses the components
    this->kernel->smc_adapt(current_state);
    // (M1) and the factors (sav(at = adaptive): theta_hat the weighted mean),
    // fixed until the next step, so every new particle's estimate uses it
    this->factors->smc_adapt(current_state->back());

    current_state->normalise_and_resample_weights();

    Particles* current_particles = &current_state->back();
    Particles* next_particles = current_state->add_particles(current_particles);
    this->the_worker->move(next_particles,
                           current_particles);

    this->evaluate_new_generation(*next_particles);
    current_state->increment_smc_iteration();
  }
}

void SMCMarginal::evaluate_new_generation(Particles &generation)
{
  const size_t n = generation.size();
  this->cancelled_values = arma::colvec(n, arma::fill::zeros);
  for (size_t i = 0; i < n; ++i)
  {
    Particle &particle = generation[i]->back();
    if (this->cancelled_index != NULL)
      this->cancelled_values[i] = particle.evaluate_likelihoods(this->cancelled_index.get());
    if (this->cancelled_values[i] != -arma::datum::inf)
      particle.evaluate_smcfixed_part_of_likelihoods(this->index.get());
  }
}

void SMCMarginal::evaluate_smc(SMCOutput* current_state)
{
  this->evaluate_smcfixed_part_smc(current_state);
  this->evaluate_smcadaptive_part_given_smcfixed_smc(current_state);
}

void SMCMarginal::evaluate_smcfixed_part_smc(SMCOutput* current_state)
{
  this->the_worker->smcfixed_weight(this->index.get(),
                                    current_state->back());
}

void SMCMarginal::evaluate_smcadaptive_part_given_smcfixed_smc(SMCOutput* current_state)
{
  if (!this->sequencer_limit_is_fixed)
    Rcpp::stop("SMCMarginal::evaluate_smcadaptive_part_given_smcfixed_smc - need fixed sequencer limit if we are not conditioning on parameters.");

  // log Σ exp(c): the estimate of the previous target's normalising constant
  // from the newest particles (0 for the first generation: its previous
  // weights are 1/P and its previous target the first, a normalised prior)
  double log_previous_estimate = 0.0;
  while (true)
  {
    check_interrupt(); // between SMC steps (dev/plan.md 3.11)
    this->sequencer.find_desired_criterion(current_state);
    this->sequencer.find_next_target_bisection(current_state, this->index.get());

    // Z_t's estimate, made afresh at each step
    current_state->log_likelihood = log_previous_estimate + current_state->calculate_latest_log_normalising_constant_ratio();
    current_state->set_llhd(current_state->log_likelihood);
    current_state->set_time_and_reset_start();

    current_state->back().schedule_parameters = this->sequencer.schedule_parameters.deep_copy();

    if (this->sequencer.check_termination())
    {
      // (M3) the last step: factors that reuse earlier steps' draws (sav(…,
      // path = nodes(…, exact = true))) remake those parts with fresh draws,
      // made once and shared, and the step's weights at the final target
      // and its evidence are made again from them
      if (this->factors->redraws_on_final_step())
      {
        this->factors->set_final_step(true);
        Particles &last = current_state->back();
        const bool screened = (this->cancelled_values.n_elem == last.size());
        for (size_t i = 0; i < last.size(); ++i)
        {
          if (screened && (this->cancelled_values[i] == -arma::datum::inf))
            continue;
          Particle &particle = last[i]->back();
          particle.factor_variables->redraw_on_final_step(this->index.get());
          particle.evaluate_smcfixed_part_of_likelihoods(this->index.get());
        }
        this->weight_for_adapting_sequence(this->index.get(), last);
        last.update_weights(this->the_worker->get_unnormalised_log_incremental_weights());
        current_state->log_likelihood = log_previous_estimate + current_state->calculate_latest_log_normalising_constant_ratio();
        current_state->set_llhd(current_state->log_likelihood);
        this->factors->set_final_step(false);
      }
      current_state->terminate();
      break;
    }

    this->simulate_smc(current_state);
    log_previous_estimate = this->correct_to_previous_target(current_state);
  }
}

MoveOutput* SMCMarginal::move(RandomNumberGenerator &rng,
                              const Particle &particle) const
{
  // (the new particle's estimates deferred to their first evaluation, which
  // evaluate_new_generation skips outside the prior's support)
  return new SinglePointMoveOutput(this->kernel->move(rng, particle, this->all_index.get()));
}

void SMCMarginal::weight_for_adapting_sequence(const Index* index,
                                               Particles &current_particles)
{
  // the reweighting from π_{t−1} to the trial target (the correction is in
  // the previous weights and previous_target_evaluated); particles outside
  // the prior's support (generations after the first) keep weight 0 without
  // their factors being evaluated
  const size_t n = current_particles.size();
  const bool screened = (this->cancelled_values.n_elem == n); // (empty for the first generation)
  arma::colvec incremental(n);
  for (size_t i = 0; i < n; ++i)
  {
    if (screened && (this->cancelled_values[i] == -arma::datum::inf))
    {
      incremental[i] = -arma::datum::inf;
      continue;
    }
    Particle &particle = current_particles[i]->back();
    double a = particle.evaluate_smcadaptive_part_given_smcfixed_likelihoods(this->index.get());
    incremental[i] = (a == -arma::datum::inf) ? -arma::datum::inf : a - particle.previous_target_evaluated;
  }
  this->the_worker->set_unnormalised_log_incremental_weights(incremental);
}

// --- not written: runs conditioned on parameters, and subsampling ----------

static void marginal_not_written(const std::string &what)
{
  Rcpp::stop("SMC_marginal: " + what + " is not written yet.");
}

SMCOutput* SMCMarginal::specific_run(const Parameters &conditioned_on_parameters)
{
  marginal_not_written("a run conditioned on parameters (marginal SMC inside another algorithm)");
  return NULL;
}

SMCOutput* SMCMarginal::specific_initialise_smc(const Parameters &conditioned_on_parameters)
{
  marginal_not_written("a run conditioned on parameters");
  return NULL;
}

void SMCMarginal::simulate_smc(SMCOutput* current_state,
                               const Parameters &conditioned_on_parameters)
{
  marginal_not_written("a run conditioned on parameters");
}

void SMCMarginal::evaluate_smc(SMCOutput* current_state,
                               const Parameters &conditioned_on_parameters)
{
  marginal_not_written("a run conditioned on parameters");
}

void SMCMarginal::evaluate_smcfixed_part_smc(SMCOutput* current_state,
                                             const Parameters &conditioned_on_parameters)
{
  marginal_not_written("a run conditioned on parameters");
}

void SMCMarginal::evaluate_smcadaptive_part_given_smcfixed_smc(SMCOutput* current_state,
                                                               const Parameters &conditioned_on_parameters)
{
  marginal_not_written("a run conditioned on parameters");
}

void SMCMarginal::subsample_simulate_smc(SMCOutput* current_state)
{
  marginal_not_written("subsampling");
}

void SMCMarginal::subsample_evaluate_smc(SMCOutput* current_state)
{
  marginal_not_written("subsampling");
}

void SMCMarginal::subsample_evaluate_smcfixed_part_smc(SMCOutput* current_state)
{
  marginal_not_written("subsampling");
}

void SMCMarginal::subsample_evaluate_smcadaptive_part_given_smcfixed_smc(SMCOutput* current_state)
{
  marginal_not_written("subsampling");
}

void SMCMarginal::subsample_simulate_smc(SMCOutput* current_state,
                                         const Parameters &conditioned_on_parameters)
{
  marginal_not_written("subsampling");
}

void SMCMarginal::subsample_evaluate_smc(SMCOutput* current_state,
                                         const Parameters &conditioned_on_parameters)
{
  marginal_not_written("subsampling");
}

void SMCMarginal::subsample_evaluate_smcfixed_part_smc(SMCOutput* current_state,
                                                       const Parameters &conditioned_on_parameters)
{
  marginal_not_written("subsampling");
}

void SMCMarginal::subsample_evaluate_smcadaptive_part_given_smcfixed_smc(SMCOutput* current_state,
                                                                         const Parameters &conditioned_on_parameters)
{
  marginal_not_written("subsampling");
}

MoveOutput* SMCMarginal::subsample_move(RandomNumberGenerator &rng,
                                        const Particle &particle) const
{
  marginal_not_written("subsampling");
  return NULL;
}

void SMCMarginal::subsample_weight_for_adapting_sequence(const Index* index,
                                                         Particles &current_particles)
{
  marginal_not_written("subsampling");
}

}
