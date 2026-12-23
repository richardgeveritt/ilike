#include <functional>
#include <limits>
#include <cmath>
#include "vector_factors.h"
#include <numeric>
#include "particle_filter.h"
#include "sde_kernel.h"
#include "series_data.h"
#include "normal_source.h"
#include "hilbert_sort.h"
#include "caller_tempering.h"
#include "factors.h"
#include "chunk_parallel.h"
#include "progress_reporter.h"
#include "smc_output.h"
#include "cess_smc_criterion.h"
#include "exact_likelihood_estimator.h"
#include "annealed_likelihood_estimator.h"
#include "utils.h"
#include "parameter_particle_simulator.h"
#include "categorical_transition_kernel.h"
#include "composite_proposal_kernel.h"
#include "custom_no_params_proposal_kernel.h"
#include "finite_state_recursions.h"
#include "vector_factor_variables.h"
#include "hmm_factor_variables.h"
#include "sequential_smc_worker.h"
#include "mcmc.h"
#include "positive_smc_criterion.h"
#include "move_output.h"
#include "single_point_move_output.h"
#include "custom_distribution_proposal_kernel.h"
#include "hmm_factors.h"
#include "hmm_index.h"
#include "vector_index.h"
#include "likelihood_estimator_output.h"
#include "quadratic_policy.h"
#include "twisted_kernel.h"
#include "gaussian_independent_proposal_kernel.h"
#include "parameter_particle_simulator.h"

namespace ilike
{
ParticleFilter::ParticleFilter()
:SMC()
{
  this->index.reset();
}

ParticleFilter::ParticleFilter(RandomNumberGenerator* rng_in,
                               size_t* seed_in,
                               Data* data_in,
                               const Parameters &algorithm_parameters,
                               size_t number_of_particles_in,
                               size_t lag_in,
                               size_t lag_proposed_in,
                               const std::string &index_name_in,
                               const std::string &time_name_in,
                               const std::string &time_diff_name_in,
                               size_t first_index_in,
                               size_t last_index_in,
                               size_t predictions_per_update_in,
                               double update_time_step_in,
                               double initial_time_in,
                               SMCCriterion* adaptive_resampling_in,
                               const std::vector<LikelihoodEstimator*> &likelihood_estimators_in,
                               IndependentProposalKernel* proposal_in,
                               ProposalKernel* transition_model_in,
                               ProposalKernel* transition_proposal_in,
                               VectorIndex* evaluated_in_initial_weight_update,
                               VectorIndex* evaluated_in_pf_weight_update,
                               bool proposal_is_evaluated_in,
                               bool transition_proposal_is_evaluated_in,
                               bool smcfixed_flag_in,
                               bool sequencer_limit_is_fixed_in,
                               bool transform_proposed_particles,
                               bool parallel_in,
                               size_t grain_size_in,
                               const std::string &results_name_in)
:SMC(rng_in, seed_in, data_in, algorithm_parameters, number_of_particles_in, lag_in, lag_proposed_in, transition_proposal_in->get_proposals(), adaptive_resampling_in, proposal_is_evaluated_in, smcfixed_flag_in, sequencer_limit_is_fixed_in, transform_proposed_particles, results_name_in)
{
  
  proposal_in->set_proposal_parameters(&this->algorithm_parameters);
  transition_proposal_in->set_proposal_parameters(&this->algorithm_parameters);
  
  this->index_name = index_name_in;
  this->time_name = time_name_in;
  this->time_diff_name = time_diff_name_in;
  this->first_index = first_index_in;
  this->last_index = last_index_in;
  this->predictions_per_update = predictions_per_update_in;
  this->update_time_step = update_time_step_in;
  this->current_time = initial_time_in;
  this->initial_time = initial_time_in;
  this->current_index = this->first_index;
  this->bridge_step = 0;
  
  this->measurement_factors = evaluated_in_pf_weight_update->get_indices();
  this->index.reset(new HMMIndex(evaluated_in_initial_weight_update->get_indices(),
                             evaluated_in_pf_weight_update->get_indices(),
                             transition_proposal_is_evaluated_in,
                             this->first_index));
  
  this->factors.reset(new HMMFactors(transition_model_in,
                                 likelihood_estimators_in));
  
  this->particle_simulator.reset(new ParameterParticleSimulator(proposal_in,
                                                            likelihood_estimators_in));
  
  this->transition_proposal.reset(transition_proposal_in);
  
  this->parallel = parallel_in;
  this->chunk_size = grain_size_in;
  this->the_worker.reset(new SequentialSMCWorker(this));
  
  this->transition_proposal_is_evaluated = transition_proposal_is_evaluated_in;

  std::vector<double> schedule_in;
  schedule_in.push_back(0.0);
  schedule_in.push_back(1.0);
  SMCCriterion* smc_criterion = new PositiveSMCCriterion();
  this->sequencer = Sequencer(this->the_worker.get(),
                              schedule_in,
                              "",
                              25,
                              smc_criterion);
  
  // also need to set up first proposal
  
}

//Copy constructor for the ParticleFilter class.
ParticleFilter::ParticleFilter(const ParticleFilter &another)
:SMC(another)
{
  this->make_copy(another);
}

//Destructor for the ParticleFilter class.
ParticleFilter::~ParticleFilter()
{
  this->transition_proposal.reset();
  
  this->index.reset();
}

void ParticleFilter::operator=(const ParticleFilter &another)
{
  if(this == &another){ //if a==a
    return;
  }
  
  this->transition_proposal.reset();
  
  this->index.reset();
  this->free_points.clear(); // (made with the old factors; the copy starts with none)
  
  SMC::operator=(another);
  this->make_copy(another);
}

SMC* ParticleFilter::smc_duplicate() const
{
  return( new ParticleFilter(*this));
}

LikelihoodEstimator* ParticleFilter::duplicate() const
{
  return( new ParticleFilter(*this));
}

void ParticleFilter::make_copy(const ParticleFilter &another)
{
  this->rqmc_points = another.rqmc_points; // (QM-S)
  // B29: the copy owns its own transition proposal (the destructor deletes it)
  if (another.transition_proposal!=NULL)
    this->transition_proposal.reset(another.transition_proposal->proposal_kernel_duplicate());
  else
    this->transition_proposal.reset();
  // (C2) pointed at this copy's parameters, not the original's
  repoint_proposal_parameters(this->transition_proposal.get(), &another.algorithm_parameters, &this->algorithm_parameters);
  
  if (another.index!=NULL)
    this->index.reset(another.index->hmm_index_duplicate());
  else
    this->index.reset();
  
  this->index_name = another.index_name;
  this->time_name = another.time_name;
  this->time_diff_name = another.time_diff_name;
  this->first_index = another.first_index;
  this->last_index = another.last_index;
  this->predictions_per_update = another.predictions_per_update;
  this->bridges = another.bridges;
  this->bridge_step = another.bridge_step;
  this->exact_observed = another.exact_observed;
  this->exact_values = another.exact_values;
  this->update_time_step = another.update_time_step;
  this->current_time = another.current_time;
  this->initial_time = another.initial_time;
  this->follows_caller_target = another.follows_caller_target;
  this->followed_variable = another.followed_variable;
  this->followed_anneal = another.followed_anneal;
  this->exchange_below = another.exchange_below;
  this->exchange_multiply = another.exchange_multiply;
  this->exchange_max = another.exchange_max;
  this->followed_steps = another.followed_steps;
  this->current_index = another.current_index;
  this->lag = another.lag;
  this->transition_proposal_is_evaluated = another.transition_proposal_is_evaluated;
  this->prior_factors = another.prior_factors;
  this->measurement_factors = another.measurement_factors;
  this->finite_state_independent = another.finite_state_independent;
  this->finite_state_names = another.finite_state_names;
  this->finite_state_lengths = another.finite_state_lengths;
  this->finite_state_sizes = another.finite_state_sizes;
  // (TW1) the copy has its own look-ahead estimator; its output and data are
  // made when it first runs
  if (another.lookahead != nullptr)
    this->lookahead.reset(another.lookahead->duplicate());
  else
    this->lookahead.reset();
  this->lookahead_predictive_mean = another.lookahead_predictive_mean;
  // (TW3) the copy shares the policy (its twisted proposal, duplicated above,
  // points at the same one); the iterations that refit it (TW5) run on one filter
  this->policy = another.policy;
  this->initial_mean = another.initial_mean;
  this->initial_covariance = another.initial_covariance;
  this->controlled = another.controlled;
  this->controlled_runs = another.controlled_runs;
  this->in_pilot = false;
  this->lookahead_output.reset();
  this->lookahead_data.reset();
  this->lookahead_previous.reset();
  // (found with C330: the copy of a model that an annealed path runs on)
  if (this->transition_proposal != NULL)
    this->use_own_proposals(this->transition_proposal->get_proposals(), !another.proposals_to_transform_for.empty());
}

SMCOutput* ParticleFilter::specific_run()
{
  // (QM-S) a direct run with random_numbers = rqmc (or a correlated filter):
  // its sorted resampling and slot-by-slot moves are written in the run
  // given parameters, so run that, given none
  if (this->sorted_resampling())
  {
    const Parameters none;
    return this->specific_run(none);
  }
  SMCOutput* simulation = this->initialise_smc();
  ProgressScope progress(this->show_progress,
                         (this->last_index >= this->first_index) ? double(this->last_index - this->first_index + 1) : -1.0,
                         "Particle filter");
  this->simulate_smc(simulation);
  this->evaluate_smc(simulation);
  simulation->normalise_and_resample_weights();
  return simulation;
}

SMCOutput* ParticleFilter::specific_initialise_smc()
{
  if (this->policy != nullptr)
    this->twist_initial_proposal();
  SMCOutput* output = new SMCOutput(this, this->lag, this->lag_proposed, this->results_name);
  this->first_index = 0;
  this->current_index = this->first_index;
  this->bridge_step = 0;
  this->current_time = this->initial_time; // (it carried over from the previous run: c2')
  this->factors->set_data(this->current_index, this->last_index);
  this->sequencer.schedule_parameters[this->time_diff_name] = this->sub_step_length();
  this->sequencer.schedule_parameters[this->time_name] = this->current_time;
  this->sequencer.schedule_parameters[this->index_name] = this->current_index;
  this->index->set_time_index(this->current_index);
  return output;
}

void ParticleFilter::simulate_smc(SMCOutput* current_state)
{
  if (current_state->number_of_smc_iterations()==0)
  {
    // (TW5) the pilot runs and fits, then this run under the fitted policy
    if (this->controlled && !this->in_pilot)
      this->controlled_iterations(NULL);
    // Simulate from the proposal.
    this->simulate_proposal(current_state);
    this->set_initial_observed(current_state);
  }
  else
  {
    // update proposals
    this->transition_proposal->smc_adapt(current_state);
    
    current_state->normalise_and_resample_weights();
    
    // Different at first step?
    //this->sequencer.find_desired_criterion(current_state);
    //this->sequencer.find_next_target_bisection(current_state);
    
    // move (sometimes only do this when resample - to do this, adapt number of moves based on diversity of positions);
    Particles* current_particles = &current_state->back();
    Particles* next_particles = current_state->add_particles(current_particles);
    
    this->increment_time_index();
    
    if (this->can_move_in_chunks())
    {
      this->move_in_chunks(next_particles,
                           current_particles);
    }
    else
    {
      if (this->parallel)
        this->parallel_refused = true;
      this->the_worker->move(next_particles,
                             current_particles);
    }
    
    current_state->increment_smc_iteration();
    // involves complete evaluation of weights using current adaptive param
  }
  
}

void ParticleFilter::evaluate_smc(SMCOutput* current_state)
{
  if (!this->sequencer_limit_is_fixed)
  {
    Rcpp::stop("ParticleFilter::evaluate - need to read in a parameter to determine last measurement index.");
  }
  else
  {
    this->current_index = this->first_index;
  this->bridge_step = 0;
    this->current_time = this->initial_time; // (it carried over from the previous run: c2')
    this->factors->set_data(this->current_index, this->last_index);
    this->sequencer.schedule_parameters[this->time_diff_name] = this->sub_step_length();
    this->sequencer.schedule_parameters[this->time_name] = this->current_time;
    this->sequencer.schedule_parameters[this->index_name] = this->current_index;
    this->index->set_time_index(this->current_index);
  }
  
  this->evaluate_smcfixed_part_smc(current_state);
  this->evaluate_smcadaptive_part_given_smcfixed_smc(current_state);
}

void ParticleFilter::evaluate_smcfixed_part_smc(SMCOutput* current_state)
{
  this->the_worker->smcfixed_weight(this->index.get(),
                                    current_state->back());
  
}

bool ParticleFilter::reuses_particle_objects() const
{
  return this->predictions_per_update == 1;
}

MoveOutput* ParticleFilter::move_reusing(RandomNumberGenerator &rng,
                                         const Particle &particle,
                                         MoveOutput* spare) const
{
  // as move (one prediction per update), building the new particle in a
  // dropped generation's object
  SinglePointMoveOutput* output = dynamic_cast<SinglePointMoveOutput*>(spare);
  if ((output == NULL) || (this->predictions_per_update != 1))
  {
    delete spare;
    return this->move(rng, particle);
  }
  this->transition_proposal->set_data(this->factors->get_current_data());
  return this->move_reusing_with_data_set(rng, particle, spare);
}

MoveOutput* ParticleFilter::move_reusing_with_data_set(RandomNumberGenerator &rng,
                                                       const Particle &particle,
                                                       MoveOutput* spare) const
{
  SinglePointMoveOutput* output = dynamic_cast<SinglePointMoveOutput*>(spare);
  if ((output == NULL) || (this->predictions_per_update != 1))
  {
    delete spare;
    return this->move_with_data_set(rng, particle);
  }
  this->transition_proposal->move_into(rng, particle, NULL, output->back());
  return output;
}

MoveOutput* ParticleFilter::move(RandomNumberGenerator &rng,
                                 const Particle &particle) const
{
  this->transition_proposal->set_data(this->factors->get_current_data());
  return this->move_with_data_set(rng, particle);
}

MoveOutput* ParticleFilter::move_with_data_set(RandomNumberGenerator &rng,
                                               const Particle &particle) const
{
  Particle moved_particle;
  for (size_t i=0; i<this->predictions_per_update; ++i)
  {
    if (i==0)
    {
      moved_particle = this->transition_proposal->move(rng,
                                                       particle);
    }
    else
    {
      moved_particle = this->transition_proposal->move(rng,
                                                       moved_particle);
    }
    
  }
  
  return new SinglePointMoveOutput(std::move(moved_particle));
}

void ParticleFilter::evaluate_smcadaptive_part_given_smcfixed_smc(SMCOutput* current_state)
{
  // set sequencer to have values from conditioned_on_parameters
  if (!this->sequencer_limit_is_fixed)
    Rcpp::stop("ParticleFilter::evaluate_smcadaptive_part_given_smcfixed_smc - need fixed sequencer limit if we are not conditioning on parameters.");
  
  // If first step, then weight then check termination. What to do about find desired criterion and find next target? See below - make it different in first iteration?
  
  // iterate until stop.
  bool terminate = FALSE;
  bool weighted = false; // (C2180) the latest generation was weighted as it was moved
  while (terminate==FALSE)
  {
    check_interrupt(); // between SMC steps (dev/plan.md 3.11)
    if (this->show_progress)
      ProgressReporter::instance().update(double(this->current_index - this->first_index + 1));
    
    if (weighted)
    {
      // (the worker holds the incremental weights)
    }
    else if (this->parallel && this->can_move_in_chunks())
    {
      this->weight_in_chunks(current_state);
    }
    else if (current_state->number_of_smc_iterations()==1)
    {
      this->the_worker->weight(this->index.get(),
                               current_state->back());
    }
    else
    {
      
      if (this->transition_proposal_is_evaluated)
      {
        this->the_worker->pf_weight(this->index.get(),
                                    current_state->back(),
                                    *(current_state->end()-2),
                                    this->transition_proposal.get());
      }
      else
      {
        this->the_worker->pf_weight(this->index.get(),
                                    current_state->back(),
                                    *(current_state->end()-2),
                                    NULL);
      }
    }
    
    if (!this->has_lookahead())
      current_state->update_weights(this->the_worker->get_unnormalised_log_incremental_weights());
    else
    {
      // (TW1) the APF's look-ahead: + log H_t(x_t) - log H_{t-1}(ancestor)
      arma::colvec incremental = this->the_worker->get_unnormalised_log_incremental_weights();
      this->add_lookahead(current_state, incremental);
      current_state->update_weights(incremental);
    }
    
    // need to add Sequencer here when we add MCMC moves
    
    current_state->log_likelihood = current_state->log_likelihood + current_state->calculate_latest_log_normalising_constant_ratio();
    current_state->set_llhd(current_state->log_likelihood);
    
    current_state->back().schedule_parameters = this->sequencer.schedule_parameters.deep_copy();
    
    current_state->set_time_and_reset_start();

    // check termination, using sequencer
    if (this->check_termination())
    {
      current_state->terminate();
      break;
    }
    
    weighted = this->simulate_and_weight(current_state, NULL);
    
  }
}

//void ParticleFilter::weight_for_adapting_sequence(Particles &current_particles)
//{
// no adaptation so don't do anything
//this->the_worker->smcadaptive_given_smcfixed_evaluate_target(current_particles);
//}

SMCOutput* ParticleFilter::specific_run(const Parameters &conditioned_on_parameters)
{
  SMCOutput* simulation = this->initialise_smc(conditioned_on_parameters);
  this->simulate_smc(simulation, conditioned_on_parameters);
  this->evaluate_smc(simulation, conditioned_on_parameters);
  simulation->normalise_and_resample_weights();
  return simulation;
}

SMCOutput* ParticleFilter::specific_initialise_smc(const Parameters &conditioned_on_parameters)
{
  if (this->policy != nullptr)
    this->twist_initial_proposal();
  SMCOutput* output = new SMCOutput(this, this->lag, this->lag_proposed, this->results_name);
  this->first_index = 0;
  this->current_index = this->first_index;
  this->bridge_step = 0;
  this->current_time = this->initial_time; // (it carried over from the previous run: c2')
  this->factors->set_data(this->current_index, this->last_index);
  this->sequencer.schedule_parameters[this->time_diff_name] = this->sub_step_length();
  this->sequencer.schedule_parameters[this->time_name] = this->current_time;
  this->sequencer.schedule_parameters[this->index_name] = this->current_index;
  this->index->set_time_index(this->current_index);
  return output;
}

void ParticleFilter::simulate_smc(SMCOutput* current_state,
                                  const Parameters &conditioned_on_parameters)
{
  if (this->sorted_resampling())
  {
    this->correlated_simulate_smc(current_state, conditioned_on_parameters);
    return;
  }
  if (current_state->number_of_smc_iterations()==0)
  {
    // (TW5) the pilot runs and fits, then this run under the fitted policy
    if (this->controlled && !this->in_pilot)
      this->controlled_iterations(&conditioned_on_parameters);
    // Simulate from the proposal.
    this->simulate_proposal(current_state, conditioned_on_parameters);
    this->set_initial_observed(current_state);
    // (CS2) a conditional run: particle 0 the reference's first state
    if (!this->reference.empty())
      this->install_reference(current_state->back(), 0, true);
  }
  else
  {
    // update proposals
    this->transition_proposal->smc_adapt(current_state);
    
    current_state->normalise_and_resample_weights();
    
    // Different at first step?
    //this->sequencer.find_desired_criterion(current_state,
    //                                       conditioned_on_parameters);
    //this->sequencer.find_next_target_bisection(current_state, conditioned_on_parameters);
    
    // move (sometimes only do this when resample - to do this, adapt number of moves based on diversity of positions);
    Particles* current_particles = &current_state->back();
    Particles* next_particles = current_state->add_particles(current_particles);
    // (SMC^2) the objects freed by the last flattened generation, if the dropped
    // one had none to give
    if (!this->free_points.empty() && next_particles->spare.empty())
      next_particles->spare.swap(this->free_points);
    
    this->increment_time_index();
    
    if (this->can_move_in_chunks())
    {
      this->move_in_chunks(next_particles,
                           current_particles);
    }
    else
    {
      if (this->parallel)
        this->parallel_refused = true;
      this->the_worker->move(next_particles,
                             current_particles);
    }
    // (CS2) a conditional run: particle 0 the reference's state at this time
    if (!this->reference.empty())
      this->install_reference(*next_particles, this->current_index - this->first_index, false);
    
    current_state->increment_smc_iteration();
    // involves complete evaluation of weights using current adaptive param
  }
  
}

void ParticleFilter::evaluate_smc(SMCOutput* current_state,
                                  const Parameters &conditioned_on_parameters)
{
  if (!this->sequencer_limit_is_fixed)
  {
    Rcpp::stop("ParticleFilter::evaluate - need to read in a parameter to determine last measurement index.");
  }
  else
  {
    this->current_index = this->first_index;
  this->bridge_step = 0;
    this->current_time = this->initial_time; // (it carried over from the previous run: c2')
    this->factors->set_data(this->current_index, this->last_index);
    this->sequencer.schedule_parameters[this->time_diff_name] = this->sub_step_length();
    this->sequencer.schedule_parameters[this->time_name] = this->current_time;
    this->sequencer.schedule_parameters[this->index_name] = this->current_index;
    this->index->set_time_index(this->current_index);
  }
  
  this->evaluate_smcfixed_part_smc(current_state,
                                   conditioned_on_parameters);
  this->evaluate_smcadaptive_part_given_smcfixed_smc(current_state,
                                                     conditioned_on_parameters);
}

void ParticleFilter::evaluate_smcfixed_part_smc(SMCOutput* current_state,
                                                const Parameters &conditioned_on_parameters)
{
  this->the_worker->smcfixed_weight(this->index.get(),
                                    current_state->back());
  
}

bool ParticleFilter::defers_simulation() const
{
  // (TW1) with a look-ahead the measurements' maxima no longer bound the
  // weights, so the early stop of 3.21 is off
  return !this->has_lookahead() && !this->follows_caller_target && this->sequencer_limit_is_fixed &&
    !this->transition_proposal_is_evaluated && !this->proposal_is_evaluated;
}

// The likelihood estimate is the product over the steps of the mean weight,
// and in a bootstrap filter a step's weights are the measurement density at
// the particles: each mean is at most the density's maximum over the state.
// So after step t the final log estimate is at most the log estimate so far
// plus the logs of the maxima at the later steps.
double ParticleFilter::run_with_threshold(SMCOutput* simulation,
                                          const Parameters &conditioned_on_parameters,
                                          double threshold,
                                          bool &below)
{
  below = false;
  this->transition_proposal->prepare_for_parameters(conditioned_on_parameters); // (C269)
  this->simulate_smc(simulation, conditioned_on_parameters);
  if (!this->defers_simulation() || (this->factors == NULL) || (this->last_index < this->first_index))
    return simulation->evaluate(conditioned_on_parameters);
  // the maxima at each step (the factors' data and index set for that step)
  size_t T = this->last_index - this->first_index + 1;
  this->stop_remaining.assign(T + 1, 0.0);
  Parameters at_step = conditioned_on_parameters.deep_copy();
  for (size_t k = 0; k < T; ++k)
  {
    size_t step = this->first_index + k;
    this->factors->set_data(step, this->last_index);
    this->index->set_time_index(step);
    if (!this->index_name.empty())
      at_step[this->index_name] = arma::mat(1, 1, arma::fill::value(double(step)));
    this->stop_remaining[k] = this->factors->log_maximum(this->index.get(), at_step);
  }
  for (size_t k = T; k > 0; --k)
    this->stop_remaining[k - 1] = this->stop_remaining[k - 1] + this->stop_remaining[k];
  this->stop_threshold = threshold;
  this->threshold_stopped = false;
  this->threshold_active = true;
  double value = simulation->evaluate(conditioned_on_parameters); // (sets the data and index back to the first step)
  this->threshold_active = false;
  if (this->threshold_stopped)
  {
    below = true;
    return -arma::datum::inf;
  }
  return value;
}

void ParticleFilter::evaluate_smcadaptive_part_given_smcfixed_smc(SMCOutput* current_state,
                                                                  const Parameters &conditioned_on_parameters)
{
  // (C269, PMMH P1) the transition's values that depend only on its declared
  // parameters, for this run (a sequential point: before any parallel chunk)
  this->transition_proposal->prepare_for_parameters(conditioned_on_parameters);
  if (this->follows_caller_target)
  {
    // (c2') a new output is run through the observations committed so far;
    // afterwards an evaluation is a trial at the caller's current target:
    // the committed observations, plus the next one whole or (F1) a share
    if (!current_state->caught_up)
    {
      this->follow_from_start(current_state, conditioned_on_parameters);
      return;
    }
    size_t k;
    double r;
    this->tempering_point(conditioned_on_parameters, k, r);
    double value = this->trial_value(current_state, k, r);
    current_state->log_likelihood = value;
    current_state->set_latest_llhd(value);
    return;
  }
  current_state->begin_run_draw(this->get_seed_pointer()); // (C2)
  // set sequencer to have values from conditioned_on_parameters
  if (!this->sequencer_limit_is_fixed)
    this->sequencer.set_next_with_parameter(conditioned_on_parameters);
  else
    this->sequencer.reset();
  
  // If first step, then weight then check termination. What to do about find desired criterion and find next target? See below - make it different in first iteration?
  
  // iterate until stop.
  bool terminate = FALSE;
  bool weighted = false; // (C2180) the latest generation was weighted as it was moved
  while (terminate==FALSE)
  {
    check_interrupt(); // between SMC steps (dev/plan.md 3.11)
    if (this->show_progress)
      ProgressReporter::instance().update(double(this->current_index - this->first_index + 1));
    
    if (weighted)
    {
      // (the worker holds the incremental weights)
    }
    else if (this->parallel && this->can_move_in_chunks())
    {
      this->weight_in_chunks(current_state);
    }
    else if (current_state->number_of_smc_iterations()==1)
    {
      this->the_worker->weight(this->index.get(),
                               current_state->back());
    }
    else
    {
      
      if (this->transition_proposal_is_evaluated)
      {
        this->the_worker->pf_weight(this->index.get(),
                                    current_state->back(),
                                    *(current_state->end()-2),
                                    this->transition_proposal.get());
        
      }
      else
      {
        this->the_worker->pf_weight(this->index.get(),
                                    current_state->back(),
                                    *(current_state->end()-2),
                                    NULL);
      }
    }
    
    if (!this->has_lookahead())
      current_state->update_weights(this->the_worker->get_unnormalised_log_incremental_weights());
    else
    {
      // (TW1) the APF's look-ahead: + log H_t(x_t) - log H_{t-1}(ancestor)
      arma::colvec incremental = this->the_worker->get_unnormalised_log_incremental_weights();
      this->add_lookahead(current_state, incremental);
      current_state->update_weights(incremental);
    }
    current_state->log_likelihood = current_state->log_likelihood + current_state->calculate_latest_log_normalising_constant_ratio();
    current_state->set_llhd(current_state->log_likelihood);
    
    current_state->back().schedule_parameters = this->sequencer.schedule_parameters.deep_copy();

    current_state->set_time_and_reset_start();

    // (dev/plan.md 3.21) stop when the estimate cannot reach the threshold:
    // the log estimate so far plus the maxima of the steps not yet weighted
    if (this->threshold_active)
    {
      size_t done = this->current_index - this->first_index + 1;
      double remaining = (done < this->stop_remaining.size()) ? this->stop_remaining[done] : 0.0;
      if (current_state->log_likelihood + remaining < this->stop_threshold)
      {
        this->threshold_stopped = true;
        current_state->terminate();
        break;
      }
    }

    // check termination, using sequencer
    if (this->check_termination())
    {
      current_state->terminate();
      // (C2) a finished run of a fixed sequence keeps its estimate when
      // evaluated again (the adaptive part is the run: it would go on
      // drawing); and the seeds the run's part after simulate used
      if (this->sequencer_limit_is_fixed)
      {
        current_state->estimate_complete = true;
        if (current_state->drawn_run_seed_known)
          current_state->drawn_run_seeds_used = *this->get_seed_pointer() - current_state->drawn_run_seed;
      }
      break;
    }
    
    weighted = this->simulate_and_weight(current_state, &conditioned_on_parameters);
    
  }
}

// (C2180) simulate_smc for a caller that weights the new generation next, at
// the same time index: when the particles are moved in parallel chunks, each
// chunk is also weighted, so a step opens one parallel region, not two.
// Returns whether the weights are done (in the worker). The callers that
// weight otherwise (SMC^2's trial weightings) call simulate_smc.
bool ParticleFilter::simulate_and_weight(SMCOutput* current_state, const Parameters* conditioned_on_parameters)
{
  this->weight_with_move = this->parallel;
  this->weighted_with_move = false;
  if (conditioned_on_parameters == NULL)
    this->simulate_smc(current_state);
  else
    this->simulate_smc(current_state, *conditioned_on_parameters);
  this->weight_with_move = false;
  return this->weighted_with_move;
}

void ParticleFilter::subsample_simulate_smc(SMCOutput* current_state,
                                            const Parameters &conditioned_on_parameters)
{
  if (current_state->number_of_smc_iterations()==0)
  {
    // Simulate from the proposal.
    this->simulate_proposal(current_state, conditioned_on_parameters);
    this->set_initial_observed(current_state);
  }
  else
  {
    // update proposals
    this->transition_proposal->smc_adapt(current_state);
    
    current_state->normalise_and_resample_weights();
    
    // Different at first step?
    //this->sequencer.find_desired_criterion(current_state,
    //                                       conditioned_on_parameters);
    //this->sequencer.subsample_find_next_target_bisection(current_state, conditioned_on_parameters);
    
    // move (sometimes only do this when resample - to do this, adapt number of moves based on diversity of positions);
    Particles* current_particles = &current_state->back();
    Particles* next_particles = current_state->add_particles(current_particles);
    
    this->increment_time_index();
    
    this->the_worker->subsample_move(next_particles,
                                     current_particles);
    
    current_state->increment_smc_iteration();
    // involves complete evaluation of weights using current adaptive param
  }
  
}

void ParticleFilter::subsample_evaluate_smc(SMCOutput* current_state)
{
  if (!this->sequencer_limit_is_fixed)
  {
    Rcpp::stop("ParticleFilter::evaluate - need to read in a parameter to determine last measurement index.");
  }
  else
  {
    this->current_index = this->first_index;
  this->bridge_step = 0;
    this->current_time = this->initial_time; // (it carried over from the previous run: c2')
    this->factors->set_data(this->current_index, this->last_index);
    this->sequencer.schedule_parameters[this->time_diff_name] = this->sub_step_length();
    this->sequencer.schedule_parameters[this->time_name] = this->current_time;
    this->sequencer.schedule_parameters[this->index_name] = this->current_index;
    this->index->set_time_index(this->current_index);
  }
  
  this->subsample_evaluate_smcfixed_part_smc(current_state);
  this->subsample_evaluate_smcadaptive_part_given_smcfixed_smc(current_state);
}

void ParticleFilter::subsample_evaluate_smcfixed_part_smc(SMCOutput* current_state)
{
  this->the_worker->subsample_smcfixed_weight(this->index.get(),
                                              current_state->back());
}

void ParticleFilter::subsample_evaluate_smcadaptive_part_given_smcfixed_smc(SMCOutput* current_state)
{
  
  // If first step, then weight then check termination. What to do about find desired criterion and find next target? See below - make it different in first iteration?
  
  // iterate until stop.
  bool terminate = FALSE;
  while (terminate==FALSE)
  {
    check_interrupt(); // between SMC steps (dev/plan.md 3.11)
    if (this->show_progress)
      ProgressReporter::instance().update(double(this->current_index - this->first_index + 1));
    
    if (current_state->number_of_smc_iterations()==1)
    {
      this->the_worker->subsample_weight(this->index.get(),
                                         current_state->back());
      
    }
    else
    {
      if (this->transition_proposal_is_evaluated)
      {
        this->the_worker->subsample_pf_weight(this->index.get(),
                                              current_state->back(),
                                              *(current_state->end()-2),
                                              this->transition_proposal.get());
      }
      else
      {
        this->the_worker->subsample_pf_weight(this->index.get(),
                                              current_state->back(),
                                              *(current_state->end()-2),
                                              NULL);
      }
    }
    
    current_state->update_weights(this->the_worker->get_unnormalised_log_incremental_weights());
    current_state->subsample_log_likelihood = current_state->subsample_log_likelihood + current_state->calculate_latest_log_normalising_constant_ratio();
    
    current_state->back().schedule_parameters = this->sequencer.schedule_parameters.deep_copy();

    current_state->set_llhd(current_state->subsample_log_likelihood);
    current_state->set_time_and_reset_start();
    
    // check termination, using sequencer
    if (this->check_termination())
    {
      current_state->terminate();
      break;
    }
    
    this->subsample_simulate_smc(current_state);
    
  }
}

void ParticleFilter::subsample_simulate_smc(SMCOutput* current_state)
{
  if (current_state->number_of_smc_iterations()==0)
  {
    // Simulate from the proposal.
    this->simulate_proposal(current_state);
    this->set_initial_observed(current_state);
  }
  else
  {
    // update proposals
    this->transition_proposal->smc_adapt(current_state);
    
    current_state->normalise_and_resample_weights();
    
    // Different at first step?
    //this->sequencer.find_desired_criterion(current_state,
    //                                       conditioned_on_parameters);
    //this->sequencer.subsample_find_next_target_bisection(current_state, conditioned_on_parameters);
    
    // move (sometimes only do this when resample - to do this, adapt number of moves based on diversity of positions);
    Particles* current_particles = &current_state->back();
    Particles* next_particles = current_state->add_particles(current_particles);
    
    this->increment_time_index();
    
    this->the_worker->subsample_move(next_particles,
                                     current_particles);
    this->subsample_evaluate_smcfixed_part_smc(current_state);
    
    current_state->increment_smc_iteration();
    // involves complete evaluation of weights using current adaptive param
  }
  
}

void ParticleFilter::subsample_evaluate_smc(SMCOutput* current_state,
                                            const Parameters &conditioned_on_parameters)
{
  if (!this->sequencer_limit_is_fixed)
  {
    Rcpp::stop("ParticleFilter::evaluate - need to read in a parameter to determine last measurement index.");
  }
  else
  {
    this->current_index = this->first_index;
  this->bridge_step = 0;
    this->current_time = this->initial_time; // (it carried over from the previous run: c2')
    this->factors->set_data(this->current_index, this->last_index);
    this->sequencer.schedule_parameters[this->time_diff_name] = this->sub_step_length();
    this->sequencer.schedule_parameters[this->time_name] = this->current_time;
    this->sequencer.schedule_parameters[this->index_name] = this->current_index;
    this->index->set_time_index(this->current_index);
  }
  
  this->subsample_evaluate_smcfixed_part_smc(current_state,
                                             conditioned_on_parameters);
  this->subsample_evaluate_smcadaptive_part_given_smcfixed_smc(current_state,
                                                               conditioned_on_parameters);
}

void ParticleFilter::subsample_evaluate_smcfixed_part_smc(SMCOutput* current_state,
                                                          const Parameters &conditioned_on_parameters)
{
  this->the_worker->subsample_smcfixed_weight(this->index.get(),
                                              current_state->back());
}

void ParticleFilter::subsample_evaluate_smcadaptive_part_given_smcfixed_smc(SMCOutput* current_state,
                                                                            const Parameters &conditioned_on_parameters)
{
  // set sequencer to have values from conditioned_on_parameters
  if (!this->sequencer_limit_is_fixed)
    this->sequencer.set_next_with_parameter(conditioned_on_parameters);
  else
    this->sequencer.reset();
  
  // If first step, then weight then check termination. What to do about find desired criterion and find next target? See below - make it different in first iteration?
  
  // iterate until stop.
  bool terminate = FALSE;
  while (terminate==FALSE)
  {
    check_interrupt(); // between SMC steps (dev/plan.md 3.11)
    if (this->show_progress)
      ProgressReporter::instance().update(double(this->current_index - this->first_index + 1));
    
    if (current_state->number_of_smc_iterations()==1)
    {
      
      this->the_worker->subsample_weight(this->index.get(),
                                         current_state->back());

    }
    else
    {
      if (this->transition_proposal_is_evaluated)
      {
        this->the_worker->subsample_pf_weight(this->index.get(),
                                              current_state->back(),
                                              *(current_state->end()-2),
                                              this->transition_proposal.get());
      }
      else
      {
        this->the_worker->subsample_pf_weight(this->index.get(),
                                              current_state->back(),
                                              *(current_state->end()-2),
                                              NULL);
      }
    }
    
    current_state->update_weights(this->the_worker->get_unnormalised_log_incremental_weights());
    current_state->subsample_log_likelihood = current_state->subsample_log_likelihood + current_state->calculate_latest_log_normalising_constant_ratio();
    
    current_state->back().schedule_parameters = this->sequencer.schedule_parameters.deep_copy();

    current_state->set_llhd(current_state->subsample_log_likelihood);
    current_state->set_time_and_reset_start();
    
    // check termination, using sequencer
    if (this->check_termination())
    {
      current_state->terminate();
      break;
    }
    
    this->subsample_simulate_smc(current_state, conditioned_on_parameters);
    
  }
}

void ParticleFilter::weight_for_adapting_sequence(const Index* index,
                                                  Particles &current_particles)
{
  this->the_worker->smcadaptive_given_smcfixed_evaluate_target(index,
                                                               current_particles);
}

MoveOutput* ParticleFilter::subsample_move(RandomNumberGenerator &rng,
                                           const Particle &particle) const
{
  
  Particle moved_particle;
  this->transition_proposal->set_data(this->factors->get_current_data());
  for (size_t i=0; i<this->predictions_per_update; ++i)
  {
    if (i==0)
    {
      moved_particle = this->transition_proposal->subsample_move(rng,
                                                                 particle);
    }
    else
    {
      moved_particle = this->transition_proposal->subsample_move(rng,
                                                                 moved_particle);
    }
  }
  return new SinglePointMoveOutput(std::move(moved_particle));
}

void ParticleFilter::subsample_weight_for_adapting_sequence(const Index* index,
                                                            Particles &current_particles)
{
  this->the_worker->subsample_smcadaptive_given_smcfixed_evaluate_target(index,
                                                                         current_particles);
}

bool ParticleFilter::check_termination() const
{
  return(this->current_index==this->last_index);
}

void ParticleFilter::increment_time_index()
{
  // (SD2) a bridge step: the time advances by one sub-step; the index, the
  // data and the measurements are those of no observation
  if ((this->bridges > 1) && (this->bridge_step + 1 < this->bridges))
  {
    this->bridge_step = this->bridge_step + 1;
    this->index->set_observed(false);
    this->current_time = this->current_time + this->update_time_step/double(this->bridges);
    this->sequencer.schedule_parameters[this->time_name] = this->current_time;
    if (this->policy != nullptr)
      this->policy->set_current_step(this->fine_step());
    if (!this->exact_observed.empty())
      this->transition_proposal->set_observation_step(false);
    return;
  }
  // the next observation time (from its last bridge step, the time is that
  // time: it is computed from the index, not summed, so it does not drift)
  const bool from_bridge = (this->bridge_step > 0);
  this->bridge_step = 0;
  // should move to sequencer
  this->current_index = this->current_index+1;
  
  // should move to sequencer
  this->sequencer.schedule_parameters[this->index_name] = this->current_index;
  
  this->factors->set_data(this->current_index, this->last_index);
  this->index->set_time_index(this->current_index);
  if (from_bridge)
    this->current_time = this->initial_time + double(this->current_index - this->first_index)*this->update_time_step;
  else
    this->current_time = this->current_time + this->update_time_step;
  this->sequencer.schedule_parameters[this->time_name] = this->current_time;
  if (this->policy != nullptr)
    this->policy->set_current_step(this->fine_step());
  if (!this->exact_observed.empty())
  {
    this->set_exact_values();
    this->transition_proposal->set_observation_step(true);
  }
}

// (SD3) the observed variables' values at the current index, from the
// filter's data (a model with no measurement factor has no other data)
void ParticleFilter::set_exact_values()
{
  arma::uvec indices(1);
  indices(0) = this->current_index;
  Data row = rows_of_series(*this->data, indices, this->last_index);
  this->exact_values = Data();
  for (const std::string &v : this->exact_observed)
  {
    const arma::mat* y = row.find_vector(v);
    if (y == NULL)
      Rcpp::stop("an sde with exact observations: the data have no " + v + ".");
    this->exact_values[v] = *y;
  }
  this->transition_proposal->set_observed_values(&this->exact_values);
}

// (SD3) exact observations
void ParticleFilter::set_exact_observations(const std::vector<std::string> &observed_in)
{
  if (observed_in.empty())
    return;
  // (the look-ahead and twisting are set after this; a look-ahead of the
  // user's refuses exact observations itself, twisting supports them)
  if (this->has_lookahead())
    Rcpp::stop("an sde with exact observations ([y, u] ~ sde(…)): lookahead is not available with it (twisting = controlled(…) is).");
  if (this->sorted_resampling())
    Rcpp::stop("an sde with exact observations: not available with " + this->sorted_resampling_name() + ".");
  if (this->follows_caller_target)
    Rcpp::stop("an sde with exact observations: not available in SMC^2's data tempering.");
  if (this->predictions_per_update != 1)
    Rcpp::stop("an sde with exact observations: one prediction per update is needed (use bridges = B for steps between observations).");
  if (dynamic_cast<SDEKernel*>(this->transition_proposal.get()) == NULL)
    Rcpp::stop("an sde with exact observations: its own transition proposal is needed (no transition_proposal = …).");
  this->exact_observed = observed_in;
  static_cast<SDEKernel*>(this->transition_proposal.get())->set_exact_observations(true);
  // the weights hold f / q, the marginal density of the data: the
  // transition model's density is evaluated
  this->transition_proposal_is_evaluated = true;
  this->index->set_evaluate_transition_model(true);
}

// (SD3b) the model's sde kernel (exact observations)
const SDEKernel* ParticleFilter::exact_model_kernel() const
{
  const HMMFactors* hmm = dynamic_cast<const HMMFactors*>(this->factors.get());
  const SDEKernel* sde = (hmm == NULL) ? NULL : dynamic_cast<const SDEKernel*>(hmm->get_transition_kernel());
  if (sde == NULL)
    Rcpp::stop("an sde with exact observations: the transition model is not the sde (internal error).");
  return sde;
}

// the observed variables' values at a time index
Data ParticleFilter::observed_values_at(size_t time_index) const
{
  arma::uvec indices(1);
  indices(0) = time_index;
  Data row = rows_of_series(*this->data, indices, this->last_index);
  Data values;
  for (const std::string &v : this->exact_observed)
  {
    const arma::mat* y = row.find_vector(v);
    if (y == NULL)
      Rcpp::stop("an sde with exact observations: the data have no " + v + ".");
    values[v] = *y;
  }
  return values;
}

// (SD3) the initial particles: the observed variables at the first data
void ParticleFilter::set_initial_observed(SMCOutput* current_state)
{
  if (this->exact_observed.empty())
    return;
  this->set_exact_values();
  Particles &particles = current_state->back();
  for (const std::string &v : this->exact_observed)
    for (size_t i = 0; i < particles.size(); ++i)
      particles[i]->back().parameters[v] = this->exact_values[v];
}

bool ParticleFilter::supports_parallel_copies() const
{
  // (dev/efficiency.md item 3) a filter that follows the caller's target
  // keeps its last generation rich, whose particles are repointed to the
  // main filter when the output leaves a group's copy (SMCOutput::repoint_estimator)
  // (TW5) a twisted filter's copies share one policy, which each would refit
  // during its runs: not copied (the caller then runs it sequentially)
  if (this->policy != nullptr)
    return false;
  return (this->compact_stored_output || (this->lag == 0) || this->follows_caller_target) &&
    (this->factors!=NULL) && this->factors->supports_parallel_copies();
}

bool ParticleFilter::can_move_in_chunks() const
{
  return this->reference.empty() && (this->factors!=NULL) && this->factors->supports_parallel_chunks() &&
    (this->transition_proposal!=NULL) &&
    (dynamic_cast<const SequentialSMCWorker*>(this->the_worker.get())!=NULL);
}

void ParticleFilter::move_in_chunks(Particles* next_particles,
                                    Particles* current_particles)
{
  // SequentialSMCWorker::specific_move and the seed bookkeeping of
  // SMCWorker::move, grain_size particles at a time: each chunk with its own
  // stream, writing only its own particles' slots (spares, the dropped
  // generation's objects, are handed out by index).
  SMCWorker* worker = this->the_worker.get();
  size_t N = this->number_of_particles;
  size_t B = ((this->chunk_size == 0) || (this->chunk_size > N)) ? N : this->chunk_size;
  size_t K = (N + B - 1)/B;
  this->transition_proposal->set_data(this->factors->get_current_data());

  std::vector<std::unique_ptr<MoveOutput>> spares;
  spares.swap(next_particles->spare);
  if (spares.size() < N)
    spares.resize(N);
  next_particles->particles.clear();
  next_particles->particles.resize(N);

  RandomNumberGenerator first_stream(*worker->get_rng());
  first_stream.seed(worker->get_seed());
  std::vector<RandomNumberGenerator> streams = chunk_streams(first_stream, K);

  // (C2180) weight each chunk once it is moved, in the same parallel region.
  // A weight needs only the particle, its ancestor and the step's data and
  // index (set before the moves), and draws no random numbers, so the
  // weights are those weight_in_chunks would give
  const bool weight = this->weight_with_move;
  const ProposalKernel* kernel = this->transition_proposal_is_evaluated ? this->transition_proposal.get() : NULL;
  arma::colvec weights;
  if (weight)
    weights.set_size(N);

  run_chunk_groups(0, K, this->parallel, this->number_of_threads,
                   [&](size_t group, size_t first_chunk, size_t end_chunk)
                   {
                     for (size_t k = first_chunk; k < end_chunk; ++k)
                     {
                       size_t first = k*B;
                       size_t n = std::min(B, N - first);
                       RandomNumberGenerator local_rng(streams[k]);
                       for (size_t i = first; i < first + n; ++i)
                       {
                         const Particle &ancestor = (*current_particles)[current_particles->ancestor_variables[i]]->back();
                         MoveOutput* spare = spares[i].release();
                         MoveOutput* moved = (spare != NULL) ?
                           this->move_reusing_with_data_set(local_rng, ancestor, spare) :
                           this->move_with_data_set(local_rng, ancestor);
                         moved->back().previous_self = &ancestor;
                         next_particles->particles[i].reset(moved);
                       }
                       if (weight)
                       {
                         for (size_t i = first; i < first + n; ++i)
                           weights[i] = this->incremental_log_weight(next_particles->particles[i]->back(), *current_particles, i, kernel);
                       }
                     }
                   });
  if (weight)
  {
    this->the_worker->set_unnormalised_log_incremental_weights(weights);
    this->weighted_with_move = true;
  }

  worker->set_seed(worker->get_seed() + N);
  this->rng->seed(worker->get_seed());
  next_particles->simulate_resampling_variables(*this->rng);
  worker->set_seed(worker->get_seed() + N);
}

// particle i's incremental log weight after the first step (as pf_weight)
double ParticleFilter::incremental_log_weight(Particle &particle, Particles &previous, size_t i, const ProposalKernel* kernel) const
{
  double weight = particle.evaluate_likelihoods(this->index.get());
  if (kernel != NULL)
    weight = weight - kernel->evaluate_kernel(particle, previous[previous.ancestor_variables[i]]->back());
  return weight;
}

void ParticleFilter::weight_in_chunks(SMCOutput* current_state)
{
  // SequentialSMCWorker::weight (first step) or pf_weight, by chunks of
  // particles; no random numbers, so the same values in any order
  size_t N = this->number_of_particles;
  size_t B = ((this->chunk_size == 0) || (this->chunk_size > N)) ? N : this->chunk_size;
  size_t K = (N + B - 1)/B;
  Particles &current = current_state->back();
  bool first_step = (current_state->number_of_smc_iterations()==1);
  Particles* previous = first_step ? NULL : &*(current_state->end()-2);
  const ProposalKernel* kernel = this->transition_proposal_is_evaluated ? this->transition_proposal.get() : NULL;
  arma::colvec weights(N);
  run_chunk_groups(0, K, this->parallel, this->number_of_threads,
                   [&](size_t group, size_t first_chunk, size_t end_chunk)
                   {
                     for (size_t i = first_chunk*B; i < std::min(N, end_chunk*B); ++i)
                     {
                       Particle &particle = current[i]->back();
                       if (first_step)
                       {
                         weights[i] = particle.evaluate_likelihoods(this->index.get()) - particle.previous_target_evaluated;
                       }
                       else
                       {
                         weights[i] = this->incremental_log_weight(particle, *previous, i, kernel);
                       }
                     }
                   });
  this->the_worker->set_unnormalised_log_incremental_weights(weights);
}


// --- SMC^2: the filter following data tempering (dev/plan.md 3.21 (c2')) ----

void ParticleFilter::set_follows_caller_target(const std::string &fraction_variable, bool anneal)
{
  this->refuse_with_lookahead("a filter whose caller's sequence takes in its observations one at a time (SMC^2)");
  this->follows_caller_target = true;
  this->followed_variable = fraction_variable;
  this->followed_anneal = anneal;
  this->smcfixed_flag = false;
  this->force_rich_generations = true;
  this->compact_stored_output = false;
}

// --- SMC^2's exchange step (dev/plan.md 3.21 (c2''), F2) ---------------------

void ParticleFilter::set_exchange(double below, double multiply, size_t maximum)
{
  this->exchange_below = below;
  this->exchange_multiply = multiply;
  this->exchange_max = maximum;
}

// the new number of particles, or 0 for no exchange: only when the caller's
// acceptance rate is below the threshold, the number is below the limit, and
// the caller's target is at a whole observation (between two, its targets
// for different numbers of particles have different marginals: C258)
size_t ParticleFilter::exchange_size(double acceptance_rate, const Parameters &caller_parameters) const
{
  if (!this->has_exchange() || !this->follows_caller_target)
    return 0;
  size_t k;
  double r;
  this->tempering_point(caller_parameters, k, r);
  return caller_exchange_size(this->number_of_particles, acceptance_rate, this->exchange_below,
                              this->exchange_multiply, this->exchange_max, r);
}

// a new number of particles for the outputs made from now on: the worker's
// weights, the default ancestors, and the resampling threshold (a number of
// particles: ess(p) is p N) follow it
void ParticleFilter::set_number_of_particles(size_t number_of_particles_in)
{
  if (number_of_particles_in == this->number_of_particles)
    return;
  double ratio = double(number_of_particles_in)/double(this->number_of_particles);
  this->number_of_particles = number_of_particles_in;
  this->setup_default_ancestor_variables();
  SequentialSMCWorker* worker = dynamic_cast<SequentialSMCWorker*>(this->the_worker.get());
  if (worker == NULL)
    Rcpp::stop("SMC^2: the exchange step needs the filter's sequential worker.");
  worker->resize_for_particles();
  if (this->resampling_criterion)
    this->resampling_criterion->scale_desired_criterion(ratio);
}

// the caller's target: n fraction = k + r, k whole observations and a share
// r in [0, 1) of the next. Without anneal, k = ceil(n fraction) and r = 0, as
// data(…, anneal = false) adds whole data points to factors of model
// statements; with anneal, k = floor(n fraction), as plates do
// (tempering_point). A fraction written as j/n gives k = j, r = 0 in both
// (rounding allowed for)
void ParticleFilter::tempering_point(const Parameters &conditioned_on_parameters, size_t &k, double &r) const
{
  caller_tempering_point(conditioned_on_parameters[this->followed_variable][0], this->observations(),
                         this->followed_anneal, k, r);
}

// (C2330) the share r of a log ratio, rounded before it is used: added to the
// committed value in one expression, the compiler may fuse the product and the
// sum into one rounding, and the results would differ in their last digits
// between machines (and from those before C2330)
static double share_of(double r, double log_ratio)
{
  volatile double share = r*log_ratio;
  return share;
}

// the value at the caller's target (k, r): the committed observations, plus
// the next one's ratio (the share r of it with anneal); no random numbers
//
// (F1) r < 1: the caller's intermediate target is the geometric bridge
// between the two extended targets, the start (the committed observations,
// with the particles already propagated: the same psi) and the end (one more
// observation): p(theta) psi Zhat_start^(1-r) Zhat_end^r, as between any two
// targets of a main sequence (geometric annealing in SMC with
// transformations, arXiv:1612.06468 §2.4.1). It needs nothing of the filter
// beyond its two estimates, so it holds whatever the filter's proposals are
double ParticleFilter::trial_value(SMCOutput *current_state, size_t k, double r)
{
  double value = current_state->committed_log_likelihood;
  if (value == -arma::datum::inf)
    return value;
  size_t committed = current_state->followed_steps;
  switch (caller_trial(committed, k, r))
  {
    case CallerTrial::committed:
      return value;
    case CallerTrial::next:
      this->set_time_step(this->first_index + committed);
      return value + share_of((r > 0.0) ? r : 1.0, this->next_ratio(current_state));
    default:
      Rcpp::stop(caller_trial_too_far_message());
  }
  return value;
}

void ParticleFilter::set_time_step(size_t step)
{
  this->current_index = step;
  this->current_time = this->initial_time + double(step - this->first_index)*this->update_time_step;
  this->sequencer.schedule_parameters[this->index_name] = this->current_index;
  this->sequencer.schedule_parameters[this->time_name] = this->current_time;
  this->factors->set_data(this->current_index, this->last_index);
  this->index->set_time_index(this->current_index);
}

// the current particles weighted by the observation at the current time (the
// weights start again from the step's starting weights: no state is kept);
// the log of the estimated ratio
double ParticleFilter::weight_current(SMCOutput *current_state)
{
  if (current_state->number_of_smc_iterations() == 1)
    this->the_worker->weight(this->index.get(), current_state->back());
  else
    this->the_worker->pf_weight(this->index.get(), current_state->back(), *(current_state->end() - 2),
                                this->transition_proposal_is_evaluated ? this->transition_proposal.get() : NULL);
  current_state->update_weights(this->the_worker->get_unnormalised_log_incremental_weights());
  return current_state->calculate_latest_log_normalising_constant_ratio();
}

// (C2330) the log ratio of the next observation (the time step set to it): the
// latest generation is weighted by it once, and keeps those weights until the
// observation is committed. Called when the caller's target reaches the
// observation, so the generation then counts as weighted (C434)
double ParticleFilter::next_ratio(SMCOutput *current_state)
{
  if (!current_state->next_ratio_known)
  {
    current_state->next_log_ratio = this->weight_current(current_state);
    current_state->next_ratio_known = true;
  }
  current_state->latest_generation_weighted = true;
  return current_state->next_log_ratio;
}

// the generation's entries (one log likelihood and one time each)
static void record_filter_generation(SMCOutput *current_state)
{
  current_state->set_llhd(current_state->committed_log_likelihood);
  current_state->set_time_and_reset_start();
}

// Whether weighting the latest generation reads its particles' ancestors: the
// transition density (a proposal that is not the transition) or a measurement
// that depends on the previous state. (A look-ahead is refused in SMC^2.)
bool ParticleFilter::rests_on_ancestors() const
{
  const HMMFactors* hmm = dynamic_cast<const HMMFactors*>(this->factors.get());
  return this->transition_proposal_is_evaluated || this->index->get_transition_model() ||
         this->has_lookahead() || (hmm == NULL) || hmm->has_lagged();
}

// after a move to the next time: the generation before becomes numbers.
// (C2330) Where the latest generation's weights read the ancestors, it is
// weighted by the next observation now, while they exist: the weights depend on
// nothing that changes before that observation is committed. (Its caller then
// sets latest_generation_weighted to false: the target has not reached it)
void ParticleFilter::flatten_previous_generation(SMCOutput *current_state)
{
  current_state->next_ratio_known = false;
  if (this->rests_on_ancestors())
  {
    this->set_time_step(this->first_index + current_state->followed_steps);
    this->next_ratio(current_state);
  }
  current_state->flatten_previous_generation(this->free_points);
  if (!this->reuses_particle_objects())
    this->free_points.clear();
}

// keep the weighting by the next observation, then (unless it was the last)
// resample and propagate to the next time
void ParticleFilter::commit_observation(SMCOutput *current_state, const Parameters &conditioned_on_parameters)
{
  size_t k = current_state->followed_steps; // (committed so far)
  this->set_time_step(this->first_index + k);
  current_state->committed_log_likelihood += this->next_ratio(current_state);
  current_state->next_ratio_known = false;
  current_state->back().schedule_parameters = this->sequencer.schedule_parameters.deep_copy();
  current_state->set_latest_llhd(current_state->committed_log_likelihood);
  current_state->followed_steps = k + 1;
  if (current_state->followed_steps > this->followed_steps)
    this->followed_steps = current_state->followed_steps;
  if ((current_state->followed_steps < this->observations()) && (current_state->committed_log_likelihood != -arma::datum::inf))
  {
    this->simulate_smc(current_state, conditioned_on_parameters); // (resample, then increment_time_index and move)
    this->flatten_previous_generation(current_state);
    current_state->latest_generation_weighted = false; // (C434: propagated, not yet weighted)
    record_filter_generation(current_state);
  }
}

void ParticleFilter::advance_at_caller_target_smc(SMCOutput *current_state, const Parameters &conditioned_on_parameters)
{
  if (!this->follows_caller_target || !current_state->caught_up)
    return;
  this->transition_proposal->prepare_for_parameters(conditioned_on_parameters); // (C269)
  // (F1) an observation is committed only once whole: at a share r > 0 the
  // filter is left as it is (the trial weighting is recomputed at the next
  // reweighting)
  size_t k;
  double r;
  this->tempering_point(conditioned_on_parameters, k, r);
  if ((current_state->committed_log_likelihood != -arma::datum::inf) && (k == current_state->followed_steps + 1) && (r == 0.0))
    this->commit_observation(current_state, conditioned_on_parameters);
  if (r > 0.0)
  {
    // the value stays the one at the caller's current target, committed +
    // r log(ratio): the next reweighting's increments are measured from it
    // (recomputed, since the caller's last trial may have been at another
    // fraction; no random numbers)
    double value = this->trial_value(current_state, k, r);
    current_state->set_latest_llhd(value);
    current_state->log_likelihood = value;
  }
  else
    current_state->log_likelihood = current_state->committed_log_likelihood;
}

// (smc2.md CF, continue_SMC) A continuation of an SMC over the data whose
// stored run ended with this output's `committed` observations taken in: the
// output is made as any new output is (its particles drawn at the first
// time), then its one generation takes the stored points and weights, and its
// estimate the stored one, as if it had followed the caller through those
// observations. Everything the filter does next depends only on this
// generation and the estimate (resampling it, moving its points by the
// transition or a proposal weighted from them as ancestors, the next
// observation's weights), so the continuation goes on as the stored run would
// have. As commit_observation does, it is then resampled and propagated to
// the next time if observations remain; the caller's next reweighting is a
// trial at the next observation.
void ParticleFilter::restore_following(SMCOutput *current_state, const Parameters &conditioned_on_parameters,
                                       const arma::mat &points, const arma::colvec &log_weights, double log_likelihood,
                                       size_t committed)
{
  if (!this->follows_caller_target)
    Rcpp::stop("continue_SMC: a particle filter is continued only when the SMC's data sequence takes in its observations.");
  if ((committed == 0) || (committed > this->observations()))
    Rcpp::stop("continue_SMC: the stored run took in " + std::to_string(committed) + " of the filter's observations, and the filter now has " +
               std::to_string(this->observations()) + ".");
  if (current_state->number_of_stored_generations() != 1)
    Rcpp::stop("continue_SMC: a filter's output to restore has " + std::to_string(current_state->number_of_stored_generations()) +
               " generations, not one (internal error).");
  Particles &generation = current_state->back();
  const size_t N = generation.size();
  if ((points.n_cols != N) || (log_weights.n_elem != N))
    Rcpp::stop("continue_SMC: the stored filter has " + std::to_string(points.n_cols) + " particles, and the filter now has " +
               std::to_string(N) + ".");
  size_t d = 0;
  for (auto s : this->vector_variable_sizes)
    d += s;
  if (points.n_rows != d)
    Rcpp::stop("continue_SMC: the stored filter's points have " + std::to_string(points.n_rows) + " numbers each, and the filter's state has " +
               std::to_string(d) + ".");
  this->transition_proposal->prepare_for_parameters(conditioned_on_parameters);
  for (size_t i = 0; i < N; ++i)
  {
    Parameters &state = generation[i]->back().parameters;
    size_t offset = 0;
    for (size_t v = 0; v < this->vector_variables.size(); ++v)
    {
      arma::mat &value = state[this->vector_variables[v]];
      const size_t size = this->vector_variable_sizes[v];
      if (value.n_elem != size)
        Rcpp::stop("continue_SMC: the filter's variable " + this->vector_variables[v] + " has " + std::to_string(value.n_elem) +
                   " numbers, and the stored run wrote " + std::to_string(size) + ".");
      // (column by column, as get_rowvec wrote it)
      value = arma::reshape(points.col(i).subvec(offset, offset + size - 1), value.n_rows, value.n_cols);
      offset += size;
    }
  }
  generation.unnormalised_log_weights = log_weights;
  generation.incremental_log_weights = log_weights;
  generation.calculate_log_normalising_constant();
  generation.normalise_weights();
  this->set_time_step(this->first_index + committed - 1);
  generation.schedule_parameters = this->sequencer.schedule_parameters.deep_copy();
  current_state->committed_log_likelihood = log_likelihood;
  current_state->log_likelihood = log_likelihood;
  current_state->followed_steps = committed;
  current_state->caught_up = true;
  current_state->latest_generation_weighted = true; // (C434)
  current_state->next_ratio_known = false;
  record_filter_generation(current_state);
  if (committed > this->followed_steps)
    this->followed_steps = committed;
  if ((committed < this->observations()) && (log_likelihood != -arma::datum::inf))
  {
    this->simulate_smc(current_state, conditioned_on_parameters); // (resample, then increment_time_index and move)
    this->flatten_previous_generation(current_state);
    current_state->latest_generation_weighted = false;
    record_filter_generation(current_state);
  }
}

// a new output (its particles drawn at the first time): committed and moved
// through the observations committed so far (the same steps as an output
// that has followed from the caller's start: the PMMH ratio needs the same
// law), then a trial at the caller's current observation if it is one more
void ParticleFilter::follow_from_start(SMCOutput *current_state, const Parameters &conditioned_on_parameters)
{
  size_t k;
  double r;
  this->tempering_point(conditioned_on_parameters, k, r);
  size_t committed = std::min(this->followed_steps, k);
  current_state->followed_steps = 0;
  current_state->committed_log_likelihood = 0.0;
  current_state->next_ratio_known = false;
  current_state->latest_generation_weighted = false; // (C434)
  record_filter_generation(current_state);
  while ((current_state->followed_steps < committed) && (current_state->committed_log_likelihood != -arma::datum::inf))
    this->commit_observation(current_state, conditioned_on_parameters);
  current_state->caught_up = true;
  bool trial = (current_state->committed_log_likelihood != -arma::datum::inf) &&
               ((k > current_state->followed_steps) || (r > 0.0));
  double value = this->trial_value(current_state, k, r);
  if (trial)
    current_state->set_latest_llhd(value);
  current_state->log_likelihood = value;
}


// (dev/plan.md 3.22 U9 R3c, C307) the correlated particle filter

void ParticleFilter::set_crank_nicolson(double sd)
{
  this->refuse_with_lookahead("pf(..., correlated = crank_nicolson(...)), which needs the bootstrap filter");
  if (this->follows_caller_target)
    Rcpp::stop("pf(..., correlated = crank_nicolson(...)) is for MCMC moves on the parameters: not available when the caller's sequence takes in the filter's observations one at a time (SMC^2).");
  if (!this->defers_simulation())
    Rcpp::stop("pf(..., correlated = crank_nicolson(...)) needs the bootstrap filter (particles moved by the transition model, with no proposal of their own).");
  if (this->random_numbers != 0)
    Rcpp::stop("pf(..., random_numbers = rqmc) gives new quasi-random points to each run: it cannot also carry its random numbers "
               "from one estimate to the next (correlated = crank_nicolson(...)).");
  this->crank_nicolson_sd = sd;
}

// (dev/algorithms/state-space.md QM-S) sequential quasi-Monte Carlo: the
// correlated filter's structure (sorted resampling at every step, each slot
// moved with the normals of its own column), with the uniforms and normals
// from a randomised Sobol' point set per step instead of stored normals
void ParticleFilter::set_random_numbers(int scramble)
{
  if (scramble == 0)
  {
    this->random_numbers = 0;
    return;
  }
  this->refuse_with_lookahead("pf(..., random_numbers = rqmc), which needs the bootstrap filter");
  // (kalman.md QM-3: carrying the points' shifts between estimates was
  // tried and gained little over uncorrelated points; refused, owner 2026-12-16)
  if (this->crank_nicolson_sd > 0.0)
    Rcpp::stop("pf(..., random_numbers = rqmc) gives new quasi-random points to each run: it cannot also carry its random numbers "
               "from one estimate to the next (correlated = crank_nicolson(...)).");
  if (this->follows_caller_target)
    Rcpp::stop("pf(..., random_numbers = rqmc): not available when the caller's sequence takes in the filter's observations one at a time (SMC^2).");
  if (!this->defers_simulation())
    Rcpp::stop("random_numbers = rqmc in a particle filter needs the bootstrap filter (particles moved by the transition model, with no proposal of their own).");
  this->random_numbers = scramble;
  this->rqmc_points.scramble = scramble;
}

namespace
{
// particle slot i's standard normals at a step, from column i of the step's
// store (installed on this thread while the slot is drawn). Every draw must
// come from them: the slot is given a generator seeded from a constant, and
// if anything draws from it the run stops.
struct SlotNormals
{
  NormalSourcesInUse in_use; // (released after the destructor has uninstalled the source)
  NormalSource source;
  RandomNumberGenerator unused, unused_copy;
  std::string setting = "pf(..., correlated = crank_nicolson(...))";
  SlotNormals(arma::mat &store, size_t particles, RandomNumberGenerator* fresh)
    : unused(*fresh), unused_copy(*fresh)
  {
    if (store.n_cols != particles)
      store.set_size(0, particles);
    this->source.store = &store;
    this->source.fresh = fresh;
  }
  // (QM-S) random_numbers = rqmc: the store (emptied: a new point set each
  // step) filled from the step's points, slot j taking point order[j] from
  // coordinate offset on
  void use_rqmc(const RQMCPoints* points, uint64_t step, const std::vector<uint32_t>* order, uint32_t offset)
  {
    this->source.store->set_size(0, this->source.store->n_cols);
    this->source.rqmc = points;
    this->source.rqmc_step = step;
    this->source.rqmc_order = order;
    this->source.rqmc_offset = offset;
    this->setting = "pf(..., random_numbers = rqmc)";
  }
  RandomNumberGenerator& slot(size_t i)
  {
    this->unused.seed(0x5bd1e995ULL);
    this->unused_copy = this->unused;
    this->source.column = arma::uword(i);
    this->source.next = 0;
    installed_normal_source = &this->source;
    return this->unused;
  }
  void check()
  {
    installed_normal_source = NULL;
    if (this->unused() != this->unused_copy())
      Rcpp::stop(this->setting + " needs every draw of the particles to be a built-in Gaussian (a norm or mvnorm prior "
                 "on the state, linear_gaussian or nonlinear_gaussian transitions): this model draws random numbers otherwise.");
  }
  ~SlotNormals() { installed_normal_source = NULL; }
};
}

void ParticleFilter::correlated_simulate_smc(SMCOutput* current_state, const Parameters &conditioned_on_parameters)
{
  std::vector<arma::mat> &store = current_state->cn_normals;
  const size_t N = this->number_of_particles;
  if (current_state->number_of_smc_iterations() == 0)
  {
    // a proposal's u: u' = sqrt(1 - s^2) u + s e, e ~ N(0, I) (reversible
    // with respect to N(0, I), so no term in the acceptance ratio)
    if (current_state->cn_move_pending)
    {
      const double sd = this->crank_nicolson_sd, keep = std::sqrt(1.0 - sd * sd);
      for (arma::mat &step : store)
        for (double &z : step)
          z = keep * z + sd * rnorm(*this->rng);
      for (double &z : current_state->cn_resampling)
        z = keep * z + sd * rnorm(*this->rng);
      current_state->cn_move_pending = false;
    }
    if (store.empty())
      store.resize(1);
    Particles* next_particles = current_state->add_particles();
    SlotNormals normals((this->random_numbers != 0) ? this->rqmc_store : store[0], N, this->rng);
    if (this->random_numbers != 0)
    {
      // (QM-S) a new randomisation of the point sets for each run, from the
      // seed counter (which a direct run sets from its seed), moved on so
      // that the next run's differs; at the first step slot i takes point i
      size_t* seed = this->get_seed_pointer();
      const uint64_t base = (seed != NULL) ? uint64_t(*seed) : uint64_t((*this->rng)());
      this->rqmc_points.key = base * 0xd1b54a32d192ed03ULL + 0x8cb92ba72f3d8dd7ULL;
      if (seed != NULL)
        *seed = *seed + 1;
      this->rqmc_order.resize(N);
      for (size_t i = 0; i < N; ++i)
        this->rqmc_order[i] = uint32_t(i);
      normals.use_rqmc(&this->rqmc_points, 0, &this->rqmc_order, 0);
    }
    for (size_t i = 0; i < N; ++i)
    {
      RandomNumberGenerator &g = normals.slot(i);
      next_particles->push_back(this->particle_simulator->simulate(g, this->factors.get(), &this->proposals_to_transform_for,
                                                                   &this->proposals_to_find_gradient_for, conditioned_on_parameters,
                                                                   this->sequencer.schedule_parameters));
      normals.check();
    }
    current_state->back().initialise_weights();
    return;
  }
  this->transition_proposal->smc_adapt(current_state);
  current_state->normalise_and_resample_weights();
  Particles* current_particles = &current_state->back();
  Particles* next_particles = current_state->add_particles(current_particles);
  if (!this->free_points.empty() && next_particles->spare.empty()) // (as in simulate_smc)
    next_particles->spare.swap(this->free_points);
  this->increment_time_index();
  const size_t step = this->current_index - this->first_index;
  if ((this->random_numbers == 0) && (store.size() <= step))
    store.resize(step + 1);
  SlotNormals normals((this->random_numbers != 0) ? this->rqmc_store : store[step], N, this->rng);
  // (QM-S) slot i takes the point whose first coordinate chose its ancestor
  // (rqmc_order, set by correlated_resample), from its second coordinate on
  if (this->random_numbers != 0)
    normals.use_rqmc(&this->rqmc_points, step, &this->rqmc_order, 1);
  for (size_t i = 0; i < N; ++i)
  {
    const Particle &ancestor = (*current_particles)[current_particles->ancestor_variables[i]]->back();
    RandomNumberGenerator &g = normals.slot(i);
    MoveOutput* spare = next_particles->take_spare();
    if (spare != NULL)
      next_particles->push_back(this->move_reusing(g, ancestor, spare));
    else
      next_particles->push_back(this->move(g, ancestor));
    next_particles->back()->back().previous_self = &ancestor;
    normals.check();
  }
  current_state->increment_smc_iteration();
}

// At every step: the particles ordered along the Hilbert curve (by value for
// a scalar state; the state is what differs between the particles), then
// systematic resampling in that order with the uniform Phi(z), z the step's
// stored resampling normal: ancestor of slot i the particle in whose share
// of the cumulative weight (i + Phi(z))/N falls.
void ParticleFilter::correlated_resample(SMCOutput* current_state)
{
  Particles &particles = current_state->back();
  const size_t N = particles.size();
  // the state: the variables that differ between the particles (found at
  // the run's first resampling; the particles' variables stay the same
  // through a run)
  const Parameters &first = particles[0]->back().parameters;
  const size_t step = this->current_index - this->first_index;
  if ((step == 0) || this->correlated_state.empty())
  {
    this->correlated_state.clear();
    std::vector<std::string> names = first.get_vector_variables();
    for (const std::string &name : names)
    {
      const arma::mat &value = first[name];
      for (size_t i = 1; i < N; ++i)
      {
        const Parameters &parameters_i = particles[i]->back().parameters;
        const arma::mat &other = parameters_i[name];
        if ((other.n_elem != value.n_elem) || arma::any(arma::vectorise(other != value)))
        {
          this->correlated_state.push_back(name);
          break;
        }
      }
    }
  }
  const std::vector<std::string> &state = this->correlated_state;
  size_t k = 0;
  for (const std::string &name : state)
    k += first[name].n_elem;
  arma::mat points(N, k);
  for (size_t i = 0; i < N; ++i)
  {
    size_t c = 0;
    for (const std::string &name : state)
    {
      const Parameters &parameters_i = particles[i]->back().parameters;
      arma::rowvec v = arma::vectorise(parameters_i[name]).t();
      points.row(i).subvec(c, c + v.n_elem - 1) = v;
      c += v.n_elem;
    }
  }
  std::vector<size_t> order = hilbert_order(points);
  // the slots' uniforms, increasing
  std::vector<double> uniforms(N);
  if (this->random_numbers != 0)
  {
    // (QM-S) the first coordinates of the next step's points, sorted: slot
    // i takes the point with the i-th smallest (Gerber & Chopin, 2015,
    // Algorithm 3)
    const uint64_t next_step = step + 1;
    std::vector<double> first(N);
    for (size_t p = 0; p < N; ++p)
      first[p] = this->rqmc_points.uniform(next_step, 0, uint32_t(p));
    this->rqmc_order.resize(N);
    for (size_t p = 0; p < N; ++p)
      this->rqmc_order[p] = uint32_t(p);
    std::sort(this->rqmc_order.begin(), this->rqmc_order.end(),
              [&first](uint32_t a, uint32_t b) { return first[a] < first[b]; });
    for (size_t i = 0; i < N; ++i)
      uniforms[i] = first[this->rqmc_order[i]];
  }
  else
  {
    // the step's resampling normal: systematic resampling
    std::vector<double> &resampling = current_state->cn_resampling;
    while (resampling.size() <= step)
      resampling.push_back(rnorm(*this->rng));
    const double u = R::pnorm(resampling[step], 0.0, 1.0, 1, 0);
    for (size_t i = 0; i < N; ++i)
      uniforms[i] = (double(i) + u) / double(N);
  }
  // the inverse CDF of the weights, along the sorted particles, at the uniforms
  arma::colvec w = arma::exp(particles.normalised_log_weights - log_sum_exp(particles.normalised_log_weights));
  std::vector<size_t> ancestors(N);
  double cumulative = w(order[0]);
  size_t j = 0;
  for (size_t i = 0; i < N; ++i)
  {
    const double v = uniforms[i];
    while ((cumulative < v) && (j + 1 < N))
    {
      j = j + 1;
      cumulative += w(order[j]);
    }
    ancestors[i] = order[j];
  }
  particles.ancestor_variables = ancestors;
  particles.resampled_flag = true;
}

// (dev/algorithms/conditional-smc.md CS2)
void ParticleFilter::check_conditional_run(const std::string &who) const
{
  this->refuse_with_lookahead(who + " (a run conditional on a path)");
  if (this->sorted_resampling())
    Rcpp::stop(who + ": a filter with " + this->sorted_resampling_name() + " cannot be run conditionally on a path.");
  if (this->follows_caller_target)
    Rcpp::stop(who + ": a filter following its caller's data tempering (SMC^2) cannot be run conditionally on a path.");
  if (this->predictions_per_update != 1)
    Rcpp::stop(who + ": a filter with more than one prediction per update keeps no state at the intermediate times, so it "
               "cannot be run conditionally on a path (predictions_per_update = 1 is needed).");
}

bool ParticleFilter::has_backward_density() const
{
  const HMMFactors* hmm = dynamic_cast<const HMMFactors*>(this->factors.get());
  return (hmm != NULL) && (hmm->get_transition_kernel() != NULL) && hmm->get_transition_kernel()->can_be_evaluated();
}

double ParticleFilter::log_backward_density(const Particle &next, const Particle &current) const
{
  if (this->has_lookahead())
    this->refuse_with_lookahead("backward sampling and averaging over the filter's paths (their weights would need the look-ahead removed)");
  if (!this->has_backward_density())
    Rcpp::stop("Backward sampling needs the density of the transition model (evaluate_log_transition_model, or a built-in transition).");
  const HMMFactors* hmm = dynamic_cast<const HMMFactors*>(this->factors.get());
  double result = hmm->get_transition_kernel()->evaluate_kernel(next, current);
  // (C406) with measurements reading the previous state, the term linking
  // the two times is f(x_t | x_{t-1}) g_t(y_t | x_t, x_{t-1}): backward and
  // ancestor sampling weight a candidate previous state by both
  if (hmm->has_lagged() && (result != -arma::datum::inf))
    result = result + this->log_lagged_density(next, current);
  return result;
}

// (C406) the measurements reading the previous state, at the state of next
// with current as its previous state (at next's time: the caller sets it)
double ParticleFilter::log_lagged_density(const Particle &next, const Particle &current) const
{
  const HMMFactors* hmm = dynamic_cast<const HMMFactors*>(this->factors.get());
  const std::set<size_t> &lagged = hmm->get_lagged_factors();
  VectorIndex index(std::vector<size_t>(lagged.begin(), lagged.end()));
  Particle at(static_cast<const Parameters&>(next.parameters), this->factors.get(), NULL, NULL);
  at.previous_self = &current;
  return at.evaluate_likelihoods(&index);
}

void ParticleFilter::set_lagged(const std::vector<size_t> &factors, const std::vector<std::string> &states, const std::string &prefix)
{
  HMMFactors* hmm = dynamic_cast<HMMFactors*>(this->factors.get());
  if (hmm == NULL)
    Rcpp::stop("internal: set_lagged on a filter without a state-space model's factors.");
  for (size_t f : factors)
    if (std::find(this->measurement_factors.begin(), this->measurement_factors.end(), f) == this->measurement_factors.end())
      Rcpp::stop("internal: a measurement reading the previous state (factor " + std::to_string(f + 1) + ") is not a measurement.");
  hmm->set_lagged(factors, states, prefix);
}

// time g of the run (index first_index + g): the measurement data and the
// schedule variables, as the run had them when it made generation g
void ParticleFilter::set_generation_context(size_t g)
{
  // (SD2) generation g is bridge step g % B after observation g / B
  const size_t time_index = this->first_index + g/this->bridges;
  const size_t bridge = g % this->bridges;
  this->factors->set_data(time_index, this->last_index);
  this->sequencer.schedule_parameters[this->index_name] = time_index;
  this->sequencer.schedule_parameters[this->time_name] = this->initial_time + double(g/this->bridges)*this->update_time_step +
                                                         double(bridge)*this->update_time_step/double(this->bridges);
  this->sequencer.schedule_parameters[this->time_diff_name] = (this->bridges > 1) ? this->sub_step_length() : this->update_time_step;
}

double ParticleFilter::complete_data_log_density(const Parameters &conditioned_on_parameters, const std::vector<Parameters> &states)
{
  if (states.size() != this->number_of_times())
    Rcpp::stop("The path of the state-space model has " + std::to_string(states.size()) + " times, the model " +
               std::to_string(this->number_of_times()) + ".");
  if (this->initialised == false)
  {
    this->setup(conditioned_on_parameters);
    this->initialised = true;
  }
  if (!this->has_backward_density())
    Rcpp::stop("The complete-data density of a state-space model needs the density of its transition model (evaluate_log_transition_model, or a built-in transition).");
  if (this->prior_factors.empty())
    Rcpp::stop("The complete-data density of a state-space model needs the density of the state's prior at the first time "
               "(its prior is given only as a simulator).");
  const HMMFactors* hmm = dynamic_cast<const HMMFactors*>(this->factors.get());
  VectorIndex priors(this->prior_factors);
  VectorIndex measurements(this->measurement_factors);
  double result = 0.0;
  Particle previous;
  for (size_t t = 0; t < states.size(); ++t)
  {
    this->set_generation_context(t);
    Parameters at = states[t];
    at.merge_with_fixed(conditioned_on_parameters, this->sequencer.schedule_parameters);
    Particle current(at, this->factors.get(), NULL, NULL);
    if (t > 0)
      current.previous_self = &previous; // (C406: measurements reading the previous state)
    if (t == 0)
      result = result + current.evaluate_likelihoods(&priors);
    else
      result = result + hmm->get_transition_kernel()->evaluate_kernel(current, previous);
    result = result + current.evaluate_likelihoods(&measurements);
    if (result == -arma::datum::inf)
      return result;
    previous = std::move(current);
  }
  return result;
}

FiniteStateLayout ParticleFilter::finite_state_layout(const Parameters &conditioned_on_parameters, size_t states_given, const std::string &who)
{
  FiniteStateLayout layout;
  const std::vector<std::string> names = this->state_variables(conditioned_on_parameters);
  if (names.empty())
    Rcpp::stop(who + ": the inner file's state was not found (does the outer model have a variable of the same name?).");
  const HMMFactors* hmm = dynamic_cast<const HMMFactors*>(this->factors.get());
  const ProposalKernel* transition = hmm->get_transition_kernel();
  // (FS16) declared by the lowering: as declared (the transition evaluated
  // pair by pair, the generic route)
  if (!this->finite_state_names.empty())
  {
    for (const std::string &v : names)
      if (std::find(this->finite_state_names.begin(), this->finite_state_names.end(), v) == this->finite_state_names.end())
        Rcpp::stop(who + ": " + v + " is a variable of the state but not of the declared finite state (internal error).");
    layout.variables = this->finite_state_names;
    layout.lengths = this->finite_state_lengths;
    layout.sizes = this->finite_state_sizes;
    layout.K = 1;
    for (size_t v = 0; v < layout.variables.size(); ++v)
      for (size_t d = 0; d < layout.lengths[v]; ++d)
        layout.K = layout.K*layout.sizes[v];
    if ((states_given > 0) && (states_given != layout.K))
      Rcpp::stop(who + ": states = " + std::to_string(states_given) + ", but the state has " + std::to_string(layout.K) + " joint values.");
    return layout;
  }
  this->set_generation_context(0);
  // every variable at 1, for a matrix that reads another variable (given)
  Parameters ones;
  for (const std::string &v : names)
    ones[v] = arma::mat(1, 1, arma::fill::value(1.0));
  ones.merge_with_fixed(conditioned_on_parameters, this->sequencer.schedule_parameters);
  if (names.size() == 1)
  {
    layout.variables = names;
    size_t K = states_given;
    if (const CategoricalTransitionKernel* categorical = dynamic_cast<const CategoricalTransitionKernel*>(transition))
    {
      bool valid = true;
      const size_t from_matrix = categorical->transition_matrix(ones, &valid).n_rows;
      if ((states_given > 0) && (states_given != from_matrix))
        Rcpp::stop(who + ": states = " + std::to_string(states_given) + ", but the transition's matrix is " +
                   std::to_string(from_matrix) + " x " + std::to_string(from_matrix) + ".");
      K = from_matrix;
    }
    if (K == 0)
      Rcpp::stop(who + ": the number of values of " + names[0] + " is not known: write the transition as categorical(matrix = P)" +
                 std::string((who.rfind("forward", 0) == 0) ? ", or give forward(inner, states = K)." : "."));
    layout.sizes.push_back(K);
    layout.lengths.push_back(1);
    layout.K = K;
    return layout;
  }
  // several variables: one transition statement each, categorical(matrix = …)
  const CompositeProposalKernel* composite = dynamic_cast<const CompositeProposalKernel*>(transition);
  const std::string requirement = who + ": a state of several variables (" + std::to_string(names.size()) + " here) takes one "
                                  "transition statement per variable, each categorical(matrix = P).";
  if (composite == NULL)
    Rcpp::stop(requirement);
  const std::vector<std::string> &variables = composite->get_variables();
  std::vector<const ProposalKernel*> kernels;
  for (size_t k = 0; k < composite->number_of_kernels(); ++k)
    kernels.push_back(composite->get_kernel(k));
  if ((variables.size() != names.size()) || (kernels.size() != variables.size()))
    Rcpp::stop(requirement);
  for (const std::string &v : names)
    if (std::find(variables.begin(), variables.end(), v) == variables.end())
      Rcpp::stop(requirement + " " + v + " has none.");
  layout.variables = variables;
  layout.K = 1;
  for (size_t k = 0; k < kernels.size(); ++k)
  {
    const CategoricalTransitionKernel* categorical = dynamic_cast<const CategoricalTransitionKernel*>(kernels[k]);
    if (categorical == NULL)
      Rcpp::stop(requirement + " The transition of " + variables[k] + " is not.");
    bool valid = true;
    const size_t size = categorical->transition_matrix(ones, &valid).n_rows;
    layout.sizes.push_back(size);
    layout.lengths.push_back(1);
    layout.K = layout.K*size;
  }
  if ((states_given > 0) && (states_given != layout.K))
    Rcpp::stop(who + ": states = " + std::to_string(states_given) + ", but the state's variables have " + std::to_string(layout.K) +
               " joint values.");
  return layout;
}

Parameters ParticleFilter::finite_state_at(const FiniteStateLayout &layout, size_t j, const Parameters &conditioned_on_parameters) const
{
  Parameters at;
  size_t rest = j - 1;
  for (size_t v = 0; v < layout.variables.size(); ++v)
  {
    arma::mat value(layout.lengths[v], 1);
    for (size_t d = 0; d < layout.lengths[v]; ++d)
    {
      value(d) = double(rest % layout.sizes[v] + 1);
      rest = rest/layout.sizes[v];
    }
    at[layout.variables[v]] = value;
  }
  at.merge_with_fixed(conditioned_on_parameters, this->sequencer.schedule_parameters);
  return at;
}

std::map<std::string, arma::mat> ParticleFilter::finite_state_decode(const FiniteStateLayout &layout, const arma::colvec &joint) const
{
  std::map<std::string, arma::mat> out;
  for (size_t v = 0; v < layout.variables.size(); ++v)
    out[layout.variables[v]] = arma::mat(joint.n_elem, layout.lengths[v]);
  for (arma::uword t = 0; t < joint.n_elem; ++t)
  {
    size_t rest = size_t(joint(t)) - 1;
    for (size_t v = 0; v < layout.variables.size(); ++v)
      for (size_t d = 0; d < layout.lengths[v]; ++d)
      {
        out[layout.variables[v]](t, d) = double(rest % layout.sizes[v] + 1);
        rest = rest/layout.sizes[v];
      }
  }
  return out;
}

bool ParticleFilter::finite_state_collapsed() const
{
  const HMMFactors* hmm = dynamic_cast<const HMMFactors*>(this->factors.get());
  return (this->predictions_per_update > 1) && (hmm != NULL) && hmm->has_lagged();
}

arma::mat ParticleFilter::finite_state_one_step(const CategoricalTransitionKernel* categorical, const std::vector<Particle> &previous,
                                                const std::vector<Particle> &current, bool* valid) const
{
  // (the old side of the step holds what the matrix reads, as in
  // evaluate_kernel; categorical's matrix does not read the state)
  if (categorical != NULL)
    return categorical->transition_matrix(previous[0].parameters, valid);
  const HMMFactors* hmm = dynamic_cast<const HMMFactors*>(this->factors.get());
  const ProposalKernel* transition = hmm->get_transition_kernel();
  const size_t K = current.size();
  arma::mat P(K, K);
  if (this->finite_state_independent)
  {
    // (FS-E1) one row, the same for every previous value
    for (size_t j = 0; j < K; ++j)
      P(0, j) = std::exp(transition->evaluate_kernel(current[j], previous[0]));
    for (size_t i = 1; i < K; ++i)
      P.row(i) = P.row(0);
  }
  else
    for (size_t i = 0; i < K; ++i)
      for (size_t j = 0; j < K; ++j)
        P(i, j) = std::exp(transition->evaluate_kernel(current[j], previous[i]));
  return P;
}

arma::mat ParticleFilter::finite_state_power_adjoint(const arma::mat &P, size_t m, const arma::mat &xi)
{
  std::vector<arma::mat> powers(m + 1);
  powers[0] = arma::eye<arma::mat>(P.n_rows, P.n_cols);
  for (size_t k = 1; k <= m; ++k)
    powers[k] = powers[k - 1]*P;
  const arma::mat &M = powers[m];
  arma::mat ratio(M.n_rows, M.n_cols, arma::fill::zeros);
  for (arma::uword k = 0; k < M.n_elem; ++k)
    if (M(k) > 0.0)
      ratio(k) = xi(k)/M(k);
  arma::mat A(P.n_rows, P.n_cols, arma::fill::zeros);
  for (size_t k = 0; k < m; ++k)
    A += powers[k].t()*ratio*powers[m - 1 - k].t();
  return A;
}

std::vector<std::pair<size_t, bool>> ParticleFilter::finite_state_steps() const
{
  std::vector<std::pair<size_t, bool>> steps;
  steps.push_back(std::make_pair(size_t(0), true));
  const size_t G = this->number_of_generations();
  const size_t m = this->finite_state_collapsed() ? 1 : this->predictions_per_update;
  for (size_t g = 1; g < G; ++g)
    for (size_t k = 0; k < m; ++k)
      steps.push_back(std::make_pair(g, (k + 1 == m) && this->generation_is_observed(g)));
  return steps;
}

std::vector<size_t> ParticleFilter::finite_state_observed_steps() const
{
  const std::vector<std::pair<size_t, bool>> steps = this->finite_state_steps();
  std::vector<size_t> observed;
  for (size_t s = 0; s < steps.size(); ++s)
    if (steps[s].second)
      observed.push_back(s);
  return observed;
}

// (FS1, dev/algorithms/state-space.md FS) what the forward algorithm cannot
// take: settings of a particle filter that change what a step is
void ParticleFilter::check_finite_state(const std::string &who) const
{
  if (this->has_lookahead())
    Rcpp::stop(who + ": the forward algorithm sums over every value of the state exactly, so it takes no look-ahead or "
               "twisting (they are settings of a particle filter).");
  if (this->sorted_resampling())
    Rcpp::stop(who + ": " + this->sorted_resampling_name() + " is a setting of a particle filter; the forward algorithm has no random numbers.");
  if (this->follows_caller_target)
    Rcpp::stop(who + ": taking the observations in one at a time (an outer sequence = data(…)) is not available with the forward algorithm yet.");
  if (!this->exact_observed.empty())
    Rcpp::stop(who + ": a state observed exactly is not available with the forward algorithm.");
  const HMMFactors* hmm = dynamic_cast<const HMMFactors*>(this->factors.get());
  if (hmm == NULL)
    Rcpp::stop(who + ": the inner file is not a state-space model.");
  if (!this->has_backward_density())
    Rcpp::stop(who + ": the forward algorithm needs the probabilities of the transition: write it as "
               "categorical(matrix = P), or give density(…, log = …).");
  if (this->prior_factors.empty())
    Rcpp::stop(who + ": the forward algorithm needs the probabilities of the state's first value (its prior is given only "
               "as a simulator): write it as x ~ categorical(p).");
}

double ParticleFilter::finite_state_log_likelihood(const Parameters &conditioned_on_parameters, size_t states_given,
                                                   std::vector<arma::colvec>* filtering,
                                                   std::vector<arma::mat>* transitions,
                                                   const std::string &who,
                                                   std::vector<arma::colvec>* log_terms_kept,
                                                   size_t observed_limit,
                                                   double share)
{
  if (this->initialised == false)
  {
    this->setup(conditioned_on_parameters);
    this->initialised = true;
  }
  this->check_finite_state(who);
  // (FS11) the state's layout: one variable, or several (joint values)
  const FiniteStateLayout layout = this->finite_state_layout(conditioned_on_parameters, states_given, who);
  const HMMFactors* hmm = dynamic_cast<const HMMFactors*>(this->factors.get());
  const ProposalKernel* transition = hmm->get_transition_kernel();
  const CategoricalTransitionKernel* categorical = (layout.variables.size() == 1) ? dynamic_cast<const CategoricalTransitionKernel*>(transition) : NULL;
  // the state at joint value j (1..K) at the current time's context
  auto at_value = [&](size_t j) { return this->finite_state_at(layout, j, conditioned_on_parameters); };
  const size_t K = layout.K;
  VectorIndex priors(this->prior_factors);
  VectorIndex measurements(this->measurement_factors);
  // (FS8) measurements reading the previous state (C406): a term L_t(i, j) for
  // each pair, folded into the step's matrix W_t(i, j) = P_t(i, j) exp(L_t(i, j) - m_t)
  std::vector<size_t> plain_factors, lagged_factors;
  for (size_t f : this->measurement_factors)
    (hmm->is_lagged(f) ? lagged_factors : plain_factors).push_back(f);
  VectorIndex plain(plain_factors);
  VectorIndex lagged(lagged_factors);
  ForwardRecursion recursion;
  std::vector<Particle> previous, current;
  // (FS9) the steps: one per observation time, or with steps between them
  const std::vector<std::pair<size_t, bool>> steps = this->finite_state_steps();
  const size_t T = steps.size();
  if (filtering != NULL)
    filtering->clear();
  if (transitions != NULL)
  {
    transitions->clear();
    transitions->push_back(arma::mat());
  }
  if (log_terms_kept != NULL)
    log_terms_kept->clear();
  size_t observed_done = 0; // (FS10)
  for (size_t t = 0; t < T; ++t)
  {
    // (FS10) the caller's data tempering: stop after observed_limit
    // observations, or take a share of the next one's measurements
    bool partial = false;
    if (steps[t].second && (observed_done == observed_limit))
    {
      if (!(share > 0.0))
        return (t == 0) ? 0.0 : recursion.get_log_likelihood();
      partial = true;
    }
    // the same context, and the same terms in the same order, as the
    // complete-data density (complete_data_log_density) at each path
    if ((t == 0) || (steps[t].first != steps[t - 1].first))
      this->set_generation_context(steps[t].first);
    current.clear();
    current.reserve(K);
    arma::colvec log_terms(K);
    for (size_t j = 0; j < K; ++j)
    {
      current.emplace_back(at_value(j + 1), this->factors.get(), (const std::vector<const ProposalKernel*>*)nullptr,
                           (const std::vector<const ProposalKernel*>*)nullptr);
      double term = 0.0;
      if (t == 0)
        term = current[j].evaluate_likelihoods(&priors);
      if ((term != -arma::datum::inf) && steps[t].second)
        term = term + (partial ? share : 1.0)*current[j].evaluate_likelihoods(lagged_factors.empty() ? &measurements : &plain);
      log_terms(j) = term;
    }
    if (log_terms_kept != NULL)
      log_terms_kept->push_back(log_terms);
    if (t == 0)
      recursion.start(log_terms);
    else
    {
      bool valid = true;
      arma::mat P = this->finite_state_one_step(categorical, previous, current, &valid);
      if (!valid)
        return -arma::datum::inf; // (an entry outside [0, 1]: a parameter outside the model's range)
      if (P.n_rows != K)
        Rcpp::stop(who + ": the transition's matrix is " + std::to_string(P.n_rows) + " x " + std::to_string(P.n_cols) +
                   " at time " + std::to_string(t + 1) + ", but " + std::to_string(K) + " x " + std::to_string(K) + " at the first.");
      // (FS13) a generation's m transitions as one step
      if (this->finite_state_collapsed())
      {
        arma::mat power = P;
        for (size_t k = 1; k < this->predictions_per_update; ++k)
          power = power*P;
        P = power;
      }
      double lagged_constant = 0.0;
      if (!lagged_factors.empty() && steps[t].second)
      {
        arma::mat L(K, K);
        for (size_t i = 0; i < K; ++i)
          for (size_t j = 0; j < K; ++j)
          {
            Particle pair(current[j].parameters, this->factors.get(), (const std::vector<const ProposalKernel*>*)nullptr,
                          (const std::vector<const ProposalKernel*>*)nullptr);
            pair.previous_self = &previous[i];
            L(i, j) = (partial ? share : 1.0)*pair.evaluate_likelihoods(&lagged);
          }
        double m = -arma::datum::inf;
        for (arma::uword k = 0; k < L.n_elem; ++k)
          if ((P(k) > 0.0) && (L(k) > m))
            m = L(k);
        if (std::isfinite(m))
        {
          for (arma::uword k = 0; k < L.n_elem; ++k)
            P(k) = (P(k) > 0.0) ? P(k)*std::exp(L(k) - m) : 0.0;
          lagged_constant = m;
        }
        else
          P.zeros(); // (no pair with positive probability: the likelihood is zero)
      }
      recursion.step(P, log_terms);
      recursion.add_log_constant(lagged_constant);
      if (transitions != NULL)
        transitions->push_back(P);
    }
    if (recursion.impossible() || std::isnan(recursion.get_log_likelihood()))
      return recursion.get_log_likelihood();
    if (steps[t].second)
      observed_done = observed_done + 1;
    if (partial)
      return recursion.get_log_likelihood();
    if (filtering != NULL)
      filtering->push_back(recursion.filtering());
    previous.swap(current);
  }
  return recursion.get_log_likelihood();
}

// (FS4, dev/algorithms/state-space.md FS) Fisher's identity: d/dtheta log p(y)
// = E[d/dtheta log p(x, y) | y], and the complete-data log density is a sum
// of blocks each reading x at one time (or two), so the expectation needs only
// the one- and two-time smoothing distributions:
//   sum_j gamma_1(j) d log mu(j) + sum_t sum_j gamma_t(j) d log g_t(y_t | j)
//   + sum_t sum_ij xi_t(i, j) d log P_t(i, j).
// Each block's gradient is the one the complete-data density uses (C375),
// at the same context (set_generation_context) and with the previous time's
// parameters on the transition's old side, as complete_data_gradient has them.
arma::mat ParticleFilter::finite_state_gradient(const std::string &variable, const Parameters &conditioned_on_parameters,
                                                size_t states_given, const std::string &who)
{
  FiniteStateSmoothing smoothed;
  {
    std::vector<arma::colvec> filtering;
    std::vector<arma::mat> transitions;
    smoothed.log_likelihood = this->finite_state_log_likelihood(conditioned_on_parameters, states_given, &filtering, &transitions, who);
    // (a point of zero likelihood, e.g. a gradient move's proposal outside the
    // parameters' range: its proposal is rejected whatever the gradient there;
    // zero, as a uniform prior's gradient is outside its range)
    if (!std::isfinite(smoothed.log_likelihood) || (filtering.size() != this->finite_state_steps().size()))
    {
      const arma::mat theta = conditioned_on_parameters[variable];
      return arma::mat(theta.n_rows, theta.n_cols, arma::fill::zeros);
    }
    smooth_finite_state(filtering, transitions, true, smoothed);
  }
  const std::vector<std::string> differenced = this->complete_data_differenced_blocks(variable, conditioned_on_parameters);
  if (!differenced.empty())
  {
    std::string list;
    for (size_t k = 0; k < differenced.size(); ++k)
      list += (k == 0 ? "" : (k + 1 == differenced.size() ? " and " : ", ")) + differenced[k];
    Rcpp::stop("the gradient of " + who + " in " + variable + " is not available: in its inner model, " + list + " " +
               (differenced.size() > 1 ? "have" : "has") + " no exact gradient (give a transition's matrix as numbers, an "
               "expression of the parameters or a C++ template; a measurement written in C++ with gradient = autodiff), "
               "or use moves without gradients on " + variable + ".");
  }
  const FiniteStateLayout layout = this->finite_state_layout(conditioned_on_parameters, states_given, who);
  if (std::find(layout.variables.begin(), layout.variables.end(), variable) != layout.variables.end())
    Rcpp::stop(who + ": " + variable + " takes the values 1 to K, so the likelihood has no gradient in it.");
  const HMMFactors* hmm = dynamic_cast<const HMMFactors*>(this->factors.get());
  const ProposalKernel* transition = hmm->get_transition_kernel();
  const CategoricalTransitionKernel* categorical = (layout.variables.size() == 1) ? dynamic_cast<const CategoricalTransitionKernel*>(transition) : NULL;
  // (FS9) the steps (one per observation time, or with steps between them)
  const std::vector<std::pair<size_t, bool>> steps = this->finite_state_steps();
  const size_t T = steps.size();
  const size_t K = smoothed.smoothing.n_cols;
  const arma::mat theta = conditioned_on_parameters[variable];
  arma::mat gradient(theta.n_rows, theta.n_cols, arma::fill::zeros);
  auto at_value = [&](size_t j) { return this->finite_state_at(layout, j, conditioned_on_parameters); };
  std::vector<Parameters> previous, current;
  for (size_t t = 0; t < T; ++t)
  {
    if ((t == 0) || (steps[t].first != steps[t - 1].first))
      this->set_generation_context(steps[t].first);
    current.clear();
    for (size_t j = 0; j < K; ++j)
      current.push_back(at_value(j + 1));
    std::vector<size_t> blocks, lagged_blocks;
    if (steps[t].second)
      for (size_t f : this->measurement_factors)
        (hmm->is_lagged(f) ? lagged_blocks : blocks).push_back(f);
    if (t == 0)
      blocks.insert(blocks.begin(), this->prior_factors.begin(), this->prior_factors.end());
    // (FS8) a measurement reading the previous state: its gradient at each
    // pair, weighted by the pairwise smoothing
    if ((t > 0) && !lagged_blocks.empty())
      for (size_t i = 0; i < K; ++i)
      {
        Particle before(previous[i], this->factors.get(), NULL, NULL);
        for (size_t j = 0; j < K; ++j)
        {
          const double weight = smoothed.pairwise(i, j, t - 1);
          if (!(weight > 0.0))
            continue;
          for (size_t f : lagged_blocks)
          {
            VectorIndex one(f);
            Particle pair(current[j], this->factors.get(), NULL, NULL);
            pair.previous_self = &before;
            pair.evaluate_likelihoods(&one);
            gradient = gradient + weight*pair.direct_get_gradient_of_log(variable, &one);
          }
        }
      }
    for (size_t j = 0; j < K; ++j)
    {
      const double weight = smoothed.smoothing(t, j);
      if (!(weight > 0.0))
        continue;
      for (size_t f : blocks)
      {
        VectorIndex one(f);
        Particle particle(current[j], this->factors.get(), NULL, NULL);
        particle.evaluate_likelihoods(&one);
        gradient = gradient + weight*particle.direct_get_gradient_of_log(variable, &one);
      }
    }
    if (t > 0)
    {
      const arma::mat &weights = smoothed.pairwise.slice(t - 1);
      if (this->finite_state_collapsed())
      {
        // (FS13) the step's matrix is M = P^m: sum_ij (xi/M)_ij dM_ij, with
        // dM = sum_k P^k dP P^(m-1-k), is one vector-Jacobian product of P
        // with the adjoint A = sum_k (P^k)^T (xi/M) (P^(m-1-k))^T
        if (categorical != NULL)
        {
          const arma::mat P = categorical->transition_matrix(previous[0]);
          gradient = gradient + categorical->adjoint_gradient(variable, finite_state_power_adjoint(P, this->predictions_per_update, weights),
                                                              previous[0]);
        }
        else
        {
          // (FS20) any other transition (several variables, density(…)):
          // dP_ij = P_ij d log P_ij, so the term is sum_ij A_ij P_ij d log P_ij
          // over the pairs P allows
          std::vector<Particle> before, after;
          for (size_t i = 0; i < K; ++i)
          {
            before.emplace_back(previous[i], this->factors.get(), (const std::vector<const ProposalKernel*>*)nullptr,
                                (const std::vector<const ProposalKernel*>*)nullptr);
            after.emplace_back(current[i], this->factors.get(), (const std::vector<const ProposalKernel*>*)nullptr,
                               (const std::vector<const ProposalKernel*>*)nullptr);
          }
          const arma::mat P = this->finite_state_one_step(NULL, before, after, NULL);
          const arma::mat AP = finite_state_power_adjoint(P, this->predictions_per_update, weights) % P;
          if (this->finite_state_independent)
          {
            // (FS-E1) d log P_ij does not depend on i: weighted by sum_i (A P)_ij
            const arma::rowvec column_sums = arma::sum(AP, 0);
            for (size_t j = 0; j < K; ++j)
              if ((column_sums(j) != 0.0) && (P(0, j) > 0.0))
                gradient = gradient + column_sums(j)*transition->parameter_gradient_of_log(variable, current[j], previous[0]);
          }
          else
            for (size_t i = 0; i < K; ++i)
              for (size_t j = 0; j < K; ++j)
                if ((AP(i, j) != 0.0) && (P(i, j) > 0.0))
                  gradient = gradient + AP(i, j)*transition->parameter_gradient_of_log(variable, current[j], previous[i]);
        }
      }
      else if (categorical != NULL)
        gradient = gradient + categorical->weighted_parameter_gradient_of_log(variable, weights, previous[0]);
      else if (this->finite_state_independent)
      {
        // (FS-E1) the gradient of log P(i, j) does not depend on i: weighted by sum_i xi(i, j)
        const arma::rowvec column_sums = arma::sum(weights, 0);
        for (size_t j = 0; j < K; ++j)
          if (column_sums(j) > 0.0)
            gradient = gradient + column_sums(j)*transition->parameter_gradient_of_log(variable, current[j], previous[0]);
      }
      else
        for (size_t i = 0; i < K; ++i)
          for (size_t j = 0; j < K; ++j)
            if (weights(i, j) > 0.0)
              gradient = gradient + weights(i, j)*transition->parameter_gradient_of_log(variable, current[j], previous[i]);
    }
    previous.swap(current);
  }
  return gradient;
}

// (FS7, dev/algorithms/state-space.md FS) Louis' identity:
//   d^2 log p(y) = E[d^2 log p(x, y) | y] + Cov(d log p(x, y) | y),
// d log p(x, y) = S = sum_t s_t(x_{t-1}, x_t), the score's blocks (the state's
// prior and measurements at t, reading x_t; the transition, reading x_{t-1}, x_t).
// The expectation: each block's second derivatives weighted by the smoothing
// (pairwise for the transition), as FS4 weights the gradients. The covariance:
// E[S1 S2^T] by a forward recursion of the score's first and second moments
// given x_t = j and y_1..t (the "forward smoothing" of an additive functional):
//   m_t(j) = sum_i b_t(i | j) [m_{t-1}(i) + s_t(i, j)],
//   M_t(j) = sum_i b_t(i | j) [M_{t-1}(i) + m1_{t-1}(i) s2_t(i, j)^T + s1_t(i, j) m2_{t-1}(i)^T + s1_t(i, j) s2_t(i, j)^T],
// with b_t(i | j) = alpha_{t-1}(i) P_t(i, j) / pred_t(j), the backward kernel;
// then E[S1 S2^T | y] = sum_j alpha_T(j) M_T(j) and E[S] = sum_j alpha_T(j) m_T(j).
// O(T K^2 d1 d2). The transition's blocks need categorical(matrix = P).
arma::mat ParticleFilter::finite_state_hessian(const std::string &variable1, const std::string &variable2,
                                               const Parameters &conditioned_on_parameters, size_t states_given, const std::string &who)
{
  const arma::mat theta1 = conditioned_on_parameters[variable1], theta2 = conditioned_on_parameters[variable2];
  const arma::uword d1 = theta1.n_elem, d2 = theta2.n_elem;
  std::vector<arma::colvec> filtering;
  std::vector<arma::mat> transitions;
  const double log_likelihood = this->finite_state_log_likelihood(conditioned_on_parameters, states_given, &filtering, &transitions, who);
  if (!std::isfinite(log_likelihood) || (filtering.size() != this->finite_state_steps().size()))
    return arma::mat(d1, d2, arma::fill::zeros); // (zero likelihood here: as the gradient, FS4)
  FiniteStateSmoothing smoothed;
  smooth_finite_state(filtering, transitions, true, smoothed);
  for (const std::string &v : {variable1, variable2})
  {
    const std::vector<std::string> differenced = this->complete_data_differenced_blocks(v, conditioned_on_parameters);
    if (!differenced.empty())
      Rcpp::stop("the second derivatives of " + who + " in " + v + " are not available: in its inner model, " + differenced[0] +
                 " has no exact gradient.");
  }
  const FiniteStateLayout layout = this->finite_state_layout(conditioned_on_parameters, states_given, who);
  for (const std::string &v : layout.variables)
    if ((variable1 == v) || (variable2 == v))
      Rcpp::stop(who + ": " + v + " takes the values 1 to K, so the likelihood has no derivatives in it.");
  const HMMFactors* hmm = dynamic_cast<const HMMFactors*>(this->factors.get());
  const std::string requirement = "the second derivatives of " + who + " need the transition written as categorical(matrix = P) (one "
                                  "per variable for several), with P as numbers, an expression of the parameters or a C++ template on "
                                  "the number type; or, for one variable, as density(…, second_gradient = autodiff).";
  const CategoricalTransitionKernel* categorical = NULL;
  // (FS14) several variables: each variable's categorical(matrix = P_v), in the layout's order
  std::vector<const CategoricalTransitionKernel*> parts;
  // (FS15) a transition written as model statements (one density for every
  // variable of the state), with its generated second derivatives
  const CustomNoParamsProposalKernel* custom = dynamic_cast<const CustomNoParamsProposalKernel*>(hmm->get_transition_kernel());
  if ((custom != NULL) && custom->has_parameter_hessian())
  {
  }
  else if (layout.variables.size() == 1)
  {
    custom = NULL;
    categorical = dynamic_cast<const CategoricalTransitionKernel*>(hmm->get_transition_kernel());
    if ((categorical == NULL) || !categorical->has_parameter_hessian())
      Rcpp::stop(requirement);
  }
  else
  {
    custom = NULL;
    const CompositeProposalKernel* composite = dynamic_cast<const CompositeProposalKernel*>(hmm->get_transition_kernel());
    if (composite == NULL)
      Rcpp::stop(requirement);
    for (size_t k = 0; k < composite->number_of_kernels(); ++k)
    {
      const CategoricalTransitionKernel* part = dynamic_cast<const CategoricalTransitionKernel*>(composite->get_kernel(k));
      if ((part == NULL) || !part->has_parameter_hessian())
        Rcpp::stop(requirement);
      parts.push_back(part);
    }
  }
  // (FS19, FS20) one step of P^m per observation (measurements reading the
  // previous state with m predictions per update), for any of the kinds above
  const bool collapsed = this->finite_state_collapsed();
  // a joint value (0-based) as each variable's value (0-based)
  auto values_of = [&](size_t joint) {
    std::vector<size_t> values(layout.variables.size());
    for (size_t v = 0; v < layout.variables.size(); ++v)
    {
      values[v] = joint % layout.sizes[v];
      joint = joint/layout.sizes[v];
    }
    return values;
  };
  // (FS9) the steps (one per observation time, or with steps between them)
  const std::vector<std::pair<size_t, bool>> steps = this->finite_state_steps();
  const size_t T = steps.size();
  const size_t K = smoothed.smoothing.n_cols;
  auto at_value = [&](size_t j) { return this->finite_state_at(layout, j, conditioned_on_parameters); };
  arma::mat expected(d1, d2, arma::fill::zeros);
  std::vector<arma::colvec> m1(K), m2(K), next_m1(K), next_m2(K);
  std::vector<arma::mat> M(K), next_M(K);
  std::vector<Parameters> previous, current;
  for (size_t t = 0; t < T; ++t)
  {
    if ((t == 0) || (steps[t].first != steps[t - 1].first))
      this->set_generation_context(steps[t].first);
    current.clear();
    for (size_t j = 0; j < K; ++j)
      current.push_back(at_value(j + 1));
    std::vector<size_t> blocks, lagged_blocks;
    if (steps[t].second)
      for (size_t f : this->measurement_factors)
        (hmm->is_lagged(f) ? lagged_blocks : blocks).push_back(f);
    if (t == 0)
      blocks.insert(blocks.begin(), this->prior_factors.begin(), this->prior_factors.end());
    // (FS8) the blocks reading x_{t-1} and x_t (measurements reading the
    // previous state): their scores per pair, and second derivatives weighted
    // by the pairwise smoothing
    std::vector<arma::colvec> l1(K*K, arma::colvec(d1, arma::fill::zeros)), l2(K*K, arma::colvec(d2, arma::fill::zeros));
    if ((t > 0) && !lagged_blocks.empty())
      for (size_t i = 0; i < K; ++i)
      {
        Particle before(previous[i], this->factors.get(), NULL, NULL);
        for (size_t j = 0; j < K; ++j)
          for (size_t f : lagged_blocks)
          {
            VectorIndex one(f);
            Particle pair(current[j], this->factors.get(), NULL, NULL);
            pair.previous_self = &before;
            pair.evaluate_likelihoods(&one);
            const arma::uword k = i + j*K;
            l1[k] += arma::vectorise(pair.direct_get_gradient_of_log(variable1, &one));
            l2[k] += (variable2 == variable1) ? arma::vectorise(pair.direct_get_gradient_of_log(variable1, &one))
                                              : arma::vectorise(pair.direct_get_gradient_of_log(variable2, &one));
            const double weight = smoothed.pairwise(i, j, t - 1);
            if (weight > 0.0)
            {
              LikelihoodEstimatorOutput* output = NULL;
              if (const HMMFactorVariables* hmm_variables = dynamic_cast<const HMMFactorVariables*>(pair.factor_variables.get()))
                output = hmm_variables->get_output(f);
              if (output == NULL)
                Rcpp::stop("internal: " + who + "'s blocks have no output for factor " + std::to_string(f + 1) + ".");
              expected += weight*output->get_second_gradient_of_log(variable1, variable2, hmm->with_previous(current[j], previous[i]));
            }
          }
      }
    // the blocks reading x_t alone: their scores e1, e2 at each value, and
    // their second derivatives weighted by the smoothing
    std::vector<arma::colvec> e1(K, arma::colvec(d1, arma::fill::zeros)), e2(K, arma::colvec(d2, arma::fill::zeros));
    for (size_t j = 0; j < K; ++j)
    {
      for (size_t f : blocks)
      {
        VectorIndex one(f);
        Particle particle(current[j], this->factors.get(), NULL, NULL);
        particle.evaluate_likelihoods(&one);
        e1[j] += arma::vectorise(particle.direct_get_gradient_of_log(variable1, &one));
        e2[j] += (variable2 == variable1) ? arma::vectorise(particle.direct_get_gradient_of_log(variable1, &one))
                                          : arma::vectorise(particle.direct_get_gradient_of_log(variable2, &one));
        const double weight = smoothed.smoothing(t, j);
        if (weight > 0.0)
        {
          LikelihoodEstimatorOutput* output = NULL;
          if (const HMMFactorVariables* hmm_variables = dynamic_cast<const HMMFactorVariables*>(particle.factor_variables.get()))
            output = hmm_variables->get_output(f);
          else if (const VectorFactorVariables* vector_variables = dynamic_cast<const VectorFactorVariables*>(particle.factor_variables.get()))
            output = vector_variables->get_output(f);
          if (output == NULL)
            Rcpp::stop("internal: " + who + "'s blocks have no output for factor " + std::to_string(f + 1) + ".");
          expected += weight*output->get_second_gradient_of_log(variable1, variable2, current[j]);
        }
      }
    }
    if (t == 0)
    {
      for (size_t j = 0; j < K; ++j)
      {
        m1[j] = e1[j];
        m2[j] = e2[j];
        M[j] = e1[j]*e2[j].t();
      }
    }
    else
    {
      const arma::mat &P = transitions[t];
      // the transition's blocks: second derivatives weighted by the pairwise smoothing; scores per pair
      const arma::mat &xi = smoothed.pairwise.slice(t - 1);
      // one transition's pair scores g1, g2 (d log P(i, j), pair i + j K) and
      // add_hessian(W): its second derivatives sum_ij W(i, j) d2 log P(i, j)
      // added to expected, by the transition's kind
      std::vector<arma::colvec> g1, g2;
      std::function<void(const arma::mat &)> add_hessian;
      if (categorical != NULL)
      {
        g1 = categorical->parameter_gradients_of_log(variable1, previous[0]);
        g2 = (variable2 == variable1) ? g1 : categorical->parameter_gradients_of_log(variable2, previous[0]);
        add_hessian = [&](const arma::mat &W) {
          expected += categorical->weighted_parameter_hessian_of_log(variable1, variable2, W, previous[0]);
        };
      }
      else if (custom != NULL)
      {
        // (FS15) the generated transition density, pair by pair
        g1.assign(K*K, arma::colvec(d1, arma::fill::zeros));
        g2.assign(K*K, arma::colvec(d2, arma::fill::zeros));
        for (size_t J = 0; J < K; ++J)
          for (size_t I = 0; I < K; ++I)
          {
            g1[I + J*K] = arma::vectorise(custom->parameter_gradient_of_log(variable1, current[J], previous[I]));
            g2[I + J*K] = (variable2 == variable1) ? g1[I + J*K]
                                                   : arma::vectorise(custom->parameter_gradient_of_log(variable2, current[J], previous[I]));
          }
        add_hessian = [&](const arma::mat &W) {
          for (size_t J = 0; J < K; ++J)
            for (size_t I = 0; I < K; ++I)
              if (W(I, J) != 0.0)
                expected += W(I, J)*custom->parameter_hessian_of_log(variable1, variable2, current[J], previous[I]);
        };
      }
      else
      {
        // (FS14) log K(J | I) = sum_v log P_v(I_v, J_v), each P_v read at the
        // new values of the variables it is given (the composite's rule; it
        // reads no other state): the pair's score the sum of the variables';
        // at each joint value J, each variable's pairs weighted by W summed
        // over the joint pairs
        g1.assign(K*K, arma::colvec(d1, arma::fill::zeros));
        g2.assign(K*K, arma::colvec(d2, arma::fill::zeros));
        for (size_t J = 0; J < K; ++J)
        {
          const std::vector<size_t> jv = values_of(J);
          for (size_t v = 0; v < parts.size(); ++v)
          {
            const size_t Kv = layout.sizes[v];
            const std::vector<arma::colvec> p1 = parts[v]->parameter_gradients_of_log(variable1, current[J]);
            const std::vector<arma::colvec> p2 = (variable2 == variable1) ? p1 : parts[v]->parameter_gradients_of_log(variable2, current[J]);
            for (size_t I = 0; I < K; ++I)
            {
              const size_t pair = values_of(I)[v] + jv[v]*Kv;
              g1[I + J*K] += p1[pair];
              g2[I + J*K] += p2[pair];
            }
          }
        }
        add_hessian = [&](const arma::mat &W) {
          for (size_t J = 0; J < K; ++J)
          {
            const std::vector<size_t> jv = values_of(J);
            for (size_t v = 0; v < parts.size(); ++v)
            {
              const size_t Kv = layout.sizes[v];
              arma::mat Wv(Kv, Kv, arma::fill::zeros);
              for (size_t I = 0; I < K; ++I)
                Wv(values_of(I)[v], jv[v]) += W(I, J);
              expected += parts[v]->weighted_parameter_hessian_of_log(variable1, variable2, Wv, current[J]);
            }
          }
        };
      }
      std::vector<arma::colvec> tau1, tau2;
      if (!collapsed)
      {
        add_hessian(xi);
        tau1.swap(g1);
        tau2.swap(g2);
      }
      else
      {
        // (FS19, FS20) the step's matrix is M = P^m: d M / d theta_a = sum_k
        // P^k dP_a P^(m-1-k), with dP_a(i, j) = P(i, j) g_a(i, j); the pair's
        // score dM_a(i, j)/M(i, j); its second derivatives weighted by xi are
        // sum_ij (xi/M)_ij d2M_ab(i, j) - sum_ij xi_ij tau1_ij tau2_ij', where
        // d2M_ab has P's own second derivatives d2P_ab = P (d2 log P + g_a g_b')
        // at one position (weighted by the gradient's adjoint A, as A P) and
        // dP_a, dP_b at two different positions
        const size_t m = this->predictions_per_update;
        arma::mat Pb;
        if (categorical != NULL)
          Pb = categorical->transition_matrix(previous[0]);
        else
        {
          std::vector<Particle> before, after;
          for (size_t i = 0; i < K; ++i)
          {
            before.emplace_back(previous[i], this->factors.get(), (const std::vector<const ProposalKernel*>*)nullptr,
                                (const std::vector<const ProposalKernel*>*)nullptr);
            after.emplace_back(current[i], this->factors.get(), (const std::vector<const ProposalKernel*>*)nullptr,
                               (const std::vector<const ProposalKernel*>*)nullptr);
          }
          Pb = this->finite_state_one_step(NULL, before, after, NULL);
        }
        std::vector<arma::mat> powers(m + 1);
        powers[0] = arma::eye<arma::mat>(K, K);
        for (size_t k = 1; k <= m; ++k)
          powers[k] = powers[k - 1]*Pb;
        const arma::mat &Mm = powers[m];
        // (a pair P does not allow has no score, and no part in dP)
        auto derivatives = [&](const std::vector<arma::colvec> &g, size_t d) {
          std::vector<arma::mat> dP(d, arma::mat(K, K, arma::fill::zeros));
          for (arma::uword k = 0; k < K*K; ++k)
            if (Pb(k) > 0.0)
              for (size_t a = 0; a < d; ++a)
                dP[a](k) = Pb(k)*g[k](a);
          return dP;
        };
        const std::vector<arma::mat> dP1 = derivatives(g1, d1), dP2 = derivatives(g2, d2);
        auto power_derivative = [&](const arma::mat &dP) {
          arma::mat out(K, K, arma::fill::zeros);
          for (size_t k = 0; k < m; ++k)
            out += powers[k]*dP*powers[m - 1 - k];
          return out;
        };
        std::vector<arma::mat> dM1(d1), dM2(d2);
        for (size_t a = 0; a < d1; ++a)
          dM1[a] = power_derivative(dP1[a]);
        for (size_t b = 0; b < d2; ++b)
          dM2[b] = power_derivative(dP2[b]);
        tau1.assign(K*K, arma::colvec(d1, arma::fill::zeros));
        tau2.assign(K*K, arma::colvec(d2, arma::fill::zeros));
        arma::mat ratio(K, K, arma::fill::zeros);
        for (arma::uword k = 0; k < K*K; ++k)
        {
          if (!(Mm(k) > 0.0))
            continue;
          for (size_t a = 0; a < d1; ++a)
            tau1[k](a) = dM1[a](k)/Mm(k);
          for (size_t b = 0; b < d2; ++b)
            tau2[k](b) = dM2[b](k)/Mm(k);
          ratio(k) = xi(k)/Mm(k);
        }
        arma::mat AP = finite_state_power_adjoint(Pb, m, xi) % Pb;
        for (arma::uword k = 0; k < K*K; ++k)
          if (!(Pb(k) > 0.0))
            AP(k) = 0.0;
        add_hessian(AP);
        for (arma::uword k = 0; k < K*K; ++k)
          if (AP(k) != 0.0)
            expected += AP(k)*g1[k]*g2[k].t();
        for (size_t p = 0; p < m; ++p)
          for (size_t q = p + 1; q < m; ++q)
            for (size_t a = 0; a < d1; ++a)
              for (size_t b = 0; b < d2; ++b)
                expected(a, b) += arma::accu(ratio % (powers[p]*dP1[a]*powers[q - p - 1]*dP2[b]*powers[m - 1 - q] +
                                                      powers[p]*dP2[b]*powers[q - p - 1]*dP1[a]*powers[m - 1 - q]));
        for (arma::uword k = 0; k < K*K; ++k)
          if (xi(k) > 0.0)
            expected -= xi(k)*tau1[k]*tau2[k].t();
      }
      const arma::colvec predicted = P.t()*filtering[t - 1];
      for (size_t j = 0; j < K; ++j)
      {
        next_m1[j].zeros(d1);
        next_m2[j].zeros(d2);
        next_M[j].zeros(d1, d2);
        if (!(predicted(j) > 0.0))
          continue;
        for (size_t i = 0; i < K; ++i)
        {
          const double b = filtering[t - 1](i)*P(i, j)/predicted(j);
          if (!(b > 0.0))
            continue;
          const arma::uword k = i + j*K; // (column-major, as P(i, j))
          const arma::colvec s1 = tau1[k] + e1[j] + l1[k], s2 = tau2[k] + e2[j] + l2[k];
          next_m1[j] += b*(m1[i] + s1);
          next_m2[j] += b*(m2[i] + s2);
          next_M[j] += b*(M[i] + m1[i]*s2.t() + s1*m2[i].t() + s1*s2.t());
        }
      }
      m1.swap(next_m1);
      m2.swap(next_m2);
      M.swap(next_M);
    }
    previous.swap(current);
  }
  arma::colvec score1(d1, arma::fill::zeros), score2(d2, arma::fill::zeros);
  arma::mat second(d1, d2, arma::fill::zeros);
  for (size_t j = 0; j < K; ++j)
  {
    const double a = filtering[T - 1](j);
    if (!(a > 0.0))
      continue;
    score1 += a*m1[j];
    score2 += a*m2[j];
    second += a*M[j];
  }
  return expected + second - score1*score2.t();
}

// (FS3) the forward pass keeping everything, then the smoothing (from the
// filtering distributions and transitions) and the Viterbi path (from the log
// terms and transitions)
void ParticleFilter::finite_state_smooth(const Parameters &conditioned_on_parameters, size_t states_given, bool pairwise,
                                         FiniteStateSmoothing &out, const std::string &who)
{
  std::vector<arma::colvec> filtering, log_terms;
  std::vector<arma::mat> transitions;
  out.log_likelihood = this->finite_state_log_likelihood(conditioned_on_parameters, states_given, &filtering, &transitions, who, &log_terms);
  const std::vector<size_t> observed = this->finite_state_observed_steps();
  const size_t steps = this->finite_state_steps().size();
  if (!std::isfinite(out.log_likelihood) || (filtering.size() != steps))
    Rcpp::stop(who + ": no path of the state has positive probability at these parameters (the likelihood is " +
               std::to_string(out.log_likelihood) + ").");
  // (FS12) with steps between the observations, the pairwise distributions
  // of consecutive observation times a, b sum over the states between them:
  // with no measurement there, p(x_a = i, x_b = j | y) = alpha_a(i) M(i, j)
  // gamma_b(j) / (alpha_a^T M)(j), M the product of the steps' matrices from a to b
  const bool steps_between = (steps != observed.size());
  smooth_finite_state(filtering, transitions, pairwise && !steps_between, out);
  if (pairwise && steps_between)
  {
    const size_t K = out.smoothing.n_cols;
    out.pairwise.zeros(K, K, observed.size() - 1);
    for (size_t o = 0; o + 1 < observed.size(); ++o)
    {
      const size_t a = observed[o], b = observed[o + 1];
      arma::mat M = transitions[a + 1];
      for (size_t s = a + 2; s <= b; ++s)
        M = M*transitions[s];
      const arma::colvec predicted = M.t()*filtering[a];
      arma::colvec ratio(K, arma::fill::zeros);
      for (size_t j = 0; j < K; ++j)
        if (predicted(j) > 0.0)
          ratio(j) = out.smoothing(b, j)/predicted(j);
      out.pairwise.slice(o) = arma::diagmat(filtering[a])*M*arma::diagmat(ratio);
    }
  }
  out.viterbi = viterbi_finite_state(log_terms, transitions);
  if (steps != observed.size())
  {
    // the observation times' rows (Viterbi: the observation times' values on
    // the most probable path over every step)
    const arma::uvec rows = arma::conv_to<arma::uvec>::from(observed);
    out.filtering = arma::mat(out.filtering.rows(rows));
    out.smoothing = arma::mat(out.smoothing.rows(rows));
    out.viterbi = arma::colvec(out.viterbi.elem(rows));
  }
  // (FS11) several variables: the Viterbi path in each one's values
  const FiniteStateLayout layout = this->finite_state_layout(conditioned_on_parameters, states_given, who);
  size_t columns = 0;
  for (size_t length : layout.lengths)
    columns += length;
  if (columns > 1)
  {
    // (FS16) one column per variable, or per element of a row (named x[d])
    const std::map<std::string, arma::mat> decoded = this->finite_state_decode(layout, out.viterbi);
    out.viterbi_values.set_size(out.viterbi.n_elem, columns);
    size_t c = 0;
    for (size_t v = 0; v < layout.variables.size(); ++v)
      for (size_t d = 0; d < layout.lengths[v]; ++d)
      {
        out.viterbi_values.col(c) = decoded.at(layout.variables[v]).col(d);
        out.variables.push_back((layout.lengths[v] == 1) ? layout.variables[v] : layout.variables[v] + "[" + std::to_string(d + 1) + "]");
        c = c + 1;
      }
  }
}

// (FS2) forward filtering, backward sampling: the forward pass keeping each
// time's filtering distribution and transition matrix, then the path drawn
// backwards (backward_sample_finite_state)
arma::colvec ParticleFilter::finite_state_draw_path(RandomNumberGenerator &rng, const Parameters &conditioned_on_parameters,
                                                    size_t states_given, const std::string &who)
{
  std::vector<arma::colvec> filtering;
  std::vector<arma::mat> transitions;
  const double log_likelihood = this->finite_state_log_likelihood(conditioned_on_parameters, states_given, &filtering, &transitions, who);
  const std::vector<size_t> observed = this->finite_state_observed_steps();
  if (!std::isfinite(log_likelihood) || (filtering.size() != this->finite_state_steps().size()))
    Rcpp::stop(who + ": no path of the state has positive probability at these parameters (the likelihood is " +
               std::to_string(log_likelihood) + "), so none can be drawn.");
  const arma::colvec path = backward_sample_finite_state(rng, filtering, transitions);
  // (FS9) the observation times' values of a path over every step
  if (path.n_elem == observed.size())
    return path;
  return arma::colvec(path.elem(arma::conv_to<arma::uvec>::from(observed)));
}

// (C375) which blocks of the complete-data density lack an exact gradient in
// the variable (named for messages)
std::vector<std::string> ParticleFilter::complete_data_differenced_blocks(const std::string &variable,
                                                                          const Parameters &conditioned_on_parameters)
{
  if (this->initialised == false)
  {
    this->setup(conditioned_on_parameters);
    this->initialised = true;
  }
  const HMMFactors* hmm = dynamic_cast<const HMMFactors*>(this->factors.get());
  std::vector<std::string> blocks;
  for (size_t f : this->prior_factors)
    if (!hmm->get_likelihood_estimator(f)->gradient_available(variable))
      blocks.push_back("the state's prior (factor " + std::to_string(f + 1) + " of the inner model)");
  for (size_t f : this->measurement_factors)
    if (!hmm->get_likelihood_estimator(f)->gradient_available(variable))
      blocks.push_back("a measurement (factor " + std::to_string(f + 1) + " of the inner model)");
  if ((hmm->get_transition_kernel() != NULL) && !hmm->get_transition_kernel()->has_parameter_gradient(variable))
    blocks.push_back("the transition");
  return blocks;
}

// (C375) d/dtheta log p_theta(x, y) = d/dtheta log mu_theta(x_0)
// + sum_t d/dtheta log f_theta(x_t | x_{t-1}) + sum_t d/dtheta log g_theta(y_t | x_t),
// each term exact where its block can give it, else central differences of
// that block alone (h = cbrt(eps) max(1, |theta_k|), as gradient = autodiff's
// helper), at each time with the time's data and time variables
arma::mat ParticleFilter::complete_data_gradient(const std::string &variable, const Parameters &conditioned_on_parameters,
                                                 const std::vector<Parameters> &states)
{
  if (states.size() != this->number_of_times())
    Rcpp::stop("The path of the state-space model has " + std::to_string(states.size()) + " times, the model " +
               std::to_string(this->number_of_times()) + ".");
  if (this->initialised == false)
  {
    this->setup(conditioned_on_parameters);
    this->initialised = true;
  }
  if (!this->has_backward_density())
    Rcpp::stop("The complete-data density of a state-space model needs the density of its transition model (evaluate_log_transition_model, or a built-in transition).");
  const HMMFactors* hmm = dynamic_cast<const HMMFactors*>(this->factors.get());
  const ProposalKernel* transition = hmm->get_transition_kernel();
  const arma::mat theta = conditioned_on_parameters[variable];
  arma::mat gradient(theta.n_rows, theta.n_cols, arma::fill::zeros);
  const double step = std::cbrt(std::numeric_limits<double>::epsilon());
  // central differences of one block, given its value at a value of theta
  auto difference = [&](const std::function<double(const arma::mat&)> &value_at) {
    arma::mat moved = theta;
    for (arma::uword k = 0; k < theta.n_elem; ++k)
    {
      const double h = step*std::max(1.0, std::abs(theta(k)));
      const double up = theta(k) + h, down = theta(k) - h;
      moved(k) = up;
      const double f_up = value_at(moved);
      moved(k) = down;
      const double f_down = value_at(moved);
      moved(k) = theta(k);
      gradient(k) = gradient(k) + (f_up - f_down)/(up - down);
    }
  };
  // the state at time u with theta set to a value (theta is merged in as a
  // fixed variable, so it is set before the merge)
  auto with_theta = [&](size_t u, const arma::mat &value) {
    Parameters conditioned = conditioned_on_parameters.deep_copy();
    conditioned.overwrite_variable(variable, value);
    Parameters moved = states[u];
    moved.merge_with_fixed(conditioned, this->sequencer.schedule_parameters);
    return moved;
  };
  Parameters previous_at;
  const bool lagged = hmm->has_lagged(); // (C406)
  for (size_t t = 0; t < states.size(); ++t)
  {
    this->set_generation_context(t);
    Parameters at = states[t];
    at.merge_with_fixed(conditioned_on_parameters, this->sequencer.schedule_parameters);
    // (C406) the previous state, for measurements reading it
    std::unique_ptr<Particle> previous_particle;
    if (lagged && (t > 0))
      previous_particle.reset(new Particle(previous_at, this->factors.get(), NULL, NULL));
    std::vector<size_t> factors = this->measurement_factors;
    if (t == 0)
      factors.insert(factors.begin(), this->prior_factors.begin(), this->prior_factors.end());
    for (size_t f : factors)
    {
      VectorIndex one(f);
      if (hmm->get_likelihood_estimator(f)->gradient_available(variable))
      {
        Particle current(at, this->factors.get(), NULL, NULL);
        current.previous_self = previous_particle.get();
        current.evaluate_likelihoods(&one);
        gradient = gradient + current.direct_get_gradient_of_log(variable, &one);
      }
      else
        difference([&](const arma::mat &value) {
          Particle moved(with_theta(t, value), this->factors.get(), NULL, NULL);
          std::unique_ptr<Particle> moved_previous;
          if (lagged && (t > 0))
          {
            moved_previous.reset(new Particle(with_theta(t - 1, value), this->factors.get(), NULL, NULL));
            moved.previous_self = moved_previous.get();
          }
          return moved.evaluate_likelihoods(&one);
        });
    }
    if (t > 0)
    {
      if (transition->has_parameter_gradient(variable))
        gradient = gradient + transition->parameter_gradient_of_log(variable, at, previous_at);
      else
        difference([&](const arma::mat &value) {
          Particle moved(with_theta(t, value), this->factors.get(), NULL, NULL);
          Particle moved_previous(with_theta(t - 1, value), this->factors.get(), NULL, NULL);
          return transition->evaluate_kernel(moved, moved_previous);
        });
    }
    previous_at = std::move(at);
  }
  return gradient;
}

std::vector<std::string> ParticleFilter::state_variables(const Parameters &conditioned_on_parameters) const
{
  const ParameterParticleSimulator* simulator = dynamic_cast<const ParameterParticleSimulator*>(this->particle_simulator.get());
  if (simulator == NULL)
    Rcpp::stop("The state of the state-space model could not be found.");
  RandomNumberGenerator local;
  local.seed(1);
  Parameters draw = simulator->simulate_parameters(local, conditioned_on_parameters);
  std::vector<std::string> names;
  for (auto i = draw.vector_begin(); i != draw.vector_end(); ++i)
    if (conditioned_on_parameters.find_vector(i->first) == NULL)
      names.push_back(i->first);
  return names;
}

void ParticleFilter::stored_run_terms(const Parameters &at, const SMCOutput &run,
                                      std::vector<arma::colvec> &state, std::vector<arma::mat> &transition)
{
  const size_t T = run.number_of_stored_generations();
  if (this->initialised == false)
  {
    this->setup(at);
    this->initialised = true;
  }
  if (!this->has_backward_density())
    Rcpp::stop("Averaging over the paths of a state-space model needs the density of its transition model.");
  const HMMFactors* hmm = dynamic_cast<const HMMFactors*>(this->factors.get());
  VectorIndex priors(this->prior_factors);
  // (C406) the measurements reading the previous state belong to the terms
  // linking two times, not to the state's
  std::vector<size_t> own;
  for (size_t f : this->measurement_factors)
    if (!hmm->is_lagged(f))
      own.push_back(f);
  VectorIndex measurements(own);
  state.assign(T, arma::colvec());
  transition.assign((T > 0) ? T - 1 : 0, arma::mat());
  std::vector<Particle> previous, current;
  for (size_t t = 0; t < T; ++t)
  {
    this->set_generation_context(t);
    const size_t M = run.stored_log_weights(t).n_elem;
    state[t].set_size(M);
    current.clear();
    current.reserve(M);
    for (size_t i = 0; i < M; ++i)
    {
      Parameters point = run.stored_point(t, i);
      point.merge_with_fixed(at, this->sequencer.schedule_parameters);
      current.emplace_back(point, this->factors.get(), (const std::vector<const ProposalKernel*>*)NULL,
                           (const std::vector<const ProposalKernel*>*)NULL);
      double value = current.back().evaluate_likelihoods(&measurements);
      if (t == 0)
        value = value + current.back().evaluate_likelihoods(&priors);
      state[t](i) = value;
    }
    if (t > 0)
    {
      arma::mat &f = transition[t - 1];
      f.set_size(previous.size(), M);
      for (size_t i = 0; i < previous.size(); ++i)
        for (size_t j = 0; j < M; ++j)
          f(i, j) = this->log_backward_density(current[j], previous[i]);
    }
    std::swap(previous, current);
  }
}

void ParticleFilter::set_series(const std::vector<std::string> &series)
{
  HMMFactors* hmm = dynamic_cast<HMMFactors*>(this->factors.get());
  if (hmm == NULL)
    Rcpp::stop("internal: set_series on a filter without a state-space model's factors.");
  hmm->set_series(series);
}

void ParticleFilter::set_whole(const std::vector<std::string> &whole)
{
  HMMFactors* hmm = dynamic_cast<HMMFactors*>(this->factors.get());
  if (hmm == NULL)
    Rcpp::stop("internal: set_whole on a filter without a state-space model's factors.");
  hmm->set_whole(whole);
}

void ParticleFilter::add_transform(DataTransform* transform)
{
  HMMFactors* hmm = dynamic_cast<HMMFactors*>(this->factors.get());
  if (hmm == NULL)
  {
    delete transform;
    Rcpp::stop("internal: add_transform on a filter without a state-space model's factors.");
  }
  hmm->add_transform(transform);
}

// --- (TW1) the auxiliary particle filter's look-ahead -------------------------

void ParticleFilter::set_lookahead(LikelihoodEstimator* lookahead_in)
{
  std::unique_ptr<LikelihoodEstimator> owned(lookahead_in);
  if (this->sorted_resampling())
    Rcpp::stop("lookahead: not available with " + this->sorted_resampling_name() + ", which needs the bootstrap filter.");
  if (this->follows_caller_target)
    Rcpp::stop("lookahead: not available in a filter whose caller's sequence takes in its observations one at a time (SMC^2).");
  if (!this->reference.empty())
    Rcpp::stop("lookahead: not available in a run conditional on a path.");
  if (this->lookahead_predictive_mean)
    Rcpp::stop("lookahead is given twice.");
  if (this->bridges > 1)
    Rcpp::stop("lookahead: not available with bridges (it looks to the next observation, not to the next bridge step).");
  if (!this->exact_observed.empty())
    Rcpp::stop("lookahead: not available with an sde that observes variables exactly ([y, u] ~ sde(…)); twisting = controlled(…) is.");
  this->lookahead = std::move(owned);
  this->lookahead_output.reset();
  this->lookahead_data.reset();
  this->lookahead_previous.reset();
}

void ParticleFilter::refuse_with_lookahead(const std::string &what) const
{
  if (this->has_lookahead())
    Rcpp::stop("lookahead (the auxiliary particle filter) is not available with " + what + ".");
  if (this->bridges > 1)
    Rcpp::stop("bridges = " + std::to_string(this->bridges) + " is not available with " + what + ".");
}

// (SD2) bridges = B: B filter steps per observation interval (each one
// weighted, resampled and stored), the measurements only at the observation
// times
void ParticleFilter::set_bridges(size_t bridges_in)
{
  if (bridges_in < 1)
    Rcpp::stop("bridges is at least 1.");
  if (bridges_in == 1)
    return;
  if (this->has_lookahead())
    Rcpp::stop("bridges: not available with a look-ahead (it looks to the next observation, not to the next bridge step); "
               "twisting = controlled(…) gives one for every step.");
  if (this->sorted_resampling())
    Rcpp::stop("bridges: not available with " + this->sorted_resampling_name() + ".");
  if (this->follows_caller_target)
    Rcpp::stop("bridges: not available in a filter whose caller's sequence takes in its observations one at a time (SMC^2).");
  if (!this->reference.empty())
    Rcpp::stop("bridges: not available in a run conditional on a path.");
  if (this->policy != nullptr)
    Rcpp::stop("bridges are set before twisting (internal error).");
  this->bridges = bridges_in;
}

// Generation t (the current one, just weighted by the measurements at t):
// add log H_t at each particle (none at the last time, where H_T = 1), and
// subtract log H_{t-1} at its ancestor, kept from the previous step. The
// look-ahead reads the data of time t + 1. Sequential: H is evaluated after
// the (possibly parallel) weights.
void ParticleFilter::add_lookahead(SMCOutput* current_state, arma::colvec &incremental)
{
  Particles &current = current_state->back();
  const size_t N = current.size();
  const bool first_step = (current_state->number_of_smc_iterations()==1);
  arma::colvec here(N, arma::fill::zeros);
  if (this->current_index < this->last_index)
  {
    const HMMFactors* hmm = dynamic_cast<const HMMFactors*>(this->factors.get());
    if (hmm == NULL)
      Rcpp::stop("lookahead: the filter's factors are not those of a state-space model.");
    if (this->policy != nullptr)
    {
      // (TW3) H_t(x_t) = K_{t+1}(psi_{t+1})(x_t), from the transition model's
      // Gaussian moments at x_t
      const size_t k = this->fine_step(); // (SD2: one policy step per generation)
      const ProposalKernel* transition = hmm->get_transition_kernel();
      std::vector<std::string> variables;
      arma::colvec m;
      arma::mat S;
      // (SD3b) the next step lands on an exact observation: H_k is the data's
      // density under the step, L_k(x_k) = N(y_{k+1}; m_y, S_yy), times the
      // integral of psi_{k+1} at the data over the conditioned step (so the
      // data's density counts at generation k, where the twisted model has
      // it, and every weight is a function of its own generation)
      if (!this->exact_observed.empty() && this->generation_is_observed(k + 1))
      {
        const Data values = this->observed_values_at(this->first_index + (k + 1)/this->bridges);
        const SDEKernel* sde = this->exact_model_kernel();
        arma::uvec fixed, free;
        arma::colvec y;
        double log_marginal;
        for (size_t i = 0; i < N; ++i)
        {
          sde->conditioned_step(current[i]->back().parameters, values, fixed, free, y, m, S, log_marginal);
          here(i) = log_marginal + this->policy->log_integral_given(k + 1, fixed, free, y, m, S);
        }
      }
      else
      for (size_t i = 0; i < N; ++i)
      {
        // (FN1b) the moments in the step's coordinates, those of the policy
        if (!transition->coordinate_moments(current[i]->back(), variables, m, S))
          Rcpp::stop("twisting needs a Gaussian transition model (linear_gaussian, nonlinear_gaussian, or an sde with scheme = lie_trotter() or euler_maruyama(); without a transform).");
        here(i) = this->policy->log_integral(k + 1, m, S);
      }
    }
    else if (this->lookahead_predictive_mean)
    {
      // (TW2) the measurements at time t + 1, at each particle's predicted
      // mean; the factors' data are set back to time t afterwards
      std::vector<size_t> own;
      for (size_t f : this->measurement_factors)
        if (!hmm->is_lagged(f))
          own.push_back(f);
      VectorIndex measurements(own);
      this->factors->set_data(this->current_index + 1, this->last_index);
      for (size_t i = 0; i < N; ++i)
        here(i) = this->predictive_mean_lookahead(current[i]->back(), &measurements);
      this->factors->set_data(this->current_index, this->last_index);
    }
    else
    {
      this->lookahead_data = std::make_shared<Data>(hmm->data_at(this->current_index + 1, this->last_index));
      this->lookahead->change_data(this->lookahead_data);
      for (size_t i = 0; i < N; ++i)
      {
        const Parameters &at = current[i]->back().parameters;
        if (this->lookahead_output == nullptr)
          this->lookahead_output.reset(this->lookahead->initialise(at));
        here(i) = this->lookahead_output->evaluate(at);
      }
    }
  }
  if (!first_step)
  {
    const Particles &previous = *(current_state->end()-2);
    if (this->lookahead_previous.n_elem != previous.size())
      Rcpp::stop("lookahead: the previous generation's look-ahead values are missing (internal error).");
    for (size_t i = 0; i < N; ++i)
      incremental(i) = incremental(i) - this->lookahead_previous(previous.ancestor_variables[i]);
  }
  incremental = incremental + here;
  this->lookahead_previous = here;
  current.lookahead_log_values = here; // (TW5: the filtering weights, when written)
}


void ParticleFilter::set_predictive_mean_lookahead()
{
  if (this->lookahead != nullptr)
    Rcpp::stop("lookahead is given twice.");
  if (this->sorted_resampling())
    Rcpp::stop("lookahead: not available with " + this->sorted_resampling_name() + ", which needs the bootstrap filter.");
  if (this->follows_caller_target)
    Rcpp::stop("lookahead: not available in a filter whose caller's sequence takes in its observations one at a time (SMC^2).");
  if (this->bridges > 1)
    Rcpp::stop("lookahead = predictive_mean(): not available with bridges (it looks to the next observation, not to the next bridge step).");
  if (!this->exact_observed.empty())
    Rcpp::stop("lookahead = predictive_mean(): not available with an sde that observes variables exactly ([y, u] ~ sde(…)); twisting = controlled(…) is.");
  if (this->predictions_per_update != 1)
    Rcpp::stop("lookahead = predictive_mean(): the filter makes several predictions per update (predictions_per_update), "
               "and the predicted mean is that of one transition; write the look-ahead as a function (lookahead = cpp::f).");
  const HMMFactors* hmm = dynamic_cast<const HMMFactors*>(this->factors.get());
  if ((hmm == NULL) || (hmm->get_transition_kernel() == NULL))
    Rcpp::stop("lookahead = predictive_mean() needs a state-space model with a transition model.");
  if (hmm->has_lagged())
    Rcpp::stop("lookahead = predictive_mean(): a measurement reads the previous state, so it cannot be evaluated at a predicted state alone; "
               "write the look-ahead as a function (lookahead = cpp::f).");
  this->lookahead_predictive_mean = true;
  this->lookahead_previous.reset();
}

// log of the measurements (at the factors' current data: time t + 1) at the
// mean of the transition from the particle's state
double ParticleFilter::predictive_mean_lookahead(const Particle &particle, const Index* measurements) const
{
  const HMMFactors* hmm = static_cast<const HMMFactors*>(this->factors.get());
  std::vector<std::string> variables;
  arma::colvec mean;
  arma::mat covariance;
  if (!hmm->get_transition_kernel()->gaussian_moments(particle, variables, mean, covariance))
    Rcpp::stop("lookahead = predictive_mean() needs a Gaussian transition model (linear_gaussian or nonlinear_gaussian, "
               "without a transform); write the look-ahead as a function (lookahead = cpp::f).");
  Parameters predicted;
  arma::uword start = 0;
  for (const std::string &v : variables)
  {
    arma::mat shape = static_cast<const Parameters&>(particle.parameters)[v];
    arma::uword n = shape.n_elem;
    if (start + n > mean.n_elem)
      Rcpp::stop("lookahead = predictive_mean(): the transition's mean does not match the state (internal error).");
    predicted[v] = arma::reshape(mean.subvec(start, start + n - 1), shape.n_rows, shape.n_cols);
    start += n;
  }
  Parameters at = particle.parameters;
  at.deep_overwrite_with_variables_in_argument(predicted);
  Particle scratch(at, this->factors.get(), NULL, NULL);
  return scratch.evaluate_likelihoods(measurements);
}

// --- (TW3) twisting by a policy ----------------------------------------------

std::shared_ptr<QuadraticPolicy> ParticleFilter::zero_policy() const
{
  const ParameterParticleSimulator* simulator = dynamic_cast<const ParameterParticleSimulator*>(this->particle_simulator.get());
  const GaussianIndependentProposalKernel* initial = (simulator == NULL) ? NULL :
    dynamic_cast<const GaussianIndependentProposalKernel*>(simulator->get_proposal());
  std::vector<std::string> variables;
  arma::colvec m;
  arma::mat S;
  if ((initial == NULL) || !initial->gaussian_moments(Particle(), variables, m, S))
    Rcpp::stop("twisting needs a Gaussian prior on the state (x ~ norm(...) or x ~ mvnorm(...)), with no proposal of its own.");
  if (!this->exact_observed.empty())
  {
    // (SD3b) the sde's whole state: the observed variables' sizes from the
    // first data, the latent ones' from their prior
    if (this->exact_model_kernel()->get_variables().size() == this->exact_observed.size())
      Rcpp::stop("twisting: the sde observes its whole state exactly, so there is nothing to twist.");
    const Data first = this->observed_values_at(this->first_index);
    size_t d = m.n_elem;
    for (const std::string &v : this->exact_observed)
      d += first[v].n_elem;
    return std::make_shared<QuadraticPolicy>(this->exact_model_kernel()->get_variables(), "", 0, this->number_of_generations(), d);
  }
  if (variables.size() != 1)
    Rcpp::stop("twisting: the state has several variables with priors of their own; one state variable (a vector if needed) is supported for now.");
  // (SD2) one step per generation, indexed by the filter's fine step (it
  // sets the policy's current step), not by the index variable
  return std::make_shared<QuadraticPolicy>(variables, "", 0, this->number_of_generations(), m.n_elem);
}

void ParticleFilter::set_policy(std::shared_ptr<QuadraticPolicy> policy_in)
{
  // (SD3b) with exact observations the policy is over the sde's whole
  // state (observed and latent), the prior over the latent variables
  if (!this->exact_observed.empty() && (this->exact_model_kernel()->get_variables().size() == this->exact_observed.size()))
    Rcpp::stop("twisting: the sde observes its whole state exactly, so there is nothing to twist.");
  if ((this->lookahead != nullptr) || this->lookahead_predictive_mean)
    Rcpp::stop("twisting: not available with a look-ahead of its own (the policy gives the look-ahead).");
  if (this->sorted_resampling())
    Rcpp::stop("twisting: not available with " + this->sorted_resampling_name() + ", which needs the bootstrap filter.");
  if (this->follows_caller_target)
    Rcpp::stop("twisting: not available in a filter whose caller's sequence takes in its observations one at a time (SMC^2).");
  if (!this->reference.empty())
    Rcpp::stop("twisting: not available in a run conditional on a path.");
  if (this->predictions_per_update != 1)
    Rcpp::stop("twisting: one prediction per update is needed (a policy for each prediction between updates is not written yet).");
  const HMMFactors* hmm = dynamic_cast<const HMMFactors*>(this->factors.get());
  if ((hmm == NULL) || (hmm->get_transition_kernel() == NULL))
    Rcpp::stop("twisting needs a state-space model with a transition model.");
  if (hmm->has_lagged())
    Rcpp::stop("twisting: a measurement reads the previous state; not supported with twisting.");
  // the state's prior, before twisting, and the transition's variables
  const ParameterParticleSimulator* simulator = dynamic_cast<const ParameterParticleSimulator*>(this->particle_simulator.get());
  const GaussianIndependentProposalKernel* initial = (simulator == NULL) ? NULL :
    dynamic_cast<const GaussianIndependentProposalKernel*>(simulator->get_proposal());
  std::vector<std::string> variables;
  if ((initial == NULL) || !initial->gaussian_moments(Particle(), variables, this->initial_mean, this->initial_covariance))
    Rcpp::stop("twisting needs a Gaussian prior on the state (x ~ norm(...) or x ~ mvnorm(...)), with no proposal of its own.");
  if (!this->exact_observed.empty())
  {
    std::vector<std::string> latent;
    for (const std::string &v : this->exact_model_kernel()->get_variables())
      if (std::find(this->exact_observed.begin(), this->exact_observed.end(), v) == this->exact_observed.end())
        latent.push_back(v);
    if (variables != latent)
      Rcpp::stop("twisting with exact observations: the latent variables' priors are not in the sde's order (or not all Gaussian).");
    if (this->exact_model_kernel()->get_variables() != policy_in->get_variables())
      Rcpp::stop("twisting: the policy's variables are not the sde's.");
  }
  else if (variables != policy_in->get_variables())
    Rcpp::stop("twisting: the policy's variables are not the state's.");
  if (policy_in->number_of_steps() != this->number_of_generations())
    Rcpp::stop("twisting: the policy has " + std::to_string(policy_in->number_of_steps()) + " steps, the filter " +
               std::to_string(this->number_of_generations()) + " generations.");
  this->policy = policy_in;
  // the transition proposal: the transition model twisted by the policy
  {
    ProposalKernel* base = hmm->get_transition_kernel()->proposal_kernel_duplicate();
    // (SD3b) the base steps conditioned on the data at observation times
    if (!this->exact_observed.empty())
      static_cast<SDEKernel*>(base)->set_exact_observations(true);
    this->transition_proposal.reset(new TwistedKernel(base, this->policy));
  }
  this->transition_proposal->set_proposal_parameters(&this->algorithm_parameters);
  this->transition_proposal_is_evaluated = true;
  // the weights now hold f / f^psi: the transition model's density is
  // evaluated (the index was made for the bootstrap filter, where f cancels)
  this->index->set_evaluate_transition_model(true);
  this->use_own_proposals(this->transition_proposal->get_proposals(), false);
  this->lookahead_previous.reset();
}

// the initial proposal N(m0, S0) (the state's prior) twisted by psi_0: the
// filter owns it (through its particle simulator) and runs one step at a
// time, so it is reset in place before each run
void ParticleFilter::twist_initial_proposal()
{
  const ParameterParticleSimulator* simulator = dynamic_cast<const ParameterParticleSimulator*>(this->particle_simulator.get());
  GaussianIndependentProposalKernel* initial = (simulator == NULL) ? NULL :
    const_cast<GaussianIndependentProposalKernel*>(dynamic_cast<const GaussianIndependentProposalKernel*>(simulator->get_proposal()));
  if (initial == NULL)
    Rcpp::stop("twisting: the initial proposal is not the state's Gaussian prior (internal error).");
  arma::colvec mean;
  arma::mat covariance;
  if (!this->exact_observed.empty())
  {
    // (SD3b) the first generation is an observation: psi_0 at y_0, on the
    // latent variables' prior (one latent variable: its prior's variable)
    const Data first = this->observed_values_at(this->first_index);
    Parameters like = first;
    std::vector<std::string> latent;
    for (const std::string &v : this->exact_model_kernel()->get_variables())
      if (!first.find_vector(v))
        latent.push_back(v);
    if (latent.size() != 1)
      Rcpp::stop("twisting with exact observations: one latent variable (a vector if needed) is supported for now.");
    like[latent[0]] = arma::mat(this->initial_mean.n_elem, 1, arma::fill::zeros);
    arma::uvec fixed, free;
    this->exact_model_kernel()->observed_split(like, fixed, free);
    arma::colvec y(fixed.n_elem);
    arma::colvec stacked = this->policy->stack(like);
    y = stacked.elem(fixed);
    this->policy->twisted_moments_given(0, fixed, free, y, this->initial_mean, this->initial_covariance, mean, covariance);
    initial->set_mean(latent[0], mean);
    initial->set_covariance(latent[0], covariance);
    return;
  }
  this->policy->twisted_moments(0, this->initial_mean, this->initial_covariance, mean, covariance);
  const std::string &v = this->policy->get_variables()[0];
  initial->set_mean(v, mean);
  initial->set_covariance(v, covariance);
}

// --- (TW4) fitting the policy: the records of a run's steps ---------------

// (shared fit: ControlledRuns::fit) step k of a twisted filter: the particles
// of generation k; their log potential, the run's incremental weight log
// G^psi_k (incremental) or the measurements' density g_k (direct, at the
// time's data); the transition's Gaussian moments at each (the next step's
// kernel); the check covariance: the prior's at k = 0, else the transition's
// at the first particle of the previous generation
std::vector<ControlledStep> ParticleFilter::controlled_records(const SMCOutput &run, bool direct)
{
  std::vector<std::vector<const Particle*>> generations(run.number_of_stored_generations());
  for (size_t k = 0; k < generations.size(); ++k)
  {
    const Particles &generation = run.stored_generation(k);
    generations[k].resize(generation.size());
    for (size_t i = 0; i < generation.size(); ++i)
      generations[k][i] = &generation[i]->back();
  }
  return this->records_of(generations, &run, direct);
}

std::vector<ControlledStep> ParticleFilter::records_of(const std::vector<std::vector<const Particle*>> &generations,
                                                       const SMCOutput* run, bool direct)
{
  if (this->policy == nullptr)
    Rcpp::stop("controlled_records: the filter is not twisted (internal error).");
  if (!direct && (run == NULL))
    Rcpp::stop("controlled_records: incremental refinement needs a run's weights (internal error).");
  const HMMFactors* hmm = static_cast<const HMMFactors*>(this->factors.get());
  const ProposalKernel* transition = hmm->get_transition_kernel();
  const size_t steps = this->policy->number_of_steps();
  const size_t d = this->policy->dimension();
  if (generations.size() != steps)
    Rcpp::stop("controlled_records: the run kept " + std::to_string(generations.size()) + " generations of " +
               std::to_string(steps) + " (internal error).");
  std::vector<size_t> own;
  for (size_t f : this->measurement_factors)
    if (!hmm->is_lagged(f))
      own.push_back(f);
  VectorIndex measurements(own);
  std::vector<std::string> variables;
  arma::colvec m;
  arma::mat S;
  std::vector<ControlledStep> records(steps);
  for (size_t k = 0; k < steps; ++k)
  {
    ControlledStep &record = records[k];
    const std::vector<const Particle*> &generation = generations[k];
    const size_t N = generation.size();
    if (direct)
      this->set_generation_context(k);
    record.X.set_size(N, d);
    record.log_potential.set_size(N);
    if (k + 1 < steps)
    {
      record.next_mean.resize(N);
      record.next_covariance.resize(N);
    }
    for (size_t i = 0; i < N; ++i)
    {
      const Particle &particle = *generation[i];
      // (FN1b) after the first step, the policy is a function of the step's
      // coordinates w (the state itself, except for the Strang scheme)
      if (k == 0)
        record.X.row(i) = this->policy->stack(particle.parameters).t();
      else
        record.X.row(i) = transition->to_coordinates(this->policy->stack(particle.parameters), particle.parameters).t();
      if (direct && (k % this->bridges != 0))
        record.log_potential(i) = 0.0; // (SD2) a bridge step: no measurement
      else if (direct)
      {
        Particle scratch(particle.parameters, this->factors.get(), NULL, NULL);
        record.log_potential(i) = scratch.evaluate_likelihoods(&measurements);
      }
      else
        record.log_potential(i) = run->stored_generation(k).incremental_log_weights(i);
      if (k + 1 < steps)
      {
        if (!transition->coordinate_moments(particle, variables, m, S))
          Rcpp::stop("twisting needs a Gaussian transition model (linear_gaussian, nonlinear_gaussian, or an sde with scheme = lie_trotter() or euler_maruyama(); without a transform).");
        record.next_mean[i] = m;
        record.next_covariance[i] = S;
      }
    }
    if (k == 0)
      record.check_covariance = this->initial_covariance;
    else
    {
      const Particle &previous = *generations[k - 1][0];
      if (!transition->coordinate_moments(previous, variables, m, S))
        Rcpp::stop("twisting needs a Gaussian transition model (internal error).");
      record.check_covariance = S;
    }
  }
  // (SD3b) exact observations: the steps landing on an observation fix the
  // observed elements, and the data's density there, L_k(x_k) = log N(y_{k+1};
  // m_y(x_k), S_yy(x_k)), is a potential of the previous generation. The
  // run's look-ahead already holds it (its incremental weights are the
  // twisted potentials); for direct refinement it is added here
  if (!this->exact_observed.empty())
  {
    const SDEKernel* sde = this->exact_model_kernel();
    std::vector<arma::colvec> L(steps);
    arma::uvec fixed, free;
    arma::colvec y, m;
    arma::mat S;
    double log_marginal;
    for (size_t k = 0; k < steps; ++k)
    {
      ControlledStep &record = records[k];
      const std::vector<const Particle*> &generation = generations[k];
      const size_t N = generation.size();
      if (this->generation_is_observed(k))
      {
        sde->observed_split(generation[0]->parameters, record.fixed, record.free);
        if (k > 0)
        {
          // the conditioned step's covariance, at the first particle's ancestor
          const Data values = this->observed_values_at(this->first_index + k/this->bridges);
          sde->conditioned_step(generations[k - 1][0]->parameters, values, fixed, free, y, m, S, log_marginal);
          record.check_covariance = S;
        }
      }
      if ((k + 1 < steps) && this->generation_is_observed(k + 1))
      {
        const Data values = this->observed_values_at(this->first_index + (k + 1)/this->bridges);
        L[k].set_size(N);
        for (size_t i = 0; i < N; ++i)
        {
          sde->conditioned_step(generation[i]->parameters, values, record.next_fixed, record.next_free, record.next_values,
                                record.next_mean[i], record.next_covariance[i], log_marginal);
          L[k](i) = log_marginal;
        }
      }
    }
    if (direct)
      for (size_t k = 0; k < steps; ++k)
        if (L[k].n_elem > 0)
          records[k].log_potential = records[k].log_potential + L[k];
  }
  return records;
}

void ParticleFilter::fit_policy(const SMCOutput &run)
{
  if (this->policy == nullptr)
    Rcpp::stop("fit_policy: the filter is not twisted (internal error).");
  this->controlled_runs.fit(*this->policy, this->controlled_records(run, this->controlled_runs.get_settings().direct));
}

// --- (TW5) the iterations ----------------------------------------------------

void ParticleFilter::set_controlled(const ControlledSettings &settings, size_t particles)
{
  if (this->policy == nullptr)
    Rcpp::stop("twisting: the filter is not built for twisting (internal error).");
  if ((settings.start == ControlledSettings::Start::coarse) && (this->bridges == 1))
    Rcpp::stop("controlled(start = \"coarse\"): the coarse start is for a filter with bridges (bridges = B, B > 1); "
               "it fits the first policy on points from the filter without them.");
  this->controlled = true;
  this->controlled_runs = ControlledRuns(settings, particles);
}

// the filter's state at its first time (as specific_initialise_smc leaves it)
void ParticleFilter::reset_to_first_time()
{
  this->current_index = this->first_index;
  this->bridge_step = 0;
  this->current_time = this->initial_time;
  this->factors->set_data(this->current_index, this->last_index);
  this->sequencer.schedule_parameters[this->time_diff_name] = this->sub_step_length();
  this->sequencer.schedule_parameters[this->time_name] = this->current_time;
  this->sequencer.schedule_parameters[this->index_name] = this->current_index;
  this->index->set_time_index(this->current_index);
  this->lookahead_previous.reset();
}

// a whole run under the current policy, keeping every generation, written nowhere
SMCOutput* ParticleFilter::pilot_run(const Parameters* conditioned_on_parameters)
{
  // (WS) the fit reads every generation of a pilot run: a filter or
  // sampler used as a factor compacts its runs, so not its pilot runs
  struct KeepRich { bool &flag; bool saved; KeepRich(bool &f) : flag(f), saved(f) { flag = false; } ~KeepRich() { flag = saved; } }
    keep_rich(this->compact_stored_output);
  const size_t times = this->number_of_generations();
  std::unique_ptr<SMCOutput> run(new SMCOutput(this, times, times, ""));
  this->reset_to_first_time();
  if (conditioned_on_parameters == NULL)
  {
    this->twist_initial_proposal();
    this->simulate_smc(run.get());
    this->evaluate_smc(run.get());
  }
  else
  {
    this->twist_initial_proposal();
    this->simulate_smc(run.get(), *conditioned_on_parameters);
    this->evaluate_smc(run.get(), *conditioned_on_parameters);
  }
  return run.release();
}

void ParticleFilter::controlled_iterations(const Parameters* conditioned_on_parameters)
{
  struct Guard { bool &flag; Guard(bool &f) : flag(f) { flag = true; } ~Guard() { flag = false; } } guard(this->in_pilot);
  this->controlled_runs.iterate(this, *this->policy, conditioned_on_parameters);
}

SMCOutput* ParticleFilter::controlled_pilot_run(const Parameters* conditioned_on_parameters)
{
  return this->pilot_run(conditioned_on_parameters);
}

void ParticleFilter::controlled_after_iterations()
{
  this->reset_to_first_time();
  this->twist_initial_proposal();
}

// (FN2, dev/algorithms/state-space.md) the coarse start. With bridges, the
// first pilot run from psi = 1 is a bootstrap filter over the bridge steps,
// which can collapse (a hypoelliptic diffusion observed exactly: a path that
// ends its interval far from the data is given a huge latent jump). Instead:
// (1) this filter without bridges runs its own controlled iterations, then
// one twisted run; (2) its particles at observation k are the points of
// generation kB (with the bridged time step), and B - 1 steps of the
// untwisted transition from each give the points of the bridge generations;
// (3) the policy is fitted to their records by direct refinement (no
// weights, so nothing collapses). The coarse runs draw from this filter's
// random-number stream, before the pilot runs, so the estimate stays
// unbiased (any policy is allowed).
void ParticleFilter::controlled_start(QuadraticPolicy &policy, const Parameters* conditioned_on_parameters)
{
  if (&policy != this->policy.get())
    Rcpp::stop("controlled_start: not the filter's policy (internal error).");
  const size_t B = this->bridges;
  if (B == 1)
    Rcpp::stop("controlled(start = \"coarse\") needs bridges (internal error).");
  // (1) the filter without bridges, with a policy of its own
  std::unique_ptr<ParticleFilter> coarse(new ParticleFilter(*this));
  coarse->bridges = 1;
  coarse->set_policy(coarse->zero_policy());
  ControlledSettings settings = this->controlled_runs.get_settings();
  settings.start = ControlledSettings::Start::none;
  settings.warm_start = ControlledSettings::WarmStart::none;
  coarse->set_controlled(settings, this->controlled_number_of_particles());
  coarse->controlled_iterations(conditioned_on_parameters);
  std::unique_ptr<SMCOutput> run(coarse->pilot_run(conditioned_on_parameters));
  // (2) the points: the coarse particles at the observations, and the
  // untwisted bridged transition from them between
  const HMMFactors* hmm = static_cast<const HMMFactors*>(this->factors.get());
  const ProposalKernel* transition = hmm->get_transition_kernel();
  const std::vector<std::string> &variables = this->policy->get_variables();
  const size_t G = this->number_of_generations();
  const size_t K = run->number_of_stored_generations();
  if ((K - 1)*B + 1 != G)
    Rcpp::stop("controlled_start: the coarse run has " + std::to_string(K) + " generations (internal error).");
  // the schedule variables of generation g (a copy each, as a particle holds them)
  auto schedule = [&](size_t g) { this->set_generation_context(g); return this->sequencer.schedule_parameters.deep_copy(); };
  std::vector<std::vector<Particle>> points(G);
  for (size_t k = 0; k < K; ++k)
  {
    const Particles &generation = run->stored_generation(k);
    const size_t N = generation.size();
    points[k*B].reserve(N);
    for (size_t i = 0; i < N; ++i)
    {
      Parameters at = generation[i]->back().parameters;
      at.merge_with_fixed(schedule(k*B));
      points[k*B].push_back(Particle(at));
    }
    if (k + 1 == K)
      break;
    for (size_t j = 1; j < B; ++j)
    {
      const Parameters next_schedule = schedule(k*B + j);
      points[k*B + j].reserve(N);
      for (size_t i = 0; i < N; ++i)
      {
        const Particle &from = points[k*B + j - 1][i];
        Parameters state = transition->simulate(*this->rng, from);
        Parameters at = from.parameters;
        at.merge_with_fixed(next_schedule);
        for (const std::string &v : variables)
          at.overwrite_variable(v, state[v]);
        points[k*B + j].push_back(Particle(at));
      }
    }
  }
  // (3) the fit, by direct refinement, from psi = 1
  std::vector<std::vector<const Particle*>> generations(G);
  for (size_t g = 0; g < G; ++g)
    for (const Particle &p : points[g])
      generations[g].push_back(&p);
  policy.reset();
  this->controlled_runs.fit(policy, this->records_of(generations, NULL, true), true);
  this->reset_to_first_time();
}
}
