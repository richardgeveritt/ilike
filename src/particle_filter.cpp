#include <functional>
#include <limits>
#include <cmath>
#include "vector_factors.h"
#include <numeric>
#include "particle_filter.h"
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
#include "sequential_smc_worker.h"
#include "mcmc.h"
#include "positive_smc_criterion.h"
#include "move_output.h"
#include "single_point_move_output.h"
#include "custom_distribution_proposal_kernel.h"
#include "hmm_factors.h"
#include "hmm_index.h"
#include "vector_index.h"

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
  // (found with C330: the copy of a model that an annealed path runs on)
  if (this->transition_proposal != NULL)
    this->use_own_proposals(this->transition_proposal->get_proposals(), !another.proposals_to_transform_for.empty());
}

SMCOutput* ParticleFilter::specific_run()
{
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
  SMCOutput* output = new SMCOutput(this, this->lag, this->lag_proposed, this->results_name);
  this->first_index = 0;
  this->current_index = this->first_index;
  this->current_time = this->initial_time; // (it carried over from the previous run: c2')
  this->factors->set_data(this->current_index, this->last_index);
  this->sequencer.schedule_parameters[this->time_diff_name] = this->update_time_step/double(this->predictions_per_update);
  this->sequencer.schedule_parameters[this->time_name] = this->current_time;
  this->sequencer.schedule_parameters[this->index_name] = this->current_index;
  this->index->set_time_index(this->current_index);
  return output;
}

void ParticleFilter::simulate_smc(SMCOutput* current_state)
{
  if (current_state->number_of_smc_iterations()==0)
  {
    // Simulate from the proposal.
    this->simulate_proposal(current_state);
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
    this->current_time = this->initial_time; // (it carried over from the previous run: c2')
    this->factors->set_data(this->current_index, this->last_index);
    this->sequencer.schedule_parameters[this->time_diff_name] = this->update_time_step/double(this->predictions_per_update);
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
  while (terminate==FALSE)
  {
    check_interrupt(); // between SMC steps (dev/plan.md 3.11)
    if (this->show_progress)
      ProgressReporter::instance().update(double(this->current_index - this->first_index + 1));
    
    if (this->parallel && this->can_move_in_chunks())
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
    
    current_state->update_weights(this->the_worker->get_unnormalised_log_incremental_weights());
    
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
    
    this->simulate_smc(current_state);
    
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
  SMCOutput* output = new SMCOutput(this, this->lag, this->lag_proposed, this->results_name);
  this->first_index = 0;
  this->current_index = this->first_index;
  this->current_time = this->initial_time; // (it carried over from the previous run: c2')
  this->factors->set_data(this->current_index, this->last_index);
  this->sequencer.schedule_parameters[this->time_diff_name] = this->update_time_step/double(this->predictions_per_update);
  this->sequencer.schedule_parameters[this->time_name] = this->current_time;
  this->sequencer.schedule_parameters[this->index_name] = this->current_index;
  this->index->set_time_index(this->current_index);
  return output;
}

void ParticleFilter::simulate_smc(SMCOutput* current_state,
                                  const Parameters &conditioned_on_parameters)
{
  if (this->crank_nicolson_sd > 0.0)
  {
    this->correlated_simulate_smc(current_state, conditioned_on_parameters);
    return;
  }
  if (current_state->number_of_smc_iterations()==0)
  {
    // Simulate from the proposal.
    this->simulate_proposal(current_state, conditioned_on_parameters);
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
    this->current_time = this->initial_time; // (it carried over from the previous run: c2')
    this->factors->set_data(this->current_index, this->last_index);
    this->sequencer.schedule_parameters[this->time_diff_name] = this->update_time_step/double(this->predictions_per_update);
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
  return !this->follows_caller_target && this->sequencer_limit_is_fixed &&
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
  while (terminate==FALSE)
  {
    check_interrupt(); // between SMC steps (dev/plan.md 3.11)
    if (this->show_progress)
      ProgressReporter::instance().update(double(this->current_index - this->first_index + 1));
    
    if (this->parallel && this->can_move_in_chunks())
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
    
    current_state->update_weights(this->the_worker->get_unnormalised_log_incremental_weights());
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
    
    this->simulate_smc(current_state, conditioned_on_parameters);
    
  }
}

void ParticleFilter::subsample_simulate_smc(SMCOutput* current_state,
                                            const Parameters &conditioned_on_parameters)
{
  if (current_state->number_of_smc_iterations()==0)
  {
    // Simulate from the proposal.
    this->simulate_proposal(current_state, conditioned_on_parameters);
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
    this->current_time = this->initial_time; // (it carried over from the previous run: c2')
    this->factors->set_data(this->current_index, this->last_index);
    this->sequencer.schedule_parameters[this->time_diff_name] = this->update_time_step/double(this->predictions_per_update);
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
    this->current_time = this->initial_time; // (it carried over from the previous run: c2')
    this->factors->set_data(this->current_index, this->last_index);
    this->sequencer.schedule_parameters[this->time_diff_name] = this->update_time_step/double(this->predictions_per_update);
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
  // should move to sequencer
  this->current_index = this->current_index+1;
  
  // should move to sequencer
  this->sequencer.schedule_parameters[this->index_name] = this->current_index;
  
  this->factors->set_data(this->current_index, this->last_index);
  this->index->set_time_index(this->current_index);
  this->current_time = this->current_time + this->update_time_step;
  this->sequencer.schedule_parameters[this->time_name] = this->current_time;
}

bool ParticleFilter::supports_parallel_copies() const
{
  // (dev/efficiency.md item 3) a filter that follows the caller's target
  // keeps its last generation rich, whose particles are repointed to the
  // main filter when the output leaves a group's copy (SMCOutput::repoint_estimator)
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
                     }
                   });

  worker->set_seed(worker->get_seed() + N);
  this->rng->seed(worker->get_seed());
  next_particles->simulate_resampling_variables(*this->rng);
  worker->set_seed(worker->get_seed() + N);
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
                         weights[i] = particle.evaluate_likelihoods(this->index.get());
                         if (kernel != NULL)
                           weights[i] = weights[i] - kernel->evaluate_kernel(particle,
                                                                            (*previous)[previous->ancestor_variables[i]]->back());
                       }
                     }
                   });
  this->the_worker->set_unnormalised_log_incremental_weights(weights);
}


// --- SMC^2: the filter following data tempering (dev/plan.md 3.21 (c2')) ----

void ParticleFilter::set_follows_caller_target(const std::string &fraction_variable, bool anneal)
{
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

// the value at the caller's target (k, r): the committed observations, plus
// the next one's weighting (the share r of it with anneal); no random numbers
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
      return value + this->weight_current(current_state, (r > 0.0) ? r : 1.0);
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
//
// (F1) power r < 1: the log ratio times r. The caller's intermediate target
// is then the geometric bridge between the two extended targets, the start
// (the committed observations, with the particles already propagated: the
// same psi) and the end (one more observation): p(theta) psi Zhat_start^(1-r)
// Zhat_end^r, as between any two targets of a main sequence (geometric
// annealing in SMC with transformations, arXiv:1612.06468 §2.4.1). It needs
// nothing of the filter beyond its two estimates, so it holds whatever the
// filter's proposals are
double ParticleFilter::weight_current(SMCOutput *current_state, double power)
{
  if (current_state->number_of_smc_iterations() == 1)
    this->the_worker->weight(this->index.get(), current_state->back());
  else
    this->the_worker->pf_weight(this->index.get(), current_state->back(), *(current_state->end() - 2),
                                this->transition_proposal_is_evaluated ? this->transition_proposal.get() : NULL);
  current_state->latest_generation_weighted = true; // (C434)
  if (power != 1.0)
  {
    current_state->update_weights(this->the_worker->get_unnormalised_log_incremental_weights());
    return power*current_state->calculate_latest_log_normalising_constant_ratio();
  }
  current_state->update_weights(this->the_worker->get_unnormalised_log_incremental_weights());
  return current_state->calculate_latest_log_normalising_constant_ratio();
}

// the generation's entries (one log likelihood and one time each)
static void record_filter_generation(SMCOutput *current_state)
{
  current_state->set_llhd(current_state->committed_log_likelihood);
  current_state->set_time_and_reset_start();
}

// keep the weighting by the next observation, then (unless it was the last)
// resample and propagate to the next time
void ParticleFilter::commit_observation(SMCOutput *current_state, const Parameters &conditioned_on_parameters)
{
  size_t k = current_state->followed_steps; // (committed so far)
  this->set_time_step(this->first_index + k);
  current_state->committed_log_likelihood += this->weight_current(current_state);
  current_state->back().schedule_parameters = this->sequencer.schedule_parameters.deep_copy();
  current_state->set_latest_llhd(current_state->committed_log_likelihood);
  current_state->followed_steps = k + 1;
  if (current_state->followed_steps > this->followed_steps)
    this->followed_steps = current_state->followed_steps;
  if ((current_state->followed_steps < this->observations()) && (current_state->committed_log_likelihood != -arma::datum::inf))
  {
    this->simulate_smc(current_state, conditioned_on_parameters); // (resample, then increment_time_index and move)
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
  if (this->follows_caller_target)
    Rcpp::stop("pf(..., correlated = crank_nicolson(...)) is for MCMC moves on the parameters: not available when the caller's sequence takes in the filter's observations one at a time (SMC^2).");
  if (!this->defers_simulation())
    Rcpp::stop("pf(..., correlated = crank_nicolson(...)) needs the bootstrap filter (particles moved by the transition model, with no proposal of their own).");
  this->crank_nicolson_sd = sd;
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
  SlotNormals(arma::mat &store, size_t particles, RandomNumberGenerator* fresh)
    : unused(*fresh), unused_copy(*fresh)
  {
    if (store.n_cols != particles)
      store.set_size(0, particles);
    this->source.store = &store;
    this->source.fresh = fresh;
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
      Rcpp::stop("pf(..., correlated = crank_nicolson(...)) needs every draw of the particles to be a built-in Gaussian (a norm or mvnorm prior "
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
    SlotNormals normals(store[0], N, this->rng);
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
  this->increment_time_index();
  const size_t step = this->current_index - this->first_index;
  if (store.size() <= step)
    store.resize(step + 1);
  SlotNormals normals(store[step], N, this->rng);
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
  // the step's resampling normal
  std::vector<double> &resampling = current_state->cn_resampling;
  while (resampling.size() <= step)
    resampling.push_back(rnorm(*this->rng));
  const double u = R::pnorm(resampling[step], 0.0, 1.0, 1, 0);
  // systematic resampling on the sorted particles
  arma::colvec w = arma::exp(particles.normalised_log_weights - log_sum_exp(particles.normalised_log_weights));
  std::vector<size_t> ancestors(N);
  double cumulative = w(order[0]);
  size_t j = 0;
  for (size_t i = 0; i < N; ++i)
  {
    const double v = (double(i) + u) / double(N);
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
  if (this->crank_nicolson_sd > 0.0)
    Rcpp::stop(who + ": a correlated filter (correlated = crank_nicolson(…)) cannot be run conditionally on a path.");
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

void ParticleFilter::set_lagged(const std::vector<size_t> &factors, const std::vector<std::string> &states)
{
  HMMFactors* hmm = dynamic_cast<HMMFactors*>(this->factors.get());
  if (hmm == NULL)
    Rcpp::stop("internal: set_lagged on a filter without a state-space model's factors.");
  for (size_t f : factors)
    if (std::find(this->measurement_factors.begin(), this->measurement_factors.end(), f) == this->measurement_factors.end())
      Rcpp::stop("internal: a measurement reading the previous state (factor " + std::to_string(f + 1) + ") is not a measurement.");
  hmm->set_lagged(factors, states);
}

// time g of the run (index first_index + g): the measurement data and the
// schedule variables, as the run had them when it made generation g
void ParticleFilter::set_generation_context(size_t g)
{
  const size_t time_index = this->first_index + g;
  this->factors->set_data(time_index, this->last_index);
  this->sequencer.schedule_parameters[this->index_name] = time_index;
  this->sequencer.schedule_parameters[this->time_name] = this->initial_time + double(g)*this->update_time_step;
  this->sequencer.schedule_parameters[this->time_diff_name] = this->update_time_step;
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

}
