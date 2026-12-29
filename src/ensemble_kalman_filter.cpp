#include "ensemble_kalman_filter.h"
#include "hooks.h"
#include "rqmc_points.h"
#include "utils.h"
#include "caller_tempering.h"
#include "ensemble_kalman_output.h"
#include "factors.h"
#include "single_point_move_output.h"
#include "proposal_kernel.h"
#include "ensemble_factor_variables.h"
#include "nested_records.h"
#include "ensemble_kalman_filter.h"
#include "ensemble_kalman_worker.h"
#include "ensemble_factors.h"
#include "vector_index.h"
#include "single_point_move_output.h"
#include "independent_proposal_kernel.h"
#include "measurement_covariance_estimator.h"
#include "hmm_ensemble_factors.h"
#include "sequential_ensemble_kalman_worker.h"
#include "positive_smc_criterion.h"

namespace ilike
{
EnsembleKalmanFilter::EnsembleKalmanFilter()
:EnsembleKalman()
{
  this->index.reset();
}

EnsembleKalmanFilter::EnsembleKalmanFilter(RandomNumberGenerator* rng_in,
                                           size_t* seed_in,
                                           Data* data_in,
                                           size_t lag_in,
                                           //const std::string &state_name,
                                           //const arma::colvec &prior_mean_in,
                                           //const arma::mat &prior_covariance_in,
                                           const std::string &index_name_in,
                                           const std::string &time_name_in,
                                           const std::string &time_diff_name_in,
                                           //const std::vector<std::string> &measurements_names_in,
                                           size_t first_index_in,
                                           size_t last_index_in,
                                           size_t predictions_per_update_in,
                                           double update_time_step_in,
                                           double initial_time_in,
                                           size_t number_of_ensemble_members_in,
                                           EnsembleShifter* shifter_in,
                                           std::shared_ptr<Transform> transform_in,
                                           IndependentProposalKernel* prior_in,
                                           ProposalKernel* transition_model_in,
                                           const std::vector<MeasurementCovarianceEstimator*> &measurement_covariance_estimators_in,
                                           bool smcfixed_flag_in,
                                           bool sequencer_limit_is_fixed_in,
                                           bool parallel_in,
                                           size_t grain_size_in,
                                           const std::string &results_name_in)
:EnsembleKalman(rng_in,
                seed_in,
                data_in,
                number_of_ensemble_members_in,
                lag_in,
                shifter_in,
                transform_in,
                smcfixed_flag_in,
                sequencer_limit_is_fixed_in,
                results_name_in)
{
  // Go through ENKI stuff.
  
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
  
  this->proposal.reset(prior_in);
  this->proposal->set_proposal_parameters(&this->algorithm_parameters);
  
  std::vector<MeasurementCovarianceEstimator*> measurement_covariance_estimators = measurement_covariance_estimators_in;
  
  std::vector<size_t> indices;
  
  for (size_t i=0;
       i<measurement_covariance_estimators.size();
       ++i)
  {
    measurement_covariance_estimators[i]->change_data();
    indices.push_back(i);
  }
  
  this->index.reset(new VectorIndex(indices));
  
  this->transition_model_kernel = transition_model_in;
  
  this->ensemble_factors.reset(new HMMEnsembleFactors(transition_model_in,
                                                  measurement_covariance_estimators));
  
  // (C2070) one worker; with parallel_in (and more members than
  // grain_size_in) the members' own work runs in chunks of grain_size_in
  // in parallel threads (it was refused before: no worker was made)
  this->the_worker.reset(new SequentialEnsembleKalmanWorker(this));
  this->set_member_chunks(parallel_in, grain_size_in);

  // needed to store schedule parameters
  this->sequencer = EnsembleSequencer();
  // (C277) the first step's index, time and time difference, so that the
  // set-up (ensemble_kalman_initialise calls setup before the run sets them)
  // can evaluate a data model whose functions read them
  this->sequencer.schedule_parameters[this->index_name] = this->current_index;
  this->sequencer.schedule_parameters[this->time_diff_name] = this->update_time_step/double(this->predictions_per_update);
  this->sequencer.schedule_parameters[this->time_name] = this->current_time;
}

EnsembleKalmanFilter::~EnsembleKalmanFilter()
{
  
  this->index.reset();
}

//Copy constructor for the EnsembleKalmanFilter class.
EnsembleKalmanFilter::EnsembleKalmanFilter(const EnsembleKalmanFilter &another)
:EnsembleKalman(another)
{
  this->make_copy(another);
}

void EnsembleKalmanFilter::operator=(const EnsembleKalmanFilter &another)
{
  if(this == &another){ //if a==a
    return;
  }

  this->index.reset();
  
  EnsembleKalman::operator=(another);
  this->make_copy(another);
}

LikelihoodEstimator* EnsembleKalmanFilter::duplicate() const
{
  return( new EnsembleKalmanFilter(*this));
}

EnsembleKalman* EnsembleKalmanFilter::ensemble_kalman_duplicate() const
{
  return( new EnsembleKalmanFilter(*this));
}

void EnsembleKalmanFilter::make_copy(const EnsembleKalmanFilter &another)
{
  //if (another.proposal_kernel!=NULL)
  // the transition kernel is owned by this filter's own HMMEnsembleFactors
  // (duplicated by EnsembleKalman::make_copy), not by the filter copied from
  this->transition_model_kernel = NULL;
  if (another.transition_model_kernel!=NULL)
    this->transition_model_kernel = dynamic_cast<HMMEnsembleFactors*>(this->ensemble_factors.get())->get_transition_kernel();
  
  if (another.index!=NULL)
    this->index.reset(another.index->duplicate());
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
  this->current_index = another.current_index;
  this->follows_caller_target = another.follows_caller_target;
  this->followed_variable = another.followed_variable;
  this->followed_anneal = another.followed_anneal;
  this->exchange_below = another.exchange_below;
  this->exchange_multiply = another.exchange_multiply;
  this->exchange_max = another.exchange_max;
  this->unbiased_density = another.unbiased_density;
  this->latent_variable = another.latent_variable;
  this->latent_log_density = another.latent_log_density;
  this->latent_draws = another.latent_draws;
  this->latent_sweeps = another.latent_sweeps;
  this->latent_random_numbers = another.latent_random_numbers;
  this->smoother_variables = another.smoother_variables;
  this->inner_states = another.inner_states;
  this->smoother_lag = another.smoother_lag;
  this->followed_steps = another.followed_steps; // (the same counter: shared)
  this->nested_records = another.nested_records; // (C2270: the same file)
  // (C2270) a copied output's record may need its update, before the copy's
  // next trial gives the filter the parameters again
  if (this->latent_log_density != NULL)
    this->latent_given = another.latent_given;
  this->lag = another.lag;

}

// double EnsembleKalmanFilter::estimate_log_likelihood(const List &inputs,
//                                                          const List &auxiliary_variables) const
// {
//   return this->func(inputs,this->observed_data);
// }

EnsembleKalmanOutput* EnsembleKalmanFilter::specific_run()
{
  EnsembleKalmanOutput* current_state = this->ensemble_kalman_initialise();
  this->ensemble_kalman_simulate(current_state);
  this->ensemble_kalman_evaluate(current_state);
  return current_state;
}

EnsembleKalmanOutput* EnsembleKalmanFilter::specific_ensemble_kalman_initialise()
{
  this->current_index = this->first_index;
  this->ensemble_factors->set_data(this->current_index, this->last_index);
  
  this->sequencer.schedule_parameters = Parameters();//this->time_name,this->current_time);
  this->sequencer.schedule_parameters[this->index_name] = this->current_index;
  this->sequencer.schedule_parameters[this->time_diff_name] = this->update_time_step/double(this->predictions_per_update);
  this->sequencer.schedule_parameters[this->time_name] = this->current_time;
  
  EnsembleKalmanOutput* output = new EnsembleKalmanOutput(this,
                                                          this->lag,
                                                          this->transform,
                                                          this->results_name);
  
  return output;
}

void EnsembleKalmanFilter::ensemble_kalman_simulate(EnsembleKalmanOutput* current_state)
{
  if (current_state->all_ensembles.size()==0)
  {
    VectorIndex index(this->current_index);
    // Simulate from the proposal.
    this->simulate_proposal(current_state,
                            &index);
  }
  else
  {
    // move (sometimes only do this when resample - to do this, adapt number of moves based on diversity of positions);
    Ensemble* current_ensemble = &current_state->back();
    Ensemble* next_ensemble = current_state->add_ensemble(this->ensemble_factors.get());
    
    this->the_worker->move(next_ensemble,
                           current_ensemble);
    
    current_state->increment_enk_iteration();
    
    // involves complete evaluation of weights using current adaptive param
  }
  
}

void EnsembleKalmanFilter::ensemble_kalman_evaluate(EnsembleKalmanOutput* current_state)
{
  if (!this->sequencer_limit_is_fixed)
  {
    ilike::stop("EnsembleKalmanFilter::evaluate - need to read in a parameter to determine last measurement index.");
  }
  else
  {
    this->current_index = this->first_index;
    this->ensemble_factors->set_data(this->current_index, this->last_index);
    
    this->sequencer.schedule_parameters = Parameters();//this->time_name,this->current_time);
    this->sequencer.schedule_parameters[this->index_name] = this->current_index;
  }
  
  this->ensemble_kalman_evaluate_smcfixed_part(current_state);
  this->ensemble_kalman_evaluate_smcadaptive_part_given_smcfixed(current_state);
}

void EnsembleKalmanFilter::ensemble_kalman_evaluate_smcfixed_part(EnsembleKalmanOutput* current_state)
{
}

// (C279) the filter's own condition for compact ensembles (the shared ones
// are EnsembleKalman::uses_compact_members): a transition to move with
bool EnsembleKalmanFilter::compact_conditions() const
{
  return this->transition_model_kernel != NULL;
}

// a member moved: its state from its row, the transition (k predictions, as
// move and move_reusing make them), and its rows in the next ensemble
void EnsembleKalmanFilter::move_compact_member_with(RandomNumberGenerator &rng,
                                                    const Ensemble* current_ensemble,
                                                    size_t i,
                                                    CompactMemberWork &work)
{
  // (C2070) the transition held by the work's factors (a parallel group's
  // copy, or the filter's own)
  ProposalKernel* transition = (work.factors == this->ensemble_factors.get()) ? this->transition_model_kernel :
    dynamic_cast<HMMEnsembleFactors*>(work.factors)->get_transition_kernel();
  this->compact_member_state(current_ensemble, i, *work.current);
  if (this->predictions_per_update == 1)
  {
    transition->move_into(rng, *work.current, NULL, *work.next);
    this->compact_member_rows_with(work, i, work.next->parameters);
  }
  else
  {
    // (C282) the intermediate positions need no measurement: the k moves are
    // made, and the measurement is simulated once, for the last position (as
    // in move())
    Particle moved = transition->move(rng, *work.current);
    for (size_t k = 1; k < this->predictions_per_update; ++k)
      moved = transition->move(rng, moved);
    this->compact_member_rows_with(work, i, moved.parameters);
  }
}

// (C277) a member's index, time and time difference are shared with the
// filter's schedule (merged in when it was made), but each run, and each
// SMC^2 step, replaces the schedule's object, so a member made before kept the
// old values: the data model, and the transition, read the first step's index
// and time throughout. Before the move, the member is pointed at the
// filter's current schedule, so the transition, the moved member and its
// measurement (simulated with the move) see this step's values. Values that
// no function reads are unaffected.
void EnsembleKalmanFilter::point_at_current_schedule(Particle &ensemble_member) const
{
  ensemble_member.parameters.merge_with_fixed(this->sequencer.schedule_parameters);
}

MoveOutput* EnsembleKalmanFilter::move(RandomNumberGenerator &rng,
                                       Particle &ensemble_member)
{
  this->point_at_current_schedule(ensemble_member);
  Particle moved_ensemble_member;
  if (this->predictions_per_update <= 1)
  {
    moved_ensemble_member = this->transition_model_kernel->move(rng,
                                                                ensemble_member);
  }
  else
  {
    // (C282) with several predictions per update, only the last position is
    // assimilated, so only it needs a predicted measurement (h(x) and its
    // noise). The intermediate positions are moved as bare parameters (a
    // particle without ensemble factor variables simulates no measurement);
    // the measurement is simulated once, after the last move, as move() would
    // have done.
    Particle intermediate;
    intermediate.parameters = ensemble_member.parameters;
    intermediate.proposals_to_transform_for_pointer = ensemble_member.proposals_to_transform_for_pointer;
    intermediate.proposals_to_find_gradient_for_pointer = ensemble_member.proposals_to_find_gradient_for_pointer;
    for (size_t i=1; i<this->predictions_per_update; ++i)
      intermediate = this->transition_model_kernel->move(rng, intermediate);
    moved_ensemble_member = this->transition_model_kernel->move(rng, intermediate);
    if ( (ensemble_member.ensemble_factor_variables!=NULL) &&
         (ensemble_member.ensemble_factor_variables->get_ensemble_factors()!=NULL) )
      moved_ensemble_member.simulate_ensemble_factor_variables(ensemble_member.ensemble_factor_variables->get_ensemble_factors());
    moved_ensemble_member.previous_self = &ensemble_member;
  }

  MoveOutput* moved_output = new SinglePointMoveOutput(std::move(moved_ensemble_member));
  
  return moved_output;
}

void EnsembleKalmanFilter::ensemble_kalman_evaluate_smcadaptive_part_given_smcfixed(EnsembleKalmanOutput* current_state)
{
  // set sequencer to have values from conditioned_on_parameters
  if (!this->sequencer_limit_is_fixed)
    ilike::stop("EnsembleKalmanFilter::evaluate_smcadaptive_part_given_smcfixed_smc - need fixed sequencer limit if we are not conditioning on parameters.");
  
  // If first step, then weight then check termination. What to do about find desired criterion and find next target? See below - make it different in first iteration?
  
  // iterate until stop.
  bool terminate = false;
  while (terminate==false)
  {
    current_state->log_likelihood = current_state->log_likelihood + this->assimilate(current_state, true);

    current_state->back().schedule_parameters = this->sequencer.schedule_parameters.deep_copy();
    
    current_state->set_llhd(current_state->log_likelihood);
    current_state->set_time();
    
    if (current_state->results_name!="")
    {
      current_state->write(results_name);
    }
    
    current_state->start_time = std::chrono::high_resolution_clock::now();
    
    // check termination, using sequencer
    if (this->check_termination())
    {
      current_state->terminate();
      break;
    }
    
    this->current_index = this->current_index+1;
    this->sequencer.schedule_parameters[this->index_name] = this->current_index;
    this->ensemble_factors->set_data(this->current_index, this->last_index);
    this->current_time = this->current_time + this->update_time_step;
    this->sequencer.schedule_parameters[this->time_diff_name] = this->update_time_step/double(this->predictions_per_update);
    this->sequencer.schedule_parameters[this->time_name] = this->current_time;
    
    this->ensemble_kalman_simulate(current_state);
    
  }
}

EnsembleKalmanOutput* EnsembleKalmanFilter::specific_run(const Parameters &conditioned_on_parameters_given)
{
  Parameters ilike_visible_storage; // (QM-13) without the caller's path variables
  const Parameters &conditioned_on_parameters = this->without_path(conditioned_on_parameters_given, ilike_visible_storage);
  EnsembleKalmanOutput* current_state = this->ensemble_kalman_initialise(conditioned_on_parameters);
  this->ensemble_kalman_simulate(current_state, conditioned_on_parameters);
  this->ensemble_kalman_evaluate(current_state, conditioned_on_parameters);
  
  return current_state;
}

EnsembleKalmanOutput* EnsembleKalmanFilter::specific_ensemble_kalman_initialise(const Parameters &parameters_given)
{
  Parameters ilike_visible_storage; // (QM-13) without the caller's path variables
  const Parameters &parameters = this->without_path(parameters_given, ilike_visible_storage);
  this->current_index = this->first_index;
  this->ensemble_factors->set_data(this->current_index, this->last_index);
  
  this->sequencer.schedule_parameters = Parameters();//this->time_name,this->current_time);
  this->sequencer.schedule_parameters[this->index_name] = this->current_index;
  this->sequencer.schedule_parameters[this->time_diff_name] = this->update_time_step/double(this->predictions_per_update);
  this->sequencer.schedule_parameters[this->time_name] = this->current_time;
  
  EnsembleKalmanOutput* output = new EnsembleKalmanOutput(this,
                                                          this->lag,
                                                          this->transform,
                                                          this->results_name);
  
  return output;
}

void EnsembleKalmanFilter::ensemble_kalman_simulate(EnsembleKalmanOutput* current_state,
                                                    const Parameters &conditioned_on_parameters_given)
{
  Parameters ilike_visible_storage; // (QM-13) without the caller's path variables
  const Parameters &conditioned_on_parameters = this->without_path(conditioned_on_parameters_given, ilike_visible_storage);
  // (C265) a following filter draws its initial ensemble when the output is
  // first evaluated, at the first time (follow_from_start)
  if (this->follows_caller_target)
    return;
  if (current_state->all_ensembles.size()==0)
  {
    // (C265) a new run starts at the first index and the initial time (both
    // were left where the previous run ended: the initial ensemble's index,
    // and a time that grew from run to run, as the particle filter's did
    // before C256)
    this->current_index = this->first_index;
    this->current_time = this->initial_time;
    VectorIndex index(this->current_index);
    // Simulate from the proposal.
    this->simulate_proposal(current_state,
                            &index,
                            conditioned_on_parameters);
  }
  else
  {
    // move (sometimes only do this when resample - to do this, adapt number of moves based on diversity of positions);
    Ensemble* current_ensemble = &current_state->back();
    Ensemble* next_ensemble = current_state->add_ensemble(this->ensemble_factors.get());
    
    this->the_worker->move(next_ensemble,
                           current_ensemble);
    
    current_state->increment_enk_iteration();
    // involves complete evaluation of weights using current adaptive param
  }
  
}

// (C264) as move (one prediction per update), the moved member built in a
// dropped ensemble's member: the same random numbers (the transition's
// simulate_into draws as its simulate does) and the same member
MoveOutput* EnsembleKalmanFilter::move_reusing(RandomNumberGenerator &rng,
                                               Particle &ensemble_member,
                                               MoveOutput* spare)
{
  SinglePointMoveOutput* output = dynamic_cast<SinglePointMoveOutput*>(spare);
  if ((output == NULL) || (this->predictions_per_update != 1))
  {
    delete spare;
    return this->move(rng, ensemble_member);
  }
  this->point_at_current_schedule(ensemble_member); // (C277)
  this->transition_model_kernel->move_into(rng, ensemble_member, NULL, output->back());
  return output;
}

MoveOutput* EnsembleKalmanFilter::subsample_move(RandomNumberGenerator &rng,
                                                 Particle &ensemble_member)
{
  
  Particle moved_ensemble_member;
  if (this->predictions_per_update <= 1)
  {
    moved_ensemble_member = this->transition_model_kernel->subsample_move(rng,
                                                                          ensemble_member);
  }
  else
  {
    // (C282) as move(): only the last position gets a measurement
    Particle intermediate;
    intermediate.parameters = ensemble_member.parameters;
    intermediate.proposals_to_transform_for_pointer = ensemble_member.proposals_to_transform_for_pointer;
    intermediate.proposals_to_find_gradient_for_pointer = ensemble_member.proposals_to_find_gradient_for_pointer;
    for (size_t i=1; i<this->predictions_per_update; ++i)
      intermediate = this->transition_model_kernel->subsample_move(rng, intermediate);
    moved_ensemble_member = this->transition_model_kernel->subsample_move(rng, intermediate);
    if ( (ensemble_member.ensemble_factor_variables!=NULL) &&
         (ensemble_member.ensemble_factor_variables->get_ensemble_factors()!=NULL) )
      moved_ensemble_member.subsample_simulate_ensemble_factor_variables(ensemble_member.ensemble_factor_variables->get_ensemble_factors());
    moved_ensemble_member.previous_self = &ensemble_member;
  }

  MoveOutput* moved_output = new SinglePointMoveOutput(std::move(moved_ensemble_member));
  
  return moved_output;
}

void EnsembleKalmanFilter::ensemble_kalman_evaluate(EnsembleKalmanOutput* current_state,
                                                    const Parameters &conditioned_on_parameters_given)
{
  Parameters ilike_visible_storage; // (QM-13) without the caller's path variables
  const Parameters &conditioned_on_parameters = this->without_path(conditioned_on_parameters_given, ilike_visible_storage);
  if (!this->sequencer_limit_is_fixed)
  {
    ilike::stop("EnsembleKalmanFilter::evaluate - setting limit with parameters not yet written.");
  }
  else
  {
    this->current_index = this->first_index;
    this->ensemble_factors->set_data(this->current_index, this->last_index);
    
    this->sequencer.schedule_parameters = Parameters();//this->time_name,this->current_time);
    this->sequencer.schedule_parameters[this->index_name] = this->current_index;
    this->sequencer.schedule_parameters[this->time_diff_name] = this->update_time_step/double(this->predictions_per_update);
    this->sequencer.schedule_parameters[this->time_name] = this->current_time;
  }
  
  this->ensemble_kalman_evaluate_smcfixed_part(current_state,
                                               conditioned_on_parameters);
  this->ensemble_kalman_evaluate_smcadaptive_part_given_smcfixed(current_state,
                                                                 conditioned_on_parameters);
}

void EnsembleKalmanFilter::ensemble_kalman_subsample_evaluate(EnsembleKalmanOutput* current_state,
                                                              const Parameters &conditioned_on_parameters_given)
{
  Parameters ilike_visible_storage; // (QM-13) without the caller's path variables
  const Parameters &conditioned_on_parameters = this->without_path(conditioned_on_parameters_given, ilike_visible_storage);
  if (!this->sequencer_limit_is_fixed)
  {
    ilike::stop("EnsembleKalmanFilter::evaluate - setting limit with parameters not yet written.");
  }
  else
  {
    this->current_index = this->first_index;
    this->ensemble_factors->set_data(this->current_index, this->last_index);
    
    this->sequencer.schedule_parameters = Parameters();//this->time_name,this->current_time);
    this->sequencer.schedule_parameters[this->index_name] = this->current_index;
    this->sequencer.schedule_parameters[this->time_diff_name] = this->update_time_step/double(this->predictions_per_update);
    this->sequencer.schedule_parameters[this->time_name] = this->current_time;
  }
  
  this->ensemble_kalman_subsample_evaluate_smcfixed_part(current_state,
                                                         conditioned_on_parameters);
  this->ensemble_kalman_subsample_evaluate_smcadaptive_part_given_smcfixed(current_state,
                                                                           conditioned_on_parameters);
}

void EnsembleKalmanFilter::ensemble_kalman_subsample_evaluate_smcfixed_part(EnsembleKalmanOutput* simulation,
                                                                            const Parameters &conditioned_on_parameters_given)
{
  Parameters ilike_visible_storage; // (QM-13) without the caller's path variables
  const Parameters &conditioned_on_parameters = this->without_path(conditioned_on_parameters_given, ilike_visible_storage);
  
}

void EnsembleKalmanFilter::ensemble_kalman_subsample_evaluate_smcadaptive_part_given_smcfixed(EnsembleKalmanOutput* current_state,
                                                                                              const Parameters &conditioned_on_parameters_given)
{
  Parameters ilike_visible_storage; // (QM-13) without the caller's path variables
  const Parameters &conditioned_on_parameters = this->without_path(conditioned_on_parameters_given, ilike_visible_storage);
  // set sequencer to have values from conditioned_on_parameters
  //if (!this->sequencer_limit_is_fixed)
  //  this->sequencer.set_next_with_parameter(conditioned_on_parameters);
  
  // If first step, then weight then check termination. What to do about find desired criterion and find next target? See below - make it different in first iteration?
  
  // iterate until stop.
  bool terminate = false;
  while (terminate==false)
  {
    current_state->log_likelihood = current_state->log_likelihood + this->assimilate(current_state, true);
    
    current_state->back().schedule_parameters = this->sequencer.schedule_parameters.deep_copy();
    
    current_state->set_llhd(current_state->log_likelihood);
    current_state->set_time();
    
    if (current_state->results_name!="")
    {
      current_state->write(results_name);
    }
    
    current_state->start_time = std::chrono::high_resolution_clock::now();

    // check termination, using sequencer
    if (this->check_termination())
    {
      current_state->terminate();
      break;
    }
    
    this->current_index = this->current_index+1;
    this->sequencer.schedule_parameters[this->index_name] = this->current_index;
    this->ensemble_factors->set_data(this->current_index, this->last_index);
    this->current_time = this->current_time + this->update_time_step;
    this->sequencer.schedule_parameters[this->time_diff_name] = this->update_time_step/double(this->predictions_per_update);
    this->sequencer.schedule_parameters[this->time_name] = this->current_time;
    
    this->ensemble_kalman_subsample_simulate(current_state,
                                             conditioned_on_parameters);
    
  }
  
}

void EnsembleKalmanFilter::ensemble_kalman_evaluate_smcfixed_part(EnsembleKalmanOutput* current_state,
                                                                  const Parameters &conditioned_on_parameters_given)
{
  Parameters ilike_visible_storage; // (QM-13) without the caller's path variables
  const Parameters &conditioned_on_parameters = this->without_path(conditioned_on_parameters_given, ilike_visible_storage);
}

void EnsembleKalmanFilter::ensemble_kalman_evaluate_smcadaptive_part_given_smcfixed(EnsembleKalmanOutput* current_state,
                                                                                    const Parameters &conditioned_on_parameters_given)
{
  Parameters ilike_visible_storage; // (QM-13) without the caller's path variables
  const Parameters &conditioned_on_parameters = this->without_path(conditioned_on_parameters_given, ilike_visible_storage);
  // (C269, PMMH P1) the transition's values that depend only on its declared
  // parameters, for this run
  if (this->transition_model_kernel != NULL)
    this->transition_model_kernel->prepare_for_parameters(conditioned_on_parameters);
  if (this->follows_caller_target)
  {
    this->follow_evaluate(current_state, conditioned_on_parameters);
    return;
  }
  // (C382) the run's random numbers: the moves' from the seed counter, the
  // measurement noise from the generator's running stream
  current_state->begin_run_stream(this->get_rng_pointer());
  current_state->begin_run_draw(this->get_seed_pointer());
  // (QM-12) the parameters the data's density may read
  if (this->latent_log_density != NULL)
    this->latent_given = conditioned_on_parameters;
  // (QM-13) each run's smoother starts empty
  current_state->smoothed.clear();
  // set sequencer to have values from conditioned_on_parameters
  //if (!this->sequencer_limit_is_fixed)
  //  this->sequencer.set_next_with_parameter(conditioned_on_parameters);
  
  // If first step, then weight then check termination. What to do about find desired criterion and find next target? See below - make it different in first iteration?
  
  // iterate until stop.
  bool terminate = false;
  while (terminate==false)
  {
    current_state->log_likelihood = current_state->log_likelihood + this->assimilate(current_state, true);
    
    current_state->back().schedule_parameters = this->sequencer.schedule_parameters.deep_copy();
    
    current_state->set_llhd(current_state->log_likelihood);
    current_state->set_time();
    
    if (current_state->results_name!="")
    {
      current_state->write(results_name);
    }
    
    current_state->start_time = std::chrono::high_resolution_clock::now();

    // (QM-6) stop when the estimate cannot reach the threshold: the log
    // estimate so far plus the bounds of the steps not yet assimilated (the
    // output is not a finished estimate: its proposal is rejected)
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
      // (C382) a finished run of a fixed sequence keeps its estimate (as a
      // particle filter's, C2), and the seeds the run used are recorded
      if (this->sequencer_limit_is_fixed)
      {
        current_state->estimate_complete = true;
        current_state->end_run_draw(this->get_seed_pointer());
      }
      break;
    }
    
    this->current_index = this->current_index+1;
    this->sequencer.schedule_parameters[this->index_name] = this->current_index;
    
    this->ensemble_factors->set_data(this->current_index, this->last_index);
    this->current_time = this->current_time + this->update_time_step;
    this->sequencer.schedule_parameters[this->time_diff_name] = this->update_time_step/double(this->predictions_per_update);
    this->sequencer.schedule_parameters[this->time_name] = this->current_time;
    
    this->ensemble_kalman_simulate(current_state,
                                   conditioned_on_parameters);
    
  }
  
}

void EnsembleKalmanFilter::ensemble_kalman_subsample_simulate(EnsembleKalmanOutput* current_state)
{
  if (current_state->all_ensembles.size()==0)
  {
    VectorIndex index(this->current_index);
    // Simulate from the proposal.
    this->simulate_proposal(current_state,
                            &index);
  }
  else
  {
    // move (sometimes only do this when resample - to do this, adapt number of moves based on diversity of positions);
    Ensemble* current_ensemble = &current_state->back();
    Ensemble* next_ensemble = current_state->add_ensemble(this->ensemble_factors.get());
    
    this->the_worker->subsample_move(next_ensemble,
                                     current_ensemble);
    
    current_state->increment_enk_iteration();
    // involves complete evaluation of weights using current adaptive param
  }
  
}

void EnsembleKalmanFilter::ensemble_kalman_subsample_simulate(EnsembleKalmanOutput* current_state,
                                                              const Parameters &conditioned_on_parameters_given)
{
  Parameters ilike_visible_storage; // (QM-13) without the caller's path variables
  const Parameters &conditioned_on_parameters = this->without_path(conditioned_on_parameters_given, ilike_visible_storage);
  if (current_state->all_ensembles.size()==0)
  {
    VectorIndex index(this->current_index);
    // Simulate from the proposal.
    this->simulate_proposal(current_state,
                            &index,
                            conditioned_on_parameters);
  }
  else
  {
    // move (sometimes only do this when resample - to do this, adapt number of moves based on diversity of positions);
    Ensemble* current_ensemble = &current_state->back();
    Ensemble* next_ensemble = current_state->add_ensemble(this->ensemble_factors.get());
    
    this->the_worker->subsample_move(next_ensemble,
                                     current_ensemble);
    
    current_state->increment_enk_iteration();
    // involves complete evaluation of weights using current adaptive param
  }
  
}

//void EnsembleKalmanFilter::evaluate(EnsembleKalmanOutput* current_state,
//                            const Parameters &conditioned_on_parameters)
//{
// unsure
// copied from KF??????

//void EnsembleKalmanFilter::subsample_evaluate(EnsembleKalmanOutput* current_state,
//                                    const Parameters &conditioned_on_parameters)
//{
// unsure
// copied from KF??????

bool EnsembleKalmanFilter::check_termination() const
{
  return(this->current_index==this->last_index);
}

// --- SMC^2 with an ensemble Kalman filter (dev/plan.md 3.21 (c2''')) ----------

void EnsembleKalmanFilter::set_follows_caller_target(const std::string &fraction_variable, bool anneal)
{
  this->follows_caller_target = true;
  this->followed_variable = fraction_variable;
  this->followed_anneal = anneal;
  this->smcfixed_flag = false; // (the value changes along the caller's sequence)
}

// the filter's shared state for an output's step: the index, time and data of
// observation step + 1 (as the full run sets them)
void EnsembleKalmanFilter::follow_set_time_step(size_t step)
{
  this->current_index = this->first_index + step;
  this->current_time = this->initial_time + double(step)*this->update_time_step;
  this->ensemble_factors->set_data(this->current_index, this->last_index);
  this->sequencer.schedule_parameters = Parameters();
  this->sequencer.schedule_parameters[this->index_name] = this->current_index;
  this->sequencer.schedule_parameters[this->time_diff_name] = this->update_time_step/double(this->predictions_per_update);
  this->sequencer.schedule_parameters[this->time_name] = this->current_time;
}

// the next observation's log-likelihood increment from the output's ensemble
// (already moved to that time; its measurement noise drawn with the move):
// packing and the measurement covariances are recomputed from the members,
// so a trial can be repeated
double EnsembleKalmanFilter::follow_increment(EnsembleKalmanOutput* current_state)
{
  return this->assimilate(current_state, false);
}

// (C278) The update with the current observation. With one measurement
// factor: pack, the measurement covariances, the log-likelihood increment and
// the gains, then (commit) the shift and unpack, as before. With several
// factors, one pass per factor (the factors' noises are independent, so
// conditioning on all of them is conditioning on the first, then on the second
// given the first, ...): factor j is made the active one; for j > 0 the
// members' predicted measurements for factor j are recomputed from their
// shifted states (h(x) again; the noise drawn with the move is kept, so no
// random numbers); then the pass as for one factor. The increments add up to
// the joint density. Before C278 all factors were taken from the same
// ensemble, which gave the product of their marginal densities and gains that
// ignored the other factors (and the square-root and adjustment shifters kept
// only the last factor's shift). Without commit (an SMC^2 trial, which may be
// repeated) the members are shifted for the later factors' passes and then
// put back: their packed positions restored and unpacked, and the predicted
// measurements recomputed from them (the same numbers).
// (dev/algorithms/kalman.md QM-5) the log density of the current
// observation given the past: the plug-in N(y; mean, covariance) of the
// (QM-6, the ensemble MCMC paper's early rejection) the log estimate is the
// sum over the steps of each step's log density N(y_t; m_t, C_t + R_t), and
// each is at most -log det(2 pi R_t)/2 whatever the ensemble. So after step t
// the final log estimate is at most the log estimate so far plus the bounds
// of the later steps: once that is below the threshold the proposal must be
// rejected, and the rest of the run is not needed. Only where every factor's
// R reads parameters only (it can then be found before the run), and not for
// the unbiased estimate (Ghurye & Olkin's estimate has no such bound) nor a
// filter that follows a caller's tempering.
void EnsembleKalmanFilter::set_random_numbers(int random_numbers_in)
{
  this->random_numbers = random_numbers_in;
  this->rqmc_points.scramble = (random_numbers_in == 0) ? int(RQMCPoints::owen) : random_numbers_in;
  if (random_numbers_in == 0)
    return;
  if (this->correlated)
    ilike::stop("The ensemble Kalman filter with random_numbers = rqmc gives new quasi-random points to each run: it cannot also carry "
               "its random numbers from one estimate to the next (correlated = …).");
  if (this->unbiased_density)
    ilike::stop("The ensemble Kalman filter with random_numbers = rqmc cannot use estimator = unbiased_gaussian: that estimate is "
               "unbiased only when the members' predicted measurements are independent, and quasi-random points are not.");
}

bool EnsembleKalmanFilter::defers_simulation() const
{
  // (QM-12: with a latent observation the Gaussian factor's bound does not bound the data's density)
  return !this->follows_caller_target && this->sequencer_limit_is_fixed && !this->unbiased_density && (this->latent_log_density == NULL) &&
    (this->ensemble_factors != NULL) && this->ensemble_factors->measurement_maximum_known() &&
    (this->last_index >= this->first_index);
}

double EnsembleKalmanFilter::run_with_threshold(EnsembleKalmanOutput* simulation,
                                                const Parameters &conditioned_on_parameters_given,
                                                double threshold,
                                                bool &below)
{
  Parameters ilike_visible_storage; // (QM-13) without the caller's path variables
  const Parameters &conditioned_on_parameters = this->without_path(conditioned_on_parameters_given, ilike_visible_storage);
  below = false;
  if (!this->defers_simulation())
    return simulation->evaluate(conditioned_on_parameters);
  // the bound at each step (the factors' data and the step's index and time
  // set for it), then the sums of the bounds of the steps from k on
  size_t T = this->last_index - this->first_index + 1;
  this->stop_remaining.assign(T + 1, 0.0);
  Parameters at_step = conditioned_on_parameters.deep_copy();
  double time = this->initial_time;
  for (size_t k = 0; k < T; ++k)
  {
    size_t step = this->first_index + k;
    this->ensemble_factors->set_data(step, this->last_index);
    if (!this->index_name.empty())
      at_step[this->index_name] = arma::mat(1, 1, arma::fill::value(double(step)));
    if (!this->time_name.empty())
      at_step[this->time_name] = arma::mat(1, 1, arma::fill::value(time));
    if (!this->time_diff_name.empty())
      at_step[this->time_diff_name] = arma::mat(1, 1, arma::fill::value(this->update_time_step/double(this->predictions_per_update)));
    this->stop_remaining[k] = this->ensemble_factors->log_measurement_maximum(at_step);
    time = time + this->update_time_step;
  }
  this->ensemble_factors->set_data(this->first_index, this->last_index); // (back to the first step)
  for (size_t k = T; k > 0; --k)
    this->stop_remaining[k - 1] = this->stop_remaining[k - 1] + this->stop_remaining[k];
  this->stop_threshold = threshold;
  this->threshold_stopped = false;
  this->threshold_active = true;
  double value = simulation->evaluate(conditioned_on_parameters);
  this->threshold_active = false;
  if (this->threshold_stopped)
  {
    below = true;
    return -arma::datum::inf;
  }
  return value;
}

// predicted measurements, or (estimator = unbiased_gaussian) Ghurye & Olkin's
// unbiased estimate from the same members (the inversion form at an inverse
// incremental temperature of 1, where its tempering terms vanish). Either way
// the Kalman gains are the plug-in ones, so the shift is unchanged.
double EnsembleKalmanFilter::step_log_density(EnsembleKalmanOutput* current_state)
{
  if (this->unbiased_density)
    return current_state->calculate_unbiased_inversion_latest_log_normalising_constant_ratio(1.0);
  return current_state->calculate_latest_log_normalising_constant_ratio();
}

double EnsembleKalmanFilter::assimilate(EnsembleKalmanOutput* current_state, bool commit)
{
  // (QM-12) non-Gaussian data through a latent Gaussian observation
  if (this->latent_log_density != NULL)
    return this->latent_assimilate(current_state, commit);
  Ensemble* ensemble = &current_state->back();
  size_t J = this->ensemble_factors->number_of_measurement_factors();
  if (J <= 1)
  {
    this->the_worker->pack(ensemble);
    this->find_measurement_covariances(current_state);
    double increment = this->step_log_density(current_state);
    if (commit)
    {
      // (QM-13) the forecast, for the smoother
      std::vector<arma::colvec> forecast;
      if (!this->smoother_variables.empty())
        forecast = ensemble->partially_packed_members_col;
      this->the_worker->shift(ensemble, 1.0);
      if (!this->smoother_variables.empty())
        this->smoother_step(current_state, forecast);
      this->the_worker->unpack(ensemble);
    }
    if (ensemble->compact)
      ensemble->release_packed_working_copies(); // (C279: the rows are what it keeps)
    return increment;
  }

  // (C279) a compact ensemble's members are its rows: factor j's predicted
  // measurements are recomputed from the (shifted) rows through a scratch
  // member, keeping the noise rows
  if (ensemble->compact)
  {
    this->compact_current = Particle();
    this->compact_current.parameters = ensemble->compact_fixed_parameters;
    this->compact_current.parameters.merge_with_fixed(this->sequencer.schedule_parameters);
  }
  auto recompute = [&](size_t j)
  {
    if (ensemble->compact)
    {
      for (size_t m = 0; m < ensemble->size(); ++m)
      {
        this->compact_member_state(ensemble, m, this->compact_current);
        ensemble->compact_measurement_states[j].row(m) =
          this->ensemble_factors->compact_measurement_state(j, this->compact_current.parameters).t();
      }
      return;
    }
    for (size_t m = 0; m < ensemble->members.size(); ++m)
    {
      Particle &member = ensemble->members[m]->back();
      if (!member.ensemble_factor_variables->recompute_measurement_state(j, member.parameters))
        ilike::stop("enkf: with several measurement factors, each must be a Gaussian data model (linear_gaussian or nonlinear_gaussian).");
    }
  };

  std::vector<arma::colvec> original_positions;
  std::vector<arma::colvec> first_forecast; // (QM-13)
  double increment = 0.0;
  for (size_t j = 0; j < J; ++j)
  {
    this->ensemble_factors->set_active_measurement_factor(int(j));
    if (j > 0)
    {
      this->the_worker->unpack(ensemble);
      recompute(j);
    }
    this->the_worker->pack(ensemble);
    if ((j == 0) && !commit)
      original_positions = ensemble->partially_packed_members_col;
    if ((j == 0) && commit && !this->smoother_variables.empty())
      first_forecast = ensemble->partially_packed_members_col;
    this->find_measurement_covariances(current_state);
    increment += this->step_log_density(current_state);
    this->the_worker->shift(ensemble, 1.0);
  }
  if (commit)
  {
    // (QM-13) the smoother, on the step's whole increment (all the passes)
    if (!this->smoother_variables.empty())
      this->smoother_step(current_state, first_forecast);
    this->the_worker->unpack(ensemble);
  }
  else
  {
    ensemble->partially_packed_members_col = original_positions;
    this->the_worker->unpack(ensemble);
    for (size_t j = 1; j < J; ++j)
      recompute(j);
  }
  this->ensemble_factors->set_active_measurement_factor(-1);
  ensemble->log_normalising_constant_ratio = increment; // (the sum of the passes)
  if (ensemble->compact)
    ensemble->release_packed_working_copies();
  return increment;
}

double EnsembleKalmanFilter::follow_trial_value(EnsembleKalmanOutput* current_state,
                                                const Parameters &conditioned_on_parameters,
                                                size_t k, double r)
{
  double value = current_state->committed_log_likelihood;
  if (value == -arma::datum::inf)
    return value;
  if (this->latent_log_density != NULL)
    this->latent_given = conditioned_on_parameters; // (QM-12)
  current_state->trial_share = 0.0;
  switch (caller_trial(current_state->followed_steps, k, r))
  {
    case CallerTrial::committed:
      return value;
    case CallerTrial::next:
      current_state->trial_share = (r > 0.0) ? r : 1.0; // (C2270)
      // (C2330) the increment does not depend on the caller's target: worked
      // out once, and kept until the observation is committed
      if (!current_state->next_increment_known)
      {
        this->follow_set_time_step(current_state->followed_steps);
        current_state->next_increment = this->follow_increment(current_state);
        current_state->next_increment_known = true;
      }
      return value + ((r > 0.0) ? r : 1.0)*current_state->next_increment;
    default:
      ilike::stop(caller_trial_too_far_message());
  }
  return value;
}

// keep the next observation: its increment, the update (shift) and unpack,
// then (unless it was the last) the move to the next time
void EnsembleKalmanFilter::follow_commit(EnsembleKalmanOutput* current_state,
                                         const Parameters &conditioned_on_parameters)
{
  size_t step = current_state->followed_steps;
  this->follow_set_time_step(step);
  if (this->latent_log_density != NULL)
    this->latent_given = conditioned_on_parameters; // (QM-12)
  current_state->committed_log_likelihood += this->assimilate(current_state, true);
  current_state->back().schedule_parameters = this->sequencer.schedule_parameters.deep_copy();
  current_state->log_likelihood = current_state->committed_log_likelihood;
  current_state->set_llhd(current_state->committed_log_likelihood);
  current_state->set_time();
  current_state->followed_steps = step + 1;
  current_state->trial_share = 0.0;
  current_state->next_increment_known = false;
  if (current_state->followed_steps > *this->followed_steps)
    *this->followed_steps = current_state->followed_steps;
  if ((current_state->followed_steps < this->observations()) && (current_state->committed_log_likelihood != -arma::datum::inf))
  {
    this->follow_set_time_step(step + 1);
    Ensemble* current_ensemble = &current_state->back();
    Ensemble* next_ensemble = current_state->add_ensemble(this->ensemble_factors.get());
    this->the_worker->move(next_ensemble, current_ensemble);
    current_state->increment_enk_iteration();
  }
}

void EnsembleKalmanFilter::set_nested_output()
{
  this->nested_records = std::make_shared<NestedRecords>();
}

void EnsembleKalmanFilter::add_updated_copy(EnsembleKalmanOutput* current_state)
{
  this->follow_set_time_step(current_state->followed_steps);
  current_state->all_ensembles.push_back(Ensemble(current_state->all_ensembles.back()));
  try
  {
    this->assimilate(current_state, true);
  }
  catch (...)
  {
    current_state->all_ensembles.pop_back();
    throw;
  }
}

// (smc2.md CF, continue_SMC) A continuation of an SMC over the data. The
// stored run's record of this output is its latest ensemble with the number
// of observations committed, c. Either c is the run's last observation (its
// SMC committed it: the ensemble is updated by it and, with no observation
// left, not moved on), or c is one fewer (the ensemble moved on to the last
// observation and weighted there by a trial, not yet committed: runs stored
// before C2270, which records the ensemble updated by it, c the last). The output is
// made again with that ensemble: the members take the stored states, and
// their predicted measurements are simulated again from them (as when
// members are given to a run).
// - With c the last observation, everything the filter does next depends
//   only on the members' states: as follow_commit does, they are moved on to
//   the next time (the measurements just simulated are not used).
// - With c one fewer, the next step uses the members' predicted measurements
//   for observation c + 1. If the estimate does not depend on anything drawn
//   with them, a redrawn part is a fresh draw from its own law given the
//   rest, as in the stored run. That is checked: the trial at observation
//   c + 1 must give the stored estimate again, or the continuation is refused.
void EnsembleKalmanFilter::restore_following(EnsembleKalmanOutput* current_state, const Parameters &conditioned_on_parameters,
                                             const arma::mat &points, double log_likelihood, double committed_log_likelihood,
                                             size_t committed)
{
  if (!this->follows_caller_target)
    ilike::stop("continue_SMC: an ensemble Kalman filter is continued only when the SMC's data sequence takes in its observations.");
  const bool weighted_only = (log_likelihood != committed_log_likelihood);
  if ((committed == 0) || (committed + (weighted_only ? 1 : 0) > this->observations()))
    ilike::stop("continue_SMC: the stored run took in " + std::to_string(committed + (weighted_only ? 1 : 0)) +
               " of the filter's observations, and the filter now has " + std::to_string(this->observations()) + ".");
  const size_t M = this->number_of_ensemble_members;
  const std::vector<std::pair<size_t, size_t>> &ranges = this->packing_instructions.states_start_and_end;
  const size_t S = ranges.empty() ? 0 : ranges.back().second + 1;
  if ((points.n_cols != M) || (points.n_rows != S))
    ilike::stop("continue_SMC: the stored ensembles have " + std::to_string(points.n_cols) + " members of " + std::to_string(points.n_rows) +
               " numbers, and the filter's have " + std::to_string(M) + " of " + std::to_string(S) + ".");
  std::vector<Parameters> members(M);
  for (size_t i = 0; i < M; ++i)
    for (size_t j = 0; j < this->packing_instructions.states_names.size(); ++j)
      members[i][this->packing_instructions.states_names[j]] = this->packing_instructions.state(j, points.col(i));
  // the ensemble at the time of observation c (updated by it) or c + 1 (predicted)
  if (this->transition_model_kernel != NULL)
    this->transition_model_kernel->prepare_for_parameters(conditioned_on_parameters); // (C269)
  this->follow_set_time_step(weighted_only ? committed : committed - 1);
  current_state->all_ensembles.clear();
  current_state->llhds.clear();
  current_state->times.clear();
  std::vector<Parameters> given = std::move(this->initial_ensemble);
  const bool given_flag = this->proposed_particles_inputted;
  this->initial_ensemble = members;
  this->proposed_particles_inputted = true;
  try
  {
    VectorIndex index(this->current_index);
    this->simulate_proposal(current_state, &index, conditioned_on_parameters);
  }
  catch (...)
  {
    this->initial_ensemble = std::move(given);
    this->proposed_particles_inputted = given_flag;
    throw;
  }
  this->initial_ensemble = std::move(given);
  this->proposed_particles_inputted = given_flag;
  current_state->back().schedule_parameters = this->sequencer.schedule_parameters.deep_copy();
  current_state->followed_steps = committed;
  current_state->next_increment_known = false;
  current_state->committed_log_likelihood = committed_log_likelihood;
  current_state->log_likelihood = committed_log_likelihood;
  current_state->caught_up = true;
  current_state->set_llhd(committed_log_likelihood);
  current_state->set_time();
  if (committed > *this->followed_steps)
    *this->followed_steps = committed;
  if (weighted_only)
  {
    double value = this->follow_trial_value(current_state, conditioned_on_parameters, committed + 1, 0.0);
    if (!(std::fabs(value - log_likelihood) <= 1e-8*std::max(1.0, std::fabs(log_likelihood))))
      ilike::stop("continue_SMC: the ensemble Kalman filter's estimate at the stored run's end (" + std::to_string(log_likelihood) +
                 ") is not reproduced from its members' states (" + std::to_string(value) + "): its members' measurements are drawn " +
                 "with them, and the stored run does not keep those draws, so it cannot be continued.");
    current_state->log_likelihood = log_likelihood;
  }
  else if (committed < this->observations())
  {
    // as follow_commit does after an update: the move to the next time
    this->follow_set_time_step(committed);
    Ensemble* current_ensemble = &current_state->back();
    Ensemble* next_ensemble = current_state->add_ensemble(this->ensemble_factors.get());
    this->the_worker->move(next_ensemble, current_ensemble);
    current_state->increment_enk_iteration();
  }
}

// a new output: the initial ensemble at the first time, then the
// observations committed so far, then a trial at the caller's target
void EnsembleKalmanFilter::follow_from_start(EnsembleKalmanOutput* current_state,
                                             const Parameters &conditioned_on_parameters)
{
  size_t k;
  double r;
  caller_tempering_point(conditioned_on_parameters[this->followed_variable][0], this->observations(),
                         this->followed_anneal, k, r);
  size_t committed = std::min(*this->followed_steps, k);
  current_state->followed_steps = 0;
  current_state->next_increment_known = false;
  current_state->committed_log_likelihood = 0.0;
  current_state->log_likelihood = 0.0;
  // (QM-12) the latent steps' seed for this run
  current_state->latent_follow_seed = uint64_t((*this->get_rng_pointer())());
  this->follow_set_time_step(0);
  if (current_state->all_ensembles.size()==0)
  {
    VectorIndex index(this->current_index);
    this->simulate_proposal(current_state, &index, conditioned_on_parameters);
  }
  while ((current_state->followed_steps < committed) && (current_state->committed_log_likelihood != -arma::datum::inf))
    this->follow_commit(current_state, conditioned_on_parameters);
  current_state->caught_up = true;
  current_state->log_likelihood = this->follow_trial_value(current_state, conditioned_on_parameters, k, r);
}

void EnsembleKalmanFilter::follow_evaluate(EnsembleKalmanOutput* current_state,
                                           const Parameters &conditioned_on_parameters)
{
  if (!current_state->caught_up)
  {
    this->follow_from_start(current_state, conditioned_on_parameters);
    return;
  }
  size_t k;
  double r;
  caller_tempering_point(conditioned_on_parameters[this->followed_variable][0], this->observations(),
                         this->followed_anneal, k, r);
  current_state->log_likelihood = this->follow_trial_value(current_state, conditioned_on_parameters, k, r);
}

// the caller's move stage: commit the next observation once it is whole; the
// value stays the one at the caller's current target
void EnsembleKalmanFilter::advance_at_caller_target_enk(EnsembleKalmanOutput* current_state,
                                                        const Parameters &conditioned_on_parameters)
{
  if (!this->follows_caller_target || !current_state->caught_up)
    return;
  if (this->transition_model_kernel != NULL)
    this->transition_model_kernel->prepare_for_parameters(conditioned_on_parameters); // (C269)
  size_t k;
  double r;
  caller_tempering_point(conditioned_on_parameters[this->followed_variable][0], this->observations(),
                         this->followed_anneal, k, r);
  if ((current_state->committed_log_likelihood != -arma::datum::inf) && (k == current_state->followed_steps + 1) && (r == 0.0))
    this->follow_commit(current_state, conditioned_on_parameters);
  current_state->log_likelihood = this->follow_trial_value(current_state, conditioned_on_parameters, k, r);
}

// --- SMC^2's exchange step for the ensemble size (C267) ----------------------

void EnsembleKalmanFilter::set_exchange(double below, double multiply, size_t maximum)
{
  this->exchange_below = below;
  this->exchange_multiply = multiply;
  this->exchange_max = maximum;
}

size_t EnsembleKalmanFilter::exchange_size(double acceptance_rate, const Parameters &caller_parameters) const
{
  if (!this->has_exchange() || !this->follows_caller_target)
    return 0;
  size_t k;
  double r;
  caller_tempering_point(caller_parameters[this->followed_variable][0], this->observations(),
                         this->followed_anneal, k, r);
  return caller_exchange_size(this->number_of_ensemble_members, acceptance_rate, this->exchange_below,
                              this->exchange_multiply, this->exchange_max, r);
}

// a new ensemble size for the outputs made from now on (each output copies
// this filter when it is made): the worker's per-member vector follows it
void EnsembleKalmanFilter::set_number_of_inner_particles(size_t number_of_inner_particles_in)
{
  if (number_of_inner_particles_in == this->number_of_ensemble_members)
    return;
  this->number_of_ensemble_members = number_of_inner_particles_in;
  SequentialEnsembleKalmanWorker* worker = dynamic_cast<SequentialEnsembleKalmanWorker*>(this->the_worker.get());
  if (worker == NULL)
    ilike::stop("SMC^2: the exchange step needs the ensemble filter's sequential worker.");
  worker->resize_for_members();
}

// (C270) this filter and its measurement estimators draw from rng_in, seed_in
void EnsembleKalmanFilter::redirect_random_numbers(RandomNumberGenerator* rng_in, size_t* seed_in)
{
  LikelihoodEstimator::redirect_random_numbers(rng_in, seed_in);
  if (this->ensemble_factors != NULL)
    this->ensemble_factors->redirect_random_numbers(rng_in, seed_in);
}

// (dev/algorithms/kalman.md QM-12; Katzfuss, Stroud & Wikle 2020, eq. 21 and
// Algorithm 3, GEnKF) a step with data z whose density f(z | w) is given a
// latent Gaussian observation w ~ N(H x, R), the one measurement factor (its
// data w a placeholder). The filter's predictive of w is N(mean, S), S =
// Cyy + R, from the forecast members as for Gaussian data.
// - The step's density: the mean of f(z | y_k) over K draws y_k ~ N(mean, S)
//   (an estimate of the integral of f against the predictive).
// - The update (commit): each member i has a pseudo-observation y_i of w,
//   started at its own perturbed predicted measurement s_i. A sweep draws a
//   forecast partner j for each member (a random permutation, so each
//   forecast member is used once), moves the state to F_j + K (y_i - s_j)
//   (the stochastic EnKF update with y_i observed), and redraws y_i given that
//   state and z: an independence Metropolis step from N(h, R), accepted with
//   probability min(1, f(z | y') / f(z | y_i)), whose target is
//   f(z | y) N(y; h, R); h = m_j + G (y_i - s_j) is the updated state's
//   predicted measurement by the ensemble's linearisation (G = Cyy S^-1, as
//   K = Cxy S^-1 moves the state). After the last sweep each state is moved
//   once more with its final y_i.
double EnsembleKalmanFilter::latent_assimilate(EnsembleKalmanOutput* current_state, bool commit)
{
  const std::string who = "enkf with data whose density reads " + this->latent_variable + " (a latent Gaussian observation)";
  if (this->ensemble_factors->number_of_measurement_factors() != 1)
    ilike::stop(who + ": the model has one Gaussian measurement factor, whose data is " + this->latent_variable + ".");
  Ensemble* ensemble = &current_state->back();
  this->the_worker->pack(ensemble);
  this->find_measurement_covariances(current_state);
  MeasurementCovarianceEstimator* measurement = this->ensemble_factors->get_measurement_covariance_estimator(0);
  if ((measurement == NULL) || (measurement->get_current_data() == NULL))
    ilike::stop(who + ": its Gaussian measurement factor is not available.");
  const Data &slice = *measurement->get_current_data();
  const arma::mat S = measurement->get_unconditional_measurement_covariance(ensemble->Cyys[0], 1.0);
  const arma::mat R = measurement->get_Cygivenx();
  arma::mat S_inverse;
  if (!arma::inv_sympd(S_inverse, S))
    ilike::stop(who + ": the predictive covariance of " + this->latent_variable + " is not positive definite at index " +
               std::to_string(this->current_index) + ".");
  const arma::mat K = ensemble->Cxys[0] * S_inverse;
  const arma::mat G = ensemble->Cyys[0] * S_inverse;
  ensemble->kalman_gains.assign(1, K);
  RandomNumberGenerator &rng = *this->get_rng_pointer();
  // (QM-12 with correlated = crank_nicolson(sd = s)) the step's random
  // numbers are auxiliary variables of the chain: normals stored for this
  // update (one vector, read in a fixed order: the draws, the resampling
  // uniform, then each sweep's permutation and Metropolis normals and
  // acceptance uniforms, then the final permutation), moved by the
  // proposal's Crank-Nicolson step with the members' (the output's
  // prepare_member_seeds); a uniform is Phi of a normal, so it moves
  // continuously too. Without it, they are drawn from the generator.
  const bool stored = (this->crank_nicolson_sd > 0.0) && (this->cn_latent != NULL);
  // (QM-12 with correlated = true) the latent step's numbers from its own
  // seed (the last of member_seeds), kept between proposals and refreshed as
  // a member's is, a stream per step
  const size_t N_members = this->number_of_ensemble_members;
  const bool seeded = !stored && this->correlated && (this->member_seeds != NULL) && (this->member_seeds->size() > N_members);
  RandomNumberGenerator latent_generator(rng);
  if (seeded)
    latent_generator.seed(uint64_t((*this->member_seeds)[N_members] + (this->current_index - this->first_index + 1) * 0xbf58476d1ce4e5b9ULL));
  // (QM-12 in SMC^2) following the caller's sequence, a step is tried, maybe
  // several times, and then committed: its numbers from the run's seed and
  // the step, so that every trial and the commit give the same increment
  // (copies made by the caller's resampling share these numbers; their
  // members' moves still differ)
  const bool following = this->follows_caller_target && !stored && !seeded;
  if (following)
    latent_generator.seed(uint64_t(current_state->latent_follow_seed + (this->current_index - this->first_index + 1) * 0x94d049bb133111ebULL));
  RandomNumberGenerator &step_rng = (seeded || following) ? latent_generator : rng;
  arma::colvec* latent_store = NULL;
  size_t latent_next = 0;
  if (stored)
  {
    const size_t step = this->current_index - this->first_index;
    if (this->cn_latent->size() <= step)
      this->cn_latent->resize(step + 1);
    latent_store = &(*this->cn_latent)[step];
  }
  auto next_normal = [&]() -> double {
    if (!stored)
      return rnorm(step_rng);
    if (latent_next >= latent_store->n_elem)
    {
      const arma::uword old = latent_store->n_elem;
      latent_store->resize(old + 64);
      for (arma::uword k = old; k < latent_store->n_elem; ++k)
        (*latent_store)(k) = rnorm(rng);
    }
    return (*latent_store)(latent_next++);
  };
  auto next_uniform = [&]() -> double {
    if (!stored)
      return runif(step_rng);
    return std::min(std::max(R::pnorm(next_normal(), 0.0, 1.0, 1, 0), 1e-300), 1.0 - 1e-16);
  };
  Parameters at = this->latent_given;
  at.merge_with_fixed(this->sequencer.schedule_parameters);
  auto log_f = [&](const arma::colvec &y) {
    at.overwrite_variable(this->latent_variable, arma::mat(y));
    return this->latent_log_density(at, slice);
  };
  // the step's density
  arma::mat S_lower, R_lower;
  if (!arma::chol(S_lower, S, "lower") || !arma::chol(R_lower, R, "lower"))
    ilike::stop(who + ": a covariance of " + this->latent_variable + " is not positive definite at index " + std::to_string(this->current_index) + ".");
  const arma::colvec mean = ensemble->myys[0];
  const size_t d = mean.n_elem;
  arma::colvec log_values(this->latent_draws);
  // the draws' normals: by default the points of a scrambled Sobol' point
  // set in w's dimension, a new randomisation at each step (an unbiased
  // estimate of the integral, far less variable for a smooth integrand of
  // low dimension, abc.md QM-A E4); or independent
  RQMCPoints points;
  // (with stored normals the draws are among them: the points' randomisation
  // cannot be moved continuously, as kalman.md QM-3 / C899 found)
  const bool quasi_random = (this->latent_random_numbers != 0) && !stored;
  if (quasi_random)
  {
    if (d > RQMCPoints::maximum_coordinates())
      ilike::stop(who + ": " + this->latent_variable + " has " + std::to_string(d) + " elements, more than the quasi-random points' " +
                 std::to_string(RQMCPoints::maximum_coordinates()) + " coordinates (latent_random_numbers = independent).");
    points.key = step_rng();
    points.scramble = this->latent_random_numbers;
  }
  std::vector<arma::colvec> draws(this->latent_draws);
  for (size_t k = 0; k < this->latent_draws; ++k)
  {
    arma::colvec e(d);
    for (size_t r = 0; r < d; ++r)
      e(r) = quasi_random ? points.normal(0, uint32_t(r), uint32_t(k)) : next_normal();
    draws[k] = mean + S_lower * e;
    log_values(k) = log_f(draws[k]);
    // (QM-12 with QM-5) estimator = unbiased_gaussian: each draw weighted by
    // the unbiased estimate of the Gaussian predictive's density over the
    // density it was drawn from, so that, given the ensemble, the average is
    // unbiased for the integral of f(z | y) against that estimate, and so
    // (the estimate being unbiased at every y) for the latent likelihood
    // when the forecast is Gaussian
    if (this->unbiased_density)
      log_values(k) += ensemble->log_unbiased_gaussian_density(std::vector<size_t>(1, 0), draws[k], 1.0) - dmvnorm(draws[k], mean, S);
  }
  const double increment = log_sum_exp(log_values) - std::log(double(this->latent_draws));
  ensemble->log_normalising_constant_ratio = increment;
  if (!commit)
  {
    if (ensemble->compact)
      ensemble->release_packed_working_copies();
    return increment;
  }
  // the update: the forecast columns, shift terms and predicted measurements
  const size_t N = ensemble->partially_packed_members_col.size();
  const std::vector<arma::colvec> F = ensemble->partially_packed_members_col;
  std::vector<arma::colvec> s(N), m(N);
  for (size_t i = 0; i < N; ++i)
  {
    m[i] = ensemble->packed_measurement_states[0].row(i).t();
    if (ensemble->compact)
      s[i] = this->ensemble_factors->compact_shift(0, arma::colvec(ensemble->compact_measurement_states[0].row(i).t()),
                                                   arma::colvec(ensemble->compact_noise[0].row(i).t()), 1.0);
    else
      s[i] = ensemble->members[i]->back().ensemble_factor_variables->get_shifts(1.0)[0];
  }
  // the pseudo-observations' starting values: resampled from the step
  // density's draws (from the predictive of w) by their weights f(z | y_k),
  // so approximately p(w | z) under the filter's Gaussian predictive (the
  // members' own perturbed predictions, the first start, were the prior's,
  // and 5 sweeps from there had not converged: on a Gaussian model the
  // log-likelihood was 2.6 too low); systematic resampling. The sweeps then
  // make them exact draws given each member's state and z
  std::vector<arma::colvec> y(N);
  std::vector<double> log_f_y(N);
  {
    arma::colvec w = arma::exp(log_values - log_values.max());
    w = w / arma::accu(w);
    const double u0 = next_uniform();
    double cumulative = w(0);
    size_t k = 0;
    for (size_t i = 0; i < N; ++i)
    {
      const double target = (double(i) + u0) / double(N);
      while ((cumulative < target) && (k + 1 < this->latent_draws))
        cumulative += w(++k);
      y[i] = draws[k];
      log_f_y[i] = log_values(k);
    }
  }
  std::vector<size_t> partner(N);
  auto shuffle = [&]() {
    for (size_t i = 0; i < N; ++i)
      partner[i] = i;
    for (size_t i = N - 1; i > 0; --i)
    {
      size_t k = std::min(size_t(next_uniform() * double(i + 1)), i);
      std::swap(partner[i], partner[k]);
    }
  };
  for (size_t sweep = 0; sweep < this->latent_sweeps; ++sweep)
  {
    shuffle();
    for (size_t i = 0; i < N; ++i)
    {
      const size_t j = partner[i];
      const arma::colvec h = m[j] + G * (y[i] - s[j]);
      arma::colvec e(d);
      for (size_t r = 0; r < d; ++r)
        e(r) = next_normal();
      const arma::colvec proposed = h + R_lower * e;
      const double log_f_proposed = log_f(proposed);
      if (std::log(next_uniform()) < log_f_proposed - log_f_y[i])
      {
        y[i] = proposed;
        log_f_y[i] = log_f_proposed;
      }
    }
  }
  shuffle();
  for (size_t i = 0; i < N; ++i)
    ensemble->partially_packed_members_col[i] = F[partner[i]] + K * (y[i] - s[partner[i]]);
  // (QM-13) the smoother: member i's past is its forecast partner's
  if (!this->smoother_variables.empty())
    this->smoother_step(current_state, F, &partner);
  this->the_worker->unpack(ensemble);
  if (ensemble->compact)
    ensemble->release_packed_working_copies();
  return increment;
}

// (dev/algorithms/kalman.md QM-13) the smoother's step: the packed columns
// after the shift are the analysis; each member's stored rows move by the
// regression on the forecast's current state (see set_smoother), then the
// analysis is appended
void EnsembleKalmanFilter::smoother_step(EnsembleKalmanOutput* current_state, const std::vector<arma::colvec> &forecast,
                                         const std::vector<size_t> *parents)
{
  Ensemble* ensemble = &current_state->back();
  const std::vector<arma::colvec> &analysis = ensemble->partially_packed_members_col;
  const size_t N = analysis.size();
  if ((N == 0) || (forecast.size() != N))
    return;
  const size_t d = analysis[0].n_elem;
  std::vector<arma::mat> &smoothed = current_state->smoothed;
  if (smoothed.size() != N)
    smoothed.assign(N, arma::mat(0, d));
  const size_t rows = smoothed[0].n_rows;
  // (QM-12 with QM-13) analysis member i came from forecast member p(i): its
  // past is p(i)'s, moved by the regression on its increment A_i - F_p(i)
  auto parent = [&](size_t i) { return (parents != NULL) ? (*parents)[i] : i; };
  if ((parents != NULL) && (rows > 0))
  {
    std::vector<arma::mat> previous = smoothed;
    for (size_t i = 0; i < N; ++i)
      smoothed[i] = previous[parent(i)];
    // (the regression's sample covariances below are over the forecast
    // members, so they are taken from the rows as they were)
    std::swap(previous, smoothed);
    const std::vector<arma::mat> &by_forecast = smoothed; // (= previous rows, indexed by forecast member)
    arma::mat F(N, d);
    for (size_t i = 0; i < N; ++i)
      F.row(i) = forecast[i].t();
    const arma::mat Fc = F.each_row() - arma::mean(F, 0);
    const arma::mat C_inverse = arma::pinv(Fc.t() * Fc / double(N - 1));
    const size_t first = ((this->smoother_lag > 0) && (rows > this->smoother_lag)) ? rows - this->smoother_lag : 0;
    arma::mat X(N, d);
    std::vector<arma::mat> B(rows);
    for (size_t l = first; l < rows; ++l)
    {
      for (size_t i = 0; i < N; ++i)
        X.row(i) = by_forecast[i].row(l);
      const arma::mat Xc = X.each_row() - arma::mean(X, 0);
      B[l] = (Xc.t() * Fc / double(N - 1)) * C_inverse;
    }
    for (size_t i = 0; i < N; ++i)
    {
      const size_t p = parent(i);
      const arma::colvec increment = analysis[i] - forecast[p];
      for (size_t l = first; l < rows; ++l)
        previous[i].row(l) += (B[l] * increment).t();
    }
    smoothed = previous;
    for (size_t i = 0; i < N; ++i)
      smoothed[i].insert_rows(rows, analysis[i].t());
    return;
  }
  if ((rows > 0) && (N > 1))
  {
    arma::mat F(N, d), D(N, d);
    for (size_t i = 0; i < N; ++i)
    {
      F.row(i) = forecast[i].t();
      D.row(i) = (analysis[i] - forecast[i]).t();
    }
    const arma::mat Fc = F.each_row() - arma::mean(F, 0);
    const arma::mat C_inverse = arma::pinv(Fc.t() * Fc / double(N - 1));
    const size_t first = ((this->smoother_lag > 0) && (rows > this->smoother_lag)) ? rows - this->smoother_lag : 0;
    arma::mat X(N, d);
    for (size_t l = first; l < rows; ++l)
    {
      for (size_t i = 0; i < N; ++i)
        X.row(i) = smoothed[i].row(l);
      const arma::mat Xc = X.each_row() - arma::mean(X, 0);
      const arma::mat B = (Xc.t() * Fc / double(N - 1)) * C_inverse;
      for (size_t i = 0; i < N; ++i)
        smoothed[i].row(l) += (B * D.row(i).t()).t();
    }
  }
  for (size_t i = 0; i < N; ++i)
    smoothed[i].insert_rows(rows, analysis[i].t());
}

arma::mat EnsembleKalmanFilter::smoothed_path(const EnsembleKalmanOutput &output, size_t k, const std::string &variable) const
{
  if (k >= output.smoothed.size())
    ilike::stop("sample_path(" + variable + "): the ensemble Kalman filter's run kept no smoothed path (enkf(…, path = " + variable + ")).");
  for (size_t j = 0; j < this->packing_instructions.states_names.size(); ++j)
    if (this->packing_instructions.states_names[j] == variable)
    {
      const std::pair<size_t, size_t> &span = this->packing_instructions.states_start_and_end[j];
      return output.smoothed[k].cols(span.first, span.second);
    }
  ilike::stop("sample_path(" + variable + "): " + variable + " is not a state of the ensemble Kalman filter's inner model.");
}

std::vector<size_t> EnsembleKalmanFilter::smoothed_sizes(const EnsembleKalmanOutput &output) const
{
  const size_t N = output.smoothed.size();
  return {N, (N > 0) ? size_t(output.smoothed[0].n_rows) : 0, (N > 0) ? size_t(output.smoothed[0].n_cols) : 0};
}

std::vector<std::string> EnsembleKalmanFilter::smoothed_columns(const EnsembleKalmanOutput &output) const
{
  const size_t d = this->smoothed_sizes(output)[2];
  std::vector<std::string> columns(d);
  for (size_t j = 0; j < this->packing_instructions.states_names.size(); ++j)
  {
    const std::pair<size_t, size_t> &span = this->packing_instructions.states_start_and_end[j];
    for (size_t c = span.first; (c <= span.second) && (c < d); ++c)
      columns[c] = this->packing_instructions.states_names[j] + "[" + std::to_string(c - span.first + 1) + "]";
  }
  return columns;
}

void EnsembleKalmanFilter::write_smoothed(const EnsembleKalmanOutput &output, double *into) const
{
  const std::vector<size_t> sizes = this->smoothed_sizes(output);
  const size_t N = sizes[0], T = sizes[1], d = sizes[2];
  for (size_t k = 0; k < d; ++k)
    for (size_t t = 0; t < T; ++t)
      for (size_t i = 0; i < N; ++i)
        into[i + N*(t + T*k)] = output.smoothed[i](t, k);
}

}
