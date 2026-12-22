#include <numeric>
#include "ensemble_kalman_mfds.h"
#include "ensemble_kalman_output.h"
#include "cess_smc_criterion.h"
#include "exact_likelihood_estimator.h"
#include "utils.h"
#include "sequential_ensemble_kalman_worker.h"
#include "mcmc.h"
#include "single_point_move_output.h"
#include "ensemble_factor_variables.h"
#include "generic_measurement_covariance_estimator.h"
#include "direct_nonlinear_gaussian_measurement_covariance_estimator.h"
#include "mixed_generic_direct_gaussian_measurement_covariance_estimator.h"
#include "vector_index.h"
#include "custom_distribution_proposal_kernel.h"
#include "vector_ensemble_factors.h"
#include "positive_smc_criterion.h"

namespace ilike
{
EnsembleKalmanMFDS::EnsembleKalmanMFDS()
:EnsembleKalman()
{
  this->mcmc.reset();
  this->index.reset();
}

EnsembleKalmanMFDS::EnsembleKalmanMFDS(RandomNumberGenerator* rng_in,
                                       size_t* seed_in,
                                       Data* data_in,
                                       size_t lag_in,
                                       const std::vector<Parameters> &initial_points_in,
                                       EnsembleShifter* shifter_in,
                                       double delta_t_in,
                                       size_t number_of_iterations_in,
                                       const Parameters &prior_means,
                                       const Parameters &prior_covariances,
                                       SimulateModelPtr simulate_model_in,
                                       size_t update_type,
                                       std::shared_ptr<Transform> summary_statistics_in,
                                       std::shared_ptr<Transform> transform_in,
                                       const std::vector<std::string> &measurement_variables_in,
                                       bool parallel_in,
                                       size_t grain_size_in,
                                       const std::string &results_name_in)
:EnsembleKalman(rng_in,
                seed_in,
                data_in,
                initial_points_in.size(),
                lag_in,
                shifter_in,
                transform_in,
                true,
                true,
                results_name_in), state_mean_as_data(prior_means)
{
  this->delta_t = delta_t_in;
  this->number_of_iterations = number_of_iterations_in;
  if (initial_points_in.size()==0)
    Rcpp::stop("EnsembleKalmanMFDS::EnsembleKalmanMFDS - must have at least one initial point.");
  
  this->proposal.reset();
  
  this->initial_ensemble = initial_points_in;
  this->proposed_particles_inputted = true;
  
  this->set_packing_instructions();
  
  std::vector<MeasurementCovarianceEstimator*> measurement_covariance_estimators;
  std::vector<size_t> indices;
  
  if (update_type==0)
  {
    // sequential update, with likelihood first, then prior
    measurement_covariance_estimators.reserve(2);
    measurement_covariance_estimators.push_back(new GenericMeasurementCovarianceEstimator(rng_in,
                                                                                          seed_in,
                                                                                          data_in,
                                                                                          transform_in,
                                                                                          summary_statistics_in,
                                                                                          simulate_model_in,
                                                                                          measurement_variables_in));
    measurement_covariance_estimators.back()->change_data();
    measurement_covariance_estimators.push_back(new DirectNonLinearGaussianMeasurementCovarianceEstimator(rng_in,
                                                                                                          seed_in,
                                                                                                          &this->state_mean_as_data,
                                                                                                          NULL,
                                                                                                          NULL,
                                                                                                          NULL,
                                                                                                          prior_covariances.get_matrices(this->packing_instructions.states_names),
                                                                                                          this->packing_instructions.states_names));
    measurement_covariance_estimators.back()->change_data();
    
    indices.push_back(0);
    indices.push_back(1);
  }
  else if (update_type==1)
  {
    // sequential update, with prior first, then likelihood
    measurement_covariance_estimators.reserve(2);
    measurement_covariance_estimators.push_back(new DirectNonLinearGaussianMeasurementCovarianceEstimator(rng_in,
                                                                                                          seed_in,
                                                                                                          &this->state_mean_as_data,
                                                                                                          NULL,
                                                                                                          NULL,
                                                                                                          NULL,
                                                                                                          prior_covariances.get_matrices(this->packing_instructions.states_names),
                                                                                                          this->packing_instructions.states_names));
    measurement_covariance_estimators.back()->change_data();
    
    measurement_covariance_estimators.push_back(new GenericMeasurementCovarianceEstimator(rng_in,
                                                                                          seed_in,
                                                                                          data_in,
                                                                                          transform_in,
                                                                                          summary_statistics_in,
                                                                                          simulate_model_in,
                                                                                          measurement_variables_in));
    measurement_covariance_estimators.back()->change_data();
    
    indices.push_back(0);
    indices.push_back(1);
  }
  else if (update_type==2)
  {
    // updating both at once, using Gaussiam for prior and intractable for llhd
    measurement_covariance_estimators.reserve(1);
    measurement_covariance_estimators.push_back(new MixedGenericDirectGaussianMeasurementCovarianceEstimator(rng_in,
                                                                                                             seed_in,
                                                                                                             data_in,
                                                                                                             transform_in,
                                                                                                             summary_statistics_in,
                                                                                                             &this->state_mean_as_data,
                                                                                                             simulate_model_in,
                                                                                                             this->packing_instructions.states_names,
                                                                                                             prior_covariances.get_matrices(this->packing_instructions.states_names),
                                                                                                             measurement_variables_in));
    measurement_covariance_estimators.back()->change_data();
    indices.push_back(0);
    
  }
  else
  {
    Rcpp::stop("EnsembleKalmanMFDS::EnsembleKalmanMFDS - invalid option for sequential_update; must be 0, 1 or 2.");
  }
  
  this->index.reset(new VectorIndex(indices));

  this->ensemble_factors.reset(new VectorEnsembleFactors(measurement_covariance_estimators));
  
  // (C2070) one worker; with parallel_in (and more members than
  // grain_size_in) the members' own work runs in chunks of grain_size_in
  // in parallel threads (it was refused before: no worker was made)
  this->the_worker.reset(new SequentialEnsembleKalmanWorker(this));
  this->set_member_chunks(parallel_in, grain_size_in);
  
  std::vector<double> schedule_in;
  schedule_in.push_back(0.0);
  schedule_in.push_back(1.0);
  SMCCriterion* smc_criterion = new PositiveSMCCriterion();
  this->sequencer = EnsembleSequencer(this->the_worker.get(),
                                      schedule_in,
                                      "",
                                      25,
                                      smc_criterion);
  
  this->mcmc.reset();
}

EnsembleKalmanMFDS::EnsembleKalmanMFDS(RandomNumberGenerator* rng_in,
                                       size_t* seed_in,
                                       Data* data_in,
                                       size_t lag_in,
                                       const std::vector<Parameters> &initial_points_in,
                                       EnsembleShifter* shifter_in,
                                       double delta_t_in,
                                       size_t number_of_iterations_in,
                                       std::shared_ptr<Transform> measurement_transform_function_in,
                                       const std::vector<std::string> &measurement_variables,
                                       const std::vector<GetMatrixPtr> &measurement_noise_functions,
                                       std::shared_ptr<Transform> summary_statistics_in,
                                       std::shared_ptr<Transform> transform_in,
                                       bool parallel_in,
                                       size_t grain_size_in,
                                       const std::string &results_name_in)
:EnsembleKalman(rng_in,
                seed_in,
                data_in,
                initial_points_in.size(),
                lag_in,
                shifter_in,
                transform_in,
                true,
                true,
                results_name_in)
{
  this->delta_t = delta_t_in;
  this->number_of_iterations = number_of_iterations_in;
  
  if (initial_points_in.size()==0)
    Rcpp::stop("EnsembleKalmanMFDS::EnsembleKalmanMFDS - must have at least one initial point.");
  
  this->proposal.reset();
  
  this->initial_ensemble = initial_points_in;
  this->proposed_particles_inputted = true;
  
  this->set_packing_instructions();
  
  std::vector<MeasurementCovarianceEstimator*> measurement_covariance_estimators;
  std::vector<size_t> indices;
  
  measurement_covariance_estimators.push_back(new DirectNonLinearGaussianMeasurementCovarianceEstimator(rng_in,
                                                                                                        seed_in,
                                                                                                        data_in,
                                                                                                        transform_in,
                                                                                                        summary_statistics_in,
                                                                                                        measurement_transform_function_in,
                                                                                                        measurement_noise_functions,
                                                                                                        measurement_variables));
  measurement_covariance_estimators.back()->change_data();
  
  indices.push_back(0);
  
  this->index.reset(new VectorIndex(indices));

  this->ensemble_factors.reset(new VectorEnsembleFactors(measurement_covariance_estimators));
  
  // Without the prior in the observation this is not the MFDS method of
  // Huang et al. (the fixed point would not be the posterior); not used.
  Rcpp::stop("EnsembleKalmanMFDS: this constructor (no prior in the augmented observation) is not available; use the one with prior means and covariances.");
  
  // (C2070) one worker; with parallel_in (and more members than
  // grain_size_in) the members' own work runs in chunks of grain_size_in
  // in parallel threads (it was refused before: no worker was made)
  this->the_worker.reset(new SequentialEnsembleKalmanWorker(this));
  this->set_member_chunks(parallel_in, grain_size_in);
  
  std::vector<double> schedule_in;
  schedule_in.push_back(0.0);
  schedule_in.push_back(1.0);
  SMCCriterion* smc_criterion = new PositiveSMCCriterion();
  this->sequencer = EnsembleSequencer(this->the_worker.get(),
                                      schedule_in,
                                      "",
                                      25,
                                      smc_criterion);
  
  this->mcmc.reset();
}

EnsembleKalmanMFDS::EnsembleKalmanMFDS(RandomNumberGenerator* rng_in,
                                       size_t* seed_in,
                                       Data* data_in,
                                       size_t lag_in,
                                       const std::vector<Parameters> &initial_points_in,
                                       EnsembleShifter* shifter_in,
                                       double delta_t_in,
                                       size_t number_of_iterations_in,
                                       SimulateModelPtr simulate_model_in,
                                       std::shared_ptr<Transform> summary_statistics_in,
                                       std::shared_ptr<Transform> transform_in,
                                       const std::vector<std::string> &measurement_variables_in,
                                       bool parallel_in,
                                       size_t grain_size_in,
                                       const std::string &results_name_in)
:EnsembleKalman(rng_in,
                seed_in,
                data_in,
                initial_points_in.size(),
                lag_in,
                shifter_in,
                transform_in,
                true,
                true,
                results_name_in)
{
  this->delta_t = delta_t_in;
  this->number_of_iterations = number_of_iterations_in;
  
  if (initial_points_in.size()==0)
    Rcpp::stop("EnsembleKalmanMFDS::EnsembleKalmanMFDS - must have at least one initial point.");
  
  this->proposal.reset();
  
  this->initial_ensemble = initial_points_in;
  this->proposed_particles_inputted = true;
  
  this->set_packing_instructions();
  
  std::vector<MeasurementCovarianceEstimator*> measurement_covariance_estimators;
  std::vector<size_t> indices;
  
  measurement_covariance_estimators.push_back(new GenericMeasurementCovarianceEstimator(rng_in,
                                                                                        seed_in,
                                                                                        data_in,
                                                                                        transform_in,
                                                                                        summary_statistics_in,
                                                                                        simulate_model_in,
                                                                                        measurement_variables_in));
  measurement_covariance_estimators.back()->change_data();
  
  indices.push_back(0);
  
  this->index.reset(new VectorIndex(indices));

  this->ensemble_factors.reset(new VectorEnsembleFactors(measurement_covariance_estimators));
  
  // Without the prior in the observation this is not the MFDS method of
  // Huang et al. (the fixed point would not be the posterior); not used.
  Rcpp::stop("EnsembleKalmanMFDS: this constructor (no prior in the augmented observation) is not available; use the one with prior means and covariances.");
  
  // (C2070) one worker; with parallel_in (and more members than
  // grain_size_in) the members' own work runs in chunks of grain_size_in
  // in parallel threads (it was refused before: no worker was made)
  this->the_worker.reset(new SequentialEnsembleKalmanWorker(this));
  this->set_member_chunks(parallel_in, grain_size_in);
  
  std::vector<double> schedule_in;
  schedule_in.push_back(0.0);
  schedule_in.push_back(1.0);
  SMCCriterion* smc_criterion = new PositiveSMCCriterion();
  this->sequencer = EnsembleSequencer(this->the_worker.get(),
                                      schedule_in,
                                      "",
                                      25,
                                      smc_criterion);
  
  this->mcmc.reset();
}

//Copy constructor for the EnsembleKalmanMFDS class.
EnsembleKalmanMFDS::EnsembleKalmanMFDS(const EnsembleKalmanMFDS &another)
:EnsembleKalman(another)
{
  this->make_copy(another);
}

//Destructor for the EnsembleKalmanMFDS class.
EnsembleKalmanMFDS::~EnsembleKalmanMFDS()
{
  this->mcmc.reset();
  
  this->index.reset();
}

void EnsembleKalmanMFDS::operator=(const EnsembleKalmanMFDS &another)
{
  if(this == &another){ //if a==a
    return;
  }
  
  this->mcmc.reset();
  
  this->index.reset();
  
  EnsembleKalman::operator=(another);
  this->make_copy(another);
}

EnsembleKalman* EnsembleKalmanMFDS::ensemble_kalman_duplicate() const
{
  return( new EnsembleKalmanMFDS(*this));
}

LikelihoodEstimator* EnsembleKalmanMFDS::duplicate() const
{
  return( new EnsembleKalmanMFDS(*this));
}

void EnsembleKalmanMFDS::make_copy(const EnsembleKalmanMFDS &another)
{
  if (another.mcmc!=NULL)
    this->mcmc.reset(another.mcmc->mcmc_duplicate());
  else
    this->mcmc.reset();
  
  if (another.index!=NULL)
    this->index.reset(another.index->duplicate());
  else
    this->index.reset();
  
  this->delta_t = another.delta_t;
  this->number_of_iterations = another.number_of_iterations;
  this->state_mean_as_data = another.state_mean_as_data;
}

EnsembleKalmanOutput* EnsembleKalmanMFDS::specific_run()
{
  EnsembleKalmanOutput* simulation = this->ensemble_kalman_initialise();
  this->ensemble_kalman_simulate(simulation);
  this->ensemble_kalman_evaluate(simulation);
  return simulation;
}

EnsembleKalmanOutput* EnsembleKalmanMFDS::specific_ensemble_kalman_initialise()
{
  EnsembleKalmanOutput* output = new EnsembleKalmanOutput(this, this->lag, this->transform, this->results_name);
  return output;
}

void EnsembleKalmanMFDS::ensemble_kalman_simulate(EnsembleKalmanOutput* current_state)
{
  if (current_state->number_of_ensemble_kalman_iterations()==0)
  {
    // Simulate from the proposal.
    this->simulate_proposal(current_state,
                            this->index.get());
  }
  else
  {
    // update MCMC proposals
    if (this->mcmc!=NULL)
      this->mcmc->ensemble_adapt(current_state);
    
    // move (sometimes only do this when resample - to do this, adapt number of moves based on diversity of positions);
    
    if (current_state->back().compact)
    {
      // (C281) the predicted rows become the members' rows; the predicted
      // members carry only their states (no outer parameters, no schedule)
      Ensemble &ensemble = current_state->back();
      ensemble.packed_members = std::move(ensemble.compact_predicted_states);
      ensemble.compact_measurement_states = std::move(ensemble.compact_predicted_measurement_states);
      ensemble.compact_noise = std::move(ensemble.compact_predicted_noise);
      ensemble.compact_predicted_states = arma::mat();
      ensemble.compact_predicted_measurement_states = std::vector<arma::mat>();
      ensemble.compact_predicted_noise = std::vector<arma::mat>();
      ensemble.compact_fixed_parameters = Parameters();
    }
    else
      current_state->back().members = std::move(current_state->back().predicted_members);
    
    Ensemble* current_particles = &current_state->back();
    Ensemble* next_particles = current_state->add_ensemble(this->ensemble_factors.get());
    this->the_worker->move(next_particles,
                           current_particles);
    
    current_state->increment_enk_iteration();
    // involves complete evaluation of weights using current adaptive param
  }
  
  // moved here - different to SMC due to setting target evaluated rather than previous target evaluated in first step
  // move in SMC also?
  //current_state->back().set_previous_target_evaluated_to_target_evaluated();
}

void EnsembleKalmanMFDS::ensemble_kalman_evaluate(EnsembleKalmanOutput* current_state)
{
  this->ensemble_kalman_evaluate_smcfixed_part(current_state);
  this->ensemble_kalman_evaluate_smcadaptive_part_given_smcfixed(current_state);
}

void EnsembleKalmanMFDS::ensemble_kalman_evaluate_smcfixed_part(EnsembleKalmanOutput* current_state)
{
}

void EnsembleKalmanMFDS::ensemble_kalman_evaluate_smcadaptive_part_given_smcfixed(EnsembleKalmanOutput* current_state)
{
  // iterate until stop.
  bool terminate = FALSE;
  while (terminate==FALSE)
  {
    this->the_worker->pack(&current_state->back());
    this->find_measurement_covariances(current_state);
    // the analysis: the noise of the augmented observation is scaled by
    // 1/delta_t (dev/plan.md 3.16), so the gains are computed for that scale
    // (there is no evidence estimate in MFDS)
    current_state->calculate_kalman_gains(1.0/this->delta_t);
    this->the_worker->shift(&current_state->back(),
                            1.0/this->delta_t);
    // the prediction for the next iteration: inflation about the mean
    this->predict_unless_last(current_state);
    
    current_state->set_llhd(current_state->log_likelihood);
    current_state->set_time();
    
    if (current_state->results_name!="")
      current_state->write(results_name);
    
    current_state->start_time = std::chrono::high_resolution_clock::now();

    // check termination, using sequencer
    if (this->number_of_iterations-1==current_state->enk_iteration)
    {
      current_state->terminate();
      break;
    }
    
    this->ensemble_kalman_simulate(current_state);
  }
}

// (C281) as move without an MCMC. (C2140) The member is copied, with the
// predicted measurement and noise unpack_with_predicted simulated for it at
// the end of the last iteration: those are what the next analysis needs (h
// at the inflated point, with its noise). The move used to simulate them
// again from the same state, so every iteration ran the simulator twice per
// member and the first results were never read.
void EnsembleKalmanMFDS::move_compact_member_with(RandomNumberGenerator &rng,
                                                  const Ensemble* current_ensemble,
                                                  size_t i,
                                                  CompactMemberWork &work)
{
  size_t row = i - work.first_row;
  arma::mat &packed = *work.packed;
  if (packed.n_cols != current_ensemble->packed_members.n_cols)
    packed.set_size(packed.n_rows, current_ensemble->packed_members.n_cols);
  packed.row(row) = current_ensemble->packed_members.row(i);
  for (size_t j = 0; j < work.measurement_states->size(); ++j)
  {
    const arma::mat &from_states = current_ensemble->compact_measurement_states[j];
    const arma::mat &from_noise = current_ensemble->compact_noise[j];
    arma::mat &states = (*work.measurement_states)[j];
    arma::mat &noises = (*work.noise)[j];
    if (states.n_cols != from_states.n_cols)
      states.set_size(states.n_rows, from_states.n_cols);
    if (noises.n_cols != from_noise.n_cols)
      noises.set_size(noises.n_rows, from_noise.n_cols);
    states.row(row) = from_states.row(i);
    noises.row(row) = from_noise.row(i);
  }
}

MoveOutput* EnsembleKalmanMFDS::move(RandomNumberGenerator &rng,
                                     Particle &particle)
{
  
  if (this->mcmc!=NULL)
  {
    MoveOutput* mcmc_moved = this->mcmc->run(rng,
                                             particle);
    
    return mcmc_moved;
  }
  else
  {
    // (C2140) a copy, with its predicted measurement and noise (simulated
    // when the predicted member was made); see move_compact_member_with
    return new SinglePointMoveOutput(particle);
  }
}

// (C2150) the analysed members written back, and the predicted members (with
// a simulation for each) made for the next iteration, unless this iteration
// is the last: its predicted members would never be used
void EnsembleKalmanMFDS::predict_unless_last(EnsembleKalmanOutput* current_state)
{
  if (this->number_of_iterations-1==current_state->enk_iteration)
  {
    this->the_worker->unpack(&current_state->back());
    return;
  }
  this->predict(current_state);
  this->the_worker->unpack_with_predicted(&current_state->back());
}

void EnsembleKalmanMFDS::predict(EnsembleKalmanOutput* simulation)
{
  if (this->number_of_ensemble_members>0)
  {
    simulation->back().partially_packed_predicted_members_col.clear();
    
    simulation->back().partially_packed_predicted_members_col.reserve(this->number_of_ensemble_members);
    
    arma::colvec mean = simulation->back().partially_packed_members_col[0];
    if (this->number_of_ensemble_members>1)
    {
      for (size_t i=1; i<this->number_of_ensemble_members; ++i)
      {
        mean = mean + simulation->back().partially_packed_members_col[i];
      }
    }
    mean = mean/double(this->number_of_ensemble_members);
    
    for (size_t i=0; i<this->number_of_ensemble_members; ++i)
    {
      simulation->back().partially_packed_predicted_members_col.push_back(mean + sqrt(1.0/(1.0-this->delta_t))*(simulation->back().partially_packed_members_col[i]-mean));
    }
  }
}

EnsembleKalmanOutput* EnsembleKalmanMFDS::specific_run(const Parameters &conditioned_on_parameters)
{
  EnsembleKalmanOutput* simulation = this->ensemble_kalman_initialise(conditioned_on_parameters);
  this->ensemble_kalman_simulate(simulation,
                                 conditioned_on_parameters);
  this->ensemble_kalman_evaluate(simulation,
                                 conditioned_on_parameters);
  return simulation;
}

EnsembleKalmanOutput* EnsembleKalmanMFDS::specific_ensemble_kalman_initialise(const Parameters &conditioned_on_parameters)
{
  EnsembleKalmanOutput* output = new EnsembleKalmanOutput(this, this->lag, this->transform, this->results_name);
  return output;
}

void EnsembleKalmanMFDS::ensemble_kalman_simulate(EnsembleKalmanOutput* current_state,
                                                  const Parameters &conditioned_on_parameters)
{
  if (current_state->number_of_ensemble_kalman_iterations()==0)
  {
    // Simulate from the proposal.
    this->simulate_proposal(current_state,
                            this->index.get(),
                            conditioned_on_parameters);
  }
  else
  {
    // update MCMC proposals
    if (this->mcmc!=NULL)
      this->mcmc->ensemble_adapt(current_state);
    
    // move (sometimes only do this when resample - to do this, adapt number of moves based on diversity of positions);
    Ensemble* current_particles = &current_state->back();
    Ensemble* next_particles = current_state->add_ensemble(this->ensemble_factors.get());
    this->the_worker->move(next_particles,
                           current_particles);
    
    current_state->increment_enk_iteration();
    // involves complete evaluation of weights using current adaptive param
  }
  
  // moved here - different to SMC due to setting target evaluated rather than previous target evaluated in first step
  // move in SMC also?
  //current_state->back().set_previous_target_evaluated_to_target_evaluated();
  
}

void EnsembleKalmanMFDS::ensemble_kalman_evaluate(EnsembleKalmanOutput* current_state,
                                                  const Parameters &conditioned_on_parameters)
{
  this->ensemble_kalman_evaluate_smcfixed_part(current_state,
                                               conditioned_on_parameters);
  this->ensemble_kalman_evaluate_smcadaptive_part_given_smcfixed(current_state,
                                                                 conditioned_on_parameters);
}

void EnsembleKalmanMFDS::ensemble_kalman_evaluate_smcfixed_part(EnsembleKalmanOutput* current_state,
                                                                const Parameters &conditioned_on_parameters)
{
}

void EnsembleKalmanMFDS::ensemble_kalman_evaluate_smcadaptive_part_given_smcfixed(EnsembleKalmanOutput* current_state,
                                                                                  const Parameters &conditioned_on_parameters)
{
  // iterate until stop.
  bool terminate = FALSE;
  while (terminate==FALSE)
  {
    
    this->the_worker->pack(&current_state->back());
    this->find_measurement_covariances(current_state);
    // the analysis: the noise of the augmented observation is scaled by
    // 1/delta_t (dev/plan.md 3.16), so the gains are computed for that scale
    // (there is no evidence estimate in MFDS)
    current_state->calculate_kalman_gains(1.0/this->delta_t);
    this->the_worker->shift(&current_state->back(),
                            1.0/this->delta_t);
    // the prediction for the next iteration: inflation about the mean
    this->predict_unless_last(current_state);
    
    current_state->set_llhd(current_state->log_likelihood);
    current_state->set_time();
    
    if (current_state->results_name!="")
      current_state->write(results_name);
    
    current_state->start_time = std::chrono::high_resolution_clock::now();

    // check termination, using sequencer
    if (this->number_of_iterations-1==current_state->enk_iteration)
    {
      current_state->terminate();
      break;
    }
    
    this->ensemble_kalman_simulate(current_state,
                                   conditioned_on_parameters);
  }
}

void EnsembleKalmanMFDS::ensemble_kalman_subsample_simulate(EnsembleKalmanOutput* current_state)
{
  if (current_state->number_of_ensemble_kalman_iterations()==0)
  {
    // Simulate from the proposal.
    this->simulate_proposal(current_state,
                            this->index.get());
  }
  else
  {
    // update MCMC proposals
    if (this->mcmc!=NULL)
      this->mcmc->ensemble_adapt(current_state);
    
    // move (sometimes only do this when resample - to do this, adapt number of moves based on diversity of positions);
    Ensemble* current_particles = &current_state->back();
    Ensemble* next_particles = current_state->add_ensemble(this->ensemble_factors.get());
    this->the_worker->subsample_move(next_particles,
                                     current_particles);
    
    current_state->increment_enk_iteration();
    // involves complete evaluation of weights using current adaptive param
  }
  
  // moved here - different to SMC due to setting target evaluated rather than previous target evaluated in first step
  // move in SMC also?
  //current_state->back().set_previous_target_evaluated_to_target_evaluated();
  
}

void EnsembleKalmanMFDS::ensemble_kalman_subsample_simulate(EnsembleKalmanOutput* current_state,
                                                            const Parameters &conditioned_on_parameters)
{
  if (current_state->number_of_ensemble_kalman_iterations()==0)
  {
    // Simulate from the proposal.
    this->simulate_proposal(current_state,
                            this->index.get(),
                            conditioned_on_parameters);
  }
  else
  {
    // update MCMC proposals
    if (this->mcmc!=NULL)
      this->mcmc->ensemble_adapt(current_state);
    
    // move (sometimes only do this when resample - to do this, adapt number of moves based on diversity of positions);
    Ensemble* current_particles = &current_state->back();
    Ensemble* next_particles = current_state->add_ensemble(this->ensemble_factors.get());
    this->the_worker->subsample_move(next_particles,
                                     current_particles);
    
    current_state->increment_enk_iteration();
    // involves complete evaluation of weights using current adaptive param
  }
  
  // moved here - different to SMC due to setting target evaluated rather than previous target evaluated in first step
  // move in SMC also?
  //current_state->back().set_previous_target_evaluated_to_target_evaluated();
  
}

void EnsembleKalmanMFDS::ensemble_kalman_subsample_evaluate(EnsembleKalmanOutput* current_state,
                                                            const Parameters &conditioned_on_parameters)
{
  this->ensemble_kalman_subsample_evaluate_smcfixed_part(current_state,
                                                         conditioned_on_parameters);
  this->ensemble_kalman_subsample_evaluate_smcadaptive_part_given_smcfixed(current_state,
                                                                           conditioned_on_parameters);
}

void EnsembleKalmanMFDS::ensemble_kalman_subsample_evaluate_smcfixed_part(EnsembleKalmanOutput* current_state,
                                                                          const Parameters &conditioned_on_parameters)
{
}

void EnsembleKalmanMFDS::ensemble_kalman_subsample_evaluate_smcadaptive_part_given_smcfixed(EnsembleKalmanOutput* current_state,
                                                                                            const Parameters &conditioned_on_parameters)
{
  // iterate until stop.
  bool terminate = FALSE;
  while (terminate==FALSE)
  {
    this->the_worker->pack(&current_state->back());
    this->find_measurement_covariances(current_state);
    // the analysis: the noise of the augmented observation is scaled by
    // 1/delta_t (dev/plan.md 3.16), so the gains are computed for that scale
    // (there is no evidence estimate in MFDS)
    current_state->calculate_kalman_gains(1.0/this->delta_t);
    this->the_worker->shift(&current_state->back(),
                            1.0/this->delta_t);
    // the prediction for the next iteration: inflation about the mean
    this->predict_unless_last(current_state);
    
    current_state->set_llhd(current_state->log_likelihood);
    current_state->set_time();
    
    if (current_state->results_name!="")
      current_state->write(results_name);
    
    current_state->start_time = std::chrono::high_resolution_clock::now();

    // check termination, using sequencer
    if (this->number_of_iterations-1==current_state->enk_iteration)
    {
      current_state->terminate();
      break;
    }
    
    this->ensemble_kalman_simulate(current_state,
                                   conditioned_on_parameters);
  }
}

MoveOutput* EnsembleKalmanMFDS::subsample_move(RandomNumberGenerator &rng,
                                               Particle &particle)
{
  if (this->mcmc!=NULL)
  {
    MoveOutput* mcmc_moved = this->mcmc->subsample_run(rng,
                                                       particle);
    
    return mcmc_moved;
  }
  else
  {
    Particle next_particle = particle.copy_without_factor_variables();
    const EnsembleFactors* ensemble_factors = particle.ensemble_factor_variables->get_ensemble_factors();
    if (ensemble_factors!=NULL)
      next_particle.subsample_simulate_ensemble_factor_variables(ensemble_factors);
    return new SinglePointMoveOutput(std::move(next_particle));
  }
}

}
