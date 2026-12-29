#include <numeric>
#include "hooks.h"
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
#include "stochastic_ensemble_shifter.h"
#include "recipe_internal.h"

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
                                       const std::string &results_name_in,
                                       std::shared_ptr<Transform> known_measurement_in,
                                       const std::vector<arma::mat> &known_noise_in,
                                       const arma::mat &kernel_noise_in,
                                       bool simulator_deterministic_in)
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
    ilike::stop("EnsembleKalmanMFDS::EnsembleKalmanMFDS - must have at least one initial point.");
  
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
    MixedGenericDirectGaussianMeasurementCovarianceEstimator* mixed = new MixedGenericDirectGaussianMeasurementCovarianceEstimator(rng_in,
                                                                                                             seed_in,
                                                                                                             data_in,
                                                                                                             transform_in,
                                                                                                             summary_statistics_in,
                                                                                                             &this->state_mean_as_data,
                                                                                                             simulate_model_in,
                                                                                                             this->packing_instructions.states_names,
                                                                                                             prior_covariances.get_matrices(this->packing_instructions.states_names),
                                                                                                             measurement_variables_in);
    // (MA) data observed through an ABC kernel: its covariance is known
    if (kernel_noise_in.n_elem > 0)
    {
      mixed->set_known_likelihood_noise(kernel_noise_in, simulator_deterministic_in);
      this->kernel_noise = kernel_noise_in;
      this->noise_known = simulator_deterministic_in;
    }
    measurement_covariance_estimators.push_back(mixed);
    measurement_covariance_estimators.back()->change_data();
    indices.push_back(0);
    
  }
  else if (update_type==3)
  {
    // (dev/algorithms/kalman.md MK) both at once with the data's mean and
    // noise covariance known: one Gaussian measurement of [data; parameters],
    // so the noise is not estimated from the ensemble
    if (known_measurement_in==NULL)
      ilike::stop("EnsembleKalmanMFDS::EnsembleKalmanMFDS - known noise needs the measurement function.");
    this->noise_known = true;
    std::vector<std::string> variables = measurement_variables_in;
    std::vector<arma::mat> covariances = known_noise_in;
    for (const std::string &name : measurement_variables_in)
      this->state_mean_as_data[name] = (*data_in)[name];
    std::vector<arma::mat> prior_noise = prior_covariances.get_matrices(this->packing_instructions.states_names);
    variables.insert(variables.end(), this->packing_instructions.states_names.begin(), this->packing_instructions.states_names.end());
    covariances.insert(covariances.end(), prior_noise.begin(), prior_noise.end());
    measurement_covariance_estimators.push_back(new DirectNonLinearGaussianMeasurementCovarianceEstimator(rng_in,
                                                                                                          seed_in,
                                                                                                          &this->state_mean_as_data,
                                                                                                          NULL,
                                                                                                          NULL,
                                                                                                          known_measurement_in,
                                                                                                          covariances,
                                                                                                          variables));
    measurement_covariance_estimators.back()->change_data();
    indices.push_back(0);
  }
  else
  {
    ilike::stop("EnsembleKalmanMFDS::EnsembleKalmanMFDS - invalid option for sequential_update; must be 0, 1, 2 or 3.");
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
    ilike::stop("EnsembleKalmanMFDS::EnsembleKalmanMFDS - must have at least one initial point.");
  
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
  ilike::stop("EnsembleKalmanMFDS: this constructor (no prior in the augmented observation) is not available; use the one with prior means and covariances.");
  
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
    ilike::stop("EnsembleKalmanMFDS::EnsembleKalmanMFDS - must have at least one initial point.");
  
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
  ilike::stop("EnsembleKalmanMFDS: this constructor (no prior in the augmented observation) is not available; use the one with prior means and covariances.");
  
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
  this->noise_known = another.noise_known;
  this->kernel_noise = another.kernel_noise;
  this->tolerance = another.tolerance;
  this->distance_left = another.distance_left;
  this->times_below_tolerance = another.times_below_tolerance;
  this->iterations_made = another.iterations_made;
  this->last_mean = another.last_mean;
  this->last_covariance = another.last_covariance;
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

// (dev/algorithms/kalman.md MK-5) whether the ensemble is large enough. With
// the noise covariance estimated as the residual of the regression of the n
// data on the d parameters, that residual is singular unless J > d + n, and
// above that the posterior is too narrow, by about the factor below for a
// linear model with informative data. With the noise known only J > d is
// needed, for the ensemble to span the parameters.
void EnsembleKalmanMFDS::check_ensemble_size(const Ensemble &ensemble) const
{
  const size_t J = this->number_of_ensemble_members;
  const size_t d = ensemble.packed_members.n_cols;
  const size_t n = ensemble.packed_measurement_states[0].n_cols - d;
  const std::string members = std::to_string(J) + " ensemble members";
  const std::string sizes = std::to_string(d) + " parameter value" + (d == 1 ? "" : "s");
  const std::string data = std::to_string(n) + " data value" + (n == 1 ? "" : "s");
  if (this->noise_known)
  {
    if (J <= d)
      ilike::stop("MFDS: " + members + " are too few: more than " + std::to_string(d) + " are needed (" + sizes + ").");
    if ((J < 5*d) && (dynamic_cast<const StochasticEnsembleShifter*>(this->ensemble_shifter.get()) != NULL))
      inform_once("MFDS: " + members + " are few for " + sizes + ", and the posterior is likely to be too narrow. Use at least " +
                  std::to_string(5*d) + ", or shifter = adjustment().");
    return;
  }
  // (MA) with an ABC kernel only a share of the noise is estimated: the sum of
  // the squares of the shares r_i, the eigenvalues of (E + S)^-1 S, takes the
  // place of n (all are 1 without a kernel)
  double estimated = double(n);
  if (this->kernel_noise.n_elem > 0)
  {
    // (data without a kernel still need their residual covariance invertible)
    const arma::uvec without = arma::find(arma::colvec(this->kernel_noise.diag()) == 0.0);
    const size_t least = d + std::max(size_t(1), size_t(without.n_elem));
    if (J <= least)
      ilike::stop("MFDS: " + members + " are too few: more than " + std::to_string(least) + " are needed (" + sizes +
                 (without.n_elem > 0 ? ", and " + std::to_string(without.n_elem) + " data values without an ABC kernel" : std::string("")) + ").");
    const arma::mat X = ensemble.packed_members.each_row() - arma::mean(ensemble.packed_members, 0);
    arma::mat Y = ensemble.packed_measurement_states[0].head_cols(n);
    Y.each_row() -= arma::mean(Y, 0);
    const arma::mat residuals = Y - X*(arma::pinv(X)*Y);
    const arma::mat S = residuals.t()*residuals/(double(J) - 1.0);
    const arma::mat shares = arma::solve(arma::symmatu(this->kernel_noise + S), S);
    estimated = arma::trace(shares*shares);
  }
  else if (J <= d + n)
    ilike::stop("MFDS: " + members + " are too few: with the noise covariance estimated from the ensemble, more than " +
               std::to_string(d + n) + " are needed (" + sizes + " + " + data + "). Use more members, fewer summaries of the data, or "
               "noise = known if the data are Gaussian with a known covariance.");
  const double lost = double(d) + 1.0 + (2.0 - this->delta_t)*estimated;
  const double ratio = std::sqrt(std::max(0.0, 1.0 - lost/(double(J) - 1.0)));
  if (ratio < 0.95)
  {
    double enough = 1.0 + lost/(1.0 - 0.95*0.95);
    const double unit = std::pow(10.0, std::max(0.0, std::floor(std::log10(enough)) - 1.0));
    enough = std::ceil(enough/unit)*unit;
    char text[32];
    std::snprintf(text, sizeof(text), "%.2f", ratio);
    inform_once("MFDS: " + members + " are few for " + sizes + " and " + data + " when the noise covariance is estimated: the posterior's "
                "standard deviations are likely to be too small, by a factor of about " + text + ". About " +
                std::to_string(long(enough)) + " members would keep them within 5%.");
  }
}

// (dev/algorithms/kalman.md MS) Whether the ensemble has settled, for a
// run with a tolerance: called after each analysis. The change since the last
// one is the larger of the mean's and the covariance's, in posterior standard
// deviations: with C' = L L' the last covariance, the rms of L^-1 (m - m') and
// half that of L^-1 C L'^-1 - I. An iteration closes about a fraction delta_t
// of the distance left, so change/delta_t is about that distance; the
// ensemble has settled when it is below the tolerance twice in a row.
void EnsembleKalmanMFDS::update_settled(const Ensemble &ensemble)
{
  const arma::uword J = ensemble.partially_packed_members_col.size();
  const arma::uword d = ensemble.partially_packed_members_col[0].n_elem;
  arma::mat members(d, J);
  for (arma::uword i = 0; i < J; ++i)
    members.col(i) = ensemble.partially_packed_members_col[i];
  const arma::colvec mean = arma::mean(members, 1);
  const arma::mat covariance = arma::cov(members.t());
  this->distance_left = arma::datum::inf;
  arma::mat L;
  if ((this->last_mean.n_elem == d) && arma::chol(L, arma::symmatu(this->last_covariance), "lower"))
  {
    const arma::colvec z = arma::solve(arma::trimatl(L), mean - this->last_mean);
    const arma::mat half = arma::solve(arma::trimatl(L), covariance);
    const arma::mat relative = arma::solve(arma::trimatl(L), half.t()) - arma::eye(d, d);
    const double change = std::max(arma::norm(z), 0.5*arma::norm(relative, "fro"))/std::sqrt(double(d));
    if (std::isfinite(change))
      this->distance_left = change/this->delta_t;
  }
  this->times_below_tolerance = (this->distance_left < this->tolerance) ? this->times_below_tolerance + 1 : 0;
  this->last_mean = mean;
  this->last_covariance = covariance;
  this->iterations_made = this->iterations_made + 1;
}

bool EnsembleKalmanMFDS::is_last_iteration(const EnsembleKalmanOutput* current_state) const
{
  return (this->number_of_iterations-1==current_state->enk_iteration) || this->has_settled();
}

void EnsembleKalmanMFDS::ensemble_kalman_evaluate_smcadaptive_part_given_smcfixed(EnsembleKalmanOutput* current_state)
{
  // iterate until stop.
  bool terminate = false;
  while (terminate==false)
  {
    this->the_worker->pack(&current_state->back());
    if (current_state->enk_iteration==0)
      this->check_ensemble_size(current_state->back());
    this->find_measurement_covariances(current_state);
    // the analysis: the noise of the augmented observation is scaled by
    // 1/delta_t (dev/plan.md 3.16), so the gains are computed for that scale
    // (there is no evidence estimate in MFDS)
    current_state->calculate_kalman_gains(1.0/this->delta_t);
    this->the_worker->shift(&current_state->back(),
                            1.0/this->delta_t);
    if (this->tolerance>0.0)
      this->update_settled(current_state->back());
    // the prediction for the next iteration: inflation about the mean
    this->predict_unless_last(current_state);
    
    current_state->set_llhd(current_state->log_likelihood);
    current_state->set_time();
    
    if (current_state->results_name!="")
      current_state->write(results_name);
    
    current_state->start_time = std::chrono::high_resolution_clock::now();

    // check termination, using sequencer
    if (this->is_last_iteration(current_state))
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
  if (this->is_last_iteration(current_state))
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
  bool terminate = false;
  while (terminate==false)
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
  bool terminate = false;
  while (terminate==false)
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
