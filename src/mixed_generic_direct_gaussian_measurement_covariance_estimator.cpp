#include "transform.h"
#include "hooks.h"

#include "mixed_generic_direct_gaussian_measurement_covariance_estimator.h"
#include "mixed_generic_direct_gaussian_measurement_covariance_estimator_output.h"
#include "utils.h"

//boost::copy_range<std::vector<std::string>>(boost::join(prior_measurement_variables_in,data_measurement_variables_in))

namespace ilike
{
MixedGenericDirectGaussianMeasurementCovarianceEstimator::MixedGenericDirectGaussianMeasurementCovarianceEstimator()
:MeasurementCovarianceEstimator()
{
}

MixedGenericDirectGaussianMeasurementCovarianceEstimator::MixedGenericDirectGaussianMeasurementCovarianceEstimator(RandomNumberGenerator* rng_in,
                                                                                                                   size_t* seed_in,
                                                                                                                   Data* data_in,
                                                                                                                   std::shared_ptr<Transform> transform_in,
                                                                                                                   std::shared_ptr<Transform> summary_statistics_in,
                                                                                                                   Data* prior_data_in,
                                                                                                                   SimulateModelPtr simulator_in,
                                                                                                                   const std::vector<std::string> &prior_measurement_variables_in,
                                                                                                                   const std::vector<arma::mat> &prior_measurement_noises_in,
                                                                                                                   const std::vector<std::string> &data_measurement_variables_in)
: MeasurementCovarianceEstimator(rng_in,
                                 seed_in,
                                 data_in,
                                 transform_in,
                                 summary_statistics_in,
                                 data_measurement_variables_in)
{
  this->set_using_parameters = false;
  this->prior_measurement_variables = prior_measurement_variables_in;
  for (size_t i=0;
       i<this->prior_measurement_variables.size();
       ++i)
  {
    this->kernel.set_mean(this->prior_measurement_variables[i],
                          arma::colvec(prior_measurement_noises_in[i].n_rows));
    this->kernel.set_covariance(this->prior_measurement_variables[i],
                                prior_measurement_noises_in[i]);
  }
  this->transform_function = NULL;
  
  this->simulator = simulator_in;
  this->prior_data = prior_data_in;
}

MixedGenericDirectGaussianMeasurementCovarianceEstimator::~MixedGenericDirectGaussianMeasurementCovarianceEstimator()
{
}

MixedGenericDirectGaussianMeasurementCovarianceEstimator::MixedGenericDirectGaussianMeasurementCovarianceEstimator(const MixedGenericDirectGaussianMeasurementCovarianceEstimator &another)
:MeasurementCovarianceEstimator(another)
{
  this->make_copy(another);
}

void MixedGenericDirectGaussianMeasurementCovarianceEstimator::operator=(const MixedGenericDirectGaussianMeasurementCovarianceEstimator &another)
{
  if(this == &another)
    return;
  
  MeasurementCovarianceEstimator::operator=(another);
  this->make_copy(another);
}

void MixedGenericDirectGaussianMeasurementCovarianceEstimator::make_copy(const MixedGenericDirectGaussianMeasurementCovarianceEstimator &another)
{
  this->measurement_dimension = another.measurement_dimension;
  this->simulator = another.simulator;
  this->Cygivenx = another.Cygivenx;
  this->likelihood_Cygivenx = another.likelihood_Cygivenx;
  this->known_likelihood_noise = another.known_likelihood_noise;
  this->simulator_deterministic = another.simulator_deterministic;
  this->gaussian_simulator = another.gaussian_simulator;
  
  this->kernel = another.kernel;
  this->prior_measurement_noise_functions = another.prior_measurement_noise_functions;
  this->transform_function = another.transform_function;
  
  this->prior_measurement_variables = another.prior_measurement_variables;
  this->prior_data = another.prior_data;
}

MeasurementCovarianceEstimator* MixedGenericDirectGaussianMeasurementCovarianceEstimator::duplicate() const
{
  return( new MixedGenericDirectGaussianMeasurementCovarianceEstimator(*this));
}

MeasurementCovarianceEstimatorOutput* MixedGenericDirectGaussianMeasurementCovarianceEstimator::initialise_measurement_covariance_estimator()
{
  MeasurementCovarianceEstimatorOutput* output = new MixedGenericDirectGaussianMeasurementCovarianceEstimatorOutput(this);
  return output;
}

MeasurementCovarianceEstimatorOutput* MixedGenericDirectGaussianMeasurementCovarianceEstimator::initialise_measurement_covariance_estimator(const Parameters &conditioned_on_parameters)
{
  MeasurementCovarianceEstimatorOutput* output = new MixedGenericDirectGaussianMeasurementCovarianceEstimatorOutput(this);
  return output;
}

void MixedGenericDirectGaussianMeasurementCovarianceEstimator::setup()
{
  this->setup_measurement_variables();
}

void MixedGenericDirectGaussianMeasurementCovarianceEstimator::setup(const Parameters &parameters)
{
  this->setup_measurement_variables(parameters);
}

void MixedGenericDirectGaussianMeasurementCovarianceEstimator::setup_measurement_variables()
{
  Data likelihood_dummy_data = this->simulator(*this->rng,Parameters());
  if (this->summary_statistics!=NULL) // (the measurement is the summaries)
    likelihood_dummy_data = this->summary_statistics->transform(likelihood_dummy_data);
  std::vector<arma::colvec> means;
  means.reserve(this->measurement_variables.size());
  std::vector<arma::mat> covs;
  covs.reserve(this->measurement_variables.size());
  this->measurement_dimension = 0;
  for (size_t i=0; i<this->measurement_variables.size(); ++i)
  {
    arma::colvec current_vector = arma::vectorise(likelihood_dummy_data[this->measurement_variables[i]]);
    means.push_back(arma::zeros<arma::colvec>(current_vector.n_rows));
    covs.push_back(arma::eye(current_vector.n_rows,current_vector.n_rows));
    this->measurement_dimension = this->measurement_dimension + current_vector.n_rows;
  }
  this->gaussian_simulator = GaussianIndependentProposalKernel(this->measurement_variables,
                                                               means,
                                                               covs);
}

void MixedGenericDirectGaussianMeasurementCovarianceEstimator::setup_measurement_variables(const Parameters &conditioned_on_parameters)
{
  Data likelihood_dummy_data = this->simulator(*this->rng,conditioned_on_parameters);
  if (this->summary_statistics!=NULL)
    likelihood_dummy_data = this->summary_statistics->transform(likelihood_dummy_data);
  std::vector<arma::colvec> means;
  means.reserve(this->measurement_variables.size());
  std::vector<arma::mat> covs;
  covs.reserve(this->measurement_variables.size());
  this->measurement_dimension = 0;
  for (size_t i=0; i<this->measurement_variables.size(); ++i)
  {
    arma::colvec current_vector = arma::vectorise(likelihood_dummy_data[this->measurement_variables[i]]);
    means.push_back(arma::zeros<arma::colvec>(current_vector.n_rows));
    covs.push_back(arma::eye(current_vector.n_rows,current_vector.n_rows));
    this->measurement_dimension = this->measurement_dimension + current_vector.n_rows;
  }
  this->gaussian_simulator = GaussianIndependentProposalKernel(this->measurement_variables,
                                                               means,
                                                               covs);
}

arma::mat MixedGenericDirectGaussianMeasurementCovarianceEstimator::get_Cygivenx() const
{
  return this->Cygivenx;
}

arma::mat MixedGenericDirectGaussianMeasurementCovarianceEstimator::get_adjustment(const arma::mat &Zf,
                                                                                   const arma::mat &Dhathalf,
                                                                                   const arma::mat &P,
                                                                                   const arma::mat &Vtranspose,
                                                                                   const arma::mat &Yhat,
                                                                                   double inverse_incremental_temperature) const
{
  // follows https://arxiv.org/abs/2006.02941
  //arma::mat for_eig = V*((inverse_incremental_temperature-1.0)*this->Cygivenx + inverse_incremental_temperature*this->get_prior_measurement_covariance_embedded_in_full_space())*V.t();
  
  
  arma::mat for_eig = adjustment_inner_matrix(Vtranspose, Yhat, (inverse_incremental_temperature-1.0)*this->get_Cygivenx() + inverse_incremental_temperature*this->get_prior_measurement_covariance_embedded_in_full_space());
  
  return adjustment_matrix(P, Dhathalf, for_eig);
}

arma::mat MixedGenericDirectGaussianMeasurementCovarianceEstimator::get_sqrt_adjustment(const arma::mat &Cxy,
                                                                                        const arma::mat &Cyy,
                                                                                        double inverse_incremental_temperature) const
{
  ilike::stop("MixedGenericDirectGaussianMeasurementCovarianceEstimator::get_sqrt_adjustment - not yet implemented.");
  
}

void MixedGenericDirectGaussianMeasurementCovarianceEstimator::set_parameters(const Parameters &conditioned_on_parameters_in)
{
  if (this->set_using_parameters)
  {
    for (size_t i=0;
         i<this->prior_measurement_variables.size();
         ++i)
    {
      this->kernel.set_covariance(this->prior_measurement_variables[i],
                                  this->prior_measurement_noise_functions[i](conditioned_on_parameters_in));
    }
  }
}

bool MixedGenericDirectGaussianMeasurementCovarianceEstimator::need_Cxx() const
{
  return true;
}

void MixedGenericDirectGaussianMeasurementCovarianceEstimator::find_Cygivenx(const arma::mat &inv_Cxx,
                                                                             const arma::mat &Cxy,
                                                                             const arma::mat &Cyy)
{
  arma::mat subCxy = Cxy.submat(0, 0, Cxy.n_rows-1, this->measurement_dimension-1);
  this->Cygivenx = arma::mat(Cyy.n_rows,Cyy.n_cols);
  this->likelihood_Cygivenx = Cyy.submat(0, 0, this->measurement_dimension-1, this->measurement_dimension-1) - subCxy.t()*inv_Cxx*subCxy;
  if (this->simulator_deterministic)
    this->likelihood_Cygivenx.zeros();
  this->Cygivenx.submat(0, 0, this->measurement_dimension-1, this->measurement_dimension-1) = this->likelihood_Cygivenx;
}

arma::mat MixedGenericDirectGaussianMeasurementCovarianceEstimator::get_unconditional_measurement_covariance(const arma::mat &Cyy,
                                                                                                             double inverse_incremental_temperature) const
{
  arma::mat gaussian_meas_cov = this->get_prior_measurement_covariance();
  arma::mat total_gaussian_meas_cov = arma::mat(Cyy.n_rows,Cyy.n_cols);
  total_gaussian_meas_cov.submat(this->measurement_dimension, this->measurement_dimension, this->measurement_dimension+gaussian_meas_cov.n_rows-1, this->measurement_dimension+gaussian_meas_cov.n_rows-1) = gaussian_meas_cov;
  if (this->known_likelihood_noise.n_elem > 0)
    total_gaussian_meas_cov.submat(0, 0, this->measurement_dimension-1, this->measurement_dimension-1) = this->known_likelihood_noise;
  return Cyy + (inverse_incremental_temperature-1.0)*this->Cygivenx + inverse_incremental_temperature*total_gaussian_meas_cov;
}

arma::mat MixedGenericDirectGaussianMeasurementCovarianceEstimator::get_prior_measurement_covariance() const
{
  return this->kernel.get_covariance(this->prior_measurement_variables);
}

arma::mat MixedGenericDirectGaussianMeasurementCovarianceEstimator::get_prior_measurement_covariance_embedded_in_full_space() const
{
  arma::mat output(this->Cygivenx.n_rows,this->Cygivenx.n_rows);
  output.submat(this->measurement_dimension, this->measurement_dimension, this->Cygivenx.n_rows-1, this->Cygivenx.n_rows-1) = this->get_prior_measurement_covariance();
  if (this->known_likelihood_noise.n_elem > 0)
    output.submat(0, 0, this->measurement_dimension-1, this->measurement_dimension-1) = this->known_likelihood_noise;
  return output;
}

void MixedGenericDirectGaussianMeasurementCovarianceEstimator::set_known_likelihood_noise(const arma::mat &covariance, bool simulator_deterministic_in)
{
  this->known_likelihood_noise = covariance;
  this->simulator_deterministic = simulator_deterministic_in;
}

// (the simulated measurement has one copy of the simulator's noise already,
// and none of the known part)
arma::mat MixedGenericDirectGaussianMeasurementCovarianceEstimator::likelihood_noise_factor(double inverse_incremental_temperature) const
{
  if (this->known_likelihood_noise.n_elem == 0)
    return arma::chol((inverse_incremental_temperature-1.0)*this->likelihood_Cygivenx, "lower");
  return arma::chol(arma::symmatu((inverse_incremental_temperature-1.0)*this->likelihood_Cygivenx + inverse_incremental_temperature*this->known_likelihood_noise), "lower");
}

arma::mat MixedGenericDirectGaussianMeasurementCovarianceEstimator::get_measurement_covariance_for_likelihood_ratio(double inverse_incremental_temperature) const
{
  arma::mat likelihood_part = inverse_incremental_temperature*this->Cygivenx;
  arma::mat prior_part = inverse_incremental_temperature*this->get_prior_measurement_covariance();
  arma::mat output(likelihood_part.n_rows+prior_part.n_rows,likelihood_part.n_rows+prior_part.n_rows);
  output.submat(0, 0, likelihood_part.n_rows-1, likelihood_part.n_rows-1) = likelihood_part;
  output.submat(likelihood_part.n_rows, likelihood_part.n_rows, likelihood_part.n_rows+prior_part.n_rows-1, likelihood_part.n_rows+prior_part.n_rows-1) = prior_part;
  return output;
}

// (C281) as MixedGenericDirectGaussianMeasurementCovarianceEstimatorOutput::
// simulate (simulate_at at the model's parameters, T^{-1}(u) with a
// transform, and the ensemble point u), with the same draws in the same order
// (the simulator, the likelihood noise, then the prior noise after
// set_parameters)
void MixedGenericDirectGaussianMeasurementCovarianceEstimator::compact_simulate(const Parameters &parameters,
                                                                                arma::colvec &measurement_state,
                                                                                arma::colvec &noise)
{
  Parameters model_parameters = (this->transform == NULL) ? parameters : this->transform->inverse_transform(parameters);
  arma::colvec likelihood_measurement_state;
  if (this->summary_statistics==NULL)
    likelihood_measurement_state = this->simulate(model_parameters).get_colvec(this->measurement_variables);
  else
    likelihood_measurement_state = this->summary_statistics->transform(this->simulate(model_parameters)).get_colvec(this->measurement_variables);
  arma::colvec prior_measurement_state;
  if (this->transform_function!=NULL)
    prior_measurement_state = this->transform_function(parameters).get_colvec(this->prior_measurement_variables);
  else
    prior_measurement_state = parameters.get_colvec(this->prior_measurement_variables);
  arma::colvec likelihood_random_shift = this->gaussian_simulate();
  this->set_parameters(parameters);
  arma::colvec prior_random_shift = this->kernel.independent_simulate(*this->rng).get_colvec(this->prior_measurement_variables);
  measurement_state = arma::join_cols(likelihood_measurement_state, prior_measurement_state);
  noise = arma::join_cols(likelihood_random_shift, prior_random_shift);
}

// (C281) as the output's get_shift, from the rows: the likelihood part is the
// first measurement_dimension entries of each row (the simulator's
// measurement, set up from its output; the likelihood noise has this length,
// and get_shift adds the two), the prior part the rest
arma::colvec MixedGenericDirectGaussianMeasurementCovarianceEstimator::compact_shift(const arma::colvec &measurement_state,
                                                                                      const arma::colvec &noise,
                                                                                      double inverse_incremental_temperature) const
{
  arma::uword n_likelihood = arma::uword(this->measurement_dimension);
  arma::colvec likelihood_measurement_state = measurement_state.head(n_likelihood);
  arma::colvec prior_measurement_state = measurement_state.tail(measurement_state.n_elem - n_likelihood);
  arma::colvec likelihood_random_shift = noise.head(n_likelihood);
  arma::colvec prior_random_shift = noise.tail(noise.n_elem - n_likelihood);
  arma::colvec blank_measurement = arma::colvec(likelihood_measurement_state.n_elem);
  arma::colvec blank_prior = arma::colvec(prior_measurement_state.n_elem);
  if ((inverse_incremental_temperature-1.0)==0.0)
  {
    return arma::join_cols(likelihood_measurement_state,prior_measurement_state) + arma::join_cols(blank_measurement,prior_random_shift);
  }
  else
  {
    return arma::join_cols(likelihood_measurement_state,prior_measurement_state) + arma::join_cols(this->likelihood_noise_factor(inverse_incremental_temperature)*likelihood_random_shift,blank_prior) + arma::join_cols(blank_measurement,sqrt(inverse_incremental_temperature)*prior_random_shift);
  }
}

Parameters MixedGenericDirectGaussianMeasurementCovarianceEstimator::simulate(const Parameters &current_state)
{
  return this->simulator(*this->rng,
                         current_state);
}

arma::colvec MixedGenericDirectGaussianMeasurementCovarianceEstimator::gaussian_simulate()
{
  return this->gaussian_simulator.independent_simulate(*this->rng).get_colvec(this->measurement_variables);
}

void MixedGenericDirectGaussianMeasurementCovarianceEstimator::change_data()
{
  this->current_data = this->data;
  if (this->measurement_variables.size()>0)
  {
    this->measurement = (*this->current_data)[this->measurement_variables[0]].as_col();
    
    for (size_t i=1; i<this->measurement_variables.size(); ++i)
    {
      this->measurement = join_cols(this->measurement,(*this->current_data)[this->measurement_variables[i]].as_col());
    }
  }
  else
  {
    ilike::stop("MixedGenericDirectGaussianMeasurementCovarianceEstimator::change_data - need measurement_variables.");
  }
  
  if (this->prior_measurement_variables.size()>0)
  {
    this->measurement = join_cols(this->measurement,(*this->prior_data)[this->prior_measurement_variables[0]].as_col());
    
    for (size_t i=1; i<this->prior_measurement_variables.size(); ++i)
    {
      this->measurement = join_cols(this->measurement,(*this->prior_data)[this->prior_measurement_variables[i]].as_col());
    }
  }
  else
  {
    ilike::stop("MixedGenericDirectGaussianMeasurementCovarianceEstimator::change_data - need prior_measurement_variables.");
  }
}

void MixedGenericDirectGaussianMeasurementCovarianceEstimator::change_data(std::shared_ptr<Data> new_data)
{
  this->current_data = new_data.get();
  if (this->measurement_variables.size()>0)
  {
    this->measurement = (*this->current_data)[this->measurement_variables[0]].as_col();
    
    if (this->measurement_variables.size()>0)
    {
      for (size_t i=1; i<this->measurement_variables.size(); ++i)
      {
        this->measurement = join_cols(this->measurement,(*this->current_data)[this->measurement_variables[i]].as_col());
      }
    }
  }
  
  if (this->prior_measurement_variables.size()>0)
  {
    this->measurement = (*this->prior_data)[this->prior_measurement_variables[0]].as_col();
    
    for (size_t i=1; i<this->prior_measurement_variables.size(); ++i)
    {
      this->measurement = join_cols(this->measurement,(*this->prior_data)[this->prior_measurement_variables[i]].as_col());
    }
  }
}

void MixedGenericDirectGaussianMeasurementCovarianceEstimator::precompute_gaussian_covariance(double inverse_incremental_temperature,
                                                                                              arma::mat &inv_sigma_precomp,
                                                                                              double &log_det_precomp)
{
  arma::mat for_precomp = this->get_measurement_covariance_for_likelihood_ratio(inverse_incremental_temperature);
  inv_sigma_precomp = arma::inv_sympd(for_precomp);
  log_det_precomp = arma::log_det_sympd(for_precomp);
}
}
