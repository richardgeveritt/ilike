#include "direct_gaussian_measurement_covariance_estimator.h"
#include "direct_gaussian_measurement_covariance_estimator_output.h"
#include "transform.h"

namespace ilike
{
DirectGaussianMeasurementCovarianceEstimator::DirectGaussianMeasurementCovarianceEstimator()
:GaussianMeasurementCovarianceEstimator()
{
}

DirectGaussianMeasurementCovarianceEstimator::DirectGaussianMeasurementCovarianceEstimator(RandomNumberGenerator* rng_in,
                                                                                           size_t* seed_in,
                                                                                           Data* data_in,
                                                                                           std::shared_ptr<Transform> transform_in,
                                                                                           std::shared_ptr<Transform> summary_statistics_in,
                                                                                           const std::vector<std::string> &measurement_variables_in)
: GaussianMeasurementCovarianceEstimator(rng_in,
                                         seed_in,
                                         data_in,
                                         transform_in,
                                         summary_statistics_in,
                                         measurement_variables_in)
{
  
}

DirectGaussianMeasurementCovarianceEstimator::~DirectGaussianMeasurementCovarianceEstimator()
{
}

DirectGaussianMeasurementCovarianceEstimator::DirectGaussianMeasurementCovarianceEstimator(const DirectGaussianMeasurementCovarianceEstimator &another)
:GaussianMeasurementCovarianceEstimator(another)
{
  this->make_copy(another);
}

void DirectGaussianMeasurementCovarianceEstimator::operator=(const DirectGaussianMeasurementCovarianceEstimator &another)
{
  if(this == &another)
    return;
  
  GaussianMeasurementCovarianceEstimator::operator=(another);
  this->make_copy(another);
}

void DirectGaussianMeasurementCovarianceEstimator::make_copy(const DirectGaussianMeasurementCovarianceEstimator &another)
{
  this->kernel = another.kernel;
  this->noise_reads_parameters_only = another.noise_reads_parameters_only;
}

arma::mat DirectGaussianMeasurementCovarianceEstimator::noise_covariance_at(size_t i, const Parameters &parameters) const
{
  return this->kernel.get_covariance(this->measurement_variables[i]);
}

// (QM-6) the factor's increment is N(y; m, C + R) with C the ensemble's
// covariance of the predicted measurement (positive semi-definite), and
// det(C + R) >= det R, so the density is at most N(0; 0, R); summed over the
// measurement variables. A covariance that is not positive definite gives no
// bound (+inf), so the filter is never stopped on a wrong one.
double DirectGaussianMeasurementCovarianceEstimator::log_noise_density_maximum(const Parameters &parameters) const
{
  if (!this->noise_reads_parameters_only)
    return arma::datum::inf;
  double result = 0.0;
  for (size_t i = 0; i < this->measurement_variables.size(); ++i)
  {
    arma::mat R = this->noise_covariance_at(i, parameters);
    double log_det = 0.0;
    if (R.n_rows == 0 || !arma::log_det_sympd(log_det, arma::symmatu(2.0 * M_PI * R)))
      return arma::datum::inf;
    result = result - 0.5 * log_det;
  }
  return result;
}

MeasurementCovarianceEstimatorOutput* DirectGaussianMeasurementCovarianceEstimator::initialise_measurement_covariance_estimator()
{
  MeasurementCovarianceEstimatorOutput* output = new DirectGaussianMeasurementCovarianceEstimatorOutput(this);
  return output;
}

MeasurementCovarianceEstimatorOutput* DirectGaussianMeasurementCovarianceEstimator::initialise_measurement_covariance_estimator(const Parameters &conditioned_on_parameters)
{
  MeasurementCovarianceEstimatorOutput* output = new DirectGaussianMeasurementCovarianceEstimatorOutput(this);
  return output;
}

void DirectGaussianMeasurementCovarianceEstimator::setup()
{
  this->setup_measurement_variables();
}

void DirectGaussianMeasurementCovarianceEstimator::setup(const Parameters &parameters)
{
  this->setup_measurement_variables(parameters);
}

arma::mat DirectGaussianMeasurementCovarianceEstimator::get_measurement_covariance() const
{
  return this->kernel.get_covariance(this->measurement_variables);
}

// (C279) h(x) for these parameters: the matrices for them first (they may
// depend on the parameters and on the time, C277), then the measurement state
// (through the summary statistics when there are some)
arma::colvec DirectGaussianMeasurementCovarianceEstimator::compact_measurement_state(const Parameters &parameters)
{
  this->set_parameters(parameters);
  if (this->summary_statistics==NULL)
    return this->get_measurement_state(parameters);
  return this->summary_statistics->transform(this->get_measurement_state_parameters(parameters)).get_colvec(this->measurement_variables);
}

arma::colvec DirectGaussianMeasurementCovarianceEstimator::compact_noise()
{
  return this->kernel.independent_simulate(*this->rng).get_colvec(this->measurement_variables);
}

arma::mat DirectGaussianMeasurementCovarianceEstimator::get_Cygivenx() const
{
  return this->kernel.get_covariance(this->measurement_variables);
}

arma::colvec DirectGaussianMeasurementCovarianceEstimator::get_measurement_state(const Parameters &parameters) const
{
  return this->get_measurement_state_parameters(parameters).get_colvec(this->measurement_variables);
}
}
