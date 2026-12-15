#ifndef DIRECTGAUSSIANMEASUREMENTCOVARIANCEESTIMATOR_H
#define DIRECTGAUSSIANMEASUREMENTCOVARIANCEESTIMATOR_H

#include <RcppArmadillo.h>
using namespace Rcpp;

#include <vector>
#include "gaussian_measurement_covariance_estimator.h"
#include "ilike_header.h"
#include "gaussian_independent_proposal_kernel.h"

namespace ilike
{

class DirectGaussianMeasurementCovarianceEstimatorOutput;

class DirectGaussianMeasurementCovarianceEstimator : public GaussianMeasurementCovarianceEstimator
{
  
public:
  
  DirectGaussianMeasurementCovarianceEstimator();

  DirectGaussianMeasurementCovarianceEstimator(RandomNumberGenerator* rng_in,
                                               size_t* seed_in,
                                               Data* data_in,
                                               std::shared_ptr<Transform> transform_in,
                                               std::shared_ptr<Transform> summary_statistics_in,
                                               const std::vector<std::string> &measurement_variables_in);
  
  virtual ~DirectGaussianMeasurementCovarianceEstimator();
  
  DirectGaussianMeasurementCovarianceEstimator(const DirectGaussianMeasurementCovarianceEstimator &another);
  
  void operator=(const DirectGaussianMeasurementCovarianceEstimator &another);
  
  virtual void set_parameters(const Parameters &conditioned_on_parameters_in)=0;
  
  // (C264: virtual, so the linear case can stack its values without a map)
  virtual arma::colvec get_measurement_state(const Parameters &parameters) const;
  virtual Parameters get_measurement_state_parameters(const Parameters &parameters) const=0;

  arma::mat get_Cygivenx() const;

  // (C279) see MeasurementCovarianceEstimator; the output's simulate uses the
  // same two functions
  bool supports_compact_members() const { return this->transform == NULL; }
  arma::colvec compact_measurement_state(const Parameters &parameters);
  arma::colvec compact_noise();

  arma::mat get_measurement_covariance() const;

  // (QM-6) see MeasurementCovarianceEstimator; set from the recipe when the
  // noise covariance is numbers or an expression (which cannot read the state)
  void set_noise_reads_parameters_only() { this->noise_reads_parameters_only = true; }
  bool noise_density_bounded() const { return this->noise_reads_parameters_only; }
  double log_noise_density_maximum(const Parameters &parameters) const;
  
  void setup();
  void setup(const Parameters &parameters);
  
protected:
  
  // mean of zero
  GaussianIndependentProposalKernel kernel;
  
  friend DirectGaussianMeasurementCovarianceEstimatorOutput;
  
  MeasurementCovarianceEstimatorOutput* initialise_measurement_covariance_estimator();
  MeasurementCovarianceEstimatorOutput* initialise_measurement_covariance_estimator(const Parameters &conditioned_on_parameters);

  void make_copy(const DirectGaussianMeasurementCovarianceEstimator &another);

  // (QM-6) the noise covariance of measurement variable i at these
  // parameters: the constant one by default; the subclasses with functions
  // evaluate them (without changing the kernel)
  virtual arma::mat noise_covariance_at(size_t i, const Parameters &parameters) const;
  bool noise_reads_parameters_only = false;

  // mean of zero
  //GaussianIndependentProposalKernel kernel;

};
}

#endif
