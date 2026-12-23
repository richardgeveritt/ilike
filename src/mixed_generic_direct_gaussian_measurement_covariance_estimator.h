#ifndef MIXEDGENERICDIRECTGAUSSIANMEASUREMENTCOVARIANCEESTIMATOR_H
#define MIXEDGENERICDIRECTGAUSSIANMEASUREMENTCOVARIANCEESTIMATOR_H

#include <RcppArmadillo.h>
using namespace Rcpp;

#include "measurement_covariance_estimator.h"
#include "ilike_header.h"
#include "gaussian_independent_proposal_kernel.h"

namespace ilike
{

class MeasurementCovarianceEstimatorOutput;
class MixedGenericDirectGaussianMeasurementCovarianceEstimatorOutput;

class MixedGenericDirectGaussianMeasurementCovarianceEstimator : public MeasurementCovarianceEstimator
{
  
public:
  
  MixedGenericDirectGaussianMeasurementCovarianceEstimator();
  
  MixedGenericDirectGaussianMeasurementCovarianceEstimator(RandomNumberGenerator* rng_in,
                                                           size_t* seed_in,
                                                           Data* data_in,
                                                           std::shared_ptr<Transform> transform_in,
                                                           std::shared_ptr<Transform> summary_statistics_in,
                                                           Data* prior_data_in,
                                                           SimulateModelPtr simulator_in,
                                                           const std::vector<std::string> &prior_measurement_variables_in,
                                                           const std::vector<arma::mat> &prior_measurement_noises_in,
                                                           const std::vector<std::string> &data_measurement_variables_in);
  
  virtual ~MixedGenericDirectGaussianMeasurementCovarianceEstimator();
  
  MixedGenericDirectGaussianMeasurementCovarianceEstimator(const MixedGenericDirectGaussianMeasurementCovarianceEstimator &another);
  
  void operator=(const MixedGenericDirectGaussianMeasurementCovarianceEstimator &another);
  MeasurementCovarianceEstimator* duplicate() const;
  
  void setup();
  void setup(const Parameters &parameters);
  
  void set_parameters(const Parameters &conditioned_on_parameters_in);

  bool need_Cxx() const;
  
  void find_partial_Cygivenx(const arma::mat &Cxy,
                             const arma::mat &Cyy,
                             const arma::mat &packed_members);
  
  void find_Cygivenx(const arma::mat &inv_Cxx,
                     const arma::mat &Cxy,
                     const arma::mat &Cyy);
  
  arma::mat get_adjustment(const arma::mat &Zf,
                           const arma::mat &Dhathalf,
                           const arma::mat &P,
                           const arma::mat &Vtranspose,
                           const arma::mat &Yhat,
                           double inverse_incremental_temperature) const;
  
  arma::mat get_sqrt_adjustment(const arma::mat &Sigma,
                                const arma::mat &HSigmaHt,
                                double inverse_incremental_temperature) const;
  
  arma::mat get_Cygivenx() const;
  
  arma::mat get_unconditional_measurement_covariance(const arma::mat &Cyy,
                                                     double inverse_incremental_temperature) const;
  
  Parameters simulate(const Parameters &current_state);
  
  arma::colvec gaussian_simulate();

  // (C281) compact ensembles (MFDS): a member's rows are its output's
  // measurement state (likelihood part, then prior part) and its noise
  // (likelihood part, then prior part); simulated and turned into shift
  // terms as the output's simulate and get_shift do
  bool supports_compact_members() const { return true; }
  void compact_simulate(const Parameters &parameters,
                        arma::colvec &measurement_state,
                        arma::colvec &noise);
  arma::colvec compact_shift(const arma::colvec &measurement_state,
                             const arma::colvec &noise,
                             double inverse_incremental_temperature) const;
  
  // (dev/algorithms/kalman.md MA) a known part of the likelihood's noise that
  // the simulator does not include (the ABC kernel's), added to the noise
  // estimated from the simulations; with simulator_deterministic_in nothing is
  // estimated, and it is all of the noise
  void set_known_likelihood_noise(const arma::mat &covariance, bool simulator_deterministic_in);

  arma::mat get_prior_measurement_covariance() const;
  arma::mat get_prior_measurement_covariance_embedded_in_full_space() const;
  arma::mat get_measurement_covariance_for_likelihood_ratio(double inverse_incremental_temperature) const;
  
  void change_data();
  void change_data(std::shared_ptr<Data> new_data);
  
  void precompute_gaussian_covariance(double inverse_incremental_temperature,
                                      arma::mat &inv_sigma_precomp,
                                      double &log_det_precomp);
  
protected:
  
  friend MixedGenericDirectGaussianMeasurementCovarianceEstimatorOutput;
  
  MeasurementCovarianceEstimatorOutput* initialise_measurement_covariance_estimator();
  MeasurementCovarianceEstimatorOutput* initialise_measurement_covariance_estimator(const Parameters &conditioned_on_parameters);
  
  void setup_measurement_variables();
  void setup_measurement_variables(const Parameters &conditioned_on_parameters);
  
  void make_copy(const MixedGenericDirectGaussianMeasurementCovarianceEstimator &another);
  
  // not stored here
  //const Parameters* conditioned_on_parameters;

  SimulateModelPtr simulator;
  
  GaussianIndependentProposalKernel gaussian_simulator;
  
  size_t measurement_dimension; // dimension of prior
  
  arma::mat Cygivenx;
  arma::mat likelihood_Cygivenx;

  // (MA) empty: the noise is all estimated
  arma::mat known_likelihood_noise;
  bool simulator_deterministic = false;

  // the Cholesky factor of the noise to add to a simulated measurement
  arma::mat likelihood_noise_factor(double inverse_incremental_temperature) const;
  
  // mean of zero
  GaussianIndependentProposalKernel kernel;
  
  TransformToDataPtr transform_function;
  std::vector<GetMatrixPtr> prior_measurement_noise_functions;
  
  // in this class, this->measurement_variables (in base) always refers to the "true" measurement variables, for the likelihood term - not those for the prior, which we store in this derived class (same goes for the prior "Data")
  std::vector<std::string> prior_measurement_variables;
  
  // not stored here - points to prior state mean in base
  Data* prior_data;
  
};
}

#endif
