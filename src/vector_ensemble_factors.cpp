#include "vector_ensemble_factors.h"
#include "series_data.h"
#include "measurement_covariance_estimator.h"
#include "measurement_covariance_estimator_output.h"
#include "vector_factor_variables.h"
#include "vector_ensemble_factor_variables.h"
#include "parameters.h"
#include "index.h"
#include "ensemble.h"

namespace ilike
{
VectorEnsembleFactors::VectorEnsembleFactors()
:EnsembleFactors()
{
  this->measurement_covariance_estimators.resize(0);
  this->measurement_covariance_estimator_temp_data.resize(0);
}

VectorEnsembleFactors::VectorEnsembleFactors(const std::vector<MeasurementCovarianceEstimator*> &measurement_covariance_estimators_in)
:EnsembleFactors()
{
  this->measurement_covariance_estimators.reserve(measurement_covariance_estimators_in.size());
  for (auto k : measurement_covariance_estimators_in)
    this->measurement_covariance_estimators.emplace_back(k);
}

VectorEnsembleFactors::~VectorEnsembleFactors()
{
  for (auto i=this->measurement_covariance_estimators.begin();
       i!=this->measurement_covariance_estimators.end();
       ++i)
  {
    if (*i!=NULL)
      (*i).reset();
  }
  
}

//Copy constructor for the VectorEnsembleFactors class.
VectorEnsembleFactors::VectorEnsembleFactors(const VectorEnsembleFactors &another)
:EnsembleFactors(another)
{
  this->make_copy(another);
}

void VectorEnsembleFactors::operator=(const VectorEnsembleFactors &another)
{
  if(this == &another){ //if a==a
    return;
  }
  
  for (auto i=this->measurement_covariance_estimators.begin();
       i!=this->measurement_covariance_estimators.end();
       ++i)
  {
    if (*i!=NULL)
      (*i).reset();
  }
  this->measurement_covariance_estimators.clear();

  EnsembleFactors::operator=(another);
  this->make_copy(another);
}

EnsembleFactors* VectorEnsembleFactors::duplicate() const
{
  return( new VectorEnsembleFactors(*this));
}

void VectorEnsembleFactors::make_copy(const VectorEnsembleFactors &another)
{
  this->measurement_covariance_estimators.resize(0);
  this->measurement_covariance_estimators.reserve(another.measurement_covariance_estimators.size());
  for (auto i=another.measurement_covariance_estimators.begin();
       i!=another.measurement_covariance_estimators.end();
       ++i)
  {
    if (*i!=NULL)
      this->measurement_covariance_estimators.emplace_back((*i)->duplicate());
    else
      this->measurement_covariance_estimators.emplace_back();
  }
  
  this->measurement_covariance_estimator_temp_data = another.measurement_covariance_estimator_temp_data;
}

void VectorEnsembleFactors::set_data(const Index* index, size_t last_index)
{
  if (this->measurement_covariance_estimators.size()==0)
    return;
  
  arma::uvec indices = index->get_uvec();
  
  // assumption that all llhd_estimators point to the same data
  Data* all_data = this->measurement_covariance_estimators[0]->get_data();
  
  if (this->measurement_covariance_estimator_temp_data.size()==0)
  {
    this->measurement_covariance_estimator_temp_data.push_back(std::make_shared<Data>(rows_of_series(*all_data, indices, last_index)));
  }
  else
  {
    this->measurement_covariance_estimator_temp_data[0] = std::make_shared<Data>(rows_of_series(*all_data, indices, last_index));
  }
  
  for (auto i=this->measurement_covariance_estimators.begin();
       i!=this->measurement_covariance_estimators.end();
       ++i)
  {
    (*i)->change_data(this->measurement_covariance_estimator_temp_data[0]);
  }
}

std::vector<arma::colvec*> VectorEnsembleFactors::get_measurements()
{
  std::vector<arma::colvec*> measurements;
  measurements.reserve(this->measurement_covariance_estimators.size());
  
  for (auto i=this->measurement_covariance_estimators.begin();
       i != this->measurement_covariance_estimators.end();
       ++i)
  {
    measurements.push_back((*i)->get_measurement_pointer());
  }
  
  return measurements;
}

EnsembleFactorVariables* VectorEnsembleFactors::simulate_ensemble_factor_variables(const Parameters &simulated_parameters) const
{
  std::vector<MeasurementCovarianceEstimatorOutput*> outputs;
  outputs.reserve(this->measurement_covariance_estimators.size());
  
  for (auto i=this->measurement_covariance_estimators.begin();
       i != this->measurement_covariance_estimators.end();
       ++i)
  {
    outputs.push_back((*i)->initialise(simulated_parameters));
    outputs.back()->simulate(simulated_parameters);
  }
  
  return new VectorEnsembleFactorVariables(this,
                                           outputs);
}

EnsembleFactorVariables* VectorEnsembleFactors::subsample_simulate_ensemble_factor_variables(const Parameters &simulated_parameters) const
{
  std::vector<MeasurementCovarianceEstimatorOutput*> outputs;
  outputs.reserve(this->measurement_covariance_estimators.size());
  
  for (auto i=this->measurement_covariance_estimators.begin();
       i != this->measurement_covariance_estimators.end();
       ++i)
  {
    outputs.push_back((*i)->initialise(simulated_parameters));
    outputs.back()->subsample_simulate(simulated_parameters);
  }
  
  return new VectorEnsembleFactorVariables(this,
                                           outputs);
}

bool VectorEnsembleFactors::need_Cxx() const
{
  for (auto i=this->measurement_covariance_estimators.begin();
       i!=this->measurement_covariance_estimators.end();
       ++i)
  {
    if ((*i)->need_Cxx()==true)
    {
      return true;
      break;
    }
  }
  return false;
}

void VectorEnsembleFactors::find_Cygivenx(const arma::mat &inv_Cxx,
                                          const std::vector<arma::mat> &Cxys,
                                          const std::vector<arma::mat> &Cyys) const
{
  for (size_t i=0;
       i<this->measurement_covariance_estimators.size();
       ++i)
  {
    this->measurement_covariance_estimators[i]->find_Cygivenx(inv_Cxx,
                                                              Cxys[i],
                                                              Cyys[i]);
  }
}

// (C2510) A step of the inversion conditions on all the data at once, so with
// several factors the update is that of one measurement, the factors' stacked:
// covariance cov(h) + V, with cov(h) of the whole stacked vector (so also how
// the factors' predictions vary together) and V block diagonal (the factors'
// noises are independent given the parameters). The joint gain is kept as its
// blocks of columns, one for each factor, so that a shifter's sum over the
// factors of K_j (y_j - ...) is K (y - ...); one matrix updates the deviations.
// Before, each factor's gain and density were found on their own, as if the
// factors' predictions did not vary together.
arma::colvec VectorEnsembleFactors::joint_data() const
{
  arma::colvec data = *this->measurement_covariance_estimators[0]->get_measurement_pointer();
  for (size_t i=1; i<this->measurement_covariance_estimators.size(); ++i)
    data = arma::join_cols(data, *this->measurement_covariance_estimators[i]->get_measurement_pointer());
  return data;
}

arma::colvec VectorEnsembleFactors::joint_mean(const Ensemble* ensemble) const
{
  arma::colvec mean = ensemble->myys[0];
  for (size_t i=1; i<this->measurement_covariance_estimators.size(); ++i)
    mean = arma::join_cols(mean, ensemble->myys[i]);
  return mean;
}

arma::mat VectorEnsembleFactors::joint_noise_covariance(double inverse_incremental_temperature) const
{
  const arma::uword d = this->joint_data().n_elem;
  arma::mat V(d, d, arma::fill::zeros);
  arma::uword start = 0;
  for (size_t i=0; i<this->measurement_covariance_estimators.size(); ++i)
  {
    const arma::uword n = this->measurement_covariance_estimators[i]->get_measurement_pointer()->n_elem;
    V.submat(start, start, start + n - 1, start + n - 1) =
      this->measurement_covariance_estimators[i]->get_unconditional_measurement_covariance(arma::mat(n, n, arma::fill::zeros),
                                                                                           inverse_incremental_temperature);
    start += n;
  }
  return V;
}

arma::mat VectorEnsembleFactors::joint_covariance(const Ensemble* ensemble, double inverse_incremental_temperature) const
{
  if (this->measurement_covariance_estimators.size() == 1)
    return this->measurement_covariance_estimators[0]->get_unconditional_measurement_covariance(ensemble->Cyys[0],
                                                                                                inverse_incremental_temperature);
  arma::mat states = ensemble->packed_measurement_states[0];
  for (size_t i=1; i<this->measurement_covariance_estimators.size(); ++i)
    states = arma::join_rows(states, ensemble->packed_measurement_states[i]);
  return arma::symmatu(arma::cov(states)) + this->joint_noise_covariance(inverse_incremental_temperature);
}

void VectorEnsembleFactors::set_kalman_gains(Ensemble* ensemble, const arma::mat &covariance) const
{
  ensemble->kalman_gains.clear();
  if (this->measurement_covariance_estimators.size() == 1)
  {
    ensemble->kalman_gains.push_back(ensemble->Cxys[0]*covariance.i());
    return;
  }
  arma::mat Cxy = ensemble->Cxys[0];
  for (size_t i=1; i<this->measurement_covariance_estimators.size(); ++i)
    Cxy = arma::join_rows(Cxy, ensemble->Cxys[i]);
  const arma::mat gain = Cxy*covariance.i();
  arma::uword start = 0;
  for (size_t i=0; i<this->measurement_covariance_estimators.size(); ++i)
  {
    ensemble->kalman_gains.push_back(gain.cols(start, start + ensemble->Cxys[i].n_cols - 1));
    start += ensemble->Cxys[i].n_cols;
  }
}

double VectorEnsembleFactors::log_tempering_constant(double inverse_incremental_temperature) const
{
  double result = 0.0;
  for (size_t i=0; i<this->measurement_covariance_estimators.size(); ++i)
  {
    arma::mat Cygivenx = this->measurement_covariance_estimators[i]->get_Cygivenx();
    double d = Cygivenx.n_rows;
    result = result + (d/2.0)*log(inverse_incremental_temperature) + (d/2.0)*(1.0-(1.0/inverse_incremental_temperature))*log(2.0*M_PI) + (1.0/2.0)*(1.0-(1.0/inverse_incremental_temperature))*arma::log_det_sympd(Cygivenx);
  }
  return result;
}

std::vector<arma::mat> VectorEnsembleFactors::get_adjustments(const arma::mat &Zf,
                                                              const arma::mat &Dhathalf,
                                                              const arma::mat &P,
                                                              const arma::mat &Vtranspose,
                                                              const std::vector<arma::mat> &Yhats,
                                                              double inverse_incremental_temperature) const
{
  if (this->measurement_covariance_estimators.size() == 1)
    return { this->measurement_covariance_estimators[0]->get_adjustment(Zf, Dhathalf, P, Vtranspose, Yhats[0], inverse_incremental_temperature) };
  arma::mat Yhat = Yhats[0];
  for (size_t i=1; i<Yhats.size(); ++i)
    Yhat = arma::join_rows(Yhat, Yhats[i]);
  const arma::mat V = this->joint_noise_covariance(inverse_incremental_temperature);
  return { adjustment_matrix(P, Dhathalf, adjustment_inner_matrix(Vtranspose, Yhat, V)) };
}

std::vector<arma::mat> VectorEnsembleFactors::get_sqrt_adjustments(const std::vector<arma::mat> &Cxys,
                                                                   const std::vector<arma::mat> &Cyys,
                                                                   double inverse_incremental_temperature) const
{
  if (this->measurement_covariance_estimators.size() == 1)
    return { this->measurement_covariance_estimators[0]->get_sqrt_adjustment(Cxys[0], Cyys[0], inverse_incremental_temperature) };
  arma::mat Cxy = Cxys[0];
  arma::mat H = this->measurement_covariance_estimators[0]->get_measurement_matrix();
  for (size_t i=1; i<Cxys.size(); ++i)
  {
    Cxy = arma::join_rows(Cxy, Cxys[i]);
    H = arma::join_cols(H, this->measurement_covariance_estimators[i]->get_measurement_matrix());
  }
  const arma::mat V = this->joint_noise_covariance(inverse_incremental_temperature);
  // (the covariance of the stacked H x is H cov(x) H^T = H cov(x, H x): each
  // measurement is linear)
  const arma::mat sqrtV = arma::sqrtmat_sympd(V);
  const arma::mat sqrtS = arma::sqrtmat_sympd(arma::symmatu(H*Cxy) + V);
  const arma::mat K = Cxy*arma::inv_sympd(sqrtS)*arma::inv_sympd(sqrtS + sqrtV);
  return { arma::eye(Cxy.n_rows, Cxy.n_rows) - K*H };
}

double VectorEnsembleFactors::get_incremental_likelihood(Ensemble* ensemble) const
{
  const arma::mat S = this->joint_covariance(ensemble, 1.0);
  this->set_kalman_gains(ensemble, S);
  return dmvnorm(this->joint_data(), this->joint_mean(ensemble), S);
}

double VectorEnsembleFactors::get_mc_inversion_incremental_likelihood(Ensemble* ensemble,
                                                                   double inverse_incremental_temperature) const
{
  return this->get_inversion_incremental_likelihood(ensemble, inverse_incremental_temperature);
}

double VectorEnsembleFactors::get_inversion_incremental_likelihood(Ensemble* ensemble,
                                                                   double inverse_incremental_temperature) const
{
  const arma::mat S = this->joint_covariance(ensemble, inverse_incremental_temperature);
  this->set_kalman_gains(ensemble, S);
  return this->log_tempering_constant(inverse_incremental_temperature) + dmvnorm(this->joint_data(), this->joint_mean(ensemble), S);
}

double VectorEnsembleFactors::get_unbiased_inversion_incremental_likelihood(Ensemble* ensemble,
                                                                            double inverse_incremental_temperature) const
{
  this->set_kalman_gains(ensemble, this->joint_covariance(ensemble, inverse_incremental_temperature));
  // (dev/algorithms/kalman.md QM-5) Ghurye & Olkin's estimate from the
  // shift terms, a sample of the predicted measurement with its noise at
  // this temperature (see Ensemble::log_unbiased_gaussian_density); before,
  // it was given Cov h + r R, not a sample covariance, which biased it
  std::vector<size_t> all(this->measurement_covariance_estimators.size());
  for (size_t i=0; i<all.size(); ++i)
    all[i] = i;
  return this->log_tempering_constant(inverse_incremental_temperature) +
    ensemble->log_unbiased_gaussian_density(all, this->joint_data(), inverse_incremental_temperature);
}

// (C2490) The members' predicted measurements without observation noise. A
// Gaussian data model's are h(x_j) itself. A simulator's are draws that
// contain the noise whose covariance R is estimated from the ensemble, as the
// residual of the regression of the measurements on the members, so their
// noise-free part is that regression's fitted value.
arma::mat VectorEnsembleFactors::noise_free_measurements(const Ensemble* ensemble, size_t i) const
{
  const arma::mat &states = ensemble->packed_measurement_states[i];
  if (!this->measurement_covariance_estimators[i]->need_Cxx())
    return states;
  arma::mat deviations = ensemble->packed_members.each_row() - arma::mean(ensemble->packed_members, 0);
  arma::mat fitted = deviations*(ensemble->inv_Cxx*ensemble->Cxys[i]);
  fitted.each_row() += arma::mean(states, 0);
  return fitted;
}

// (C2490) the log of each member's estimate of the ratio of normalising
// constants, with r the inverse incremental temperature: the sum over the
// factors of c + log N(y; g_j, r R), g_j the noise-free measurement. (For
// a simulator the members' weights use the simulated measurement in place of
// g_j, whose noise would then count twice.)
arma::colvec VectorEnsembleFactors::log_increment_terms(const Ensemble* ensemble, double inverse_incremental_temperature) const
{
  const double r = inverse_incremental_temperature;
  arma::colvec terms(ensemble->size(), arma::fill::zeros);
  for (size_t i=0; i<this->measurement_covariance_estimators.size(); ++i)
  {
    const arma::mat R = this->measurement_covariance_estimators[i]->get_Cygivenx();
    const double d = R.n_rows;
    const double log_det = arma::log_det_sympd(R);
    terms += (d/2.0)*log(r) + (d/2.0)*(1.0-(1.0/r))*log(2.0*M_PI) + (1.0/2.0)*(1.0-(1.0/r))*log_det
             - (d/2.0)*log(2.0*M_PI*r) - 0.5*log_det - (0.5/r)*this->squared_distances(ensemble, i, R);
  }
  return terms;
}

// (C2490) for path sampling: the ensemble's mean and variance of
// sum_i log N(y_i; g_ij, R_i), the log-likelihood whose expectation is the
// derivative of the log normalising constant in the power
void VectorEnsembleFactors::log_likelihood_moments(const Ensemble* ensemble, double &mean, double &variance) const
{
  arma::colvec terms(ensemble->size(), arma::fill::zeros);
  for (size_t i=0; i<this->measurement_covariance_estimators.size(); ++i)
  {
    const arma::mat R = this->measurement_covariance_estimators[i]->get_Cygivenx();
    terms += -(double(R.n_rows)/2.0)*log(2.0*M_PI) - 0.5*arma::log_det_sympd(R) - 0.5*this->squared_distances(ensemble, i, R);
  }
  mean = arma::mean(terms);
  variance = arma::var(terms);
}

// (y - g_j)^T R^-1 (y - g_j) for each member j
arma::colvec VectorEnsembleFactors::squared_distances(const Ensemble* ensemble, size_t i, const arma::mat &R) const
{
  arma::mat differences = this->noise_free_measurements(ensemble, i);
  differences.each_row() -= this->measurement_covariance_estimators[i]->get_measurement_pointer()->t();
  const arma::mat whitened = arma::solve(arma::trimatl(arma::chol(R, "lower")), differences.t());
  return arma::sum(arma::square(whitened), 0).t();
}

void VectorEnsembleFactors::calculate_kalman_gains(Ensemble* ensemble,
                                                   double inverse_incremental_temperature) const
{
  this->set_kalman_gains(ensemble, this->joint_covariance(ensemble, inverse_incremental_temperature));
}

void VectorEnsembleFactors::setup()
{
  for (auto i=this->measurement_covariance_estimators.begin();
       i!=this->measurement_covariance_estimators.end();
       ++i)
  {
    (*i)->setup();
  }
}

void VectorEnsembleFactors::setup(const Parameters &conditioned_on_parameters)
{
  for (auto i=this->measurement_covariance_estimators.begin();
       i!=this->measurement_covariance_estimators.end();
       ++i)
  {
    (*i)->setup(conditioned_on_parameters);
  }
}

void VectorEnsembleFactors::precompute_gaussian_covariance(double inverse_incremental_temperature,
                                                           std::vector<arma::mat> &inv_sigma_precomps,
                                                           std::vector<double> &log_det_precomps) const
{
  for (auto i=this->measurement_covariance_estimators.begin();
       i!=this->measurement_covariance_estimators.end();
       ++i)
  {
    arma::mat inv_sigma_precomp;
    double log_det_precomp;
    (*i)->precompute_gaussian_covariance(inverse_incremental_temperature,
                                         inv_sigma_precomp,
                                         log_det_precomp);
    inv_sigma_precomps.push_back(inv_sigma_precomp);
    log_det_precomps.push_back(log_det_precomp);
  }
}


// (C280) member i's weight from its rows, as its outputs' ratios add up
double VectorEnsembleFactors::compact_ensemble_likelihood_ratios(const Index* index,
                                               const Ensemble* ensemble,
                                               size_t i,
                                               double inverse_incremental_temperature,
                                               const std::vector<arma::mat> &inv_sigma_precomps,
                                               const std::vector<double> &log_det_precomps) const
{
  double result = 0.0;
  for (auto j=index->begin(); j!=index->end(); ++j)
    result = result + this->measurement_covariance_estimators[*j]->ensemble_likelihood_ratio(arma::colvec(ensemble->compact_measurement_states[*j].row(i).t()),
                                                                                            inverse_incremental_temperature,
                                                                                            inv_sigma_precomps[*j],
                                                                                            log_det_precomps[*j]);
  return result;
}

bool VectorEnsembleFactors::supports_compact_members() const
{
  if (this->measurement_covariance_estimators.empty())
    return false;
  for (auto i = this->measurement_covariance_estimators.begin(); i != this->measurement_covariance_estimators.end(); ++i)
    if ((*i == NULL) || !(*i)->supports_compact_members())
      return false;
  return true;
}

arma::colvec VectorEnsembleFactors::compact_measurement_state(size_t j, const Parameters &parameters)
{
  return this->measurement_covariance_estimators[j]->compact_measurement_state(parameters);
}

arma::colvec VectorEnsembleFactors::compact_noise(size_t j)
{
  return this->measurement_covariance_estimators[j]->compact_noise();
}

void VectorEnsembleFactors::compact_simulate(size_t j, const Parameters &parameters, arma::colvec &measurement_state, arma::colvec &noise)
{
  this->measurement_covariance_estimators[j]->compact_simulate(parameters, measurement_state, noise);
}

arma::colvec VectorEnsembleFactors::compact_shift(size_t j, const arma::colvec &measurement_state, const arma::colvec &noise, double inverse_incremental_temperature) const
{
  return this->measurement_covariance_estimators[j]->compact_shift(measurement_state, noise, inverse_incremental_temperature);
}
// (C2070) each measurement estimator draws its noise from this generator
void VectorEnsembleFactors::redirect_random_numbers(RandomNumberGenerator* rng_in, size_t* seed_in)
{
  for (auto &estimator : this->measurement_covariance_estimators)
    if (estimator != NULL)
      estimator->redirect_random_numbers(rng_in, seed_in);
}

}
