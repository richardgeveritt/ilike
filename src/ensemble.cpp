// Include the class definition.
#include "ensemble.h"
#include "ensemble_factor_variables.h"
#include "ensemble_factors.h"
#include "ensemble_kalman.h"
#include "move_output.h"
#include "single_point_move_output.h"
#include "utils.h"
#include "nan_weights.h"
#include <sstream>

namespace ilike
{
// Include other class definitions that are needed.

// Public functions //

// Default constructor and destructor.

// Comment about function.
Ensemble::Ensemble()
{
  // Set all the pointers owned by this class to be something (possibly NULL).
  //this->packing_instructions = NULL;
  this->ensemble_factors = NULL;
  this->log_normalising_constant_ratio = 0.0;
}

// Comment about function.
Ensemble::~Ensemble()
{
  // Delete all the pointers owned by this class.
  for (auto i=this->members.begin();
       i!=this->members.end();
       ++i)
  {
    if (*i!=NULL)
      (*i).reset();
  }
  
  // Delete all the pointers owned by this class.
  for (auto i=this->predicted_members.begin();
       i!=this->predicted_members.end();
       ++i)
  {
    if (*i!=NULL)
      (*i).reset();
  }
}

// Other constuctors.

Ensemble::Ensemble(EnsembleFactors* ensemble_factors_in)
{
  this->ensemble_factors = ensemble_factors_in;
}

Ensemble::Ensemble(std::vector<Parameters> &initial_values_in,
                   EnsembleFactors* factors_in,
                   const Parameters &conditioned_on_parameters)
{
  this->setup(initial_values_in,factors_in,conditioned_on_parameters);
}

void Ensemble::setup(std::vector<Parameters> &initial_values_in,
                     EnsembleFactors* factors_in,
                     const Parameters &conditioned_on_parameters)
{
  size_t number_of_particles_in = initial_values_in.size();
  this->members.reserve(number_of_particles_in);
  this->unnormalised_log_weights = arma::colvec(number_of_particles_in);
  this->log_normalising_constant_ratio = 0.0;
  
  size_t counter = 0;
  for (std::vector<Parameters>::iterator i=initial_values_in.begin();
       i!=initial_values_in.end();
       ++i, ++counter)
  {
    i->merge_with_fixed(conditioned_on_parameters);
    this->push_back(std::move(*i),factors_in);
  }
  
  this->ensemble_factors = factors_in;
}

Ensemble::Ensemble(std::vector<Parameters> &initial_values_in,
                   EnsembleFactors* factors_in,
                   const Parameters &conditioned_on_parameters,
                   const Parameters &sequencer_parameters)
{
  this->setup(initial_values_in,factors_in,conditioned_on_parameters,sequencer_parameters);
}

void Ensemble::setup(std::vector<Parameters> &initial_values_in,
                     EnsembleFactors* factors_in,
                     const Parameters &conditioned_on_parameters,
                     const Parameters &sequencer_parameters)
{
  size_t number_of_particles_in = initial_values_in.size();
  this->members.reserve(number_of_particles_in);
  this->unnormalised_log_weights = arma::colvec(number_of_particles_in);
  this->log_normalising_constant_ratio = 0.0;
  
  size_t counter = 0;
  for (std::vector<Parameters>::iterator i=initial_values_in.begin();
       i!=initial_values_in.end();
       ++i, ++counter)
  {
    i->merge_with_fixed(conditioned_on_parameters);
    i->merge_with_fixed(sequencer_parameters);
    this->push_back(std::move(*i),factors_in);
  }
  
  this->ensemble_factors = factors_in;
}

// Everything you need to copy the class.

// The copy constructor.
Ensemble::Ensemble(const Ensemble &another)
{
  this->make_copy(another);
}

Ensemble::Ensemble(Ensemble &&another)
{
  this->make_copy(std::move(another));
}

// Returns a pointer to a base class of type Ensemble.
Ensemble* Ensemble::duplicate() const
{
  return new Ensemble(*this);
}

// Copy all the members of the class.
void Ensemble::make_copy(const Ensemble &another)
{
  // Copy all members, duplicating the memory where appropriate.
  
  this->members.resize(0);
  this->members.reserve(another.members.size());
  for (auto i=another.members.begin();
       i!=another.members.end();
       ++i)
  {
    if (*i!=NULL)
      this->members.emplace_back((*i)->duplicate());
    else
      this->members.emplace_back();
  }
  
  this->predicted_members.resize(0);
  this->predicted_members.reserve(another.predicted_members.size());
  for (auto i=another.predicted_members.begin();
       i!=another.predicted_members.end();
       ++i)
  {
    if (*i!=NULL)
      this->predicted_members.emplace_back((*i)->duplicate());
    else
      this->predicted_members.emplace_back();
  }
  
  this->packed_members = another.packed_members;
  this->partially_packed_members_row = another.partially_packed_members_row;
  this->partially_packed_members_col = another.partially_packed_members_col;
  this->partially_packed_predicted_members_col = another.partially_packed_predicted_members_col;
  this->packed_measurement_states = another.packed_measurement_states;
  this->partially_packed_measurement_states = another.partially_packed_measurement_states;
  this->Cxys = another.Cxys;
  this->Cyys = another.Cyys;
  this->myys = another.myys;
  this->kalman_gains = another.kalman_gains;
  this->inv_sigma_precomps = another.inv_sigma_precomps;
  this->log_det_precomps = another.log_det_precomps;
  this->inv_Cxx = another.inv_Cxx;
  this->ensemble_factors = another.ensemble_factors;
  this->log_normalising_constant_ratio = another.log_normalising_constant_ratio;
  this->unnormalised_log_weights = another.unnormalised_log_weights;
  this->schedule_parameters = another.schedule_parameters;
  this->ess = another.ess;
  this->log_measurement_likelihood_means = another.log_measurement_likelihood_means;
  this->log_measurement_likelihood_variances = another.log_measurement_likelihood_variances;
  this->compact = another.compact;
  this->compact_measurement_states = another.compact_measurement_states;
  this->compact_noise = another.compact_noise;
  this->compact_fixed_parameters = another.compact_fixed_parameters;
  this->compact_predicted_states = another.compact_predicted_states;
  this->compact_predicted_measurement_states = another.compact_predicted_measurement_states;
  this->compact_predicted_noise = another.compact_predicted_noise;
}

void Ensemble::make_copy(Ensemble &&another)
{
  // Copy all members, duplicating the memory where appropriate.
  
  this->members = std::move(another.members);
  this->predicted_members = std::move(another.predicted_members);
  
  this->packed_members = std::move(another.packed_members);
  this->partially_packed_members_row = std::move(another.partially_packed_members_row);
  this->partially_packed_members_col = std::move(another.partially_packed_members_col);
  this->partially_packed_predicted_members_col = std::move(another.partially_packed_predicted_members_col);
  this->packed_measurement_states = std::move(another.packed_measurement_states);
  this->partially_packed_measurement_states = std::move(another.partially_packed_measurement_states);
  this->Cxys = std::move(another.Cxys);
  this->Cyys = std::move(another.Cyys);
  this->myys = std::move(another.myys);
  this->inv_sigma_precomps = std::move(another.inv_sigma_precomps);
  this->log_det_precomps = std::move(another.log_det_precomps);
  
  this->inv_Cxx = std::move(another.inv_Cxx);
  this->ensemble_factors = another.ensemble_factors;
  this->log_normalising_constant_ratio = std::move(another.log_normalising_constant_ratio);
  this->unnormalised_log_weights = std::move(another.unnormalised_log_weights);
  this->schedule_parameters = std::move(another.schedule_parameters);
  this->ess = std::move(another.ess);
  this->log_measurement_likelihood_means = std::move(another.log_measurement_likelihood_means);
  this->log_measurement_likelihood_variances = std::move(another.log_measurement_likelihood_variances);
  this->compact = another.compact;
  this->compact_measurement_states = std::move(another.compact_measurement_states);
  this->compact_noise = std::move(another.compact_noise);
  this->compact_fixed_parameters = std::move(another.compact_fixed_parameters);
  this->compact_predicted_states = std::move(another.compact_predicted_states);
  this->compact_predicted_measurement_states = std::move(another.compact_predicted_measurement_states);
  this->compact_predicted_noise = std::move(another.compact_predicted_noise);
  another.compact_predicted_states = arma::mat();
  another.compact_predicted_measurement_states = std::vector<arma::mat>();
  another.compact_predicted_noise = std::vector<arma::mat>();
  another.compact = false;
  another.compact_measurement_states = std::vector<arma::mat>();
  another.compact_noise = std::vector<arma::mat>();
  another.compact_fixed_parameters = Parameters();
  
  another.members.clear();
  
  another.packed_members = arma::mat();
  another.predicted_members.clear();
  another.partially_packed_members_row = std::vector<arma::rowvec>();
  another.partially_packed_members_col = std::vector<arma::colvec>();
  another.partially_packed_predicted_members_col = std::vector<arma::colvec>();
  another.packed_measurement_states = std::vector<arma::mat>();
  another.partially_packed_measurement_states = std::vector< std::vector<arma::rowvec> >();
  another.Cxys = std::vector<arma::mat>();
  another.Cyys = std::vector<arma::mat>();
  another.myys = std::vector<arma::colvec>();
  another.kalman_gains = std::vector<arma::mat>();
  another.inv_sigma_precomps = std::vector<arma::mat>();
  another.log_det_precomps = std::vector<double>();
  another.inv_Cxx = arma::mat();
  another.ensemble_factors = NULL;
  another.log_normalising_constant_ratio = 0.0;
  another.unnormalised_log_weights = arma::colvec();
  another.schedule_parameters = Parameters();
  another.ess = 0.0;
  another.log_measurement_likelihood_means = std::vector<double>();
  another.log_measurement_likelihood_variances = std::vector<double>();
}

// The = operator.
Ensemble& Ensemble::operator=(const Ensemble &another)
{
  if(this==&another)//a==a
    return *this;
  
  for (auto i=this->members.begin();
       i!=this->members.end();
       ++i)
  {
    if (*i!=NULL)
      (*i).reset();
  }
  
  // Delete all the pointers owned by this class.
  for (auto i=this->predicted_members.begin();
       i!=this->predicted_members.end();
       ++i)
  {
    if (*i!=NULL)
      (*i).reset();
  }
  
  this->members.clear();
  this->predicted_members.clear();
  
  this->make_copy(another);
  
  return *this;
}

Ensemble& Ensemble::operator=(Ensemble &&another)
{
  if(this==&another)//a==a
    return *this;
  
  for (auto i=this->members.begin();
       i!=this->members.end();
       ++i)
  {
    if (*i!=NULL)
      (*i).reset();
  }
  
  // Delete all the pointers owned by this class.
  for (auto i=this->predicted_members.begin();
       i!=this->predicted_members.end();
       ++i)
  {
    if (*i!=NULL)
      (*i).reset();
  }
  
  this->members.clear();
  this->predicted_members.clear();
  
  this->make_copy(std::move(another));
  
  return *this;
}

void Ensemble::reserve(size_t number_of_ensemble_members_in)
{
  this->members.reserve(number_of_ensemble_members_in);
  this->unnormalised_log_weights = arma::colvec(number_of_ensemble_members_in);
}

void Ensemble::push_back(Particle &&particle_in)
{
  MoveOutput* single_particle = new SinglePointMoveOutput(std::move(particle_in));
  this->members.emplace_back(single_particle);
}

void Ensemble::push_back(Parameters &&parameters_in,
                         EnsembleFactors* factors_in)
{
  MoveOutput* single_particle = new SinglePointMoveOutput(std::move(parameters_in),
                                                          factors_in);
  this->members.emplace_back(single_particle);
}

MoveOutput* Ensemble::take_spare()
{
  if (this->spare.empty())
    return NULL;
  MoveOutput* output = this->spare.back().release();
  this->spare.pop_back();
  return output;
}

void Ensemble::push_back(MoveOutput* move_output_in)
{
  this->members.emplace_back(move_output_in);
}

Particle* Ensemble::add_ensemble_member()
{
  MoveOutput* single_particle = new SinglePointMoveOutput();
  this->members.emplace_back(single_particle);
  return &this->members.back()->back();
}

MoveOutput* Ensemble::operator[](const size_t &i)
{
  return(this->members[i].get());
}

MoveOutput* Ensemble::operator[](const size_t &i) const
{
  return(this->members[i].get());
}

MoveOutput* Ensemble::back()
{
  return this->members.back().get();
}

MoveOutput* Ensemble::back() const
{
  return this->members.back().get();
}

size_t Ensemble::size() const
{
  if (this->compact)
    return this->packed_members.n_rows;
  return(this->members.size());
}

void Ensemble::release_packed_working_copies()
{
  this->partially_packed_members_col = std::vector<arma::colvec>();
  this->partially_packed_members_row = std::vector<arma::rowvec>();
  this->partially_packed_measurement_states = std::vector< std::vector<arma::rowvec> >();
  this->packed_measurement_states = std::vector<arma::mat>();
}

void Ensemble::update_weights(const arma::colvec &latest_unnormalised_log_incremental_weights)
{
  this->unnormalised_log_weights = latest_unnormalised_log_incremental_weights;
  // (C570) a NaN target is zero density: weight -inf, counted for a warning
  arma::colvec none;
  replace_nan_weights(this->unnormalised_log_weights, none, none);
}

double Ensemble::calculate_log_normalising_constant()
{
  this->log_normalising_constant_ratio = this->ensemble_factors->get_incremental_likelihood(this);
  this->ess = exp(2.0*log_sum_exp(this->unnormalised_log_weights) - log_sum_exp(2.0*this->unnormalised_log_weights));
  return this->log_normalising_constant_ratio;
}

double Ensemble::calculate_mc_inversion_log_normalising_constant(const arma::colvec &unnormalised_log_weights,
                                                                 double inverse_incremental_temperature)
{
  this->log_normalising_constant_ratio = log_sum_exp(unnormalised_log_weights) - log(unnormalised_log_weights.size());
  this->ess = exp(2.0*log_sum_exp(unnormalised_log_weights) - log_sum_exp(2.0*unnormalised_log_weights));
  return this->log_normalising_constant_ratio;
}

double Ensemble::calculate_inversion_log_normalising_constant(double inverse_incremental_temperature)
{
  this->log_normalising_constant_ratio = this->ensemble_factors->get_inversion_incremental_likelihood(this,
                                                                                                      inverse_incremental_temperature);
  this->ess = exp(2.0*log_sum_exp(this->unnormalised_log_weights) - log_sum_exp(2.0*this->unnormalised_log_weights));
  return this->log_normalising_constant_ratio;
}

// (dev/algorithms/kalman.md QM-5) The estimator assumes the mean and
// covariance it is given are the sample mean and covariance of N draws from
// the Gaussian whose density it estimates. The members' shift terms are such
// draws: h(x_i) + sqrt(r) e_i for a Gaussian data model with noise
// covariance R (so covariance Cov h + r R), and for a simulated measurement
// y_i + chol((r - 1) C) z_i (covariance Cov y + (r - 1) C). Before this, the
// estimator was given Cov h + r R, which is not a sample covariance: with
// N = 6 and Cov h = R its mean was 12% above the density, more biased than the
// plug-in density.
double Ensemble::log_unbiased_gaussian_density(size_t k,
                                               const arma::colvec &y,
                                               double inverse_incremental_temperature) const
{
  const size_t n = this->size();
  const size_t d = y.n_elem;
  if (n < d + 4)
    Rcpp::stop("The unbiased Gaussian estimate (estimator = unbiased_gaussian) needs more than d + 3 ensemble members, d being the "
               "size of the measurement: here d = " + std::to_string(d) + " and there are " + std::to_string(n) + " members.");
  arma::mat sample(n, d);
  if (this->compact)
  {
    const size_t j = this->ensemble_factors->active_measurement_factor_indices()[k];
    for (size_t i = 0; i < n; ++i)
      sample.row(i) = this->ensemble_factors->compact_shift(j,
                                                            arma::colvec(this->compact_measurement_states[j].row(i).t()),
                                                            arma::colvec(this->compact_noise[j].row(i).t()),
                                                            inverse_incremental_temperature).t();
  }
  else
  {
    for (size_t i = 0; i < n; ++i)
      sample.row(i) = this->members[i]->back().ensemble_factor_variables->get_shifts(inverse_incremental_temperature)[k].t();
  }
  arma::colvec mean = arma::mean(sample, 0).t();
  arma::mat covariance = arma::cov(sample);
  covariance = (covariance + covariance.t()) / 2.0;
  return dmvnorm_estimated_params(y, mean, covariance, n);
}

double Ensemble::calculate_unbiased_inversion_log_normalising_constant(double inverse_incremental_temperature)
{
  this->log_normalising_constant_ratio = this->ensemble_factors->get_unbiased_inversion_incremental_likelihood(this,
                                                                                                               inverse_incremental_temperature);
  this->ess = exp(2.0*log_sum_exp(this->unnormalised_log_weights) - log_sum_exp(2.0*this->unnormalised_log_weights));
  return this->log_normalising_constant_ratio;
}

void Ensemble::calculate_path1_inversion_log_normalising_constant(std::vector<double> &log_measurement_likelihood_means,
                                                                  double temperature,
                                                                  double multiplier)
{
  this->ensemble_factors->get_path1_inversion_incremental_likelihood(this,
                                                                     log_measurement_likelihood_means,
                                                                     temperature,
                                                                     multiplier);
}

void Ensemble::calculate_path2_inversion_log_normalising_constant(std::vector<double> &log_measurement_likelihood_means,
                                                                  std::vector<double> &log_measurement_likelihood_variances)
{
  this->ensemble_factors->get_path2_inversion_incremental_likelihood(this,
                                                                     log_measurement_likelihood_means,
                                                                     log_measurement_likelihood_variances);
}

void Ensemble::calculate_kalman_gains(double inverse_incremental_temperature)
{
  this->ensemble_factors->calculate_kalman_gains(this,
                                                 inverse_incremental_temperature);
  this->ess = exp(2.0*log_sum_exp(this->unnormalised_log_weights) - log_sum_exp(2.0*this->unnormalised_log_weights));
}

arma::rowvec Ensemble::get_output_lengths() const
{
  arma::rowvec output_lengths(this->size());
  if (this->compact)
  {
    output_lengths.ones(); // (one point per member, as a member object's length)
    return output_lengths;
  }
  
  for (size_t i=0; i<this->members.size(); ++i)
  {
    output_lengths[i] = this->members[i]->length();
  }
  
  return output_lengths;
}

// (C1761) The ensemble Kalman update uses the mean and covariance of all the
// members' predicted measurements, so one member whose measurement is NaN or
// infinite (a measurement function or simulator undefined there, e.g. the
// square root of a negative value) makes every member's shift and weight NaN.
// A member cannot be given weight zero alone, as a particle can (owner: stop
// with an error). Before, IENKI returned NaN silently, or, with an adaptive
// sequence, looped for ever.
static void stop_if_measurements_not_finite(const std::vector<arma::mat> &measurements,
                                            const arma::mat &members)
{
  for (size_t i=0; i<measurements.size(); ++i)
  {
    if (measurements[i].is_finite())
      continue;
    for (arma::uword r=0; r<measurements[i].n_rows; ++r)
    {
      if (measurements[i].row(r).is_finite())
        continue;
      std::ostringstream message;
      message << "ensemble Kalman methods: the predicted measurement of ensemble member " << (r+1) << " (of "
              << measurements[i].n_rows << ") is not finite (NaN or infinite), and the update uses every member's, so the "
              << "ensemble cannot be updated";
      if (r < members.n_rows)
      {
        message << "; the member's values are";
        for (arma::uword c=0; c<members.n_cols; ++c)
          message << " " << members(r,c);
      }
      message << ". The measurement function or simulator should be defined wherever the prior puts mass (a transform of "
              << "the parameters can keep them in its support).";
      Rcpp::stop(message.str());
    }
  }
}

void Ensemble::find_measurement_covariances()
{
  stop_if_measurements_not_finite(this->packed_measurement_states, this->packed_members);
  this->Cxys.clear();
  this->myys.clear();
  this->Cyys.clear();
  this->Cxys.reserve(this->packed_measurement_states.size());
  this->Cyys.reserve(this->packed_measurement_states.size());
  
  for (size_t i=0;
       i<this->packed_measurement_states.size();
       ++i)
  {
    this->Cxys.push_back(arma::cov(this->packed_members,this->packed_measurement_states[i]));
    
    arma::mat Cyy = arma::cov(this->packed_measurement_states[i]);
    this->Cyys.push_back((Cyy+Cyy.t())/2.0);
    this->myys.push_back(arma::conv_to<arma::colvec>::from(arma::mean(this->packed_measurement_states[i],0)));
  }
  
  if (this->ensemble_factors->need_Cxx()==true)
  {
    this->inv_Cxx = arma::inv_sympd(arma::cov(this->packed_members));
    this->ensemble_factors->find_Cygivenx(this->inv_Cxx,
                                          this->Cxys,
                                          this->Cyys);
  }
  
}

void Ensemble::find_measurement_covariances(const Parameters &conditioned_on_parameters)
{
  stop_if_measurements_not_finite(this->packed_measurement_states, this->packed_members);
  this->Cxys.clear();
  this->myys.clear();
  this->Cyys.clear();
  this->Cxys.reserve(this->packed_measurement_states.size());
  this->Cyys.reserve(this->packed_measurement_states.size());
  
  for (size_t i=0;
       i<this->packed_measurement_states.size();
       ++i)
  {
    this->Cxys.push_back(arma::cov(this->packed_members,this->packed_measurement_states[i]));
    this->Cyys.push_back(arma::cov(this->packed_measurement_states[i]));
    this->myys.push_back(arma::conv_to<arma::colvec>::from(arma::mean(this->packed_measurement_states[i],0)));
  }
  
  if (this->ensemble_factors->need_Cxx()==true)
  {
    this->inv_Cxx = arma::inv_sympd(arma::cov(this->packed_members));
    this->ensemble_factors->find_Cygivenx(this->inv_Cxx,
                                          this->Cxys,
                                          this->Cyys);
  }
}

void Ensemble::set_temperature(double temperature_in)
{
  Rcpp::stop("Ensemble::set_temperature - should no longer be used.");
}

double Ensemble::get_inverse_incremental_temperature() const
{
  Rcpp::stop("Ensemble::get_inverse_incremental_temperature - should no longer be used.");
}

void Ensemble::precompute_gaussian_covariance(double inverse_incremental_temperature)
{
  this->inv_sigma_precomps.clear();
  this->inv_sigma_precomps.reserve(this->Cyys.size());
  this->log_det_precomps.clear();
  this->log_det_precomps.reserve(this->Cyys.size());
  this->ensemble_factors->precompute_gaussian_covariance(inverse_incremental_temperature,
                                                         this->inv_sigma_precomps,
                                                         this->log_det_precomps);
}

arma::mat Ensemble::get_packed_members() const
{
  return this->packed_members;
}

void Ensemble::close_ofstreams()
{
  for (size_t i=0; i<this->members.size(); ++i)
  {
    this->members[i]->close_ofstreams();
  }
}

}
