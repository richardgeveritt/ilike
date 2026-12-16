#ifndef ENSEMBLE_H
#define ENSEMBLE_H

#include "particle.h"

namespace ilike
{

class SequentialEnsembleKalmanWorker;
class PackingInstructions;
class EnsembleFactors;
class AdjustmentEnsembleShifter;
class SquareRootEnsembleShifter;
class MoveOutput;
class GaussianSMCAdaptor;
class EnsembleKalmanMFDS;
class EnsembleKalmanFilter;
class EnsembleKalmanOutput;
class EnsembleKalman;
class EnsembleKalmanInversion;
class VectorEnsembleFactors;
class HMMEnsembleFactors;
class ESSSMCCriterion;
class KhatSMCCriterion;

class Ensemble
{
public:
  
  Ensemble();
  virtual ~Ensemble();
  
  Ensemble(EnsembleFactors* ensemble_factors_in);
  Ensemble(std::vector<Parameters> &initial_values_in,
           EnsembleFactors* factors_in,
           const Parameters &conditioned_on_parameters);
  
  Ensemble(std::vector<Parameters> &initial_values_in,
           EnsembleFactors* factors_in,
           const Parameters &conditioned_on_parameters,
           const Parameters &sequencer_parameters);
  
  // Everything you need to copy the class.
  Ensemble(const Ensemble &another);
  Ensemble& operator=(const Ensemble &another);
  
  Ensemble(Ensemble &&another);
  Ensemble& operator=(Ensemble &&another);
  
  Ensemble* duplicate() const;
  
  void setup(std::vector<Parameters> &initial_values_in,
             EnsembleFactors* factors_in,
             const Parameters &conditioned_on_parameters);
  
  void setup(std::vector<Parameters> &initial_values_in,
             EnsembleFactors* factors_in,
             const Parameters &conditioned_on_parameters,
             const Parameters &sequencer_parameters);
  
  void reserve(size_t number_of_ensemble_members_in);
  void push_back(Particle &&ensemble_member_in);
  void push_back(MoveOutput* move_output_in);
  void push_back(Parameters &&parameters_in,
                 EnsembleFactors* factors_in);
  
  Particle* add_ensemble_member();
  
  MoveOutput* operator[](const size_t &i);
  MoveOutput* operator[](const size_t &i) const;
  
  MoveOutput* back();
  MoveOutput* back() const;
  
  size_t size() const;
  
  arma::rowvec get_output_lengths() const;
  
  void find_measurement_covariances();
  void find_measurement_covariances(const Parameters &conditioned_on_parameters);
  
  void set_temperature(double temperature_in);
  double get_inverse_incremental_temperature() const;
  void update_weights(const arma::colvec &latest_unnormalised_log_incremental_weights);
  
  double calculate_log_normalising_constant();
  double calculate_mc_inversion_log_normalising_constant(const arma::colvec &unnormalised_log_weights, double inverse_incremental_temperature);
  double calculate_inversion_log_normalising_constant(double inverse_incremental_temperature);
  double calculate_unbiased_inversion_log_normalising_constant(double inverse_incremental_temperature);
  // (dev/algorithms/kalman.md QM-5) Ghurye & Olkin's unbiased estimate of
  // log N(y; mu, Sigma) from the members' shift terms for the k-th active
  // measurement factor (predicted measurement plus noise, the noise scaled to
  // the inverse incremental temperature): a sample from N(mu, Sigma) when the
  // predicted measurements are Gaussian
  double log_unbiased_gaussian_density(size_t k,
                                       const arma::colvec &y,
                                       double inverse_incremental_temperature) const;
  void calculate_path1_inversion_log_normalising_constant(std::vector<double> &log_measurement_likelihood_means,
                                                          double temperature,
                                                          double multiplier);
  void calculate_path2_inversion_log_normalising_constant(std::vector<double> &log_measurement_likelihood_means,
                                                          std::vector<double> &log_measurement_likelihood_variances);
  
  void calculate_kalman_gains(double inverse_incremental_temperature);
  
  void set_previous_target_evaluated_to_target_evaluated();
  void subsample_set_previous_target_evaluated_to_target_evaluated();
  
  void precompute_gaussian_covariance(double inverse_incremental_temperature);
  
  arma::mat get_packed_members() const;
  
  // (set when the ensemble is weighted; until then, as a new ensemble is
  // written when its caller follows it (SMC²: predicted, not yet weighted by
  // its observation), 0 and NaN, as Particles starts, rather than unset
  // memory: found 2026-12-16, values of 1e-312 that changed run to run)
  double log_normalising_constant_ratio = 0.0;
  
  // stored here
  std::vector<std::unique_ptr<MoveOutput>> members;
  std::vector<std::unique_ptr<MoveOutput>> predicted_members;
  // (C264) the members of a dropped ensemble, for this one's moves to reuse
  // (EnsembleKalman::move_reusing); never copied (a copy starts with none)
  std::vector<std::unique_ptr<MoveOutput>> spare;
  void set_ensemble_factors(EnsembleFactors* ensemble_factors_in) { this->ensemble_factors = ensemble_factors_in; } // (C265)
  MoveOutput* take_spare();
  
  // only here for output
  Parameters schedule_parameters;
  
  double ess = arma::datum::nan;
  
  // used in path sampling, otherwise empty
  std::vector<double> log_measurement_likelihood_means;
  std::vector<double> log_measurement_likelihood_variances;
  
  void close_ofstreams();

  // (C279) a compact ensemble: no member objects; the members' states are
  // the rows of packed_members, and, per measurement factor, their predicted
  // measurements and the noise drawn with their moves are the rows of
  // compact_measurement_states[j] and compact_noise[j]. The members share
  // compact_fixed_parameters (the outer parameters they were made with), as
  // member objects share them through their parameter maps.
  bool compact = false;
  std::vector<arma::mat> compact_measurement_states;
  std::vector<arma::mat> compact_noise;
  Parameters compact_fixed_parameters;
  // (C281) MFDS's predicted members (the inflated analysis), as rows: their
  // states, predicted measurements and noise (drawn when they are made, as
  // the predicted member objects simulate theirs)
  arma::mat compact_predicted_states;
  std::vector<arma::mat> compact_predicted_measurement_states;
  std::vector<arma::mat> compact_predicted_noise;
  // the packed working copies the update makes, freed after it (the rows
  // above are what the ensemble keeps)
  void release_packed_working_copies();
  
protected: // Things that can be accessed in this class and subclasses.
  
  void make_copy(const Ensemble &another);
  void make_copy(Ensemble &&another);
  
  friend SequentialEnsembleKalmanWorker;
  friend AdjustmentEnsembleShifter;
  friend SquareRootEnsembleShifter;
  friend EnsembleKalmanMFDS;
  friend EnsembleKalmanFilter; // (C278: saves and restores the packed positions in an SMC^2 trial)
  friend EnsembleKalmanOutput; // (C279: writes a compact ensemble's rows)
  friend EnsembleKalman; // (C280: compact members, for every method)
  friend EnsembleKalmanInversion;
  friend VectorEnsembleFactors;
  friend HMMEnsembleFactors;
  friend ESSSMCCriterion;
  friend KhatSMCCriterion; // (C921 stage 2: reads the weights, as the ESS criterion does)
  
  std::vector<arma::colvec> partially_packed_members_col;
  std::vector<arma::colvec> partially_packed_predicted_members_col;
  std::vector<arma::rowvec> partially_packed_members_row;
  arma::mat packed_members;
  
  // inner vector is different measurements, outer is realisations from different members of the ensemble
  std::vector< std::vector<arma::rowvec> > partially_packed_measurement_states;
  
  std::vector<arma::mat> packed_measurement_states;
  
  // vectors over different measurements
  // first two of these could be stored in EnsembleFactors - a bunch of the work that relies on storing vectors of these things (where we don't know that we really have a vector of factors) could be done in that class.
  std::vector<arma::mat> Cxys;
  std::vector<arma::colvec> myys;
  std::vector<arma::mat> Cyys; // need to rename since this is the raw estimate, but it is not exactly Cyy (needs +\Lambda)
  std::vector<arma::mat> kalman_gains;
  
  std::vector<arma::mat> inv_sigma_precomps;
  std::vector<double> log_det_precomps;
  
  arma::mat inv_Cxx; // not calculated unless we can help it (have intractable llhds)
  
  // vector of different measurements
  // should be vector, but not written yet
  //arma::colvec measurements;
  
  arma::colvec unnormalised_log_weights;
  
  // not stored here
  //PackingInstructions* packing_instructions;
  EnsembleFactors* ensemble_factors;
  
private: // Things that can be accessed only by this class.
  
};
}

#endif
