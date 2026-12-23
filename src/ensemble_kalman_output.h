#ifndef ENSEMBLEKALMANOUTPUT_H
#define ENSEMBLEKALMANOUTPUT_H

#include <RcppArmadillo.h>
#include <memory>
using namespace Rcpp;

#include <deque>
#include <chrono>

#include "likelihood_estimator_output.h"
#include "ilike_hdf5_utils.h"
#include "ensemble.h"
#include "ilike_header.h"

namespace ilike
{
struct NestedRecords;

class EnsembleKalman;
class EnsembleKalmanFilter;
class EnsembleSequencer;
class EnsembleKalmanInversion;
class EnsembleKalmanMFDS;

class EnsembleKalmanOutput : public LikelihoodEstimatorOutput
{
  
public:
  
  // unsure
  // copied from KF
  
  EnsembleKalmanOutput();
  EnsembleKalmanOutput(EnsembleKalman* estimator_in,
                       size_t lag_in,
                       std::shared_ptr<Transform> transform_in,
                       const std::string &results_name_in);
  virtual ~EnsembleKalmanOutput();
  
  EnsembleKalmanOutput(const EnsembleKalmanOutput &another);
  void operator=(const EnsembleKalmanOutput &another);
  LikelihoodEstimatorOutput* duplicate() const;
  
  Ensemble* add_ensemble(EnsembleFactors* ensemble_factors);
  void initialise_next_step();
  
  Ensemble back() const;
  Ensemble& back();
  
  double calculate_latest_log_normalising_constant_ratio();
  double calculate_mc_inversion_latest_log_normalising_constant_ratio(const Index* index,
                                                                      double inverse_incremental_temperature);
  double calculate_inversion_latest_log_normalising_constant_ratio(double inverse_incremental_temperature);
  double calculate_unbiased_inversion_latest_log_normalising_constant_ratio(double inverse_incremental_temperature);
  double calculate_path1_inversion_latest_log_normalising_constant_ratio(const std::vector<double> &previous_log_measurement_likelihood_means,
                                                                         double inverse_incremental_temperature,
                                                                         double temperature,
                                                                         double multiplier);
  double calculate_path2_inversion_latest_log_normalising_constant_ratio(const std::vector<double> &previous_log_measurement_likelihood_means,
                                                                         const std::vector<double> &previous_log_measurement_likelihood_variances,
                                                                         double inverse_incremental_temperature);
  
  void calculate_path1_inversion_initial_quantities(std::vector<double> &initial_log_measurement_likelihood_means,
                                                    double temperature,
                                                    double multiplier);
  void calculate_path2_inversion_initial_quantities(std::vector<double> &initial_log_measurement_likelihood_means,
                                                    std::vector<double> &initial_log_measurement_likelihood_variances);
  
  void calculate_kalman_gains(double inverse_incremental_temperature);
  
  void simulate();
  
  void simulate(const Parameters &parameters);

  void evaluate_smcfixed_part(const Parameters &conditioned_on_parameters);
  void evaluate_smcadaptive_part_given_smcfixed(const Parameters &conditioned_on_parameters);
  int adaptive_summary_size() const;
  void adaptive_summary(double *values) const;
  double smcadaptive_from_summary(const double *values,
                                  const Parameters &parameters) const;

  void subsample_simulate();
  void subsample_simulate(const Parameters &parameters);

  void subsample_evaluate_smcfixed_part(const Parameters &parameters);
  void subsample_evaluate_smcadaptive_part_given_smcfixed(const Parameters &parameters);

  LikelihoodEstimator* get_likelihood_estimator() const;
  
  arma::mat get_gradient_of_log(const std::string &variable,
                                const Parameters &x);
  arma::mat subsample_get_gradient_of_log(const std::string &variable,
                                          const Parameters &x);
  
  size_t number_of_ensemble_kalman_iterations() const;
  
  void increment_enk_iteration();
  
  void set_time();
  
  void set_llhd(double llhd_in);

  void forget_you_were_already_written_to_file();
  
  void terminate();
  
  void skip_to_end_of_sequence_if_points_are_gaussian(double significance_level);
  
  // (C264) a compact record when nothing is stored (iterations_to_store =
  // 0, the default inside another algorithm): the log-likelihood, and the
  // file write_to_file would make (its attributes only); an MCMC chain then
  // stores each iteration as numbers instead of a copy of the particle.
  // (C2270) A filter that follows its caller (SMC^2) is written as a particle
  // filter is: one run per stored outer state, the ensemble given the
  // observations its caller has taken in (a particle filter's particles
  // weighted by the latest of them; here the members updated by it). Its
  // record: [0] its length (C2340: with the exchange step the ensembles grow
  // between the caller's steps, never within a chain), [1] 1 if there is an
  // ensemble to write, [2] the log-likelihood, [3] the time, [4] the latest
  // observation's log-likelihood increment, [5] the observations taken in
  // (plus the share of one partly in), [6] the log-likelihood of those, then
  // each member's packed state, member by member. continue_SMC reads it back
  size_t compact_size() const;
  size_t record_size(const double *values) const { return (this->compact_size() <= 1) ? this->compact_size() : size_t(values[0]); }
  void compact_values(double *values) const;
  void write_compact_values(const std::string &directory_name,
                            const std::string &index,
                            const double *values);
  HighFive::File& output_file(const std::string &dir_name);
  // (C2270) of a filter inside another algorithm
  size_t packed_state_size() const;
  void fill_record(std::vector<double> &values) const;
  void write_record(const std::string &dir_name, const double *values, size_t size);
  void write_stored_ensembles(const std::string &dir_name);
  NestedRecords& nested_file(const std::string &dir_name);
  // (dev/plan.md 3.21 (c2''')) following the caller's data tempering: the
  // observations committed, their log-likelihood, and whether this output has
  // been run through the caller's committed observations yet
  size_t followed_steps = 0;
  double committed_log_likelihood = 0.0;
  bool caught_up = false;
  // (C2270) the share of the observation after the committed ones that the
  // latest ensemble was last weighted by (1: the whole; 0: none)
  double trial_share = 0.0;
  // (C2330) that observation's log-likelihood increment, once worked out
  bool next_increment_known = false;
  double next_increment = 0.0;
  void advance_at_caller_target(const Parameters &parameters);
  bool repoint_estimator(LikelihoodEstimator* estimator_in); // (C270)
  // (dev/plan.md 3.22 U9 R3b) correlated estimates: a proposed output runs
  // at its first evaluation, after carry_over_from has given it the current
  // output's member seeds (refresh_members of them then replaced)
  bool simulation_pending() const { return this->pending; }
  void simulate_when_needed(const Parameters &parameters);
  // (QM-6) early rejection: a deferred run stops once it cannot reach the
  // threshold (EnsembleKalmanFilter::run_with_threshold)
  double evaluate_with_threshold(const Parameters &parameters, double threshold, bool &below);
  bool carries_over() const;
  void carry_over_from(const LikelihoodEstimatorOutput &previous,
                       const Parameters &previous_parameters,
                       const Parameters &new_parameters,
                       const std::vector<std::string>* changed = NULL);
  void close_ofstreams();
  
protected:
  
  friend EnsembleKalmanFilter;
  friend EnsembleKalmanInversion;
  friend EnsembleSequencer;
  friend EnsembleKalmanMFDS;
  
  // Stored in Factors.
  // Moving to be stored here (May 2024).
  std::unique_ptr<EnsembleKalman> estimator;
  
  size_t enk_iteration;
  
  int iteration_written_to_file;
  
  std::string results_name;
  
  double log_likelihood_smcfixed_part;
  double subsample_log_likelihood_smcfixed_part;
  
  bool skip_to_end_of_sequence;
  
  std::shared_ptr<Transform> transform;
  
  void close_ofstreams(size_t deque_index);
  
  void write_to_file(const std::string &directory_name,
                     const std::string &index = "");
  
  void make_copy(const EnsembleKalmanOutput &another);
  
  std::deque<Ensemble> all_ensembles;
public:
  // (dev/algorithms/kalman.md QM-13) enkf(…, path = x): each member's
  // smoothed states, one row per update so far (the packed state), for
  // sample_path(x); empty without a path
  std::vector<arma::mat> smoothed;
protected:

  // (U9 R3b) u: one seed per member (empty: drawn afresh when the run starts);
  // the number of them to replace then; whether the run waits for the first
  // evaluation
  std::vector<uint64_t> member_seeds;
  size_t members_to_refresh = 0;
  // (C306) correlated = crank_nicolson(sd): u, the members' standard normals
  // (one D x N matrix per step; empty: drawn as needed), and whether a
  // Crank-Nicolson step on them is to be made when the run starts
  std::vector<arma::mat> cn_normals;
  std::vector<arma::colvec> cn_latent; // (QM-12: the latent step's normals, per update)
  uint64_t latent_follow_seed = 0; // (QM-12 in SMC^2: the latent steps' seed, so trials and the commit repeat)
  bool cn_move_pending = false;
  bool pending = false;
  void prepare_member_seeds();
  void run_if_pending(const Parameters &parameters);
  
  std::deque<double> times;
  
  std::deque<double> llhds;
  
  size_t lag;
  size_t output_lag;
  
  std::chrono::high_resolution_clock::time_point start_time;
  
};
}

#endif
