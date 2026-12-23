#ifndef KALMANFILTER_H
#define KALMANFILTER_H

#include <RcppArmadillo.h>
using namespace Rcpp;

#include <vector>
#include <string>
#include <memory>

#include "likelihood_estimator.h"
#include "ilike_header.h"
#include "parameters.h"
#include "ilike_hdf5_utils.h"

namespace ilike
{
struct NestedRecords;

class KalmanFilterOutput;
class KalmanUpdater;
class KalmanPredictor;

class KalmanFilter : public LikelihoodEstimator
{
  
public:
  bool gives_gradient() const { return false; } // (C2990)
  
  KalmanFilter();
  
  KalmanFilter(Data* data_in,
               size_t lag_in,
               //const std::string &state_name,
               const arma::colvec &prior_mean_in,
               const arma::mat &prior_covariance_in,
               const std::string &index_name_in,
               const std::string &time_name_in,
               const std::string &time_diff_name_in,
               //const std::vector<std::string> &measurements_names_in,
               size_t first_index_in,
               size_t last_index_in,
               size_t predictions_per_update_in,
               double update_time_step_in,
               double initial_time_in,
               bool last_index_is_fixed_in,
               KalmanPredictor* predictor_in,
               const std::vector<KalmanUpdater*> &updaters_in,
               bool smcfixed_flag_in,
               const std::string &results_name_in);
  
  virtual ~KalmanFilter();
  
  KalmanFilter(const KalmanFilter &another);
  
  void operator=(const KalmanFilter &another);

  LikelihoodEstimator* duplicate() const;
  
  void setup();
  void setup(const Parameters &parameters);
  
  LikelihoodEstimatorOutput* initialise();
  KalmanFilterOutput* kalman_filter_initialise();
  
  void evaluate(KalmanFilterOutput* simulation);

  KalmanFilterOutput* run();
  
  LikelihoodEstimatorOutput* initialise(const Parameters &parameters);
  KalmanFilterOutput* kalman_filter_initialise(const Parameters &parameters);
  
  void evaluate(KalmanFilterOutput* simulation,
                const Parameters &conditioned_on_parameters);
  
  void subsample_evaluate(KalmanFilterOutput* simulation);
  
  void subsample_evaluate(KalmanFilterOutput* simulation,
                          const Parameters &conditioned_on_parameters);

  KalmanFilterOutput* run(const Parameters &conditioned_on_parameters);

  // (dev/plan.md 3.21 (c2''')) SMC^2 with a Kalman filter: the caller's data
  // tempering takes in the filter's observations one at a time (or a share of
  // one, with anneal). Each output keeps its own committed statistics; a trial
  // at the caller's target runs one predict-and-update step on a copy of the
  // output (no random numbers: the increment is the exact predictive density);
  // the caller's move stage commits the observation once it is whole; a new
  // output is run through the observations committed so far.
  void set_follows_caller_target(const std::string &fraction_variable, bool anneal);
  bool advances_at_caller_target() const { return this->follows_caller_target; }
  // (C2290) a filter inside another algorithm: its runs are written as a
  // particle filter's are, all the outer points' in one file
  void set_nested_output();
  bool is_written_while_following() const { return this->follows_caller_target && (this->nested_records != NULL); }
  // (C270) parallel outer chunks: a copy (its own predictor and updaters,
  // and the shared state an evaluation changes) runs in each chunk group; the
  // filter draws no random numbers; its outputs are repointed afterwards
  bool supports_parallel_copies() const { return true; }
  // (C276) the steady-state option: once the matrices stay the same and the
  // predicted covariance changes by at most `tolerance` (relative to its
  // largest element) from one step to the next, the covariances and gains are
  // frozen and only the mean is propagated; any change of the matrices ends
  // it. 0 (the default): off. Not with SMC^2 (refused by the recipe).
  void set_steady_state_tolerance(double tolerance);
  size_t observations() const { return this->last_index - this->first_index + 1; }
  void advance_at_caller_target_kf(KalmanFilterOutput* current_state, const Parameters &conditioned_on_parameters);
  // (smc2.md CF, continue_SMC) a continuation of an SMC over the data whose
  // stored run took in `committed` observations: nothing random is kept, so
  // the output is run again through them when it is first evaluated (as a new
  // output is), exactly
  void restore_following(KalmanFilterOutput* current_state, size_t committed);
  // (smc2.md CF) or, from the stored run's record of the output, its posterior
  // mean and covariance after the committed observations and its committed
  // estimate, without running it again
  void restore_following(KalmanFilterOutput* current_state, size_t committed, const arma::colvec &mean, const arma::mat &covariance,
                         double committed_log_likelihood);
  // (smc2.md CF) the state's size (0 if the prior mean is not given as numbers)
  // and whether the filter follows its caller's data sequence
  size_t state_size() const { return this->prior_mean.n_elem; }
  bool follows_data() const { return this->follows_caller_target; }
  
  // (ST1) the variables of a stacked state and their sizes, for the output
  void set_state_layout(const std::vector<std::string> &names, const std::vector<size_t> &sizes);

protected:

  bool follows_caller_target = false;
  std::string followed_variable;
  bool followed_anneal = false;
  size_t followed_steps = 0; // (the most observations any output has committed)
  void follow_evaluate(KalmanFilterOutput* current_state, const Parameters &conditioned_on_parameters);
  void follow_step(KalmanFilterOutput* current_state, const Parameters &conditioned_on_parameters);
  double follow_trial_value(KalmanFilterOutput* current_state, const Parameters &conditioned_on_parameters,
                            size_t k, double r);
  void follow_commit(KalmanFilterOutput* current_state, const Parameters &conditioned_on_parameters);
  void follow_from_start(KalmanFilterOutput* current_state, const Parameters &conditioned_on_parameters);

  // (C273) one step: the prior (initial) or the predictions from the last
  // posterior, then the updates with the observation at `index`. The model's
  // matrix functions are given the parameters with the step's index, time and
  // time difference, as the particle filter gives them to its transition and
  // data models (so matrices may depend on time).
  // schedule: the step's index, time and time difference, written at each
  // step; all_parameters: the caller's parameters merged with schedule (set
  // up once per run, merged last so that the schedule's values win, sharing
  // its memory)
  void kf_step(KalmanFilterOutput* current_state, const Parameters &all_parameters,
               Parameters &schedule, size_t index, double time, bool initial);
  void step_parameters_for_run(const Parameters &conditioned_on_parameters,
                               Parameters &schedule, Parameters &all_parameters) const;
  // (C276) the steady-state option and its state during a run
  double steady_state_tolerance = 0.0;
  bool in_steady_state = false;
  arma::mat previous_predicted_covariance;
  arma::mat frozen_predicted_covariance;
  arma::mat frozen_posterior_covariance;
  bool steady_state_possible() const;
  // the steps of a run, from current_index to last_index
  void run_steps(KalmanFilterOutput* current_state, const Parameters &conditioned_on_parameters);
  
  void specific_change_data(Data* new_data);
  
  bool check_termination() const;
  
  friend KalmanFilterOutput;
  
  arma::colvec prior_mean;
  arma::mat prior_covariance;
  
  std::string state_name;
  size_t state_dimension;
  // (dev/algorithms/state-space.md ST1) a state drawn by several transition
  // statements: the variables of the stacked state and their sizes, for the
  // output (empty: the one state_name)
  std::vector<std::string> output_names;
  std::vector<size_t> output_sizes;
  std::string index_name;
  std::string time_name;
  std::string time_diff_name;
  size_t first_index;
  size_t last_index;
  size_t predictions_per_update;
  double update_time_step;
  double initial_time; // (C273: each run starts its time here)
  double current_time;
  size_t current_index;
  bool last_index_is_fixed;
  size_t lag;
  
  // stored here
  // owned (dev/plan.md 3.5, CH3)
  std::vector<std::unique_ptr<KalmanUpdater>> updaters;
  // owned (dev/plan.md 3.5, CH3)
  std::unique_ptr<KalmanPredictor> predictor;
  
  Parameters schedule_parameters;
  
  std::string results_name;
  
  void make_copy(const KalmanFilter &another);
  
  std::shared_ptr<HighFive::File> h5_file;
  std::string h5_file_path;
  // (C2290: NULL unless nested; shared by the copies of this filter)
  std::shared_ptr<NestedRecords> nested_records;
  
};
}

#endif
