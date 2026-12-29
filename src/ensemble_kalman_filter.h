#ifndef ENSEMBLEKALMANFILTER_H
#define ENSEMBLEKALMANFILTER_H

#include "linear_algebra.h"
#include <memory>

#include <vector>
#include <string>

#include "ensemble_kalman.h"
#include "ilike_header.h"
#include "parameters.h"

namespace ilike
{
struct NestedRecords;

class EnsembleKalmanOutput;
class ProposalKernel;
class MoveOutput;

class EnsembleKalmanFilter : public EnsembleKalman
{
  
public:
  
  EnsembleKalmanFilter();
  
  EnsembleKalmanFilter(RandomNumberGenerator* rng_in,
                       size_t* seed_in,
                       Data* data_in,
                       size_t lag_in,
                       const std::string &index_name_in,
                       const std::string &time_name_in,
                       const std::string &time_diff_name_in,
                       size_t first_index_in,
                       size_t last_index_in,
                       size_t predictions_per_update_in,
                       double update_time_step_in,
                       double initial_time_in,
                       size_t number_of_ensemble_members_in,
                       EnsembleShifter* shifter_in,
                       std::shared_ptr<Transform> transform_in,
                       IndependentProposalKernel* prior_in,
                       ProposalKernel* transition_model_in,
                       const std::vector<MeasurementCovarianceEstimator*> &measurement_covariance_estimators_in,
                       bool smcfixed_flag_in,
                       bool sequencer_limit_is_fixed_in,
                       bool parallel_in,
                       size_t grain_size_in,
                       const std::string &results_name_in);
  
  virtual ~EnsembleKalmanFilter();
  
  EnsembleKalmanFilter(const EnsembleKalmanFilter &another);
  
  void operator=(const EnsembleKalmanFilter &another);
  LikelihoodEstimator* duplicate() const;
  EnsembleKalman* ensemble_kalman_duplicate() const;

  EnsembleKalmanOutput* specific_ensemble_kalman_initialise();
  EnsembleKalmanOutput* specific_ensemble_kalman_initialise(const Parameters &parameters);

  void evaluate(EnsembleKalmanOutput* simulation,
                const Parameters &conditioned_on_parameters);
  
  void subsample_evaluate(EnsembleKalmanOutput* simulation,
                          const Parameters &conditioned_on_parameters);

  EnsembleKalmanOutput* specific_run();
  EnsembleKalmanOutput* specific_run(const Parameters &conditioned_on_parameters);
  
  void point_at_current_schedule(Particle &ensemble_member) const; // (C277)
  // (C278) the update with the current observation: its log-likelihood
  // increment; with commit, the members are shifted (and unpacked), without
  // it (an SMC^2 trial) they are left as they were
  double assimilate(EnsembleKalmanOutput* current_state, bool commit);
  MoveOutput* move(RandomNumberGenerator &rng,
                   Particle &particle);
  bool reuses_member_objects() const { return this->predictions_per_update == 1; }
  // (C279) compact ensembles (dev/plan.md, "members stored compactly")
  void move_compact_member_with(RandomNumberGenerator &rng,
                                const Ensemble* current_ensemble,
                                size_t i,
                                CompactMemberWork &work);

  // (dev/plan.md 3.21 (c2''')) SMC^2 with an ensemble Kalman filter: the
  // caller's data tempering takes in the filter's observations one at a time
  // (or a share of one, with anneal). Each output keeps its ensemble, already
  // moved to the next time; a trial is the next observation's likelihood
  // increment from that ensemble (no random numbers); the caller's move stage
  // commits the observation once it is whole (the update, then the move to
  // the next time); a new output is run through the observations committed.
  void set_follows_caller_target(const std::string &fraction_variable, bool anneal);
  bool advances_at_caller_target() const { return this->follows_caller_target; }
  // (C2270) a filter inside another algorithm: its runs are written as a
  // particle filter's are, all the outer points' in one file
  void set_nested_output();
  bool is_written_while_following() const { return this->follows_caller_target && (this->nested_records != NULL); }
  // (smc2.md CF, continue_SMC) an output of a filter that follows its caller,
  // made from a stored run's record of it at the run's end: its predicted
  // ensemble at observation committed + 1 (each member's packed state, one
  // column each), the committed estimate, and the estimate with that
  // observation, which the restored ensemble must reproduce
  void restore_following(EnsembleKalmanOutput* current_state, const Parameters &conditioned_on_parameters, const arma::mat &points,
                         double log_likelihood, double committed_log_likelihood, size_t committed);
  // (C270) parallel outer chunks: a copy runs in each chunk group, drawing
  // from the group's stream (its measurement estimators too); each output owns
  // its own copy of the filter, which is given the main filter's generator
  // afterwards (EnsembleKalmanOutput::repoint_estimator)
  bool supports_parallel_copies() const { return true; }
  void redirect_random_numbers(RandomNumberGenerator* rng_in, size_t* seed_in);
  size_t observations() const { return this->last_index - this->first_index + 1; }
  void advance_at_caller_target_enk(EnsembleKalmanOutput* current_state,
                                    const Parameters &conditioned_on_parameters);
  // (C267) SMC^2's exchange step for the ensemble size (see
  // LikelihoodEstimator::has_exchange)
  void set_exchange(double below, double multiply, size_t maximum);
  // (dev/algorithms/kalman.md QM-5) estimator = unbiased_gaussian: each
  // step's density by Ghurye & Olkin's unbiased estimate instead of the
  // plug-in N(y; mean, covariance)
  void set_unbiased_density(bool unbiased_density_in) { this->unbiased_density = unbiased_density_in; }
  // (dev/algorithms/kalman.md QM-4) after the other settings: refuses the
  // combinations not available with quasi-random numbers
  void set_random_numbers(int random_numbers_in);
  // (dev/algorithms/kalman.md QM-12) non-Gaussian data z with a latent
  // Gaussian observation w (z ~ f(z | w), w ~ N(H x, R) the measurement
  // factor whose data is w): each step's density by Monte Carlo,
  // log (1/K) sum_k f(z | y_k), y_k ~ N(mean, S) the filter's predictive of
  // w, and the update by Katzfuss, Stroud & Wikle's Gibbs sweeps (GEnKF):
  // each member's pseudo-observation of w drawn given its state and z
  // (independence Metropolis from N(h, R)), the state updated with it
  void set_latent_measurement(const std::string &variable_in, EvaluateLogLikelihoodPtr log_density_in)
  {
    this->latent_variable = variable_in;
    this->latent_log_density = log_density_in;
    this->latent_seed = true;
  }
  // (QM-12) random_numbers_in: the latent integral's draws, quasi-random
  // (RQMCPoints' scramble, the default Owen) or independent (0)
  void set_latent_settings(size_t draws_in, size_t sweeps_in, int random_numbers_in)
  {
    this->latent_draws = draws_in;
    this->latent_sweeps = sweeps_in;
    this->latent_random_numbers = random_numbers_in;
  }
  bool has_latent_measurement() const { return this->latent_log_density != NULL; }
  // (dev/algorithms/kalman.md QM-13) path = x [, lag = L]: the ensemble
  // Kalman smoother (Evensen & van Leeuwen 2000) kept with each run, for
  // sample_path(x). At each update every stored state of a member moves by
  // the ensemble regression of that time's states on the current forecast
  // state, applied to the member's increment: x_l += C(x_l, x_t) C(x_t)^+
  // (x_t^a - x_t^f) — the same as K_{l,t} (y - s_i) for the stochastic
  // shifter with a linear measurement, and the matching transform for the
  // square-root shifter. lag = L (> 0) updates only the last L stored times.
  void set_smoother(const std::vector<std::string> &variables_in, size_t lag_in)
  {
    this->smoother_variables = variables_in;
    this->smoother_lag = lag_in;
  }
  bool keeps_smoother() const { return !this->smoother_variables.empty(); }
  // (2026-12-19) the inner model's state variables, removed (as the path's)
  // from the caller's parameters, with which they collided
  void set_inner_states(const std::vector<std::string> &variables_in) { this->inner_states = variables_in; }
  // (QM-13) the setup's dummy member drawn without the caller's path variables
  void setup(const Parameters &parameters)
  {
    Parameters storage;
    EnsembleKalman::setup(this->without_path(parameters, storage));
  }
  using EnsembleKalman::setup;
  // the caller's parameters without the path variables, which the inner
  // model holds as its own states under the same names (as SMC::visible)
  const Parameters& without_path(const Parameters &parameters, Parameters &storage) const
  {
    bool any = false;
    for (const std::string &v : this->smoother_variables)
      any = any || (parameters.find_vector(v) != NULL);
    for (const std::string &v : this->inner_states)
      any = any || (parameters.find_vector(v) != NULL);
    if (!any)
      return parameters;
    storage = parameters;
    for (const std::string &v : this->smoother_variables)
      if (storage.find_vector(v) != NULL)
        storage.erase_variable(v);
    for (const std::string &v : this->inner_states)
      if (storage.find_vector(v) != NULL)
        storage.erase_variable(v);
    return storage;
  }
  // member k's smoothed path of the state variable (one row per update time)
  arma::mat smoothed_path(const EnsembleKalmanOutput &output, size_t k, const std::string &variable) const;
  // (QM-13, EnKF(…, smoother = TRUE)) the smoothed members as an array of
  // (member, time, state column), the first changing fastest, written straight
  // into the caller's memory: its three sizes, the columns' names (x[1], x[2],
  // …), and the numbers
  std::vector<size_t> smoothed_sizes(const EnsembleKalmanOutput &output) const;
  std::vector<std::string> smoothed_columns(const EnsembleKalmanOutput &output) const;
  void write_smoothed(const EnsembleKalmanOutput &output, double *into) const;

  // (QM-6) early rejection in Metropolis-Hastings: a proposed run is deferred
  // to its evaluation, which stops once the estimate so far plus the bounds of
  // the steps left is below the threshold (see EnsembleFactors::
  // log_measurement_maximum)
  bool defers_simulation() const;
  double run_with_threshold(EnsembleKalmanOutput* simulation,
                            const Parameters &conditioned_on_parameters,
                            double threshold,
                            bool &below);
  bool has_exchange() const { return this->exchange_below >= 0.0; }
  size_t exchange_size(double acceptance_rate, const Parameters &caller_parameters) const;
  size_t get_number_of_inner_particles() const { return this->number_of_ensemble_members; }
  void set_number_of_inner_particles(size_t number_of_inner_particles_in);
  MoveOutput* move_reusing(RandomNumberGenerator &rng,
                           Particle &particle,
                           MoveOutput* spare);
  
  MoveOutput* subsample_move(RandomNumberGenerator &rng,
                             Particle &particle);

protected:
  
  void ensemble_kalman_simulate(EnsembleKalmanOutput* simulation);
  
  void ensemble_kalman_evaluate(EnsembleKalmanOutput* simulation);
  
  void ensemble_kalman_evaluate_smcfixed_part(EnsembleKalmanOutput* simulation);
  void ensemble_kalman_evaluate_smcadaptive_part_given_smcfixed(EnsembleKalmanOutput* simulation);
  
  void ensemble_kalman_simulate(EnsembleKalmanOutput* simulation,
                                const Parameters &conditioned_on_parameters);
  
  void ensemble_kalman_evaluate(EnsembleKalmanOutput* simulation,
                                const Parameters &conditioned_on_parameters);
  
  void ensemble_kalman_subsample_evaluate(EnsembleKalmanOutput* simulation,
                                          const Parameters &conditioned_on_parameters);
  
  void ensemble_kalman_evaluate_smcfixed_part(EnsembleKalmanOutput* simulation,
                                              const Parameters &conditioned_on_parameters);
  void ensemble_kalman_evaluate_smcadaptive_part_given_smcfixed(EnsembleKalmanOutput* simulation,
                                                                const Parameters &conditioned_on_parameters);
  
  void ensemble_kalman_subsample_simulate(EnsembleKalmanOutput* simulation);
  
  void ensemble_kalman_subsample_evaluate_smcfixed_part(EnsembleKalmanOutput* simulation,
                                                        const Parameters &conditioned_on_parameters);
  void ensemble_kalman_subsample_evaluate_smcadaptive_part_given_smcfixed(EnsembleKalmanOutput* simulation,
                                                                          const Parameters &conditioned_on_parameters);
  
  void ensemble_kalman_subsample_simulate(EnsembleKalmanOutput* simulation,
                                          const Parameters &conditioned_on_parameters);

  bool check_termination() const;
  
  //
  void setup_variables();
  
  friend EnsembleKalmanOutput;

  // A flag to determine if the terms are deemed to be "smcfixed" (will not be reevaluated when finding the next target in adaptive SMC).
  // (C265: no smcfixed_flag of its own here: it hid LikelihoodEstimator::smcfixed_flag, which the outputs read)
  
  // point to the one in the hmm_ensemble_factors required to construct this class
  ProposalKernel* transition_model_kernel;
  
  // stored here
  std::unique_ptr<Index> index;

  std::string index_name;
  std::string time_name;
  std::string time_diff_name;
  size_t first_index;
  size_t last_index;
  size_t predictions_per_update;
  double update_time_step;
  double current_time;
  double initial_time = 0.0; // (each run starts here, C265)
  size_t current_index;
  bool follows_caller_target = false;
  bool compact_conditions() const; // (C279)
  std::string followed_variable;
  bool followed_anneal = false;
  double exchange_below = -1.0; // (C267: no exchange when negative)
  double exchange_multiply = 2.0;
  size_t exchange_max = 0; // (no limit when 0)
  bool unbiased_density = false; // (QM-5)
  // (QM-12) the latent Gaussian observation and its data's density
  std::string latent_variable;
  EvaluateLogLikelihoodPtr latent_log_density = NULL;
  size_t latent_draws = 100;
  size_t latent_sweeps = 5;
  int latent_random_numbers = 1; // (RQMCPoints::owen; 0: independent draws)
  Parameters latent_given; // (the run's parameters, which the density may read)
  double latent_assimilate(EnsembleKalmanOutput* current_state, bool commit);
  // (QM-13) the smoother
  std::vector<std::string> smoother_variables;
  std::vector<std::string> inner_states;
  size_t smoother_lag = 0;
  // parents: analysis member i's forecast member (NULL: itself), as the
  // latent observation's update pairs them (QM-12)
  void smoother_step(EnsembleKalmanOutput* current_state, const std::vector<arma::colvec> &forecast,
                     const std::vector<size_t> *parents = NULL);
  double step_log_density(EnsembleKalmanOutput* current_state);
  // (QM-6) during run_with_threshold only
  bool threshold_active = false;
  bool threshold_stopped = false;
  double stop_threshold = 0.0;
  std::vector<double> stop_remaining;
  // (the most observations any output has committed; shared by the copies of
  // this filter, since each output owns its own copy of the filter)
  std::shared_ptr<size_t> followed_steps = std::make_shared<size_t>(0);
  // (C2270: NULL unless nested; shared by the copies of this filter)
  std::shared_ptr<NestedRecords> nested_records;
  // (C2270) a copy of the output's latest ensemble added after it and updated
  // by the observation it was last weighted by, which the filter has not
  // committed yet: the ensemble that follow_commit will make. No random
  // numbers: the measurement noise was drawn when the members were moved
  void add_updated_copy(EnsembleKalmanOutput* current_state);
  void follow_set_time_step(size_t step);
  double follow_increment(EnsembleKalmanOutput* current_state);
  double follow_trial_value(EnsembleKalmanOutput* current_state, const Parameters &conditioned_on_parameters,
                            size_t k, double r);
  void follow_commit(EnsembleKalmanOutput* current_state, const Parameters &conditioned_on_parameters);
  void follow_from_start(EnsembleKalmanOutput* current_state, const Parameters &conditioned_on_parameters);
  void follow_evaluate(EnsembleKalmanOutput* current_state, const Parameters &conditioned_on_parameters);

  // Stored here.
  //EnsembleKalmanFilterOutput* output;
  
  void make_copy(const EnsembleKalmanFilter &another);
  
};
}

#endif
