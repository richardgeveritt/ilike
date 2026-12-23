#ifndef ENSEMBLEKALMANMFDS_H
#define ENSEMBLEKALMANMFDS_H

#include "ensemble_kalman.h"
#include "ensemble_sequencer.h"

namespace ilike
{

class EnsembleKalmanOutput;
class MCMC;
class Index;

class EnsembleKalmanMFDS : public EnsembleKalman
{
public:
  
  EnsembleKalmanMFDS();
  
  // constructor for all variants that have a joint representation as intractable and Gaussian
  EnsembleKalmanMFDS(RandomNumberGenerator* rng_in,
                     size_t* seed_in,
                     Data* data_in,
                     size_t lag_in,
                     const std::vector<Parameters> &initial_points_in,
                     EnsembleShifter* shifter_in,
                     double delta_t_in,
                     size_t number_of_iterations_in,
                     const Parameters &prior_means,
                     const Parameters &prior_covariances,
                     SimulateModelPtr simulate_model_in,
                     size_t update_type,
                     std::shared_ptr<Transform> summary_statistics_in,
                     std::shared_ptr<Transform> transform_in,
                     const std::vector<std::string> &measurement_variables_in,
                     bool parallel_in,
                     size_t grain_size_in,
                     const std::string &results_name_in,
                     std::shared_ptr<Transform> known_measurement_in = NULL,
                     const std::vector<arma::mat> &known_noise_in = std::vector<arma::mat>(),
                     // (MA) an ABC kernel's covariance, added to the simulator's
                     // noise (update_type 2), and whether that has none
                     const arma::mat &kernel_noise_in = arma::mat(),
                     bool simulator_deterministic_in = false);
  
  // constructor for case of everything Gaussians - must construct data and Gaussian info in the correct way (data must include prior, etc)
  EnsembleKalmanMFDS(RandomNumberGenerator* rng_in,
                     size_t* seed_in,
                     Data* data_in,
                     size_t lag_in,
                     const std::vector<Parameters> &initial_points_in,
                     EnsembleShifter* shifter_in,
                     double delta_t_in,
                     size_t number_of_iterations_in,
                     std::shared_ptr<Transform> measurement_transform_function_in,
                     const std::vector<std::string> &measurement_variables,
                     const std::vector<GetMatrixPtr> &measurement_noise_functions,
                     std::shared_ptr<Transform> summary_statistics_in,
                     std::shared_ptr<Transform> transform_in,
                     bool parallel_in,
                     size_t grain_size_in,
                     const std::string &results_name_in);
  
  // constructor for case of everything intractable - must construct data and projection to measurements in the correct way (data must include prior, etc)
  EnsembleKalmanMFDS(RandomNumberGenerator* rng_in,
                     size_t* seed_in,
                     Data* data_in,
                     size_t lag_in,
                     const std::vector<Parameters> &initial_points_in,
                     EnsembleShifter* shifter_in,
                     double delta_t_in,
                     size_t number_of_iterations_in,
                     SimulateModelPtr simulate_model_in,
                     std::shared_ptr<Transform> summary_statistics_in,
                     std::shared_ptr<Transform> transform_in,
                     const std::vector<std::string> &measurement_variables_in,
                     bool parallel_in,
                     size_t grain_size_in,
                     const std::string &results_name_in);
  
  EnsembleKalmanMFDS(const EnsembleKalmanMFDS &another);
  
  virtual ~EnsembleKalmanMFDS(void);
  
  void operator=(const EnsembleKalmanMFDS &another);
  EnsembleKalman* ensemble_kalman_duplicate() const;
  LikelihoodEstimator* duplicate() const;
  
  // (C281) compact ensembles (dev/plan.md, "members stored compactly")
  bool compact_conditions() const { return this->mcmc == NULL; }
  bool compact_allows_transform() const { return true; }
  bool compact_points_at_schedule() const { return false; }
  void move_compact_member_with(RandomNumberGenerator &rng,
                                const Ensemble* current_ensemble,
                                size_t i,
                                CompactMemberWork &work);
  
  // (MS, dev/algorithms/kalman.md) stop when the ensemble has settled to
  // within this many posterior standard deviations (number_of_iterations is
  // then the most iterations); for an ensemble with no noise after its draw
  void set_tolerance(double tolerance_in) { this->tolerance = tolerance_in; }
  bool has_settled() const { return this->times_below_tolerance >= 2; }
  double get_distance_left() const { return this->distance_left; }
  size_t get_iterations_made() const { return this->iterations_made; }

  MoveOutput* move(RandomNumberGenerator &rng,
                   Particle &particle);
  
  MoveOutput* subsample_move(RandomNumberGenerator &rng,
                             Particle &particle);

protected:
  
  // stops, or gives a note, when there are too few members
  void check_ensemble_size(const Ensemble &ensemble) const;

  EnsembleKalmanOutput* specific_run();
  
  EnsembleKalmanOutput* specific_ensemble_kalman_initialise();
  void ensemble_kalman_simulate(EnsembleKalmanOutput* simulation);
  void ensemble_kalman_evaluate(EnsembleKalmanOutput* simulation);
  void ensemble_kalman_evaluate_smcfixed_part(EnsembleKalmanOutput* simulation);
  void ensemble_kalman_evaluate_smcadaptive_part_given_smcfixed(EnsembleKalmanOutput* simulation);
  
  EnsembleKalmanOutput* specific_run(const Parameters &parameters);
  
  EnsembleKalmanOutput* specific_ensemble_kalman_initialise(const Parameters &parameters);
  void ensemble_kalman_simulate(EnsembleKalmanOutput* simulation,
                                const Parameters &conditioned_on_parameters);
  
  void ensemble_kalman_subsample_simulate(EnsembleKalmanOutput* simulation);
  
  void ensemble_kalman_evaluate(EnsembleKalmanOutput* simulation,
                                const Parameters &conditioned_on_parameters);
  void ensemble_kalman_evaluate_smcfixed_part(EnsembleKalmanOutput* simulation,
                                              const Parameters &conditioned_on_parameters);
  void ensemble_kalman_evaluate_smcadaptive_part_given_smcfixed(EnsembleKalmanOutput* simulation,
                                                                const Parameters &conditioned_on_parameters);
  
  void ensemble_kalman_subsample_simulate(EnsembleKalmanOutput* simulation,
                                          const Parameters &conditioned_on_parameters);
  
  void ensemble_kalman_subsample_evaluate(EnsembleKalmanOutput* simulation,
                                          const Parameters &conditioned_on_parameters);
  void ensemble_kalman_subsample_evaluate_smcfixed_part(EnsembleKalmanOutput* simulation,
                                                        const Parameters &conditioned_on_parameters);
  void ensemble_kalman_subsample_evaluate_smcadaptive_part_given_smcfixed(EnsembleKalmanOutput* simulation,
                                                                          const Parameters &conditioned_on_parameters);
  
  void predict(EnsembleKalmanOutput* simulation);
  
  void predict_unless_last(EnsembleKalmanOutput* current_state); // (C2150)

  void make_copy(const EnsembleKalmanMFDS &another);
  
  // Stored here.
  std::unique_ptr<MCMC> mcmc;
  
  Data state_mean_as_data;
  
  EnsembleSequencer sequencer;
  bool sequencer_limit_is_fixed;
  
  double delta_t;

  // whether the data's noise covariance is the model's (update type 3)
  bool noise_known = false;
  arma::mat kernel_noise; // (MA) empty without an ABC kernel

  // (MS) the stopping rule: see update_settled. 0: none (every iteration is made)
  double tolerance = 0.0;
  double distance_left = arma::datum::inf;
  size_t times_below_tolerance = 0;
  size_t iterations_made = 0;
  arma::colvec last_mean;
  arma::mat last_covariance;
  void update_settled(const Ensemble &ensemble);
  bool is_last_iteration(const EnsembleKalmanOutput* current_state) const;
  size_t number_of_iterations;

  // stored here
  std::unique_ptr<Index> index;

};
}

#endif
