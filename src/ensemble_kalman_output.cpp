#include "transform.h"
#include "ensemble_kalman_output.h"
#include "ensemble_factor_variables.h"
#include "ensemble_kalman.h"
#include "ensemble_kalman_filter.h"
#include "ensemble_kalman_worker.h"
#include "move_output.h"
#include "filesystem.h"
#include "utils.h"
#include "ilike_hdf5_utils.h"
#include <sstream>

namespace ilike
{
EnsembleKalmanOutput::EnsembleKalmanOutput()
:LikelihoodEstimatorOutput()
{
  this->log_likelihood_smcfixed_part = 0.0;
  this->subsample_log_likelihood_smcfixed_part = 0.0;
  this->estimator.reset();
  this->iteration_written_to_file = -1;
  this->transform = NULL;
  this->enk_iteration = 0;
  this->skip_to_end_of_sequence = false;
  
  this->start_time = std::chrono::high_resolution_clock::now();
}

EnsembleKalmanOutput::EnsembleKalmanOutput(EnsembleKalman* estimator_in,
                                           size_t lag_in,
                                           std::shared_ptr<Transform> transform_in,
                                           const std::string &results_name_in)
:LikelihoodEstimatorOutput()
{
  this->estimator.reset(estimator_in->ensemble_kalman_duplicate());
  this->log_likelihood_smcfixed_part = 0.0;
  this->subsample_log_likelihood_smcfixed_part = 0.0;
  if (lag_in<2)
  {
    this->lag = 2;
  }
  else
  {
    this->lag = lag_in;
  }
  this->output_lag = lag_in;
  this->iteration_written_to_file = -1;
  this->results_name = results_name_in;
  this->transform = transform_in;
  this->enk_iteration = 0;
  this->skip_to_end_of_sequence = false;
  this->start_time = std::chrono::high_resolution_clock::now();
}

EnsembleKalmanOutput::~EnsembleKalmanOutput()
{
  this->estimator.reset();
}

//Copy constructor for the EnsembleKalmanOutput class.
EnsembleKalmanOutput::EnsembleKalmanOutput(const EnsembleKalmanOutput &another)
:LikelihoodEstimatorOutput(another)
{
  this->make_copy(another);
}

void EnsembleKalmanOutput::operator=(const EnsembleKalmanOutput &another)
{
  if(this == &another){ //if a==a
    return;
  }
  
  this->estimator.reset();
  
  LikelihoodEstimatorOutput::operator=(another);
  this->make_copy(another);
}

LikelihoodEstimatorOutput* EnsembleKalmanOutput::duplicate() const
{
  return( new EnsembleKalmanOutput(*this));
}

void EnsembleKalmanOutput::make_copy(const EnsembleKalmanOutput &another)
{
  this->followed_steps = another.followed_steps;
  this->smoothed = another.smoothed;
  this->committed_log_likelihood = another.committed_log_likelihood;
  this->caught_up = another.caught_up;
  if (another.estimator!=NULL)
    this->estimator.reset(another.estimator->ensemble_kalman_duplicate());
  else
    this->estimator.reset();
  this->enk_iteration = another.enk_iteration;
  this->iteration_written_to_file = another.iteration_written_to_file;
  this->transform = another.transform;
  this->log_likelihood_smcfixed_part = another.log_likelihood_smcfixed_part;
  this->subsample_log_likelihood_smcfixed_part = another.subsample_log_likelihood_smcfixed_part;
  this->all_ensembles = another.all_ensembles;
  this->member_seeds = another.member_seeds;
  this->cn_normals = another.cn_normals;
  this->cn_latent = another.cn_latent;
  this->latent_follow_seed = another.latent_follow_seed;
  this->cn_move_pending = another.cn_move_pending;
  this->members_to_refresh = another.members_to_refresh;
  this->pending = another.pending;
  // (C265) the copied ensembles' members point at this output's own copy of
  // the filter, not at the one copied from (deleted with its output: a
  // following filter, which goes on moving a copied output's ensemble, then
  // read freed memory)
  if (this->estimator != NULL)
  {
    EnsembleFactors* factors = this->estimator->ensemble_factors.get();
    for (Ensemble &ensemble : this->all_ensembles)
    {
      ensemble.set_ensemble_factors(factors);
      for (auto &member : ensemble.members)
        if ((member != NULL) && (member->back().ensemble_factor_variables != NULL))
          member->back().ensemble_factor_variables->repoint_ensemble_factors(factors);
      for (auto &member : ensemble.predicted_members)
        if ((member != NULL) && (member->back().ensemble_factor_variables != NULL))
          member->back().ensemble_factor_variables->repoint_ensemble_factors(factors);
    }
  }
  this->lag = another.lag;
  this->output_lag = another.output_lag;
  this->start_time = another.start_time;
  this->times = another.times;
  this->llhds = another.llhds;
  this->skip_to_end_of_sequence = another.skip_to_end_of_sequence;
  this->results_name = another.results_name;
}

Ensemble* EnsembleKalmanOutput::add_ensemble(EnsembleFactors* ensemble_factors)
{
  size_t num_to_pop_front = std::max<int>(0,this->all_ensembles.size()-this->lag+1);
  // (C264) the dropped ensemble's members are kept for the new one's moves
  std::vector<std::unique_ptr<MoveOutput>> recycled;
  for (size_t i=0; i<num_to_pop_front; ++i)
  {
    if (this->estimator->reuses_member_objects() && recycled.empty())
      recycled.swap(this->all_ensembles.front().members);
    this->all_ensembles.pop_front();
  }
  this->all_ensembles.push_back(Ensemble(ensemble_factors));
  this->all_ensembles.back().spare.swap(recycled);
  this->all_ensembles.back().reserve(this->estimator->number_of_ensemble_members);
  return &this->all_ensembles.back();
}

Ensemble EnsembleKalmanOutput::back() const
{
  return this->all_ensembles.back();
}

Ensemble& EnsembleKalmanOutput::back()
{
  return this->all_ensembles.back();
}

double EnsembleKalmanOutput::calculate_latest_log_normalising_constant_ratio()
{
  return this->all_ensembles.back().calculate_log_normalising_constant();
}

double EnsembleKalmanOutput::calculate_mc_inversion_latest_log_normalising_constant_ratio(const Index* index,
                                                                                          double inverse_incremental_temperature)
{
  this->estimator->the_worker->weight(&this->back(),
                                      index,
                                      inverse_incremental_temperature);
  return this->all_ensembles.back().calculate_mc_inversion_log_normalising_constant(this->estimator->the_worker->get_unnormalised_log_incremental_weights(),inverse_incremental_temperature);

}

double EnsembleKalmanOutput::calculate_inversion_latest_log_normalising_constant_ratio(double inverse_incremental_temperature)
{
  return this->all_ensembles.back().calculate_inversion_log_normalising_constant(inverse_incremental_temperature);
}

double EnsembleKalmanOutput::calculate_unbiased_inversion_latest_log_normalising_constant_ratio(double inverse_incremental_temperature)
{
  return this->all_ensembles.back().calculate_unbiased_inversion_log_normalising_constant(inverse_incremental_temperature);
}

double EnsembleKalmanOutput::calculate_path1_inversion_latest_log_normalising_constant_ratio(const std::vector<double> &previous_log_measurement_likelihood_means,
                                                                                             double inverse_incremental_temperature,
                                                                                             double temperature,
                                                                                             double multiplier)
{
  this->all_ensembles.back().calculate_path1_inversion_log_normalising_constant((this->all_ensembles.end()-1)->log_measurement_likelihood_means,
                                                                                temperature,
                                                                                multiplier);
  
  std::deque<Ensemble>::iterator current_ensemble = this->all_ensembles.end()-1;
  
  double log_ratio = 0.0;
  for (size_t i=0; i<current_ensemble->log_measurement_likelihood_means.size(); ++i)
  {
    log_ratio = log_ratio + (0.5/inverse_incremental_temperature)*(current_ensemble->log_measurement_likelihood_means[i] + previous_log_measurement_likelihood_means[i]);
  }
  
  return log_ratio;
}

double EnsembleKalmanOutput::calculate_path2_inversion_latest_log_normalising_constant_ratio(const std::vector<double> &previous_log_measurement_likelihood_means,
                                                                                             const std::vector<double> &previous_log_measurement_likelihood_variances,
                                                                                             double inverse_incremental_temperature)
{
  this->all_ensembles.back().calculate_path2_inversion_log_normalising_constant((this->all_ensembles.end()-1)->log_measurement_likelihood_means,
                                                                                (this->all_ensembles.end()-1)->log_measurement_likelihood_variances);
  
  std::deque<Ensemble>::iterator current_ensemble = this->all_ensembles.end()-1;
  
  double log_ratio = 0.0;
  for (size_t i=0; i<current_ensemble->log_measurement_likelihood_means.size(); ++i)
  {
    log_ratio = log_ratio + (1.0/(2.0*inverse_incremental_temperature))*(current_ensemble->log_measurement_likelihood_means[i] + previous_log_measurement_likelihood_means[i]);
    
    log_ratio = log_ratio - (1.0/(12.0*pow(inverse_incremental_temperature,2.0)))*(current_ensemble->log_measurement_likelihood_variances[i] - previous_log_measurement_likelihood_variances[i]);
  }
  
  return log_ratio;
}

void EnsembleKalmanOutput::calculate_path1_inversion_initial_quantities(std::vector<double> &initial_log_measurement_likelihood_means,
                                                                        double temperature,
                                                                        double multiplier)
{
  this->all_ensembles.back().calculate_path1_inversion_log_normalising_constant(initial_log_measurement_likelihood_means,
                                                                                temperature,
                                                                                multiplier);
}

void EnsembleKalmanOutput::calculate_path2_inversion_initial_quantities(std::vector<double> &initial_log_measurement_likelihood_means,
                                                                        std::vector<double> &initial_log_measurement_likelihood_variances)
{
  this->all_ensembles.back().calculate_path2_inversion_log_normalising_constant(initial_log_measurement_likelihood_means,
                                                                                initial_log_measurement_likelihood_variances);
}

void EnsembleKalmanOutput::calculate_kalman_gains(double inverse_incremental_temperature)
{
  this->all_ensembles.back().calculate_kalman_gains(inverse_incremental_temperature);
}

// (C270) after a parallel chunk group: this output's own copy of the filter
// was made from the group's copy, so it would draw from the group's
// generator (gone with the group); it draws from the main filter's instead
bool EnsembleKalmanOutput::repoint_estimator(LikelihoodEstimator* estimator_in)
{
  if ((estimator_in == NULL) || (this->estimator == NULL))
    return false;
  this->estimator->redirect_random_numbers(estimator_in->get_rng_pointer(), estimator_in->get_seed_pointer());
  return true;
}

// (dev/plan.md 3.21 (c2''')) the caller's move stage
void EnsembleKalmanOutput::advance_at_caller_target(const Parameters &parameters)
{
  this->estimator->advance_at_caller_target_enk(this, parameters);
}

// (dev/plan.md 3.22 U9 R3b) u for this run: fresh seeds, or the current
// output's with k of them, chosen uniformly without replacement, replaced
// (block pseudo-marginal with one block per member: a symmetric kernel that
// leaves u's law invariant); the filter's members then draw from them
void EnsembleKalmanOutput::prepare_member_seeds()
{
  if (!this->estimator->correlated)
    return;
  RandomNumberGenerator &rng = *this->estimator->get_rng_pointer();
  if (this->estimator->crank_nicolson_sd > 0.0)
  {
    // (C306) u' = sqrt(1 - sd^2) u + sd e, e ~ N(0, I): leaves N(0, I)
    // invariant and is reversible with respect to it, so the acceptance
    // ratio has no term for it (Deligiannidis, Doucet & Pitt 2018)
    if (this->cn_move_pending)
    {
      const double sd = this->estimator->crank_nicolson_sd;
      const double keep = std::sqrt(1.0 - sd * sd);
      for (arma::mat &step : this->cn_normals)
        for (double &z : step)
          z = keep * z + sd * rnorm(rng);
      for (arma::colvec &step : this->cn_latent)
        for (double &z : step)
          z = keep * z + sd * rnorm(rng);
    }
    this->cn_move_pending = false;
    this->estimator->cn_normals = &this->cn_normals;
    this->estimator->cn_latent = &this->cn_latent;
    return;
  }
  // (QM-12) and the latent step's seed, as one more member's
  const size_t N = this->estimator->number_of_ensemble_members + (this->estimator->latent_seed ? 1 : 0);
  if (this->member_seeds.size() != N)
  {
    this->member_seeds.resize(N);
    for (size_t i = 0; i < N; ++i)
      this->member_seeds[i] = uint64_t(rng());
  }
  else if (this->members_to_refresh > 0)
  {
    std::vector<size_t> order(N);
    for (size_t i = 0; i < N; ++i)
      order[i] = i;
    const size_t k = std::min(this->members_to_refresh, N);
    for (size_t j = 0; j < k; ++j)
    {
      size_t pick = j + std::min(size_t(runif(rng) * double(N - j)), N - j - 1);
      std::swap(order[j], order[pick]);
      this->member_seeds[order[j]] = uint64_t(rng());
    }
  }
  this->members_to_refresh = 0;
  this->estimator->member_seeds = &this->member_seeds;
}

void EnsembleKalmanOutput::simulate()
{
  this->pending = false;
  this->prepare_member_seeds();
  this->estimator->ensemble_kalman_simulate(this);
}

void EnsembleKalmanOutput::simulate(const Parameters &parameters)
{
  this->pending = false;
  // (C382) a new draw: not a finished estimate; where its random numbers
  // come from (the initial ensemble here; the run, made when it is
  // evaluated, recorded by the filter)
  this->estimate_complete = false;
  this->drawn_run_seed_known = false;
  this->drawn_run_stream_known = false;
  this->begin_draw(this->estimator->get_seed_pointer());
  this->begin_stream(this->estimator->get_rng_pointer());
  this->prepare_member_seeds();
  this->estimator->ensemble_kalman_simulate(this, parameters);
  this->end_draw(this->estimator->get_seed_pointer());
}

void EnsembleKalmanOutput::simulate_when_needed(const Parameters &parameters)
{
  if (!this->estimator->correlated)
  {
    // (QM-6) a filter that can stop early makes its run when evaluated
    if (this->estimator->defers_simulation())
    {
      this->estimate_complete = false;
      this->drawn_run_seed_known = false;
      this->drawn_run_stream_known = false;
      this->pending = true;
      return;
    }
    this->simulate(parameters);
    return;
  }
  this->member_seeds.clear();
  this->members_to_refresh = 0;
  this->cn_normals.clear();
  this->cn_latent.clear();
  this->cn_move_pending = false;
  this->pending = true;
}

double EnsembleKalmanOutput::evaluate_with_threshold(const Parameters &parameters, double threshold, bool &below)
{
  below = false;
  if (!this->pending || !this->estimator->defers_simulation())
    return this->evaluate(parameters);
  return this->estimator->run_with_threshold(this, parameters, threshold, below);
}

bool EnsembleKalmanOutput::carries_over() const
{
  return (this->estimator != NULL) && this->estimator->correlated;
}

void EnsembleKalmanOutput::carry_over_from(const LikelihoodEstimatorOutput &previous,
                                           const Parameters &previous_parameters,
                                           const Parameters &new_parameters,
                                           const std::vector<std::string>* changed)
{
  if (!this->carries_over())
    return;
  const EnsembleKalmanOutput* source = dynamic_cast<const EnsembleKalmanOutput*>(&previous);
  if (source == NULL)
    return;
  if (this->estimator->crank_nicolson_sd > 0.0)
  {
    this->cn_normals = source->cn_normals;
    this->cn_latent = source->cn_latent;
    this->cn_move_pending = true;
    return;
  }
  if (source->member_seeds.size() != this->estimator->number_of_ensemble_members + (this->estimator->latent_seed ? 1 : 0))
    return;
  this->member_seeds = source->member_seeds;
  this->members_to_refresh = this->estimator->refresh_members;
}

void EnsembleKalmanOutput::run_if_pending(const Parameters &parameters)
{
  if (this->pending)
    this->simulate(parameters);
  // (a copied output's filter is a new copy: point it at these seeds again)
  if (this->estimator->correlated)
  {
    if (this->estimator->crank_nicolson_sd > 0.0)
    {
      this->estimator->cn_normals = &this->cn_normals;
      this->estimator->cn_latent = &this->cn_latent;
    }
    else
      this->estimator->member_seeds = &this->member_seeds;
  }
}

void EnsembleKalmanOutput::evaluate_smcfixed_part(const Parameters &conditioned_on_parameters)
{
  // (C382) a finished run keeps its estimate (evaluated again it would run
  // the filter again with new random numbers, adding to its value)
  if (this->estimate_complete && !this->pending)
    return;
  this->run_if_pending(conditioned_on_parameters);
  if (this->estimator->smcfixed_flag)
  {
    this->estimator->ensemble_kalman_evaluate(this, conditioned_on_parameters);
  }
  else
  {
    this->estimator->ensemble_kalman_evaluate_smcfixed_part(this, conditioned_on_parameters);
  }
}

void EnsembleKalmanOutput::evaluate_smcadaptive_part_given_smcfixed(const Parameters &conditioned_on_parameters)
{
  if (this->estimate_complete && !this->pending)
    return;
  this->run_if_pending(conditioned_on_parameters);
  if (!this->estimator->smcfixed_flag)
  {
    this->estimator->ensemble_kalman_evaluate_smcadaptive_part_given_smcfixed(this,conditioned_on_parameters);
  }
  
}

void EnsembleKalmanOutput::subsample_simulate()
{
  this->estimator->ensemble_kalman_simulate(this);
}

void EnsembleKalmanOutput::subsample_simulate(const Parameters &parameters)
{
  this->estimator->ensemble_kalman_simulate(this, parameters);
}

void EnsembleKalmanOutput::subsample_evaluate_smcfixed_part(const Parameters &conditioned_on_parameters)
{
  if (this->estimator->smcfixed_flag)
  {
    this->estimator->ensemble_kalman_subsample_evaluate(this, conditioned_on_parameters);
  }
  else
  {
    this->estimator->ensemble_kalman_subsample_evaluate_smcfixed_part(this, conditioned_on_parameters);
  }
}

void EnsembleKalmanOutput::subsample_evaluate_smcadaptive_part_given_smcfixed(const Parameters &conditioned_on_parameters)
{
  if (!this->estimator->smcfixed_flag)
  {
    this->estimator->ensemble_kalman_subsample_evaluate_smcadaptive_part_given_smcfixed(this,conditioned_on_parameters);
  }
  
}

LikelihoodEstimator* EnsembleKalmanOutput::get_likelihood_estimator() const
{
  return this->estimator.get();
}

arma::mat EnsembleKalmanOutput::get_gradient_of_log(const std::string &variable,
                                                    const Parameters &x)
{
  Rcpp::stop("EnsembleKalmanOutput::get_gradient_of_log - not yet implemented.");
}

arma::mat EnsembleKalmanOutput::subsample_get_gradient_of_log(const std::string &variable,
                                                              const Parameters &x)
{
  Rcpp::stop("EnsembleKalmanOutput::subsample_get_gradient_of_log - not yet implemented.");
}

void EnsembleKalmanOutput::set_time()
{
  size_t num_to_pop_front = std::max<int>(0,this->times.size()-this->lag+1);
  for (size_t i=0; i<num_to_pop_front; ++i)
  {
    this->times.pop_front();
  }
  std::chrono::high_resolution_clock::time_point end_time = std::chrono::high_resolution_clock::now();
  std::chrono::duration<double> elapsed_time = end_time - this->start_time;
  if (this->times.size()>0)
    this->times.push_back(elapsed_time.count()+this->times.back());
  else
    this->times.push_back(elapsed_time.count());
}

void EnsembleKalmanOutput::set_llhd(double llhd_in)
{
  size_t num_to_pop_front = std::max<int>(0,this->llhds.size()-this->lag+1);
  for (size_t i=0; i<num_to_pop_front; ++i)
  {
    this->llhds.pop_front();
  }
  this->llhds.push_back(llhd_in);
}

size_t EnsembleKalmanOutput::number_of_ensemble_kalman_iterations() const
{
  return this->all_ensembles.size();
}

void EnsembleKalmanOutput::increment_enk_iteration()
{
  this->enk_iteration = this->enk_iteration + 1;
}

void EnsembleKalmanOutput::forget_you_were_already_written_to_file()
{
  this->iteration_written_to_file = -1;
}

void EnsembleKalmanOutput::terminate()
{
  while (this->all_ensembles.size()>this->output_lag)
  {
    this->all_ensembles.pop_back();
  }
  
  while (this->llhds.size()>this->output_lag)
  {
    this->llhds.pop_back();
  }
  
  while (this->times.size()>this->output_lag)
  {
    this->times.pop_back();
  }
}

void EnsembleKalmanOutput::skip_to_end_of_sequence_if_points_are_gaussian(double significance_level)
{
  if (hz(this->back().get_packed_members())>significance_level)
  {
    this->skip_to_end_of_sequence = true;
  }
}

// the output file (made with its attributes the first time)
HighFive::File& EnsembleKalmanOutput::output_file(const std::string &dir_name)
{
  std::string directory_name = dir_name + "_enk";

  if (!directory_exists(directory_name))
    make_directory(directory_name);

  if (!this->estimator->h5_file)
  {
    this->estimator->h5_file_path = directory_name + "/output.h5";
    this->estimator->h5_file = h5_open_or_create(this->estimator->h5_file_path);

    auto root = this->estimator->h5_file->getGroup("/");
    h5_set_str_attr(root, "variable_names", this->estimator->vector_variables);
    std::vector<size_t> vsizes(this->estimator->vector_variable_sizes.begin(),
                               this->estimator->vector_variable_sizes.end());
    h5_set_sizet_attr(root, "variable_sizes", vsizes);
  }
  return *this->estimator->h5_file;
}

size_t EnsembleKalmanOutput::compact_size() const
{
  if (this->output_lag != 0)
    return 0;
  // (smc2.md CF) a filter that follows its caller with no exchange step: the
  // numbers in a member's packed state (0 before the filter has packed one)
  const EnsembleKalmanFilter* filter = dynamic_cast<const EnsembleKalmanFilter*>(this->estimator.get());
  if ((filter == NULL) || !filter->advances_at_caller_target() || filter->has_exchange())
    return 1;
  const std::vector<std::pair<size_t, size_t>> &ranges = this->estimator->packing_instructions.states_start_and_end;
  const size_t S = ranges.empty() ? 0 : ranges.back().second + 1;
  if (S == 0)
    return 1;
  return 4 + this->estimator->number_of_ensemble_members*S;
}

void EnsembleKalmanOutput::compact_values(double *values) const
{
  const size_t size = this->compact_size();
  if (size == 0)
    return;
  values[0] = this->log_likelihood;
  if (size == 1)
    return;
  std::fill(values + 1, values + size, 0.0);
  if (this->all_ensembles.empty() || !this->caught_up)
    return;
  const size_t M = this->estimator->number_of_ensemble_members;
  const size_t S = (size - 4)/M;
  // (back() gives a reference only from a non-const output; it is only read here)
  Ensemble &ensemble = const_cast<EnsembleKalmanOutput*>(this)->all_ensembles.back();
  if (ensemble.size() != M)
    Rcpp::stop("EnsembleKalmanOutput::compact_values: the ensemble does not have the filter's number of members (internal error).");
  values[1] = 1.0;
  values[2] = this->committed_log_likelihood;
  values[3] = double(this->followed_steps);
  for (size_t i = 0; i < M; ++i)
  {
    arma::rowvec state = ensemble.compact ? arma::rowvec(ensemble.packed_members.row(i))
                                          : ensemble.members[i]->back().get_rowvec(this->estimator->packing_instructions.states_names);
    if (state.n_elem != S)
      Rcpp::stop("EnsembleKalmanOutput::compact_values: a member's state does not have the filter's size (internal error).");
    std::copy(state.begin(), state.end(), values + 4 + i*S);
  }
}

// (C264) with nothing stored, write_to_file makes the file and writes no
// iteration: the same here. (smc2.md CF) A following filter's record also
// writes its ensemble once it has taken in all but at most one of its
// observations, as a particle filter's is written (one record per outer
// point, its members' states appended as rows)
void EnsembleKalmanOutput::write_compact_values(const std::string &dir_name,
                                                const std::string &index,
                                                const double *values)
{
  HighFive::File &hf = this->output_file(dir_name);
  const size_t size = this->compact_size();
  if ((size <= 1) || (values[1] == 0.0))
    return;
  // (only near the end of the data: a continuation reads the stored run's
  // last target, and writing every target's ensembles would cost every run)
  const EnsembleKalmanFilter* filter = dynamic_cast<const EnsembleKalmanFilter*>(this->estimator.get());
  if ((filter == NULL) || (values[3] + 1.0 < double(filter->observations())))
    return;
  const size_t M = this->estimator->number_of_ensemble_members;
  const size_t S = (size - 4)/M;
  auto root = hf.getGroup("/");
  if (!root.hasAttribute("packed_state_size"))
    h5_set_sizet_attr(root, "packed_state_size", {S});
  h5_append_double(hf, "log_likelihood", values[0]);
  h5_append_double(hf, "committed_log_likelihood", values[2]);
  h5_append_double(hf, "committed_steps", values[3]);
  h5_ensure_group(hf, "iteration/1");
  h5_append_rows(hf, "iteration/1/vector_points", values + 4, M, S);
}

void EnsembleKalmanOutput::write_to_file(const std::string &dir_name,
                                         const std::string &index)
{
  HighFive::File &hf = this->output_file(dir_name);
  std::string directory_name = dir_name + "_enk";

  for (size_t iteration = this->iteration_written_to_file+1;
       iteration < this->enk_iteration+1;
       ++iteration)
  {
    size_t distance_from_end = this->enk_iteration - iteration;

    if (this->all_ensembles.size() > distance_from_end)
    {
      size_t deque_index = this->all_ensembles.size()-1-distance_from_end;

      h5_append_double(hf, "log_likelihood", this->llhds[deque_index]);
      h5_append_double(hf, "time",           this->times[deque_index]);

      {
        arma::rowvec ol = this->all_ensembles[deque_index].get_output_lengths();
        std::vector<double> ol_vec(ol.begin(), ol.end());
        h5_append_row(hf, "output_lengths", ol_vec);
      }

      std::string iter_grp_path = "iteration/" + std::to_string(iteration+1);
      HighFive::Group iter_grp = h5_ensure_group(hf, iter_grp_path);

      h5_write_scalar_double(iter_grp, "incremental_log_likelihood",
                             this->all_ensembles[deque_index].log_normalising_constant_ratio);
      h5_write_scalar_double(iter_grp, "ess",
                             this->all_ensembles[deque_index].ess);
      {
        std::ostringstream oss;
        if (this->estimator->reciprocal_schedule_scale == 0.0)
          oss << this->all_ensembles[deque_index].schedule_parameters;
        else
          oss << this->estimator->reciprocal_schedule_scale *
                 pow(this->all_ensembles[deque_index].schedule_parameters, -0.5);
        h5_write_string(iter_grp, "schedule_parameters", oss.str());
      }

      // vector_points: collect all ensemble members into one matrix (C279: a
      // compact ensemble's rows are that matrix: its members hold only the
      // state variables, without a transform)
      if (this->all_ensembles[deque_index].compact)
      {
        const arma::mat &rows = this->all_ensembles[deque_index].packed_members;
        if ((rows.n_rows > 0) && (this->transform == NULL))
          h5_write_mat(iter_grp, "vector_points", rows);
        else if (rows.n_rows > 0)
        {
          // (C281, MFDS) each member through the inverse transform, as a
          // member object's get_matrix_of_vector_points
          const PackingInstructions &packing = this->estimator->packing_instructions;
          arma::mat points;
          for (arma::uword i = 0; i < rows.n_rows; ++i)
          {
            Parameters member;
            for (size_t j = 0; j < packing.states_names.size(); ++j)
              member[packing.states_names[j]] = arma::colvec(rows.row(i).subvec(packing.states_start_and_end[j].first,
                                                                                 packing.states_start_and_end[j].second).t());
            arma::rowvec point = this->transform->inverse_transform(member).get_rowvec(this->estimator->vector_variables);
            if (i == 0)
              points.set_size(rows.n_rows, point.n_elem);
            points.row(i) = point;
          }
          h5_write_mat(iter_grp, "vector_points", points);
        }
      }
      else
      {
        std::vector<arma::mat> mats;
        mats.reserve(this->all_ensembles[deque_index].members.size());
        size_t total_rows = 0;
        for (auto &m : this->all_ensembles[deque_index].members)
        {
          arma::mat row_mat = m->get_matrix_of_vector_points(
                                this->estimator->vector_variables, this->transform);
          total_rows += row_mat.n_rows;
          mats.push_back(std::move(row_mat));
        }
        if (total_rows > 0 && !mats.empty())
        {
          size_t ncols = mats[0].n_cols;
          arma::mat combined(total_rows, ncols);
          size_t row_offset = 0;
          for (auto &m : mats)
          {
            if (m.n_rows > 0)
            {
              combined.rows(row_offset, row_offset + m.n_rows - 1) = m;
              row_offset += m.n_rows;
            }
          }
          h5_write_mat(iter_grp, "vector_points", combined);
        }
      }

      std::string smc_iteration_directory = directory_name + "/iteration" + std::to_string(iteration+1);
      if (!directory_exists(smc_iteration_directory))
        make_directory(smc_iteration_directory);

      for (size_t i = 0; i < this->all_ensembles[deque_index].members.size(); ++i)
        this->all_ensembles[deque_index].members[i]->write_factors(smc_iteration_directory,
                                                                   std::to_string(i));

      for (size_t i = 0; i < this->all_ensembles[deque_index].members.size(); ++i)
        this->all_ensembles[deque_index].members[i]->write_ensemble_factors(smc_iteration_directory,
                                                                            std::to_string(i));

      this->close_ofstreams(deque_index);
    }
  }

  this->iteration_written_to_file = this->enk_iteration;
}

void EnsembleKalmanOutput::close_ofstreams()
{
  this->estimator->h5_file.reset();

  for (auto i = this->all_ensembles.begin();
       i != this->all_ensembles.end();
       ++i)
  {
    i->close_ofstreams();
  }
}

void EnsembleKalmanOutput::close_ofstreams(size_t deque_index)
{
  this->all_ensembles[deque_index].close_ofstreams();
}

// Adaptive summary (dev/plan.md 2.6a): only when smcfixed, where the adaptive
// part leaves log_likelihood as the smcfixed part set it.
int EnsembleKalmanOutput::adaptive_summary_size() const
{
  return this->estimator->smcfixed_flag ? 1 : -1;
}

void EnsembleKalmanOutput::adaptive_summary(double *values) const
{
  values[0] = this->log_likelihood;
}

double EnsembleKalmanOutput::smcadaptive_from_summary(const double *values,
                                     const Parameters &parameters) const
{
  return values[0];
}

}
