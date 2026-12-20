#include "kalman_filter_output.h"
#include "utils.h"
#include "kalman_filter.h"
#include "filesystem.h"
#include "ilike_hdf5_utils.h"
#include <sstream>

namespace ilike
{
KalmanFilterOutput::KalmanFilterOutput()
:LikelihoodEstimatorOutput()
{
  this->log_likelihood_smcfixed_part = 0.0;
  this->subsample_log_likelihood_smcfixed_part = 0.0;
  
  this->kf_iteration = 0;
  this->iteration_written_to_file = -1;
  
  this->start_time = std::chrono::high_resolution_clock::now();
}

KalmanFilterOutput::KalmanFilterOutput(KalmanFilter* estimator_in,
                                       size_t lag_in,
                                       const std::string &results_name_in)
:LikelihoodEstimatorOutput()
{
  this->estimator = estimator_in;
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
  this->results_name = results_name_in;
  this->kf_iteration = 0;
  this->iteration_written_to_file = -1;
  this->start_time = std::chrono::high_resolution_clock::now();
}

KalmanFilterOutput::~KalmanFilterOutput()
{
  
}

//Copy constructor for the KalmanFilterOutput class.
KalmanFilterOutput::KalmanFilterOutput(const KalmanFilterOutput &another)
:LikelihoodEstimatorOutput(another)
{
  this->make_copy(another);
}

void KalmanFilterOutput::operator=(const KalmanFilterOutput &another)
{
  if(this == &another){ //if a==a
    return;
  }
  
  LikelihoodEstimatorOutput::operator=(another);
  this->make_copy(another);
}

LikelihoodEstimatorOutput* KalmanFilterOutput::duplicate() const
{
  return( new KalmanFilterOutput(*this));
}

void KalmanFilterOutput::make_copy(const KalmanFilterOutput &another)
{
  this->estimator = another.estimator;
  this->log_likelihood_smcfixed_part = another.log_likelihood_smcfixed_part;
  this->subsample_log_likelihood_smcfixed_part = another.log_likelihood_smcfixed_part;
  this->posterior_means = another.posterior_means;
  this->posterior_covariances = another.posterior_covariances;
  this->predicted_means = another.predicted_means;
  this->predicted_covariances = another.predicted_covariances;
  this->current_predicted_mean = another.current_predicted_mean;
  this->current_predicted_covariance = another.current_predicted_covariance;
  this->current_posterior_mean = another.current_posterior_mean;
  this->current_posterior_covariance = another.current_posterior_covariance;
  this->log_normalising_constant_ratios = another.log_normalising_constant_ratios;
  this->schedule_parameters = another.schedule_parameters;
  this->lag = another.lag;
  this->output_lag = another.output_lag;
  
  this->times = another.times;
  this->llhds = another.llhds;
  this->kf_iteration = another.kf_iteration;
  this->iteration_written_to_file = another.iteration_written_to_file;
  this->results_name = another.results_name;
  this->start_time = another.start_time;
  this->followed_steps = another.followed_steps;
  this->committed_log_likelihood = another.committed_log_likelihood;
  this->caught_up = another.caught_up;
  
}

// (C270) belong to the main filter after a parallel chunk group
bool KalmanFilterOutput::repoint_estimator(LikelihoodEstimator* estimator_in)
{
  KalmanFilter* filter = dynamic_cast<KalmanFilter*>(estimator_in);
  if (filter == NULL)
    return false;
  this->estimator = filter;
  return true;
}

// (dev/plan.md 3.21 (c2''')) the caller's move stage
void KalmanFilterOutput::advance_at_caller_target(const Parameters &parameters)
{
  this->estimator->advance_at_caller_target_kf(this, parameters);
}

void KalmanFilterOutput::set_time()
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

void KalmanFilterOutput::set_llhd(double llhd_in)
{
  size_t num_to_pop_front = std::max<int>(0,this->llhds.size()-this->lag+1);
  for (size_t i=0; i<num_to_pop_front; ++i)
  {
    this->llhds.pop_front();
  }
  this->llhds.push_back(llhd_in);
}

void KalmanFilterOutput::simulate()
{
  // Deterministic, so nothing happens here.
}

void KalmanFilterOutput::simulate(const Parameters &parameters)
{
  // Deterministic, so nothing happens here.
}

void KalmanFilterOutput::evaluate_smcfixed_part(const Parameters &conditioned_on_parameters)
{
  if (this->estimator->smcfixed_flag)
  {
    this->estimator->evaluate(this, conditioned_on_parameters);
    this->log_likelihood_smcfixed_part = this->log_likelihood;
  }
}

void KalmanFilterOutput::evaluate_smcadaptive_part_given_smcfixed(const Parameters &conditioned_on_parameters)
{
  if (!this->estimator->smcfixed_flag)
  {
    this->estimator->evaluate(this, conditioned_on_parameters);
  }
  else
  {
    this->log_likelihood = this->log_likelihood_smcfixed_part;
  }
  
}

void KalmanFilterOutput::subsample_simulate(const Parameters &parameters)
{
  // Deterministic, so nothing happens here.
}

void KalmanFilterOutput::subsample_evaluate_smcfixed_part(const Parameters &conditioned_on_parameters)
{
  if (this->estimator->smcfixed_flag)
  {
    this->estimator->subsample_evaluate(this,conditioned_on_parameters);
    this->subsample_log_likelihood_smcfixed_part = this->subsample_log_likelihood;
  }
}

void KalmanFilterOutput::subsample_evaluate_smcadaptive_part_given_smcfixed(const Parameters &conditioned_on_parameters)
{
  if (!this->estimator->smcfixed_flag)
  {
    this->estimator->subsample_evaluate(this, conditioned_on_parameters);
  }
  else
  {
    this->subsample_log_likelihood = this->subsample_log_likelihood_smcfixed_part;
  }
  
}

void KalmanFilterOutput::set_current_predicted_statistics(const arma::colvec &latest_mean,
                                                          const arma::mat &latest_covariance)
{
  this->current_predicted_mean = latest_mean;
  this->current_predicted_covariance = latest_covariance;
}

void KalmanFilterOutput::set_current_posterior_statistics(const arma::colvec &latest_mean,
                                                          const arma::mat &latest_covariance)
{
  this->current_posterior_mean = latest_mean;
  this->current_posterior_covariance = latest_covariance;
}

// (C274) push a copy of value, keeping at most lag entries: the oldest
// entries are dropped (C271), and the memory of the last one dropped holds the
// new copy (the same size: no allocation at each step)
template<class T>
static void push_keeping_lag(std::deque<T> &entries, const T &value, size_t lag)
{
  size_t keep = (lag > 0) ? lag - 1 : 0;
  if (entries.size() > keep)
  {
    while (entries.size() > keep + 1)
      entries.pop_front();
    T reused = std::move(entries.front());
    entries.pop_front();
    reused = value;
    entries.push_back(std::move(reused));
  }
  else
  {
    entries.push_back(value);
  }
}

void KalmanFilterOutput::add_predicted_statistics()
{
  push_keeping_lag(this->predicted_means, this->current_predicted_mean, this->lag);
  push_keeping_lag(this->predicted_covariances, this->current_predicted_covariance, this->lag);
}

void KalmanFilterOutput::add_posterior_statistics()
{
  push_keeping_lag(this->posterior_means, this->current_posterior_mean, this->lag);
  push_keeping_lag(this->posterior_covariances, this->current_posterior_covariance, this->lag);
}

void KalmanFilterOutput::add_schedule_parameters(const Parameters &current_schedule_parameters)
{
  size_t num_to_pop_front = std::max<int>(0,this->schedule_parameters.size()-this->lag+1);
  for (size_t i=0; i<num_to_pop_front; ++i)
  {
    this->schedule_parameters.pop_front(); // (C271: the oldest, as for times and llhds)
  }
  this->schedule_parameters.push_back(current_schedule_parameters);
}

void KalmanFilterOutput::add_log_normalising_constant_ratio(double log_normalising_constant_ratio)
{
  size_t num_to_pop_front = std::max<int>(0,this->log_normalising_constant_ratios.size()-this->lag+1);
  for (size_t i=0; i<num_to_pop_front; ++i)
  {
    this->log_normalising_constant_ratios.pop_front(); // (C271: the oldest, as for times and llhds)
  }
  this->log_normalising_constant_ratios.push_back(log_normalising_constant_ratio);
}

void KalmanFilterOutput::set_current_predicted_to_be_current_posterior()
{
  this->current_predicted_mean = this->current_posterior_mean;
  this->current_predicted_covariance = this->current_posterior_covariance;
}

void KalmanFilterOutput::set_current_posterior_to_be_current_predicted()
{
  this->current_posterior_mean = this->current_predicted_mean;
  this->current_posterior_covariance = this->current_predicted_covariance;
}

void KalmanFilterOutput::increment_kf_iteration()
{
  this->kf_iteration = this->kf_iteration + 1;
}

LikelihoodEstimator* KalmanFilterOutput::get_likelihood_estimator() const
{
  return this->estimator;
}

arma::colvec KalmanFilterOutput::predicted_mean_back() const
{
  return this->predicted_means.back();
}

arma::colvec KalmanFilterOutput::posterior_mean_back() const
{
  return this->posterior_means.back();
}

arma::mat KalmanFilterOutput::predicted_covariance_back() const
{
  return this->predicted_covariances.back();
}

arma::mat KalmanFilterOutput::posterior_covariance_back() const
{
  return this->posterior_covariances.back();
}

size_t KalmanFilterOutput::predicted_size() const
{
  return this->predicted_means.size();
}

arma::mat KalmanFilterOutput::get_gradient_of_log(const std::string &variable,
                                                  const Parameters &x)
{
  Rcpp::stop("KalmanFilterOutput::get_gradient_of_log - not yet implemented.");
}

arma::mat KalmanFilterOutput::subsample_get_gradient_of_log(const std::string &variable,
                                                            const Parameters &x)
{
  Rcpp::stop("KalmanFilterOutput::subsample_get_gradient_of_log - not yet implemented.");
}

void KalmanFilterOutput::print(std::ostream &os) const
{
  
}

void KalmanFilterOutput::forget_you_were_already_written_to_file()
{
  this->iteration_written_to_file = -1;
}

void KalmanFilterOutput::terminate()
{
  while (this->posterior_means.size()>this->output_lag)
  {
    this->posterior_means.pop_back();
  }
  
  while (this->posterior_covariances.size()>this->output_lag)
  {
    this->posterior_covariances.pop_back();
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

// the output file (made with its attributes the first time)
HighFive::File& KalmanFilterOutput::output_file(const std::string &dir_name)
{
  KalmanFilter* estimator = this->estimator;
  std::string directory_name = dir_name + "_kf";

  if (!directory_exists(directory_name))
    make_directory(directory_name);

  if (!estimator->h5_file)
  {
    estimator->h5_file_path = directory_name + "/output.h5";
    estimator->h5_file = h5_open_or_create(estimator->h5_file_path);

    auto root = estimator->h5_file->getGroup("/");
    // (ST1) a stacked state: each of its variables, with its size
    if (!estimator->output_names.empty())
    {
      h5_set_str_attr(root, "variable_names", estimator->output_names);
      h5_set_sizet_attr(root, "variable_sizes", estimator->output_sizes);
    }
    else
    {
      h5_set_str_attr(root, "variable_names",
                      std::vector<std::string>{estimator->state_name});
      std::vector<size_t> vsizes{estimator->state_dimension};
      h5_set_sizet_attr(root, "variable_sizes", vsizes);
    }
  }
  return *estimator->h5_file;
}

// (C264) with nothing stored, write_to_file makes the file and writes no
// iteration: the same here
size_t KalmanFilterOutput::compact_size() const
{
  if (this->output_lag != 0)
    return 0;
  const size_t d = this->estimator->follows_data() ? this->estimator->state_size() : 0;
  return (d == 0) ? 1 : 4 + d + d*d;
}

void KalmanFilterOutput::compact_values(double *values) const
{
  const size_t size = this->compact_size();
  if (size == 0)
    return;
  values[0] = this->log_likelihood;
  if (size == 1)
    return;
  std::fill(values + 1, values + size, 0.0);
  const size_t d = this->estimator->state_size();
  if (!this->caught_up || (this->current_posterior_mean.n_elem != d) || (this->current_posterior_covariance.n_elem != d*d))
    return;
  values[1] = 1.0;
  values[2] = this->committed_log_likelihood;
  values[3] = double(this->followed_steps);
  std::copy(this->current_posterior_mean.begin(), this->current_posterior_mean.end(), values + 4);
  std::copy(this->current_posterior_covariance.begin(), this->current_posterior_covariance.end(), values + 4 + d);
}

// (C264) with nothing stored, write_to_file makes the file and writes no
// iteration: the same here. (smc2.md CF) A following filter's record also
// writes its state (as one row, the mean then the covariance by columns) once
// it has taken in all but at most one of its observations: a continuation
// reads the stored run's last target only
void KalmanFilterOutput::write_compact_values(const std::string &dir_name,
                                              const std::string &index,
                                              const double *values)
{
  HighFive::File &hf = this->output_file(dir_name);
  const size_t size = this->compact_size();
  if ((size <= 1) || (values[1] == 0.0) || (values[3] + 1.0 < double(this->estimator->observations())))
    return;
  const size_t d = this->estimator->state_size();
  auto root = hf.getGroup("/");
  if (!root.hasAttribute("packed_state_size"))
    h5_set_sizet_attr(root, "packed_state_size", {d});
  h5_append_double(hf, "log_likelihood", values[0]);
  h5_append_double(hf, "committed_log_likelihood", values[2]);
  h5_append_double(hf, "committed_steps", values[3]);
  h5_append_rows(hf, "posterior", values + 4, 1, d + d*d);
}

void KalmanFilterOutput::write_to_file(const std::string &dir_name,
                                       const std::string &index)
{
  HighFive::File &hf = this->output_file(dir_name);

  for (size_t iteration = this->iteration_written_to_file+1;
       iteration < this->kf_iteration+1;
       ++iteration)
  {
    size_t distance_from_end = this->kf_iteration - iteration;

    if (this->posterior_means.size() > distance_from_end)
    {
      size_t deque_index = this->posterior_means.size()-1-distance_from_end;

      h5_append_double(hf, "log_likelihood", this->llhds[deque_index]);
      h5_append_double(hf, "time",           this->times[deque_index]);
      h5_append_double(hf, "output_lengths", 1.0);

      std::string iter_grp_path = "iteration/" + std::to_string(iteration+1);
      HighFive::Group iter_grp = h5_ensure_group(hf, iter_grp_path);

      h5_write_scalar_double(iter_grp, "incremental_log_likelihood",
                             this->log_normalising_constant_ratios[deque_index]);
      {
        std::ostringstream oss;
        oss << this->schedule_parameters[deque_index];
        h5_write_string(iter_grp, "schedule_parameters", oss.str());
      }
      h5_write_vec(iter_grp, "posterior_means",
                   this->posterior_means[deque_index]);
      h5_write_mat(iter_grp, "posterior_covariances",
                   this->posterior_covariances[deque_index]);
      h5_write_vec(iter_grp, "predicted_means",
                   this->predicted_means[deque_index]);
      h5_write_mat(iter_grp, "predicted_covariances",
                   this->predicted_covariances[deque_index]);
    }
  }

  this->iteration_written_to_file = this->kf_iteration;
}

void KalmanFilterOutput::close_ofstreams()
{
  this->estimator->h5_file.reset();
}

// Adaptive summary (dev/plan.md 2.6a): only when smcfixed (the cached value).
int KalmanFilterOutput::adaptive_summary_size() const
{
  return this->estimator->smcfixed_flag ? 1 : -1;
}

void KalmanFilterOutput::adaptive_summary(double *values) const
{
  values[0] = this->log_likelihood_smcfixed_part;
}

double KalmanFilterOutput::smcadaptive_from_summary(const double *values,
                                                    const Parameters &parameters) const
{
  return values[0];
}

}
