#ifndef HMMFACTORS_H
#define HMMFACTORS_H

#include <set>
#include <RcppArmadillo.h>
#include <memory>
using namespace Rcpp;

#include <vector>
#include "factors.h"
#include "parameters.h"
#include "data_transform.h"

namespace ilike
{

class ProposalKernel;
class HMMFactorVariables;
class LikelihoodEstimator;
class FactorVariables;
class Particle;

class HMMFactors : public Factors
{
  
public:
  
  HMMFactors();
  HMMFactors(ProposalKernel* transition_kernel_in,
             const std::vector<LikelihoodEstimator*> &likelihood_estimators_in);
  
  virtual ~HMMFactors();
  
  HMMFactors(const HMMFactors &another);
  
  void operator=(const HMMFactors &another);
  Factors* duplicate() const;
  
  void set_data(const Index* index, size_t last_index);
  Data rows_at(const Data &all_data, const arma::uvec &indices, size_t last_index) const;

  // (C401) the data read by the time's row, when the model names them
  // (Route B); otherwise the rule by the number of rows (rows_of_series)
  void set_series(const std::vector<std::string> &series_in) { this->series = std::set<std::string>(series_in.begin(), series_in.end()); this->series_given = true; }
  // (WH stage 2, state-space.md Q13) data passed whole at every time, whatever
  // their number of rows: a local Whittle measurement reads the whole signal
  // and its own time's row of the spectral estimate it makes from it
  void set_whole(const std::vector<std::string> &whole_in) { this->whole = std::set<std::string>(whole_in.begin(), whole_in.end()); }
  // (WH6, engine item 14) data derived by a recursion over time (a local
  // Whittle measurement's recursive spectral estimate), added to each
  // time's data under the transform's name; takes ownership
  void add_transform(DataTransform* transform) { this->transforms.emplace_back(transform); }

  // (C406, dev/algorithms/conditional-smc.md (3) item 4) measurements reading
  // the previous state, g_t(y_t | x_t, x_{t-1}): these factors are evaluated
  // with the state variables of the particle's ancestor added under the
  // names ilike_previous_<v>; with no previous state (the first time) their
  // term is zero. (FS19) prefix: the names' prefix (previous_ for the
  // measurements of inner files, density(…, previous = [x]))
  void set_lagged(const std::vector<size_t> &factors_in, const std::vector<std::string> &states_in,
                  const std::string &prefix = "ilike_previous_")
  { this->lagged_factors = std::set<size_t>(factors_in.begin(), factors_in.end()); this->lagged_states = states_in; this->lagged_prefix = prefix; }
  bool is_lagged(size_t factor) const { return this->lagged_factors.count(factor) > 0; }
  bool has_lagged() const { return !this->lagged_factors.empty(); }
  const std::set<size_t>& get_lagged_factors() const { return this->lagged_factors; }
  Parameters with_previous(const Parameters &current, const Parameters &previous) const;
  
  FactorVariables* simulate_factor_variables(const Parameters &simulated_parameters) const;
  FactorVariables* subsample_simulate_factor_variables(const Parameters &simulated_parameters) const;
  
  double log_maximum(const Index* index, const Parameters &parameters) const;
  void setup();
  void setup(const Parameters &conditioned_on_parameters);
  
  Data* get_current_data();
  // (TW1, dev/algorithms/state-space.md) the data the factors would see at
  // time `index` (a look-ahead reads the next time's), sliced as set_data does
  Data data_at(size_t index, size_t last_index) const;
  // (CS2) the transition model (NULL if none)
  const ProposalKernel* get_transition_kernel() const { return this->transition_kernel.get(); }
  // (C375) its data-model and prior estimators
  const LikelihoodEstimator* get_likelihood_estimator(size_t i) const { return this->likelihood_estimators[i].get(); }
  
  //std::shared_ptr<Data> get
  
protected:
  
  void specific_change_data(Data* new_data);
  
  friend HMMFactorVariables;
public:
  // G5 (dev/plan.md 2.6b): the data-model estimators; the transition kernel
  // is only read
  void set_outputs_written(bool written);
  bool supports_parallel_chunks() const;
  bool supports_parallel_copies() const;
  void redirect_random_numbers(RandomNumberGenerator* rng_in,
                               size_t* seed_in);
protected:
  // stored here
  std::unique_ptr<ProposalKernel> transition_kernel;
  
  // A flag to determine if the terms are deemed to be "smcfixed" (will not be reevaluated when finding the next target in adaptive SMC).
  bool smcfixed_flag;
  
  // stored here
  //std::vector<Data> data_time_slices;
  
  // pointers to llhd estimators
  // stored here
  // owned (dev/plan.md 3.5, CH3)
  std::vector<std::unique_ptr<LikelihoodEstimator>> likelihood_estimators;
  
  // stored here
  // data temporarily used in a likelihood estimator
  std::vector< std::shared_ptr<Data> > likelihood_estimator_temp_data;

  std::set<std::string> series;
  bool series_given = false;
  std::set<std::string> whole;
  std::vector<std::unique_ptr<DataTransform>> transforms; // (WH6)
  std::set<size_t> lagged_factors;        // (C406)
  std::vector<std::string> lagged_states; // (C406)
  std::string lagged_prefix = "ilike_previous_"; // (FS19)
  
  void make_copy(const HMMFactors &another);
  
};
}

#endif
