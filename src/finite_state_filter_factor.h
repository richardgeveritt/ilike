#ifndef FINITESTATEFILTERFACTOR_H
#define FINITESTATEFILTERFACTOR_H

#include <RcppArmadillo.h>
using namespace Rcpp;

#include <memory>
#include <string>
#include <map>
#include <vector>

#include "likelihood_factor.h"
#include "plate_likelihood_estimator.h"
#include "finite_state_recursions.h"

namespace ilike
{

class ParticleFilter;

// factor f = forward(inner) (FS1, dev/algorithms/state-space.md FS): the exact
// likelihood log p(y | theta) of a state-space model whose state takes the
// values 1..K, by the forward algorithm (ParticleFilter::finite_state_log_likelihood),
// summing over all K^T paths in O(T K^2). The exact analogue of kf(inner) for
// a finite state. The filter it holds is only the model: the inner file's
// blocks (the state's prior, the transition, the measurements and the time
// index), as ssm(inner, path = x) holds them; it is never run as a particle
// filter. Not named "HMM...": HMMFactors etc. are the general state-space
// structure.
class FiniteStateFilterFactor : public LikelihoodFactor
{
public:

  FiniteStateFilterFactor();
  // filter_in: owned; states_in: K, or 0 to take it from the transition's matrix
  FiniteStateFilterFactor(ParticleFilter* filter_in, size_t states_in);
  virtual ~FiniteStateFilterFactor();

  FiniteStateFilterFactor(const FiniteStateFilterFactor &another);
  void operator=(const FiniteStateFilterFactor &another);
  Factor* duplicate() const;
  LikelihoodFactor* likelihood_factor_duplicate() const;

  double likelihood_evaluate(const Parameters &input) const;
  // (FS4) the exact gradient by Fisher's identity
  arma::mat likelihood_evaluate_gradient(const std::string &variable, const Parameters &input) const;
  // (FS7) the exact second derivatives, by Louis' identity
  arma::mat evaluate_second_gradient(const std::string &variable1, const std::string &variable2, const Parameters &input) const;

  // (evaluating sets the filter's data and time variables)
  bool thread_safe() const { return false; }

  // (C3060) integrate z with enumeration: the sum over z's values, generated as
  // one function, and its gradients (see enumerated_functions in
  // ilike_language_lowering.cpp). The filter still draws and smooths z
  void set_sum(EvaluateLogLikelihoodPtr sum_in, PlateGradientsPtr gradients_in, PlateValueGradientsPtr value_gradients_in)
  {
    this->sum = sum_in;
    this->sum_gradients = gradients_in;
    this->sum_value_gradients = value_gradients_in;
  }
  bool evaluate_with_gradients(const std::vector<std::string> &variables, const Parameters &input,
                               double* value, std::vector<arma::mat> &gradients) const;

  const ParticleFilter* get_filter() const { return this->filter.get(); }

  // (FS2) forward(inner, path = x): x, a variable of the outer model named as
  // the inner state (one row per time), drawn by sample_path(x); the
  // likelihood does not read it
  void set_path_variable(const std::string &path_in) { this->path_variable = path_in; }
  const std::string& get_path_variable() const { return this->path_variable; }
  // the outer parameters without the path
  Parameters conditioned_on(const Parameters &input) const;
  // a path drawn exactly from p(x | y, theta) at input's parameters: each
  // state variable's values, one row per time ((FS11) several variables:
  // path = [x, v], joined by commas)
  std::map<std::string, arma::mat> draw_path(RandomNumberGenerator &rng, const Parameters &input) const;
  std::vector<std::string> path_variables() const;
  // (FS3) forward_backward() at input's parameters
  void smooth(const Parameters &input, bool pairwise, FiniteStateSmoothing &out) const;
  // (FS10) SMC^2: the caller's sequence = data(…) takes in the observations
  // one at a time; the value is then the forward algorithm's over the
  // observations taken in (and a share of the next, with anneal = true)
  void set_follows_caller(const std::string &fraction_variable, bool anneal)
  {
    this->followed_variable = fraction_variable;
    this->followed_anneal = anneal;
  }
  size_t observations() const;
  // (as LikelihoodFactor) a chain started without the path draws one
  bool has_missing(const Parameters &parameters) const;
  double draw_missing(RandomNumberGenerator &rng, Parameters &parameters, bool weighted) const;

protected:

  void specific_set_data();
  void make_copy(const FiniteStateFilterFactor &another);
  void caller_point(const Parameters &input, size_t &k, double &r) const;

  mutable std::unique_ptr<ParticleFilter> filter;
  size_t states = 0;
  std::string path_variable; // (FS2: empty when no path is kept)
  std::string followed_variable; // (FS10: empty unless SMC^2 follows)
  bool followed_anneal = false;
  EvaluateLogLikelihoodPtr sum = NULL; // (C3060)
  PlateGradientsPtr sum_gradients = NULL;
  PlateValueGradientsPtr sum_value_gradients = NULL;

};

}

#endif
