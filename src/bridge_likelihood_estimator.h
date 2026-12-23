#ifndef BRIDGELIKELIHOODESTIMATOR_H
#define BRIDGELIKELIHOODESTIMATOR_H

#include <RcppArmadillo.h>
using namespace Rcpp;

#include <memory>
#include <string>
#include "likelihood_estimator.h"

namespace ilike
{

class BridgeLikelihoodEstimatorOutput;

// (L11, dev/algorithms/unnormalised.md) a factor on the geometric bridge of
// an annealed move: with s the path variable, the factor's log value
//   (1 - s) log f(theta, x) + s log f(theta', x),
// theta the path's start (the parameters as given) and theta' its end (each
// moved parameter v's end value given beside it as v + end_suffix(), by the
// sequencer in bridge mode). Every move only evaluates factors, so any
// kernel move (in-place element moves and gradient-based ones included) is
// invariant for the bridge's intermediate target
// pi(theta, x)^(1 - s) pi(theta', x)^s with no change to it. The factor's
// value at both ends is exact here: an estimated factor is refused.
class BridgeLikelihoodEstimator : public LikelihoodEstimator
{
public:

  BridgeLikelihoodEstimator();
  // estimator_in: taken
  BridgeLikelihoodEstimator(RandomNumberGenerator* rng_in, size_t* seed_in, Data* data_in,
                            LikelihoodEstimator* estimator_in, const std::string &path_variable_in);
  virtual ~BridgeLikelihoodEstimator();
  BridgeLikelihoodEstimator(const BridgeLikelihoodEstimator &another);
  void operator=(const BridgeLikelihoodEstimator &another);
  LikelihoodEstimator* duplicate() const;

  int terms_read_one_element(const std::string &variable) const { return (this->estimator != NULL) ? this->estimator->terms_read_one_element(variable) : -1; }
  bool gives_gradient() const { return (this->estimator == NULL) || this->estimator->gives_gradient(); } // (C2990)
  bool gradient_available(const std::string &variable) const { return (this->estimator != NULL) && this->estimator->gradient_available(variable); }

  LikelihoodEstimatorOutput* initialise();
  LikelihoodEstimatorOutput* initialise(const Parameters &parameters);
  void setup();
  void setup(const Parameters &parameters);
  void redirect_random_numbers(RandomNumberGenerator* rng_in, size_t* seed_in);

  static const std::string& end_suffix();
  // the path variable s, and the parameters at the path's end
  double path_value(const Parameters &parameters) const;
  static Parameters at_end(const Parameters &parameters);

protected:

  friend BridgeLikelihoodEstimatorOutput;
  void specific_change_data(Data* new_data);
  void make_copy(const BridgeLikelihoodEstimator &another);

  std::unique_ptr<LikelihoodEstimator> estimator;
  std::string path_variable;
};

}

#endif
