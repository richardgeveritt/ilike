#ifndef FITTEDSURROGATEESTIMATOR_H
#define FITTEDSURROGATEESTIMATOR_H

#include <RcppArmadillo.h>
using namespace Rcpp;

#include <memory>
#include <string>
#include <vector>
#include "likelihood_estimator.h"

namespace ilike
{
class FittedSurrogateEstimatorOutput;

// (DA5, dev/algorithms/mcmc-kernels.md DA-5a) surrogate s = fitted(lik,
// variables = [...]): a quadratic in the variables (flattened), its
// coefficients fitted by the sampler (least squares on the population's
// values of the factor lik, refit), shared by every copy. 0 until fitted.
class FittedSurrogateEstimator : public LikelihoodEstimator
{
public:
  FittedSurrogateEstimator();
  FittedSurrogateEstimator(RandomNumberGenerator* rng_in, size_t* seed_in, Data* data_in,
                           size_t target_factor_in, const std::vector<std::string> &variables_in);
  virtual ~FittedSurrogateEstimator();
  FittedSurrogateEstimator(const FittedSurrogateEstimator &another);
  void operator=(const FittedSurrogateEstimator &another);
  LikelihoodEstimator* duplicate() const;
  LikelihoodEstimatorOutput* initialise();
  LikelihoodEstimatorOutput* initialise(const Parameters &parameters);
  void setup() {}
  void setup(const Parameters &parameters) {}

  size_t get_target_factor() const { return this->target_factor; }
  // the quadratic's features at these parameters: 1, x, and x_i x_j (i <= j)
  arma::colvec features(const Parameters &parameters) const;
  double value(const Parameters &parameters) const;
  // its gradient in one of the variables (that variable's shape)
  arma::mat gradient(const std::string &variable, const Parameters &parameters) const;
  // least squares with a small ridge term on rows of features against y;
  // false (the fit kept) with too few rows
  bool refit(const arma::mat &feature_rows, const arma::colvec &y);
  bool fitted() const { return (this->coefficients != NULL) && (this->coefficients->n_elem > 0); }

protected:
  void specific_change_data(Data* new_data) {}
  void make_copy(const FittedSurrogateEstimator &another);
  size_t target_factor = 0;
  std::vector<std::string> variables;
  std::shared_ptr<arma::colvec> coefficients;
};
}

#endif
