#ifndef HMCGRADIENTCACHE_H
#define HMCGRADIENTCACHE_H

#include <RcppArmadillo.h>
#include "hooks.h"
using namespace Rcpp;

#include "gradient_estimator_output.h"

namespace ilike
{

// (C496) hmc's gradient at the end of the trajectory that made a particle,
// kept in that particle's proposal store, so the next trajectory from it does
// not compute the gradient at its starting point again. The store is new for
// every new particle, and forget_gradients clears it when the SMC's target
// changes (C323) or a transform's version changes (R2a). The gradient is used
// only when the next trajectory starts at exactly the point stored here
// (bit for bit), so a particle whose block changed in any other way computes
// it again.
class HMCGradientCache : public GradientEstimatorOutput
{
public:
  HMCGradientCache() {}
  virtual ~HMCGradientCache() {}
  HMCGradientCache(const HMCGradientCache &another)
  : GradientEstimatorOutput(another), x(another.x), gradient(another.gradient), valid(another.valid) {}
  GradientEstimatorOutput* duplicate() const { return new HMCGradientCache(*this); }
  arma::mat get_gradient_of_log(const std::string &variable, const Index* index, const Particle &particle)
  {
    ilike::stop("HMCGradientCache: holds the gradient of hmc's block only.");
  }
  arma::mat subsample_get_gradient_of_log(const std::string &variable, const Index* index, const Particle &particle)
  {
    ilike::stop("HMCGradientCache: holds the gradient of hmc's block only.");
  }
  void simulate_auxiliary_variables() {}
  void forget_gradients() { this->valid = false; this->x.reset(); this->gradient.reset(); }
  // whether the gradient at x_in is stored
  bool holds(const arma::colvec &x_in) const
  {
    return this->valid && (this->x.n_elem == x_in.n_elem) && arma::all(this->x == x_in);
  }
  // the block's value (on the kernel's scale) and the gradient there
  arma::colvec x;
  arma::colvec gradient;
  bool valid = false;
};

}

#endif
