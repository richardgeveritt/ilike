#ifndef PRECONDITIONADAPTOR_H
#define PRECONDITIONADAPTOR_H

#include <RcppArmadillo.h>
using namespace Rcpp;

#include <map>
#include <string>
#include "mcmc_adaptor.h"
#include "distributions.h"

namespace ilike
{

// (P, dev/algorithms/optimisation.md) adapt = precondition(until =
// iterations(n), source = gradients | draws) on langevin (SGLD under
// unadjusted(…), MALA under metropolis_hastings(…)) and adaptive_langevin:
// a diagonal mass learnt over the second half of the warm-up and then fixed.
//   gradients (default): M_i = Var(x_i)/(-Cov(x_i, g_i)) over the warm-up's
//     points x and gradients g: the inverse of the slope of the gradient on the
//     position. By Stein's identity Cov_pi(x_i, g_i) = -1, so at stationarity
//     this is the draws' variance; away from it, it is the local curvature
//     (sigma_i^2 for a Gaussian however little the chain has moved), where
//     1/mean g_i^2, the Fisher information's diagonal, is right only at
//     stationarity and far too large while a coordinate has barely moved
//     (measured: a diverging chain). Minibatch noise is in the regression's
//     response, so adds no bias. Where -Cov <= 0 (no curvature seen), the
//     draws' variance; where the warm-up did not move the coordinate (its
//     variance below 1e-12 of its mass), the mass it had (the owner's guard). g is the gradient estimate the move uses (minibatch or
//     control variate), drawn from a generator of the adaptor's own (one more
//     estimate per warm-up iteration; the chain's random numbers untouched)
//   draws: diag of the warm-up's variances (Stan's diagonal metric)
// The mass is the kernel's proposal covariance (its scale, the step, is
// kept). Fixed afterwards, so the chain's target is unchanged.
class PreconditionAdaptor : public MCMCAdaptor
{
public:
  PreconditionAdaptor(bool from_gradients_in, double epsilon_in, bool dense_in = false);
  virtual ~PreconditionAdaptor();
  PreconditionAdaptor(const PreconditionAdaptor &another);
  MCMCAdaptor* duplicate() const;
  void adapt(const AdaptationStep &step);
  void append_state(std::vector<std::string> *names, std::vector<double> *values, bool final, const std::string &prefix) const;
  bool needs_acceptance() const { return false; }
  std::string state_label() const { return "precondition"; }
protected:
  bool from_gradients = true;
  double epsilon = 1e-12;
  size_t seen = 0;
  size_t counted = 0;
  std::map<std::string, arma::colvec> first, second; // sums of x and x^2
  std::map<std::string, arma::colvec> gradient_sum, cross; // sums of g and x g
  std::map<std::string, arma::colvec> mass; // the diagonal set, once the warm-up ends
  // (L2, dense = true) the matrix form, M = (-Cov(x, g))^-1 Var(x) symmetrised,
  // Cov(x, g) = E[(x - xbar)(g - gbar)']
  // (Stein's identity: Sigma for a Gaussian however little the chain moved),
  // or Var(x) from the draws; the diagonal estimate where it is not
  // positive definite. Sums of x x' and x g' (d^2 memory)
  bool dense = false;
  std::map<std::string, arma::mat> outer, cross_outer;
  std::map<std::string, arma::mat> dense_mass;
  RandomNumberGenerator rng;
};

}

#endif
