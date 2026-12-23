#ifndef HOPPROPOSALKERNEL_H
#define HOPPROPOSALKERNEL_H

#include <RcppArmadillo.h>
using namespace Rcpp;

#include "langevin_proposal_kernel.h"
#include "local_metric.h"

namespace ilike
{

// Hop (Ludkin & Sherlock, Hug and Hop, arXiv:1907.13570, Section 2.4 and
// Appendices A and D; dev/algorithms/mcmc-kernels.md V1, C499): a Gaussian
// proposal centred at the current point, which jumps between contours of the
// target. With Sigma = L L' the `cov` argument (global preconditioning; the
// covariance-scale matrix, as langevin's) and the whitened gradient
// gt = L' g, g the gradient of the move's log density at x,
//   y = x + L (mu z + (lambda - mu) u u' z)/s,  z ~ N(0, I),
// u = gt/|gt| and s = max(1, |gt|): scale lambda/s along the gradient and
// mu/s across it, smaller where the gradient is steep (the paper's robust
// form, 1 v |g|^2). mu^2 = lambda kappa (the paper's parameterisation; kappa
// sets the acceptance rate, Theorem 2). (C500) lambda is the proposal's scale,
// lambda^2 = the GaussianProposalInfo's scale, as hmc keeps eps^2, so the
// scale and scaled_am adaptors tune it with kappa fixed, and esjd(scale) in
// SMC multiplies it per particle; mu follows lambda. The proposal's density is Gaussian
// with covariance L B L'/s^2, B = mu^2 I + (lambda^2 - mu^2) u u', so it is
// an ordinary Metropolis-Hastings proposal; the gradient at both points comes
// from langevin's per-particle store. Where gt = 0, B = mu^2 I. Sigma is the
// GaussianProposalInfo's covariance (1 x 1: c I), so am and rb_am adapt it.
class HopProposalKernel : public LangevinProposalKernel
{
public:
  std::string kernel_name() const { return "hop"; } // (C2990) in messages

  // (C1768) hop on the active entries alone, with the active block of Sigma
  // (by exact class; not with metric = hessian)
  bool set_active_indicator(const std::string &variable, const std::string &indicator, size_t dimension);


  HopProposalKernel();
  virtual ~HopProposalKernel();
  HopProposalKernel(const std::string &variable_in, const arma::mat &covariance_in,
                    double lambda_in, double kappa_in,
                    GradientEstimator* gradient_estimator_in);
  HopProposalKernel(const HopProposalKernel &another);
  void operator=(const HopProposalKernel &another);
  Kernel* duplicate() const;
  ProposalKernel* proposal_kernel_duplicate() const;
  double get_kappa() const { return this->kappa; }
  // (C500) the default target acceptance of the adaptors that tune lambda:
  // 0.4 times the plateau 2 Phi(-kappa/2) of Theorem 2 (the paper's Cauchit
  // study: the best lambda, for every kappa, where the rate is a third to a
  // half of the plateau)
  double default_target_acceptance() const;
  // (C504, hop(…, metric = hessian, epsilon = e)) HopHess: Sigma(x) from the
  // Hessian at the current point (LocalMetric) in place of cov, A = V diag(m^-1/2)
  // its square root; the reverse density uses Sigma(y) at the proposed point
  void set_hessian_metric(double epsilon_in) { this->hessian_metric = true; this->metric_epsilon = epsilon_in; }
  bool uses_local_metric() const { return this->hessian_metric; }
  // (unbiased-mcmc.md UM-31, UM-35) the proposal N(x, R B R'/s^2) at a point,
  // R = L (cov) or the Hessian metric's root, for unbiased MCMC (in place of
  // Langevin's, whose drift is not hop's); with a model indicator, of the
  // whole vector, zero outside the active block. Its covariance
  // depends on the point, so its natural coupling is the maximal one (from
  // its density), and gcrn (each chain's own square root) is available;
  // gcrefl, a reflection in one metric, is not
  bool gaussian_moments(const Particle &from, std::vector<std::string> &variables,
                        arma::colvec &mean_out, arma::mat &covariance_out) const;
  CouplingKind natural_coupling() const { return this->plain_for_coupling() ? CouplingKind::maximal : CouplingKind::none; }
  bool couples_by_gradient() const { return this->plain_for_coupling(); }
  // (UM-35) with a model indicator hop draws on the active block alone
  bool draws_on_active_block() const { return this->has_active_indicator(); }
private:
  // ((UM-35) with the Hessian metric and with a model indicator too)
  bool plain_for_coupling() const { return typeid(*this) == typeid(HopProposalKernel); }
public:

protected:

  double specific_evaluate_kernel(const Particle &proposed_particle,
                                  const Particle &old_particle) const;
  double specific_subsample_evaluate_kernel(const Particle &proposed_particle,
                                            const Particle &old_particle) const;
  Parameters simulate(RandomNumberGenerator &rng,
                      const Particle &particle) const;
  void simulate_into(RandomNumberGenerator &rng,
                     const Particle &particle,
                     ProposalTarget &target) const;
  Parameters subsample_simulate(RandomNumberGenerator &rng,
                                const Particle &particle) const;
  Parameters subsample_simulate(RandomNumberGenerator &rng,
                                const std::string &variable,
                                const Particle &particle) const;

  // at the particle: x, L (lower Cholesky factor of Sigma; 1 x 1 for c I),
  // u and s as above, and lambda and mu (with the particle's esjd multiplier)
  // (C504) with metric = hessian, `local` is the local metric (valid) and
  // `lower` is not used
  // ((C1768) active: the entries in the target when the variable is in loops
  // to a model indicator (x, lower and the gradient are then those of the
  // active block: hop on the active entries alone); empty when all are)
  void geometry(const Particle &particle, arma::colvec &x, arma::mat &lower,
                arma::colvec &u, double &s, double &lambda, double &mu, LocalMetric &local, arma::uvec &active) const;
  // ((C1771) active: the Hessian's block for those entries)
  LocalMetric metric_at(const Particle &particle, const arma::uvec* active = NULL) const;
  arma::colvec draw(RandomNumberGenerator &rng, const Particle &particle) const;

  void make_copy(const HopProposalKernel &another);

  std::string variable;
  double kappa = 1.0;
  bool hessian_metric = false; // (C504)
  double metric_epsilon = 1e-3;
};

}

#endif
