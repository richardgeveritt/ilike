#ifndef PCNLANGEVINPROPOSALKERNEL_H
#define PCNLANGEVINPROPOSALKERNEL_H

#include <RcppArmadillo.h>
using namespace Rcpp;

#include "langevin_proposal_kernel.h"
#include "subspace_basis.h"
#include <memory>

namespace ilike
{

// pCN-MALA (the preconditioned Crank-Nicolson Langevin proposal, Cotter,
// Roberts, Stuart & White 2013; dev/plan.md 3.21 (c3)): for u with a
// Gaussian distribution N(m, C) and the other factors exp(-Phi(u)) (e.g. an
// ABC kernel with a gradient),
//   u* = m + a (u - m) - b C DPhi(u) + c L xi,  xi ~ N(0, I), C = L L^T,
// a = (2 - delta)/(2 + delta), b = 2 delta/(2 + delta), c = sqrt(8 delta)/(2 + delta).
// DPhi(u) = -grad log pi(u) - C^-1 (u - m) (the gradient of the move's whole
// target, less that of the Gaussian). With DPhi = 0 it is pCN (rho = a). An MH
// proposal: q(u* | u) = N(u*; mean, c^2 C) is in the ratio, so it is exact
// for any delta.
class PCNLangevinProposalKernel : public LangevinProposalKernel
{
public:

  PCNLangevinProposalKernel();
  virtual ~PCNLangevinProposalKernel();
  PCNLangevinProposalKernel(const std::string &variable_in, const arma::colvec &mean_in,
                            const arma::mat &covariance_in, double delta_in,
                            GradientEstimator* gradient_estimator_in);
  PCNLangevinProposalKernel(const PCNLangevinProposalKernel &another);
  void operator=(const PCNLangevinProposalKernel &another);
  Kernel* duplicate() const;
  ProposalKernel* proposal_kernel_duplicate() const;

protected:

  double specific_evaluate_kernel(const Particle &proposed_particle,
                                  const Particle &old_particle) const;
  Parameters simulate(RandomNumberGenerator &rng,
                      const Particle &particle) const;
  void simulate_into(RandomNumberGenerator &rng,
                     const Particle &particle,
                     ProposalTarget &target) const;

  // the proposal's mean at the particle
  arma::colvec proposal_mean(const Particle &particle) const;
  // (C460) esjd(delta = [lower, upper]) in SMC: the particle's own delta
  // gives a, b, c (the same tuning in both directions of the ratio); else
  // the kernel's own
  void coefficients(const Particle &particle, double &a_out, double &b_out, double &c_out) const;

public:
  // (C459) pcn_mala(theta, delta = d, subspace = s.inactive): the move on the
  // block's coordinates, its reference Gaussian the prior of the block given
  // the other block (from the basis, made again whenever the basis changes);
  // refused when that prior's mean depends on the other block
  void set_subspace_reference(std::shared_ptr<SubspaceBasis> basis_in, const std::string &block_in);
protected:
  std::shared_ptr<SubspaceBasis> reference_basis;
  std::string reference_block;
  mutable size_t reference_version = 0;
  double delta = 0.0;
  void refresh_reference() const;
  void set_reference(const arma::colvec &mean_in, const arma::mat &covariance_in) const;

  void make_copy(const PCNLangevinProposalKernel &another);

  std::string variable;
  // ((C459) mutable: a subspace's reference is made again when its basis changes)
  mutable arma::colvec mean;
  mutable arma::mat covariance;
  mutable arma::mat inverse_covariance;
  mutable arma::mat lower_chol;
  double a = 1.0, b = 0.0, c = 0.0;
  mutable arma::mat inverse_step_covariance; // (c^2 C)^-1
  mutable double log_det_step_covariance = 0.0;
};

}

#endif
