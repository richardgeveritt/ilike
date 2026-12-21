#ifndef PCNPROPOSALKERNEL_H
#define PCNPROPOSALKERNEL_H

#include <RcppArmadillo.h>
using namespace Rcpp;

#include <string>
#include <vector>
#include "proposal_kernel.h"
#include "subspace_basis.h"
#include <memory>
#include "particle.h"
#include "distributions.h"
#include "ilike_header.h"
#include "laplace_approximation.h"

namespace ilike
{

// The preconditioned Crank-Nicolson proposal pcn(u, mean, cov, rho) (dev/plan.md
// 3.21, (c1); Cotter, Roberts, Stuart & White 2013): u* = m + rho (u - m) +
// sqrt(1 - rho^2) L xi, with cov = L L^T and xi ~ N(0, I). It leaves the
// Gaussian N(m, cov) invariant (it is reversible with respect to it), so when
// u's prior is that Gaussian the prior cancels from the Metropolis-Hastings
// ratio, which then has only the other factors (e.g. an ABC kernel); its
// acceptance does not degrade with u's dimension. q(u* | u) is
// N(m + rho (u - m), (1 - rho^2) cov): an MH proposal (the prior and q are
// both evaluated, and their ratio cancels numerically).
class PCNProposalKernel : public ProposalKernel
{
public:

  // (C1768) on a whole variable in loops to a model indicator: the step drawn
  // in full, the entries beyond the indicator then put back, and the density
  // that of the active block, N(m_a + rho (u_a - m_a), (1 - rho^2) cov_aa):
  // pCN on the active entries alone (by exact class; not on a subspace or
  // with a Laplace approximation)
  bool set_active_indicator(const std::string &variable, const std::string &indicator, size_t dimension);


  PCNProposalKernel();
  virtual ~PCNProposalKernel();
  PCNProposalKernel(const std::string &variable_in, const arma::colvec &mean_in,
                    const arma::mat &covariance_in, double rho_in);
  PCNProposalKernel(const PCNProposalKernel &another);
  void operator=(const PCNProposalKernel &another);
  Kernel* duplicate() const;
  ProposalKernel* proposal_kernel_duplicate() const;

  void set_proposal_parameters(Parameters* proposal_parameters_in);
  GradientEstimatorOutput* simulate_gradient_estimator_output() const;
  std::vector<const ProposalKernel*> get_proposals() const;
  void set_index(Index* index_in);
  void set_index_if_null(Index* index_in);
  bool can_be_evaluated() const;
  void set_data(Data* data_in);

  // (dev/algorithms/active-subspaces.md R2a) the Gaussian it is reversible
  // for: N(mean + gain * conditioning, covariance), conditioning another
  // variable on its scale (a subspace's other block: the prior of one block
  // given the other), or none
  void set_gaussian(const arma::colvec &mean_in, const arma::mat &covariance_in,
                    const std::string &conditioning_variable_in = "", const arma::mat &gain_in = arma::mat());

  // (AS8) the inactive block of a subspace, on theta's own scale: theta's
  // prior given its active coordinates (Matheron's rule, the basis's
  // conditional_draw), O(dk) per draw beyond a draw from the prior; for a
  // points variable, each row given the common active part
  void set_subspace(std::shared_ptr<SubspaceBasis> basis_in);
  // (A, dev/algorithms/optimisation.md) pCN about a Laplace approximation's
  // Gaussian N(xhat, Sigma) of a variable (rows x cols): xi drawn through it
  // (its sparse factor above the dense limit, a constraint kept), log q by its
  // log_gaussian (so the MH ratio is the target's part the Gaussian misses)
  void set_laplace(std::shared_ptr<const LaplaceApproximation> laplace_in, const std::string &variable_in,
                   arma::uword rows_in, arma::uword cols_in, double rho_in);

protected:

  double specific_evaluate_kernel(const Particle &proposed_particle,
                                  const Particle &old_particle) const;
  double specific_subsample_evaluate_kernel(const Particle &proposed_particle,
                                            const Particle &old_particle) const;
  Parameters simulate(RandomNumberGenerator &rng,
                      const Particle &particle) const;
  // (C268) simulate, written into the proposal's own storage
  void simulate_into(RandomNumberGenerator &rng,
                     const Particle &particle,
                     ProposalTarget &target) const;
  Parameters subsample_simulate(RandomNumberGenerator &rng,
                                const Particle &particle) const;
  Parameters subsample_simulate(RandomNumberGenerator &rng,
                                const std::string &variable,
                                const Particle &particle) const;
  arma::mat specific_gradient_of_log(const std::string &variable,
                                     const Particle &proposed_particle,
                                     const Particle &old_particle);
  arma::mat specific_subsample_gradient_of_log(const std::string &variable,
                                               const Particle &proposed_particle,
                                               const Particle &old_particle);

  void make_copy(const PCNProposalKernel &another);
  // the mean at a point (on the proposal's scale)
  arma::colvec mean_at(const Parameters &current) const;
  std::string variable;
  arma::colvec mean;
  std::string conditioning_variable;
  arma::mat gain;
  double rho;
  arma::mat lower_chol;        // L, cov = L L^T
  arma::mat inverse_step_cov;  // ((1 - rho^2) cov)^-1
  double log_det_step_cov;     // log det((1 - rho^2) cov)
  // (C460) esjd(beta = [lower, upper]) in SMC: a particle's own
  // beta = sqrt(1 - rho^2), or rho for every particle
  double rho_at(const Particle &particle) const;
public:
  bool is_on_subspace() const { return this->on_subspace != NULL; }
  // (unbiased-mcmc.md UM-29) the proposal N(m + rho (u - m), (1 - rho^2) cov)
  // at a point, for the couplings of unbiased MCMC (reflection; maximal from
  // the density): the plain kernel only (not about a Laplace approximation
  // or on a subspace, whose draws are made otherwise)
  bool gaussian_moments(const Particle &from, std::vector<std::string> &variables,
                        arma::colvec &mean_out, arma::mat &covariance_out) const;
  CouplingKind natural_coupling() const
  {
    return ((typeid(*this) == typeid(PCNProposalKernel)) && (this->laplace == NULL) && (this->on_subspace == NULL))
           ? CouplingKind::reflection : CouplingKind::none;
  }
  const std::string &get_moved_variable() const { return this->variable; }
protected:
  std::shared_ptr<SubspaceBasis> on_subspace;   // (AS8) the inactive block of this subspace
  std::shared_ptr<const LaplaceApproximation> laplace; // (A)
  arma::uword laplace_rows = 0, laplace_cols = 0;
};

}

#endif
