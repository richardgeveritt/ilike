#ifndef PROXIMALLANGEVINPROPOSALKERNEL_H
#define PROXIMALLANGEVINPROPOSALKERNEL_H

#include "linear_algebra.h"
#include <vector>
#include "langevin_proposal_kernel.h"

namespace ilike
{

// (C539, mcmc-kernels.md Q1) a prox map: prox_lambda of the factors it covers
// at the point y of the variable (lambda one value per element, the
// proposal's own metric), the other parameters as in parameters
typedef arma::mat (*ProxMapPtr)(const std::string &variable, const arma::mat &y, const arma::mat &lambda,
                                const Parameters &parameters, const Data &data);
// the gradient of log of the statements a generated prox covers (prox = prior),
// taken out of the move's gradient so that the drift is that of the rest
typedef arma::mat (*ProxGradientPtr)(const std::string &variable, const Parameters &parameters);

// Proximal MALA (Pereyra 2016) in its forward-backward form: the Langevin
// proposal with mean prox^{lambda}_{g2}(x + (scale C/2) grad g1(x)), lambda =
// scale diag(C)/2, where g2 is the part of log pi the prox covers and g1 the
// rest. Exact under metropolis_hastings for any prox (the proposal is Gaussian
// about a deterministic map of x); under unadjusted, P-ULA/MYULA.
class ProximalLangevinProposalKernel : public LangevinProposalKernel
{

public:

  ProximalLangevinProposalKernel();
  virtual ~ProximalLangevinProposalKernel();

  ProximalLangevinProposalKernel(const std::string &variable_name_in,
                                 const arma::mat &covariance_in,
                                 double scale_in,
                                 GradientEstimator* gradient_estimator_in);

  ProximalLangevinProposalKernel(const ProximalLangevinProposalKernel &another);
  void operator=(const ProximalLangevinProposalKernel &another);
  Kernel* duplicate() const;
  ProposalKernel* proposal_kernel_duplicate() const;

  // the prox map, the gradient of what it covers (generated prox only), and
  // the factors it covers (0-based; a user's prox: left out of the gradient)
  void set_prox(ProxMapPtr prox_in, ProxGradientPtr covered_gradient_in, const Data* data_in,
                const std::vector<size_t> &covered_factors_in);

  void set_index(Index* index_in);
  void set_index_if_null(Index* index_in);

protected:

  arma::colvec drift(const Particle &particle, const std::string &variable, const arma::colvec &x,
                     double scale, const arma::mat &cov, const arma::colvec &gradient) const;

  // the move's index without the covered factors
  Index* without_covered(const Index* index_in) const;

  ProxMapPtr prox = NULL;
  ProxGradientPtr covered_gradient = NULL;
  const Data* data = NULL;
  std::vector<size_t> covered_factors;
};

}

#endif
