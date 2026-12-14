#ifndef TWISTEDKERNEL_H
#define TWISTEDKERNEL_H

#include <RcppArmadillo.h>
using namespace Rcpp;

#include <memory>
#include <vector>
#include "proposal_kernel.h"

namespace ilike
{

class QuadraticPolicy;

// (TW3, dev/algorithms/state-space.md) A Gaussian kernel K twisted by a
// policy: K^psi(x, .) proportional to K(x, .) psi_k(.), with k the step the
// particle's time index gives (the index of the time being proposed). Built
// on any kernel that gives its Gaussian moments (ProposalKernel::
// gaussian_moments: the Gaussian transitions), so the particle filter uses
// it as an ordinary transition proposal, evaluated in the weights. With
// psi_k = 1 it draws and evaluates as K.
class TwistedKernel : public ProposalKernel
{
public:

  TwistedKernel();
  virtual ~TwistedKernel();

  // takes ownership of base_in; the policy is shared with the filter
  TwistedKernel(ProposalKernel* base_in, std::shared_ptr<const QuadraticPolicy> policy_in);

  TwistedKernel(const TwistedKernel &another);
  void operator=(const TwistedKernel &another);
  Kernel* duplicate() const;
  ProposalKernel* proposal_kernel_duplicate() const;

  void set_proposal_parameters(Parameters* proposal_parameters_in);
  GradientEstimatorOutput* simulate_gradient_estimator_output() const;
  std::vector<const ProposalKernel*> get_proposals() const;
  void set_index(Index* index_in);
  void set_index_if_null(Index* index_in);
  bool can_be_evaluated() const;
  void set_data(Data* data_in);
  // (SD3b) forwarded to the base kernel (exact observations of an sde)
  void set_observation_step(bool observing);
  void set_observed_values(const Data* values);
  void prepare_for_parameters(const Parameters &parameters);

  // the twisted kernel's own moments (Gaussian too)
  bool gaussian_moments(const Particle &from, std::vector<std::string> &variables,
                        arma::colvec &mean, arma::mat &covariance) const;

  void set_policy(std::shared_ptr<const QuadraticPolicy> policy_in) { this->policy = policy_in; }
  // (TW-S3) the base kernel's adaptation (smc_adapt = …)
  void smc_adapt(SMCOutput* current_state);

protected:

  double specific_evaluate_kernel(const Particle &proposed_particle,
                                  const Particle &old_particle) const;
  double specific_subsample_evaluate_kernel(const Particle &proposed_particle,
                                            const Particle &old_particle) const;
  Parameters simulate(RandomNumberGenerator &rng,
                      const Particle &particle) const;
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

  void make_copy(const TwistedKernel &another);
  void moments(const Particle &from, arma::colvec &mean, arma::mat &covariance) const;

  std::unique_ptr<ProposalKernel> base;
  std::shared_ptr<const QuadraticPolicy> policy;
};

}

#endif
