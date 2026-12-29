#ifndef DISCRETEGRADIENTPROPOSALKERNEL_H
#define DISCRETEGRADIENTPROPOSALKERNEL_H

#include "linear_algebra.h"
#include <memory>
#include <vector>
#include "proposal_kernel.h"
#include "particle.h"

namespace ilike
{

class GradientEstimator;
class Index;

// (C545, mcmc-kernels.md F7) a categorical's one-hot gradient: one row per
// element, one column per category k (d log pi / d h_ek at the current point)
typedef arma::mat (*OneHotGradientPtr)(const Parameters &parameters, const Data &data, arma::uword K);

// (C540, mcmc-kernels.md Q5-Q8 D2, D3) gradient-informed proposals for a
// variable of 0/1 elements, from the gradient g of the continuous extension
// f of log pi (the generated gradient, with a bern target's own derivative
// log p - log(1 - p)). With d_i = g_i (1 - 2 x_i), the first-order estimate of
// log pi(x with element i flipped) - log pi(x):
// - gibbs_with_gradients (Grathwohl et al. 2021): one element flipped, i
//   drawn from softmax(d/2) (the sqrt balancing of the estimated ratios);
// - discrete_langevin (Zhang, Liu & Liu 2022): every element flipped
//   independently with probability inv_logit(d_i/2 - 1/(2 step)), the
//   discrete Langevin proposal of step size step.
// Both are evaluable, so ordinary metropolis_hastings proposals (exact; the
// reverse from the gradient at the proposed point); discrete_langevin also
// unadjusted (DULA).
class DiscreteGradientProposalKernel : public ProposalKernel
{

public:

  enum class Method { gibbs_with_gradients, discrete_langevin };

  DiscreteGradientProposalKernel();
  virtual ~DiscreteGradientProposalKernel();
  DiscreteGradientProposalKernel(const std::string &variable_in, Method method_in, double step_in,
                                 GradientEstimator* gradient_estimator_in);
  DiscreteGradientProposalKernel(const DiscreteGradientProposalKernel &another);
  void operator=(const DiscreteGradientProposalKernel &another);
  Kernel* duplicate() const;
  ProposalKernel* proposal_kernel_duplicate() const;

  void set_proposal_parameters(Parameters* proposal_parameters_in);
  GradientEstimatorOutput* simulate_gradient_estimator_output() const;
  std::vector<const ProposalKernel*> get_proposals() const;
  void factor_needs(std::vector<FactorNeed> &needs) const; // (C2990)
  void set_index(Index* index_in);
  void set_index_if_null(Index* index_in);
  bool can_be_evaluated() const;
  void set_data(Data* data_in);
  // (C545, F7) z categorical (codes 1, …, K): the generated one-hot gradient
  void set_onehot(OneHotGradientPtr onehot_in, size_t categories_in, const Data* data_in)
  {
    this->onehot = onehot_in;
    this->categories = categories_in;
    this->data = data_in;
  }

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

  // x's elements (checked 0 or 1) and d, the estimated log-ratios of the flips
  void estimated_flips(const Particle &particle, arma::colvec &x, arma::colvec &d) const;
  // the log probabilities of each element flipping (discrete_langevin), or of
  // each being the one flipped (gibbs_with_gradients)
  arma::colvec log_flip(const arma::colvec &d) const;

  void make_copy(const DiscreteGradientProposalKernel &another);

  // (C545, F7) the categorical case: the estimated log-ratios D(i, k) of
  // setting element i to category k + 1 (0 for its own), and each
  // proposal's log probabilities (gibbs_with_gradients: one matrix over every
  // change; discrete_langevin: each row over its element's categories)
  void categorical_changes(const Particle &particle, arma::colvec &x, arma::mat &D) const;
  arma::mat categorical_log_probabilities(const arma::colvec &x, const arma::mat &D) const;
  OneHotGradientPtr onehot = NULL;
  size_t categories = 0;
  const Data* data = NULL;

  std::string variable;
  Method method = Method::gibbs_with_gradients;
  double step = 1.0;
  std::unique_ptr<GradientEstimator> gradient_estimator;
  std::unique_ptr<Index> index;
};

}

#endif
