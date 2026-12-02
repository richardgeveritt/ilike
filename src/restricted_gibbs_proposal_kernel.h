#ifndef RESTRICTEDGIBBSPROPOSALKERNEL_H
#define RESTRICTEDGIBBSPROPOSALKERNEL_H

#include <RcppArmadillo.h>
using namespace Rcpp;

#include <memory>
#include <vector>
#include "proposal_kernel.h"

namespace ilike
{

class Index;

// (T1 stage b, dev/algorithms/conditional-smc.md) the proposal of split–merge's
// conditional SMC (Bouchard-Côté, Doucet & Roth, §3.3): at the step where the
// point at position c of the order enters (c the value of count_variable, the
// SMCGeneric sampler's schedule), its allocation z[j] is drawn from
//   q(ℓ) ∝ γ_c(rest, z[j] = ℓ)
// over its support: for anchor k, the labels anchors 1..k − 1 hold in the
// particle and the next label of the list (a new block); for every later
// point the labels the anchors hold in the particle (so that every block of
// the points entered holds an anchor). With two anchors: ℓ₁ for the first,
// {ℓ₁, ℓ₂} for the second (T1 stage c: any number of anchors). γ_c is the
// sampler's target, the factors in `index` with the points not yet entered
// absent (PlateLikelihoodEstimator::set_entering). Each alternative is one
// item moved between groups of the closed forms, in place and undone.
//
// Its log density, -proposal_log_ratio of the proposed particle, is kept by
// the move (C208's convention for densities known at simulation), so that
// SMCGeneric's weight γ_c(x_c) / (γ_{c−1}(x_{c−1}) q(z[j])) is Σ_ℓ γ_c / γ_{c−1}
// without evaluating the alternatives again. Its L-kernel drops z[j] again
// (log density 0: an InvolutionProposalKernel).
class RestrictedGibbsProposalKernel : public ProposalKernel
{
public:

  RestrictedGibbsProposalKernel();
  // labels_variable: the labels of the blocks in the order they form (at
  // most anchors_in); index_in (owned): the target's factors
  RestrictedGibbsProposalKernel(const std::string &variable_in, const std::string &order_variable_in,
                                const std::string &count_variable_in, const std::string &labels_variable_in,
                                size_t anchors_in, Index* index_in);
  virtual ~RestrictedGibbsProposalKernel();

  RestrictedGibbsProposalKernel(const RestrictedGibbsProposalKernel &another);
  void operator=(const RestrictedGibbsProposalKernel &another);
  Kernel* duplicate() const;
  ProposalKernel* proposal_kernel_duplicate() const;

  using ProposalKernel::move;
  Particle move(RandomNumberGenerator &rng,
                const Particle &particle,
                const Index* new_outputs_index) const;
  // the reference's continuation: the entering element set to its value in point
  Particle move_to(const Particle &particle, const Parameters &point) const;

  void set_proposal_parameters(Parameters* proposal_parameters_in);
  GradientEstimatorOutput* simulate_gradient_estimator_output() const;
  std::vector<const ProposalKernel*> get_proposals() const;
  void set_index(Index* index_in);
  void set_index_if_null(Index* index_in);
  bool can_be_evaluated() const;
  void set_data(Data* data_in);

protected:

  // the move, drawing the label (forced NULL) or setting it to *forced
  Particle propose(RandomNumberGenerator* rng, const Particle &particle, const double* forced) const;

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

  void make_copy(const RestrictedGibbsProposalKernel &another);

  std::string variable, order_variable, count_variable, labels_variable;
  size_t anchors = 2;
  std::unique_ptr<Index> index;
};

}

#endif
