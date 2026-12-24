#ifndef REPROJECTTRANSFORMATION_H
#define REPROJECTTRANSFORMATION_H

#include <memory>
#include <string>
#include <vector>
#include "smc_transformation.h"
#include "subspace_basis.h"
#include "distributions.h"

namespace ilike
{

class ImportanceSampler;
class Factors;
class Index;
class ProposalKernel;

// (dev/algorithms/active-subspaces.md AS7, stage 3) transformation =
// reproject(T, s): adaptive AS-SMC's change of basis (the SMC paper's
// section 2.3, a TSMC transformation with a conditional IS step, Chopin et al.
// 2013). First s is estimated from every particle's points, each weighted by
// its particle's weight and its own weight at the current power
// (sum_m omega_m sum_n w_n grad log l(T_n) grad log l(T_n)', the gradients at
// power 1). Then, for each particle: u is drawn by the points' weights at the
// current power, T_u is kept, a = A'(T_u - c) in the new basis, and the other
// rows are drawn from the prior of the inactive coordinates given a. Its
// weight is 1 (log increment 0); the particle is made again at its new T.
class MoveOutput;

// (AS7, AS13) a particle's points T remade from its kept point u: the other
// rows drawn from theta's prior given u's active part in the basis (Matheron's
// rule, without B), and the particle evaluated again. Used by the
// reprojection and (AS13) by the initial particles of a prior points subspace.
void redraw_from_kept_point(MoveOutput &state, size_t u, const SubspaceBasis &basis, RandomNumberGenerator &rng,
                            Factors* factors, const Index* index,
                            const std::vector<const ProposalKernel*>* proposals_to_transform_for,
                            const std::vector<const ProposalKernel*>* proposals_to_find_gradient_for);

class ReprojectTransformation : public SMCTransformation
{
public:

  ReprojectTransformation(std::shared_ptr<SubspaceBasis> basis_in,
                          ImportanceSampler* sampler_in,
                          Factors* factors_in,
                          const Index* index_in,
                          const std::vector<const ProposalKernel*>* proposals_to_transform_for_in,
                          const std::vector<const ProposalKernel*>* proposals_to_find_gradient_for_in,
                          RandomNumberGenerator* rng_in,
                          size_t* seed_in,
                          const std::string &annealing_variable_in,
                          bool before_weighting_in = true);

  void transform(SMCOutput* current_state, arma::colvec &log_weight_increments, bool initial);

  // (AS10) the SMC paper's order: the reprojection on the previous target's
  // particles, called once the next target is chosen and before its weights,
  // with the schedule set back to the previous target (so the particles'
  // points are weighted at its power, and the remade particles evaluated at
  // it). The particles' weights are the previous target's (before this step's
  // increment), and k = ess(…) weighs its draws at the power of the target
  // just chosen (chosen_schedule).
  bool before_weighting() const { return this->before; }
  void transform_before_weighting(SMCOutput* current_state, const Parameters &chosen_schedule);

private:

  std::shared_ptr<SubspaceBasis> basis;
  ImportanceSampler* sampler;   // (not owned: one of the SMC's factors)
  Factors* factors;             // (not owned)
  const Index* index;           // (not owned)
  const std::vector<const ProposalKernel*>* proposals_to_transform_for;
  const std::vector<const ProposalKernel*>* proposals_to_find_gradient_for;
  RandomNumberGenerator* rng;
  size_t* seed;
  std::string annealing_variable;
  bool before = true;
  // (AS10) set during transform_before_weighting
  bool previous_weights = false;
  double ess_power = arma::datum::nan;
};

}

#endif
