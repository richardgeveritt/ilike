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
                          const std::string &annealing_variable_in);

  void transform(SMCOutput* current_state, arma::colvec &log_weight_increments, bool initial);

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
};

}

#endif
