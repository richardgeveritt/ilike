#ifndef LOWRANKSMCADAPTOR_H
#define LOWRANKSMCADAPTOR_H

#include <memory>
#include <string>
#include "smc_adaptor.h"
#include "subspace_basis.h"

namespace ilike
{

// (dev/algorithms/active-subspaces.md R2b) The low-rank-plus-prior
// preconditioner of SMC-MALA and SMC-HMC on all of theta (the SMC paper's
// new_methods.tex): before each step's moves, the proposal's covariance (for
// HMC, its mass) is set to M = A S_a A' + P, with A the active directions of
// a declared subspace (estimated just before), S_a the weighted covariance of
// A'(theta - c) shrunk towards its diagonal with weight k / (N + k), and P
// the prior's scale on the other directions: sd^2 (I - A A') with sd given,
// or B (B' Sigma B) B' from a Gaussian prior. The data-informed directions
// are scaled by the population; the others keep the prior's scale, which a
// population covariance in high dimension shrinks after resampling.
class LowRankSMCAdaptor : public SMCAdaptor
{
public:

  LowRankSMCAdaptor(std::shared_ptr<SubspaceBasis> basis_in, const std::string &variable_in, double sd_in);
  virtual ~LowRankSMCAdaptor();
  LowRankSMCAdaptor(const LowRankSMCAdaptor &another);
  void operator=(const LowRankSMCAdaptor &another);
  SMCAdaptor* duplicate() const;

  void smc_adapt(SMCOutput* current_state);
  void ensemble_adapt(EnsembleKalmanOutput* current_state);

private:

  std::shared_ptr<SubspaceBasis> basis;
  std::string variable;
  double sd; // < 0: from the Gaussian prior
};

}

#endif
