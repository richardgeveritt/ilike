#ifndef SUBSPACEPRIORSMCADAPTOR_H
#define SUBSPACEPRIORSMCADAPTOR_H

#include <memory>
#include <string>
#include "smc_adaptor.h"
#include "subspace_basis.h"

namespace ilike
{

// (dev/algorithms/active-subspaces.md R2a) Before each SMC step's moves: a
// pCN proposal on a block of a subspace (pcn(theta, rho = r, subspace = …),
// prior(theta, subspace = …) with rho = 0) is given the Gaussian it is
// reversible for, theta's prior of the block given the other block, in the
// basis of that step. The move's ratio is then the likelihood ratio.
class SubspacePriorSMCAdaptor : public SMCAdaptor
{
public:

  SubspacePriorSMCAdaptor(std::shared_ptr<SubspaceBasis> basis_in, const std::string &block_in);
  virtual ~SubspacePriorSMCAdaptor();
  SubspacePriorSMCAdaptor(const SubspacePriorSMCAdaptor &another);
  void operator=(const SubspacePriorSMCAdaptor &another);
  SMCAdaptor* duplicate() const;

  void smc_adapt(SMCOutput* current_state);
  void ensemble_adapt(EnsembleKalmanOutput* current_state);

private:

  std::shared_ptr<SubspaceBasis> basis;
  std::string block;
  size_t set_for_version = 0;
};

}

#endif
