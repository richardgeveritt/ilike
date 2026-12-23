#ifndef DCNODETARGET_H
#define DCNODETARGET_H

#include <memory>
#include <string>
#include <vector>
#include "distribution_factor.h"

namespace ilike
{

// (dev/algorithms/smc.md DC-a) the target of one node of divide-and-conquer
// SMC, given to the builder of the node's SMC (get_likelihood_estimators):
// for each of the model's factors, the terms whole at the node (those of
// its descendants) and those it anneals in (its own); the factors that are
// not plates are the root's (annealed in at the root, absent elsewhere);
// the distributions annealed out (the children's artificial priors, and the
// node's draw distribution when it is not its own artificial prior) and
// those kept whole (its own artificial prior). (C2870) A node below the root
// that draws its elements from a proposal has its artificial prior annealed
// in instead: the first target is then what its particles are drawn from.
struct DCNodeTarget
{
  std::string power_variable;
  bool root = false;
  std::vector<std::vector<size_t>> whole_terms;
  std::vector<std::vector<size_t>> new_terms;
  std::vector<std::shared_ptr<DistributionFactor>> annealed_out;
  std::vector<std::shared_ptr<DistributionFactor>> whole;
  std::vector<std::shared_ptr<DistributionFactor>> annealed_in;
};

}

#endif
