#ifndef PATHCACHETRANSFORMATION_H
#define PATHCACHETRANSFORMATION_H

#include "linear_algebra.h"
#include "smc_transformation.h"

namespace ilike
{

class Factors;
class Index;

// (M4, dev/algorithms/unnormalised.md, T2 F4) SMC with MCMC moves on factors
// set from the population (sav(…, at = adaptive, path = nodes(…))). At the
// start of each move stage (after the reweighting, before the resampling and
// the moves) the factors are set from the weighted generation (smc_adapt:
// the draws made since the last stage join the cache; theta_hat, V and the
// tree are remade), and each particle's estimate is re-evaluated at its own
// draws under the new cache. The target is the extended-space pseudo-marginal
// target with the factor that the new cache defines, so the change at the same
// (theta, x) is the particle's log weight increment; the moves that follow are
// then invariant for the new target. On the initial particles: the factors
// set from them (theta_hat), before any estimate is made.
class PathCacheTransformation : public SMCTransformation
{
public:
  PathCacheTransformation(Factors* factors_in, const Index* index_in);
  void transform(SMCOutput* current_state, arma::colvec &log_weight_increments, bool initial);

private:
  Factors* factors;    // (not owned)
  const Index* index;  // (not owned) the factors in the weights
};

}

#endif
