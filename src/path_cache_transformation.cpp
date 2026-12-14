#include "path_cache_transformation.h"
#include "smc_output.h"
#include "particles.h"
#include "particle.h"
#include "factors.h"
#include "factor_variables.h"
#include "move_output.h"
#include "index.h"

namespace ilike
{

PathCacheTransformation::PathCacheTransformation(Factors* factors_in, const Index* index_in)
  : factors(factors_in), index(index_in)
{
}

void PathCacheTransformation::transform(SMCOutput* current_state, arma::colvec &log_weight_increments, bool initial)
{
  Particles &generation = current_state->back();
  this->factors->smc_adapt(generation);
  if (initial)
    return;
  for (size_t i = 0; i < generation.size(); ++i)
  {
    Particle &particle = generation[i]->back();
    double before = particle.evaluate_smcadaptive_part_given_smcfixed_likelihoods(this->index);
    particle.factor_variables->refresh_after_smc_adapt(this->index);
    particle.evaluate_smcfixed_part_of_likelihoods(this->index);
    double after = particle.evaluate_smcadaptive_part_given_smcfixed_likelihoods(this->index);
    if ((before != -arma::datum::inf) && (after != -arma::datum::inf))
      log_weight_increments[i] += after - before;
    else if (after == -arma::datum::inf)
      log_weight_increments[i] = -arma::datum::inf;
  }
}

}
