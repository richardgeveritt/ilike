#ifndef ITERATEDIMPORTANCESAMPLING_H
#define ITERATEDIMPORTANCESAMPLING_H

#include "linear_algebra.h"
#include <string>

namespace ilike
{

class ImportanceSampler;
class RecipeValue;

// (dev/algorithms/smc.md MIS-5) Iterated importance sampling: T runs of an
// importance sampler (each an ordinary, chunked IS generation), its proposal
// adapted between runs from the weighted points:
//  - adapt = means (APIS, Martino et al. 2015): a mixture of Gaussian
//    components of one variable; each component's mean moves to the
//    weighted mean of the points it drew (with the balance heuristic's
//    weights). The estimate is the average of the runs' estimates, each
//    unbiased given its proposal.
//  - adapt = amis (AMIS, Cornuet et al. 2012): after each run a Gaussian
//    fitted to all the weighted points so far is the next run's proposal,
//    and every point so far is reweighted by the deterministic mixture of
//    all the proposals used (each with its share of the points): target /
//    sum_s (N_s / N) q_s. The estimate is consistent (not unbiased: the
//    proposals depend on the points). The proposals must be densities of the
//    point alone (a Gaussian, or a mixture with heuristic = balance).
// The importance sampler's own run (the last one) is written as usual when
// a results name is given. Returns a list: value (the log evidence),
// iterations (each run's own log estimate) and, for means, component_means
// or, for amis, weighted_sample (all the points and their normalised log
// weights).
RecipeValue run_iterated_importance_sampling(ImportanceSampler *alg,
                                             const RecipeValue &model,
                                             const std::string &results_name);

}

#endif
