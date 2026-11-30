#ifndef ESTIMATEREPLAY_H
#define ESTIMATEREPLAY_H

#include <RcppArmadillo.h>
using namespace Rcpp;

#include <string>
#include "parameters.h"

namespace ilike
{

class LikelihoodEstimator;
class LikelihoodEstimatorOutput;
class Particle;

// (dev/algorithms/conditional-smc.md C2) Carrying an estimate between two
// copies of its estimator (the chain's factors and conditional_smc(u)'s
// sampler's). An estimate is a function of the point and of the seed counter
// its estimator drew from (LikelihoodEstimatorOutput::drawn_seed): the other
// copy, evaluated at the same point with its counter set to that seed, draws
// the same random numbers v and gives the same estimate. The extended-space
// argument needs the same v on both sides, never a fresh draw.

// a new output of `estimator` at `parameters`, drawn from the seed `original`
// drew from (the counter set, then restored); stops unless it has original's
// value to the last bit and used as many seeds (an estimator whose draws do
// not come from its counter alone). who: the move, for messages.
LikelihoodEstimatorOutput* replay_estimate(LikelihoodEstimator* estimator, const Parameters &parameters,
                                           const LikelihoodEstimatorOutput &original, const std::string &who,
                                           size_t factor);

// factor f of `target` given the estimate of factor f of `source` (each the
// factor's output, or the output inside an annealed one: the estimate itself),
// replayed by target's estimator at target's parameters; target's output of
// the factor then evaluated at its parameters (its power there, if annealed).
// The particles' cached sums are not updated: evaluate their indices after.
void replay_factor(Particle &target, const Particle &source, size_t factor, const std::string &who);

// the estimate inside an output (the output itself, or the one an annealed output raises to its power)
const LikelihoodEstimatorOutput* estimate_of(const LikelihoodEstimatorOutput* output);
// the estimator inside a factor's estimator (likewise)
LikelihoodEstimator* estimator_of(LikelihoodEstimator* estimator);

}

#endif
