#ifndef ESTIMATEREPLAY_H
#define ESTIMATEREPLAY_H

#include <RcppArmadillo.h>
using namespace Rcpp;

#include <string>
#include <vector>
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
// value (up to rounding: 1e-10 relative) and used as many seeds (an estimator whose draws do
// not come from its counter alone). who: the move, for messages.
LikelihoodEstimatorOutput* replay_estimate(LikelihoodEstimator* estimator, const Parameters &parameters,
                                           const LikelihoodEstimatorOutput &original, const std::string &who,
                                           size_t factor, const Parameters* original_parameters = NULL);

// factor f of `target` given the estimate of factor f of `source` (each the
// factor's output, or the output inside an annealed one: the estimate itself),
// replayed by target's estimator at target's parameters; target's output of
// the factor then evaluated at its parameters (its power there, if annealed).
// The particles' cached sums are not updated: evaluate their indices after.
void replay_factor(Particle &target, const Particle &source, size_t factor, const std::string &who);
// (C373) factor f of `target` given the estimate drawn again at target's
// parameters from original's seed (redraw_estimate: no comparison); target's
// output then evaluated there. The cached sums are not updated.
void redraw_factor(Particle &target, const LikelihoodEstimatorOutput &original, size_t factor, const std::string &who);

// (C2, C4) stops unless the estimator (or the one inside an annealed one)
// is of a kind whose output keeps its estimate when evaluated again, and
// non-negative and not correlated; named: the start of the message
void check_estimate_kind(LikelihoodEstimator* estimator, const std::string &named);
// (C4) the factors of a particle that are estimates (0-based), each checked
std::vector<size_t> estimated_factors_of(const Particle &particle, const std::string &who);

// the estimate inside an output (the output itself, or the one an annealed output raises to its power)
// (C368, conditional-smc.md C4 case B) the estimate at other parameters
// from the same random numbers: the original's seed counter (and chunk size,
// and a two-part run's second seed) set, then drawn and evaluated at
// `parameters`. Common random numbers: Zhat(theta', u, s) for the original's
// Zhat(theta, u, s). No comparison (the draws may read the parameters that
// changed); the stream is checked once, where the estimate enters the move.
LikelihoodEstimatorOutput* redraw_estimate(LikelihoodEstimator* estimator, const Parameters &parameters,
                                           const LikelihoodEstimatorOutput &original, const std::string &who,
                                           size_t factor);
const LikelihoodEstimatorOutput* estimate_of(const LikelihoodEstimatorOutput* output);
// the estimator inside a factor's estimator (likewise)
LikelihoodEstimator* estimator_of(LikelihoodEstimator* estimator);

}

#endif
