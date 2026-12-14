#ifndef ACCEPTSTEP_H
#define ACCEPTSTEP_H

#include <RcppArmadillo.h>
#include <cmath>
#include "distributions.h"
#include "particle.h"
#include "index.h"
#include "early_rejection.h"

namespace ilike
{

// The shared accept step of the Metropolis-type moves (mcmc-kernels.md BA-0).
// Layer 1 is the test itself (a threshold made from a uniform, compared with
// the log ratio); layer 2 (decide_by_factors) is the whole decision of a move
// whose ratio is its factors' ratio plus other terms. Committing an accepted
// proposal (set_acceptance, cut factors, moving the particle) and the
// adaptors' calls stay with the moves, which differ there.
//
// Hooks planned for the other users (designed in BA-0, added by them): the
// shared form of AcceptUniforms (common uniforms for coupled chains), and the
// stages of delayed acceptance as an argument of decide_by_factors.

// Where the uniforms of one decision come from. By default each is drawn from
// the move's generator when asked for, so the draws are those the moves made
// before the helper, in the same order.
class AcceptUniforms
{
public:
  explicit AcceptUniforms(RandomNumberGenerator &rng_in) : rng(&rng_in) {}
  double next() { return runif(*this->rng); }
private:
  RandomNumberGenerator* rng;
};

// The test: accept iff threshold(u) < log ratio. For Metropolis the threshold
// is log u (accept with probability min(1, r)). A NaN ratio is never accepted.
class AcceptanceTest
{
public:
  double threshold(double u) const { return std::log(u); }
  double draw_threshold(AcceptUniforms &uniforms) const { return this->threshold(uniforms.next()); }
  static bool passes(double threshold, double log_ratio) { return threshold < log_ratio; }
  // the acceptance probability, for adaptors and diagnostics: min(1, r), 0 for NaN
  double probability(double log_ratio) const
  {
    if (log_ratio >= 0.0)
      return 1.0;
    if (log_ratio != log_ratio)
      return 0.0;
    return std::exp(log_ratio);
  }
};

// The rule every move uses until moves hold their own (BA-1).
inline const AcceptanceTest& metropolis_acceptance()
{
  static const AcceptanceTest test;
  return test;
}

struct AcceptOutcome
{
  bool accepted = false;
  // false: the proposal's factors gave -inf (rejected; no ratio)
  bool in_support = true;
  // false: decided by early rejection (only the decision is known)
  bool ratio_known = true;
  // when ratio_known: the log ratio (-inf when !in_support)
  double log_ratio = -arma::datum::inf;
  // the acceptance probability for adaptors and tuning: the test's
  // probability of log_ratio; the indicator after early rejection; 0 when
  // !in_support. (Computed only when asked for: an exp per decision.)
  double acceptance_probability(const AcceptanceTest &test) const
  {
    if (!this->in_support)
      return 0.0;
    if (!this->ratio_known)
      return this->accepted ? 1.0 : 0.0;
    return test.probability(this->log_ratio);
  }
};

// The decision of a move whose acceptance ratio is its factors' ratio
// (`index`, the proposal's sum over the current one's cached sum) and other
// terms. log_ratio(numerator, denominator) gives the whole log ratio from the
// two sums; the caller handles a current point of zero target
// (leaves_zero_target) in its own order of draws. It is called once, for a
// proposal in the support; with early_rejection (factors with deferred draws
// pending), log_ratio(0, 0) instead gives the terms that are not factors.
// The uniform is drawn first, before the evaluation, as early rejection needs.
template <class LogRatio>
inline AcceptOutcome decide_by_factors(const AcceptanceTest &test,
                                       AcceptUniforms &uniforms,
                                       const Particle &current,
                                       Particle &proposed,
                                       const Index* index,
                                       LogRatio log_ratio,
                                       bool early_rejection)
{
  AcceptOutcome outcome;
  double threshold = test.draw_threshold(uniforms);
  // (dev/plan.md 3.21) factors with deferred draws: early rejection
  if (early_rejection && proposed.simulation_pending(index))
  {
    double extra = log_ratio(0.0, 0.0);
    outcome.accepted = early_rejection_accepts(threshold, current.get_cached_likelihoods(index), extra, proposed, index);
    outcome.ratio_known = false;
    return outcome;
  }
  double numerator = proposed.evaluate_likelihoods(index);
  // The denominator is read from the current particle's per-factor cache over
  // the move's own index (B6).
  double denominator = current.get_cached_likelihoods(index);
  if (numerator == -arma::datum::inf)
  {
    outcome.in_support = false;
    return outcome;
  }
  outcome.log_ratio = log_ratio(numerator, denominator);
  outcome.accepted = AcceptanceTest::passes(threshold, outcome.log_ratio);
  return outcome;
}

}

#endif
