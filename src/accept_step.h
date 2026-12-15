#ifndef ACCEPTSTEP_H
#define ACCEPTSTEP_H

#include <RcppArmadillo.h>
#include <cmath>
#include "distributions.h"
#include "particle.h"
#include "index.h"
#include "early_rejection.h"
#include "acceptance_test.h"
#include "bernoulli_factory.h"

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
  // (BA-2) the generator of the decision's other draws (the Bernoulli
  // factory's portkey coin and flips): the move's, by default
  RandomNumberGenerator& generator() { return *this->rng; }
private:
  RandomNumberGenerator* rng;
};

// The test (the rule and its threshold) is in acceptance_test.h. The move's
// threshold, drawn from the decision's uniforms.
inline double draw_threshold(const AcceptanceTest &test, AcceptUniforms &uniforms)
{
  return test.threshold(uniforms.next());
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
  // (BA-2) the loops of the Bernoulli factory that decided (0: no factory)
  size_t loops = 0;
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
//
// (BA-2) With bernoulli_factory factors in the move (factory, NULL if none) or
// the portkey rule, the decision is the Bernoulli factory's (the two-coin
// algorithm of Goncalves, Latuszynski & Roberts 2017; portkey and flipped
// portkey, Vats et al. 2022). The coin factors' values are the logs of their
// bounds, so log_ratio is log(c_y/c_x) in the two-coin algorithm's notation
// (log(c~_x/c~_y) with lower bounds), and its first coin, of probability
// c_y/(c_x + c_y), is Barker's test of that ratio. In each loop: (portkey)
// reject with probability 1 - beta; then the first coin C; then the product
// coin of the move's factors, at the proposal when C = 1 and at the current
// point when C = 0 (the other way round with lower bounds): heads ends the
// loop, accepting if C = 1 and rejecting if C = 0; tails loops. Without coins
// the product coin is always heads. Early rejection is not used with it, and
// the outcome is the indicator (ratio_known false): its probability is not
// known.
inline bool factory_decides(const AcceptanceTest &test, AcceptUniforms &uniforms, double threshold, double log_ratio,
                            const BernoulliFactory* factory, const Particle &current, const Particle &proposed,
                            size_t &loops)
{
  RandomNumberGenerator &rng = uniforms.generator();
  const bool lower = (factory != NULL) && factory->lower_bounds();
  const double beta = test.is_portkey() ? test.get_beta() : 1.0;
  for (loops = 1; ; ++loops)
  {
    if (loops > 1)
      threshold = draw_threshold(test, uniforms);
    if ((beta < 1.0) && !(runif(rng) < beta))
      return false;
    const bool first = AcceptanceTest::passes(threshold, log_ratio);
    if (factory == NULL)
      return first;
    const Particle &at = (first != lower) ? proposed : current;
    if (factory->all_heads(rng, at.parameters))
      return first;
    if ((loops % 65536) == 0)
      Rcpp::checkUserInterrupt();
  }
}

template <class LogRatio>
inline AcceptOutcome decide_by_factors(const AcceptanceTest &test,
                                       AcceptUniforms &uniforms,
                                       const Particle &current,
                                       Particle &proposed,
                                       const Index* index,
                                       LogRatio log_ratio,
                                       bool early_rejection,
                                       const BernoulliFactory* factory = NULL)
{
  AcceptOutcome outcome;
  double threshold = draw_threshold(test, uniforms);
  const bool by_factory = (factory != NULL) || test.is_portkey();
  // (dev/plan.md 3.21) factors with deferred draws: early rejection
  if (early_rejection && !by_factory && proposed.simulation_pending(index))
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
  if (by_factory)
  {
    // (a current point of zero target, log ratio +inf: accepted, as by the tests)
    outcome.ratio_known = false;
    outcome.accepted = (outcome.log_ratio == arma::datum::inf) ||
                       factory_decides(test, uniforms, threshold, outcome.log_ratio, factory, current, proposed, outcome.loops);
    return outcome;
  }
  outcome.accepted = AcceptanceTest::passes(threshold, outcome.log_ratio);
  return outcome;
}

}

#endif
