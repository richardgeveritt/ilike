#ifndef ACCEPTSTEP_H
#define ACCEPTSTEP_H

#include "linear_algebra.h"
#include <cmath>
#include "distributions.h"
#include "particle.h"
#include "index.h"
#include "early_rejection.h"
#include "vector_index.h"
#include <algorithm>
#include <vector>
#include "acceptance_test.h"
#include "bernoulli_factory.h"
#include "chunk_parallel.h"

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
  // (unbiased MCMC, unbiased-mcmc.md UM-2) the shared form: the k-th uniform
  // of the decision is the k-th of shared, drawn by whichever chain of a
  // coupled pair asks for it first, so the two chains' decisions use common
  // uniforms (each chain's uniforms are still independent uniforms, in order)
  AcceptUniforms(RandomNumberGenerator &rng_in, std::vector<double>* shared_in) : rng(&rng_in), shared(shared_in) {}
  double next()
  {
    if (this->shared == NULL)
      return runif(*this->rng);
    if (this->position < this->shared->size())
      return (*this->shared)[this->position++];
    const double u = runif(*this->rng);
    // only the first uniforms of a decision are kept for the other chain: a
    // Bernoulli factory's decision asks for one at each loop, without limit
    // (a decision that did not end grew this list by gigabytes). Beyond them
    // each chain draws its own, which leaves each chain's law as it was.
    if (this->shared->size() < 4096)
      this->shared->push_back(u);
    this->position = this->position + 1;
    return u;
  }
  // (BA-2) the generator of the decision's other draws (the Bernoulli
  // factory's portkey coin and flips): the move's, by default
  RandomNumberGenerator& generator() { return *this->rng; }
  // (UM-27.2, Wang, O'Leary & Jacob 2021, Algorithm 5) the decision's first
  // uniform u mapped for this chain of a coupled pair, with r = q_m/q at the
  // chain's proposal (q its proposal density there, q_m the proposal
  // coupling's density on the diagonal, the smaller of the two chains'):
  // equal proposals, u r (accept with probability min(1, a/r)); different
  // ones, u + (1 - u) r (accept with probability (a - r)^+/(1 - r)). Each
  // chain's acceptance probability is kept, and the whole transition's
  // coupling is maximal when the proposals' is.
  void set_maximal_accept(bool same_in, double ratio_in) { this->mapped = true; this->same = same_in; this->ratio = ratio_in; }
private:
  double map(double u)
  {
    if (!this->mapped)
      return u;
    this->mapped = false;
    return this->same ? u*this->ratio : u + (1.0 - u)*this->ratio;
  }
public:
  double mapped_next() { return this->map(this->next()); }
private:
  RandomNumberGenerator* rng;
  std::vector<double>* shared = NULL;
  size_t position = 0;
  bool mapped = false;
  bool same = false;
  double ratio = 1.0;
};

// The test (the rule and its threshold) is in acceptance_test.h. The move's
// threshold, drawn from the decision's uniforms.
inline double draw_threshold(const AcceptanceTest &test, AcceptUniforms &uniforms)
{
  return test.threshold(uniforms.mapped_next());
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
  // (DA1) with stages of delayed acceptance: the number of stages the
  // proposal passed (all of them when it is accepted); 0 without stages
  size_t stages_passed = 0;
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
// The Bernoulli factory's loops that the run in hand may still use, in
// decisions of 65536 loops or more (limit 0: no limit). Set by a coupled
// pair with a cap (MCMC::run_coupled_pair); one per thread, as a pair's
// decisions are made on the thread that runs it. Once it is used up every
// decision by the factory is a rejection, made at once, and the pair is
// given up as one that did not meet.
struct FactoryLoopBudget
{
  size_t limit = 0;
  size_t used = 0;
  bool exhausted = false;
};
inline FactoryLoopBudget& factory_loop_budget()
{
  thread_local FactoryLoopBudget budget;
  return budget;
}

inline bool factory_decides(const AcceptanceTest &test, AcceptUniforms &uniforms, double threshold, double log_ratio,
                            const BernoulliFactory* factory, const Particle &current, const Particle &proposed,
                            size_t &loops)
{
  RandomNumberGenerator &rng = uniforms.generator();
  const bool lower = (factory != NULL) && factory->lower_bounds();
  const double beta = test.is_portkey() ? test.get_beta() : 1.0;
  FactoryLoopBudget &budget = factory_loop_budget();
  if (budget.exhausted)
  {
    loops = 0;
    return false;
  }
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
    {
      check_interrupt(); // (asks R only from the main thread, outside a parallel region)
      if (loops == 153*65536) // (about 10 million)
        inform_from_run("One decision of accept = barker or portkey has taken 10 million loops and is still going: at the chain's point the coins of "
                        "the bernoulli_factory are nearly always tails, and it may never end. Interrupt the run, and give initial_values "
                        "nearer the posterior, or accept = portkey(beta), which limits the loops.");
      if (budget.limit > 0)
      {
        budget.used = budget.used + 65536;
        if (budget.used >= budget.limit)
        {
          budget.exhausted = true;
          return false;
        }
      }
    }
  }
}

// (DA1, mcmc-kernels.md DA) The stages of delayed acceptance. The move's own
// factors (its index) are the last stage, F_K; the screens are the earlier
// ones, F_1, ..., F_{K-1}, sets of factors that may include factors outside
// the target (surrogates). Stage k accepts with the move's rule applied to
//   Delta_k = [A_k(x*) - A_k(x)] - [A_{k-1}(x*) - A_{k-1}(x)],
// A_k the sum of the logs of F_k's factors (A_0 = 0), plus, at stage 1 only,
// the move's terms that are not factors (the proposal's densities, a
// transform's Jacobian). Each stage has its own uniform, and the proposal is
// accepted only if it passes every stage; this is the move with the earlier
// stages as its proposal (Christen & Fox 2005), invariant for the target.
// Factors in both F_{k-1} and F_k cancel: stage k evaluates only F_k's new
// factors at x*, reading the others from the caches.
class AcceptanceStages
{
public:
  // screens: F_1, ..., F_{K-1}; last: F_K (0-based factor positions)
  AcceptanceStages(const std::vector<std::vector<size_t>> &screens, const std::vector<size_t> &last)
  {
    std::vector<std::vector<size_t>> sets = screens;
    sets.push_back(last);
    std::vector<size_t> previous;
    for (const std::vector<size_t> &set : sets)
    {
      std::vector<size_t> fresh, leaving;
      for (size_t f : set)
        if (std::find(previous.begin(), previous.end(), f) == previous.end())
          fresh.push_back(f);
      for (size_t f : previous)
        if (std::find(set.begin(), set.end(), f) == set.end())
          leaving.push_back(f);
      this->fresh.push_back(VectorIndex(fresh));
      this->leaving.push_back(VectorIndex(leaving));
      previous = set;
    }
    for (const std::vector<size_t> &set : screens)
      for (size_t f : set)
        if ((std::find(last.begin(), last.end(), f) == last.end()) &&
            (std::find(this->screen_only.begin(), this->screen_only.end(), f) == this->screen_only.end()))
          this->screen_only.push_back(f);
  }
  // K, the number of stages (the screens and the move's own factors)
  size_t size() const { return this->fresh.size(); }
  // the factors stage k (0-based) evaluates at the proposal: F_k minus F_{k-1}
  const Index* new_factors(size_t k) const { return &this->fresh[k]; }
  // the factors of stage k-1 that stage k leaves: F_{k-1} minus F_k
  const Index* leaving_factors(size_t k) const { return &this->leaving[k]; }
  // the factors of the screens that are not the move's own: they too need
  // new outputs in a proposed particle
  const std::vector<size_t>& screen_only_factors() const { return this->screen_only; }
private:
  std::vector<VectorIndex> fresh;
  std::vector<VectorIndex> leaving;
  std::vector<size_t> screen_only;
};

// (DA1) The decision with stages (decide_by_factors below, when the move has
// them). Stage 1's uniform is drawn first, as without stages. A later stage
// draws its uniform before its evaluation when its new factors have deferred
// draws (early rejection inside the stage: they are evaluated only while the
// stage can still be passed), else after it, and, with Metropolis's rule,
// only when Delta_k < 0 (a stage that is certain to be passed needs none).
// From a current point of zero target (C364) the whole target decides at
// once, as without stages. The outcome is the decision alone (ratio_known
// false): the move's acceptance probability is known only when every stage is
// evaluated, so tuning reads the accept indicator, as after early rejection.
// Early rejection inside a stage only when the move allows it
// (early_rejection, as without stages). (DA2) last_term, when has_last_term:
// a term of the last stage beyond its factors (a ratio-estimating move's
// step, as the exchange algorithm's), drawn only for a proposal that passed
// every screen and is in the support of the last stage's factors; that stage
// is then evaluated whole (the term is not known before the factors are).
struct NoLastTerm
{
  double operator()() const { return 0.0; }
};

template <class LogRatio, class LastTerm = NoLastTerm>
inline AcceptOutcome decide_by_stages(const AcceptanceTest &test,
                                      AcceptUniforms &uniforms,
                                      const Particle &current,
                                      Particle &proposed,
                                      const Index* index,
                                      LogRatio log_ratio,
                                      const AcceptanceStages &stages,
                                      bool early_rejection = true,
                                      LastTerm last_term = LastTerm(),
                                      bool has_last_term = false)
{
  AcceptOutcome outcome;
  outcome.ratio_known = false;
  const size_t K = stages.size();
  for (size_t k = 0; k < K; ++k)
  {
    const Index* fresh = stages.new_factors(k);
    const Index* leaving = stages.leaving_factors(k);
    // the terms of Delta_k already known: the new factors' values at the
    // current point, and the leaving factors' at both points (the
    // proposal's evaluated at an earlier stage)
    double known = - current.get_cached_likelihoods(fresh)
                   - (proposed.get_cached_likelihoods(leaving) - current.get_cached_likelihoods(leaving));
    if (k == 0)
      known = known + log_ratio(0.0, 0.0);
    const bool last_with_term = has_last_term && (k + 1 == K);
    const bool pending = early_rejection && !last_with_term && proposed.simulation_pending(fresh);
    double threshold = 0.0;
    bool drawn = false;
    if ((k == 0) || pending || !test.is_metropolis())
    {
      threshold = draw_threshold(test, uniforms);
      drawn = true;
    }
    double value;
    if (pending)
    {
      bool below = false;
      value = proposed.evaluate_likelihoods_with_threshold(fresh, threshold - known, below);
      if (below)
        return outcome;
    }
    else
      value = proposed.evaluate_likelihoods(fresh);
    if (value == -arma::datum::inf)
    {
      outcome.in_support = false;
      return outcome;
    }
    double delta = value + known;
    if (last_with_term)
    {
      const double term = last_term();
      if ((term == -arma::datum::inf) || std::isnan(term))
        return outcome;
      delta = delta + term;
    }
    if (!drawn)
    {
      if (delta >= 0.0)
      {
        outcome.stages_passed = k + 1;
        continue;
      }
      threshold = draw_threshold(test, uniforms);
    }
    if (!AcceptanceTest::passes(threshold, delta))
      return outcome;
    outcome.stages_passed = k + 1;
  }
  proposed.target_evaluated = proposed.get_cached_likelihoods(index);
  outcome.accepted = true;
  return outcome;
}

template <class LogRatio>
inline AcceptOutcome decide_by_factors(const AcceptanceTest &test,
                                       AcceptUniforms &uniforms,
                                       const Particle &current,
                                       Particle &proposed,
                                       const Index* index,
                                       LogRatio log_ratio,
                                       bool early_rejection,
                                       const BernoulliFactory* factory = NULL,
                                       const AcceptanceStages* stages = NULL)
{
  // (DA1) with stages, except from a current point of zero target (C364),
  // where the whole target decides as without them
  if ((stages != NULL) && (current.get_cached_likelihoods(index) != -arma::datum::inf))
    return decide_by_stages(test, uniforms, current, proposed, index, log_ratio, *stages, early_rejection);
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
