#include "multiple_try_step.h"
#include "hooks.h"
#include "proposal_kernel.h"
#include "particle.h"
#include "distributions.h"
#include "chunk_parallel.h"
#include <functional>

namespace ilike
{

// log sum_j exp(a_j) (-Inf if every a_j is)
static double log_sum_exp(const arma::colvec &a)
{
  const double top = a.max();
  if (!std::isfinite(top))
    return top;
  return top + std::log(arma::accu(arma::exp(a - top)));
}

void MultipleTryStep::factor_needs(std::vector<FactorNeed> &needs) const
{
  if (!this->parallel)
    return;
  FactorNeed need;
  need.kind = FactorNeed::Kind::several_threads;
  need.who = "multiple_try(…, parallel = true)";
  need.because = "the tries are evaluated at the same time, in several threads";
  need.advice = "Remove parallel = true from the move: it is exact without it.";
  needs.push_back(need);
}

double MultipleTryStep::draw_state(RandomNumberGenerator &rng,
                                   const Index* index,
                                   const Particle &current,
                                   Particle &proposed) const
{
  if (this->proposal == NULL)
    ilike::stop("multiple_try: the move's proposal is not known.");
  if (this->adaptive)
    return this->draw_adaptive(rng, index, current, proposed);
  const size_t n = this->tries;
  // the tries: the move's own draw and n - 1 more from x ((C545) with
  // parallel = true, each on its own stream, in parallel)
  std::vector<Particle> tries(n);
  arma::colvec log_targets(n);
  tries[0] = proposed;
  log_targets(0) = tries[0].evaluate_likelihoods(index);
  std::vector<RandomNumberGenerator> streams;
  if (this->parallel)
  {
    RandomNumberGenerator first;
    first.seed(rng());
    streams = chunk_streams(first, 2*n - 2);
    std::function<void(size_t, size_t, size_t)> body = [&](size_t g, size_t a, size_t b) {
      for (size_t j = a; j < b; ++j)
      {
        tries[j] = this->proposal->move(streams[j - 1], current, index);
        log_targets(j) = tries[j].evaluate_likelihoods(index);
      }
    };
    run_chunk_groups(1, n, true, this->threads, body);
  }
  else
  for (size_t j = 1; j < n; ++j)
  {
    tries[j] = this->proposal->move(rng, current, index);
    log_targets(j) = tries[j].evaluate_likelihoods(index);
  }
  for (size_t j = 0; j < n; ++j)
    if (std::isnan(log_targets(j)))
      log_targets(j) = -arma::datum::inf;
  // (C542) with q not symmetric, each weight pi(y_j) / q(x, y_j): Liu et al.'s
  // w = pi(y) q(y, x) lambda(x, y) with the symmetric lambda = 1 / (q(x, y) q(y, x))
  // (importance weights, which favour exploration)
  if (this->asymmetric)
    for (size_t j = 0; j < n; ++j)
      if (log_targets(j) > -arma::datum::inf)
        log_targets(j) = log_targets(j) - this->proposal->evaluate_kernel(tries[j], current);
  const double log_numerator = log_sum_exp(log_targets);
  if (log_numerator == -arma::datum::inf)
    return -arma::datum::inf; // (every try outside the support: rejected)
  // one of them, in proportion to pi
  const double u = runif(rng);
  double cumulative = 0.0;
  size_t chosen = n - 1;
  for (size_t j = 0; j < n; ++j)
  {
    cumulative += std::exp(log_targets(j) - log_numerator);
    if (u < cumulative)
    {
      chosen = j;
      break;
    }
  }
  while (log_targets(chosen) == -arma::datum::inf) // (rounding: never a try of density 0)
    chosen = (chosen == 0) ? n - 1 : chosen - 1;
  proposed = tries[chosen];
  // the reference points: n - 1 from y, and x itself
  arma::colvec log_references(n);
  if (this->parallel)
  {
    std::function<void(size_t, size_t, size_t)> body = [&](size_t g, size_t a, size_t b) {
      for (size_t j = a; j < b; ++j)
      {
        Particle reference = this->proposal->move(streams[n - 1 + j], proposed, index);
        log_references(j) = reference.evaluate_likelihoods(index);
        if (std::isnan(log_references(j)))
          log_references(j) = -arma::datum::inf;
        if (this->asymmetric && (log_references(j) > -arma::datum::inf))
          log_references(j) = log_references(j) - this->proposal->evaluate_kernel(reference, proposed);
      }
    };
    run_chunk_groups(0, n - 1, true, this->threads, body);
  }
  else
  for (size_t j = 0; j + 1 < n; ++j)
  {
    Particle reference = this->proposal->move(rng, proposed, index);
    log_references(j) = reference.evaluate_likelihoods(index);
    if (std::isnan(log_references(j)))
      log_references(j) = -arma::datum::inf;
    if (this->asymmetric && (log_references(j) > -arma::datum::inf))
      log_references(j) = log_references(j) - this->proposal->evaluate_kernel(reference, proposed); // (C542: / q(y, x*_j))
  }
  log_references(n - 1) = current.get_cached_likelihoods(index);
  if (this->asymmetric && (log_references(n - 1) > -arma::datum::inf))
    log_references(n - 1) = log_references(n - 1) - this->proposal->evaluate_kernel(current, proposed); // (/ q(y, x))
  const double log_denominator = log_sum_exp(log_references);
  if (log_denominator == -arma::datum::inf)
    return arma::datum::inf; // (x of density 0: accepted)
  return log_numerator - log_denominator;
}

// (C519) the rule: stop at the first i >= 2 with sum_{j<=i} pi(z_j) / pi(start)
// >= threshold, or at i = max_tries
size_t MultipleTryStep::stop_index(const std::vector<double> &log_targets, double log_pi_start) const
{
  const double log_threshold = std::log(this->threshold);
  double top = -arma::datum::inf, sum = 0.0; // (the running sum, scaled by exp(top))
  for (size_t i = 0; i < log_targets.size(); ++i)
  {
    const double l = log_targets[i];
    if (l > top)
    {
      sum = sum*std::exp(top - l) + 1.0;
      top = l;
    }
    else if (l > -arma::datum::inf)
      sum += std::exp(l - top);
    const double log_sum = (top == -arma::datum::inf) ? -arma::datum::inf : top + std::log(sum);
    if ((i + 1 >= 2) && ((log_sum - log_pi_start >= log_threshold) || (i + 1 >= this->tries)))
      return i + 1;
  }
  return 0; // (not stopped yet)
}

// (C519) the stopping-time form, with w = pi (q symmetric):
//  forward: tries y_1, y_2, ... from x until the rule stops them at n;
//           y = y_l, l in [n - 1] with P(l) proportional to pi(y_l);
//  reverse: x*_1 = x, then x*_2, ... from y until the rule (from y) stops at m;
//           k uniform in [m - 1];
//  log r = log sum_{j<n} pi(y_j) - log sum_{j<m} pi(x*_j) + log(m - 1) - log(n - 1),
//  and r = 0 unless the forward tries with y swapped to the front still stop
//  at n (from x) and the reverse with x swapped to position k still stop at m
//  (from y): the swaps are the involution's, and a running-sum rule can stop
//  a swapped sequence earlier. Checked exact by enumeration
//  (dev/checks/stopping_time_mtm_enumeration.R).
double MultipleTryStep::draw_adaptive(RandomNumberGenerator &rng,
                                      const Index* index,
                                      const Particle &current,
                                      Particle &proposed) const
{
  const double log_pi_x = current.get_cached_likelihoods(index);
  auto finite_or_minus_inf = [](double l) { return std::isnan(l) ? -arma::datum::inf : l; };
  // forward tries from x (the first is the move's own draw)
  std::vector<Particle> forward;
  std::vector<double> log_forward;
  forward.push_back(proposed);
  log_forward.push_back(finite_or_minus_inf(forward.back().evaluate_likelihoods(index)));
  while (this->stop_index(log_forward, log_pi_x) == 0)
  {
    forward.push_back(this->proposal->move(rng, current, index));
    log_forward.push_back(finite_or_minus_inf(forward.back().evaluate_likelihoods(index)));
  }
  const size_t n = log_forward.size();
  // y among the first n - 1, in proportion to pi
  arma::colvec selectable(n - 1);
  for (size_t j = 0; j + 1 < n; ++j)
    selectable(j) = log_forward[j];
  const double log_forward_sum = log_sum_exp(selectable);
  if (log_forward_sum == -arma::datum::inf)
    return -arma::datum::inf;
  const double u = runif(rng);
  double cumulative = 0.0;
  size_t l = n - 2;
  for (size_t j = 0; j + 1 < n; ++j)
  {
    cumulative += std::exp(selectable(j) - log_forward_sum);
    if (u < cumulative)
    {
      l = j;
      break;
    }
  }
  while (selectable(l) == -arma::datum::inf)
    l = (l == 0) ? n - 2 : l - 1;
  proposed = forward[l];
  const double log_pi_y = log_forward[l];
  // reverse tries from y, x first
  std::vector<double> log_reverse(1, log_pi_x);
  while (this->stop_index(log_reverse, log_pi_y) == 0)
  {
    Particle reference = this->proposal->move(rng, proposed, index);
    log_reverse.push_back(finite_or_minus_inf(reference.evaluate_likelihoods(index)));
  }
  const size_t m = log_reverse.size();
  const size_t k = size_t(std::floor(runif(rng)*double(m - 1))); // (0-based, uniform in [m - 1])
  // the swapped sequences must stop where these did
  std::vector<double> swapped_forward = log_forward, swapped_reverse = log_reverse;
  std::swap(swapped_forward[0], swapped_forward[l]);
  std::swap(swapped_reverse[0], swapped_reverse[std::min(k, m - 2)]);
  if ((this->stop_index(swapped_forward, log_pi_x) != n) || (this->stop_index(swapped_reverse, log_pi_y) != m))
    return -arma::datum::inf;
  arma::colvec reverse_selectable(m - 1);
  for (size_t j = 0; j + 1 < m; ++j)
    reverse_selectable(j) = log_reverse[j];
  const double log_reverse_sum = log_sum_exp(reverse_selectable);
  if (log_reverse_sum == -arma::datum::inf)
    return arma::datum::inf;
  return log_forward_sum - log_reverse_sum + std::log(double(m - 1)) - std::log(double(n - 1));
}

}
