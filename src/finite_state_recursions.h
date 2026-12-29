#ifndef FINITESTATERECURSIONS_H
#define FINITESTATERECURSIONS_H

#include "linear_algebra.h"
#include <cmath>
#include <limits>
#include <vector>
#include "distributions.h"

namespace ilike
{

// (FS1, dev/algorithms/state-space.md FS) the forward algorithm for a state
// with finitely many values, in its scaled form. After time t, alpha holds the
// filtering distribution p(x_t = j | y_1..t) (summing to 1), and
// log_likelihood holds log p(y_1..t). Each time's terms come in on the log
// scale; before exponentiating, the largest term with positive weight is
// taken out (m_t), so extreme log densities neither underflow nor overflow,
// and the normalising constant c_t of each step is added back as
// log c_t + m_t. Exact: no Monte Carlo, no truncation.
// Not named "HMM...": HMMFactors etc. are the general state-space structure.
class ForwardRecursion
{
public:

  // the first time: log_terms(j) = log p(x_1 = j) + log g_1(y_1 | x_1 = j)
  void start(const arma::colvec &log_terms)
  {
    this->log_likelihood = 0.0;
    this->absorb(arma::colvec(log_terms.n_elem, arma::fill::ones), log_terms);
  }

  // a later time: P(i, j) = p(x_t = j | x_{t-1} = i) and
  // log_emissions(j) = log g_t(y_t | x_t = j)
  void step(const arma::mat &P, const arma::colvec &log_emissions)
  {
    if (this->impossible())
      return;
    this->absorb(P.t()*this->alpha, log_emissions);
  }

  // (FS8) a constant taken out of a step's terms (the lagged measurements'
  // largest log value), added back
  void add_log_constant(double c) { if (!this->impossible()) this->log_likelihood = this->log_likelihood + c; }

  bool impossible() const { return this->log_likelihood == -arma::datum::inf; }
  double get_log_likelihood() const { return this->log_likelihood; }
  const arma::colvec& filtering() const { return this->alpha; }

private:

  // alpha_t(j) proportional to weights(j) exp(log_terms(j))
  void absorb(const arma::colvec &weights, const arma::colvec &log_terms)
  {
    double m = -arma::datum::inf;
    for (arma::uword j = 0; j < log_terms.n_elem; ++j)
    {
      if (std::isnan(log_terms(j)))
      {
        this->log_likelihood = std::numeric_limits<double>::quiet_NaN();
        return;
      }
      if ((weights(j) > 0.0) && (log_terms(j) > m))
        m = log_terms(j);
    }
    if (m == arma::datum::inf)
    {
      this->log_likelihood = arma::datum::inf;
      return;
    }
    if (m == -arma::datum::inf)
    {
      this->log_likelihood = -arma::datum::inf;
      return;
    }
    arma::colvec scaled(log_terms.n_elem);
    for (arma::uword j = 0; j < log_terms.n_elem; ++j)
      scaled(j) = (weights(j) > 0.0) ? weights(j)*std::exp(log_terms(j) - m) : 0.0;
    const double c = arma::accu(scaled);
    if (!(c > 0.0))
    {
      this->log_likelihood = -arma::datum::inf;
      return;
    }
    this->alpha = scaled/c;
    this->log_likelihood = this->log_likelihood + m + std::log(c);
  }

  arma::colvec alpha;
  double log_likelihood = 0.0;
};

// (FS2) a value 0..K-1 drawn with probabilities proportional to weights (one uniform)
inline size_t draw_finite_state(RandomNumberGenerator &rng, const arma::colvec &weights)
{
  const double total = arma::accu(weights);
  const double u = runif(rng)*total;
  double cumulative = 0.0;
  for (arma::uword j = 0; j < weights.n_elem; ++j)
  {
    cumulative = cumulative + weights(j);
    if ((u < cumulative) && (weights(j) > 0.0))
      return j;
  }
  // (rounding: the last value with positive weight)
  for (arma::uword j = weights.n_elem; j > 0; --j)
    if (weights(j - 1) > 0.0)
      return j - 1;
  return weights.n_elem - 1;
}

// (FS2) backward sampling (forward filtering, backward sampling): a path
// x_1..T from p(x_1..T | y_1..T), given the filtering distributions alpha_t
// and the transition matrices (transitions[t] takes x_{t-1} to x_t; [0] is
// not used): x_T ~ alpha_T, then x_t ~ alpha_t(i) P_{t+1}(i, x_{t+1}).
// Values 1..K.
inline arma::colvec backward_sample_finite_state(RandomNumberGenerator &rng,
                                                 const std::vector<arma::colvec> &filtering,
                                                 const std::vector<arma::mat> &transitions)
{
  const size_t T = filtering.size();
  arma::colvec path(T);
  size_t next = draw_finite_state(rng, filtering[T - 1]);
  path(T - 1) = double(next + 1);
  for (size_t t = T - 1; t > 0; --t)
  {
    const arma::colvec weights = filtering[t - 1] % transitions[t].col(next);
    next = draw_finite_state(rng, weights);
    path(t - 1) = double(next + 1);
  }
  return path;
}

// (FS3) what forward_backward() reports at one value of the parameters:
// T x K matrices (one row per time) of the filtering distributions
// p(x_t | y_1..t) and the smoothing distributions p(x_t | y_1..T); K x K x
// (T - 1) pairwise distributions p(x_t = i, x_{t+1} = j | y_1..T) (only when
// asked); the most probable path (Viterbi), values 1..K; and log p(y_1..T)
struct FiniteStateSmoothing
{
  double log_likelihood = 0.0;
  arma::mat filtering;
  arma::mat smoothing;
  arma::cube pairwise;
  arma::colvec viterbi;
  // (FS11) a state of several variables: their names, and the Viterbi path
  // decoded into each one's values (one column each); smoothing, filtering and
  // pairwise are then over the joint values (the first variable varying fastest)
  std::vector<std::string> variables;
  arma::mat viterbi_values;
};

// (FS3) smoothing from the forward pass's filtering distributions and
// transition matrices alone (the backward pass in its "alpha-gamma" form,
// which needs no rescaled backward messages): gamma_T = alpha_T and
// gamma_t(i) = alpha_t(i) sum_j P_{t+1}(i, j) gamma_{t+1}(j) / pred_{t+1}(j),
// with pred_{t+1}(j) = sum_k alpha_t(k) P_{t+1}(k, j), the one-step
// prediction; xi_t(i, j) = alpha_t(i) P_{t+1}(i, j) gamma_{t+1}(j) / pred_{t+1}(j).
// A value with no predicted probability has no smoothed probability either
// (its ratio is taken as 0).
inline void smooth_finite_state(const std::vector<arma::colvec> &filtering,
                                const std::vector<arma::mat> &transitions,
                                bool pairwise,
                                FiniteStateSmoothing &out)
{
  const size_t T = filtering.size();
  const size_t K = filtering[0].n_elem;
  out.filtering.set_size(T, K);
  out.smoothing.set_size(T, K);
  for (size_t t = 0; t < T; ++t)
    out.filtering.row(t) = filtering[t].t();
  if (pairwise)
    out.pairwise.zeros(K, K, (T > 0) ? T - 1 : 0);
  arma::colvec gamma = filtering[T - 1];
  out.smoothing.row(T - 1) = gamma.t();
  for (size_t t = T - 1; t > 0; --t)
  {
    const arma::mat &P = transitions[t];
    const arma::colvec predicted = P.t()*filtering[t - 1];
    arma::colvec ratio(K, arma::fill::zeros);
    for (size_t j = 0; j < K; ++j)
      if (predicted(j) > 0.0)
        ratio(j) = gamma(j)/predicted(j);
    const arma::colvec previous = filtering[t - 1] % (P*ratio);
    if (pairwise)
      out.pairwise.slice(t - 1) = arma::diagmat(filtering[t - 1])*P*arma::diagmat(ratio);
    gamma = previous;
    out.smoothing.row(t - 1) = gamma.t();
  }
}

// (FS3) the most probable path argmax_x p(x | y_1..T) (Viterbi), from each
// time's log terms (log_terms[0]: log p(x_1) + log g_1; later: log g_t) and
// the transition matrices, by max-product in log space with back-pointers;
// ties go to the smaller value. Values 1..K.
inline arma::colvec viterbi_finite_state(const std::vector<arma::colvec> &log_terms,
                                         const std::vector<arma::mat> &transitions)
{
  const size_t T = log_terms.size();
  const size_t K = log_terms[0].n_elem;
  arma::colvec delta = log_terms[0];
  arma::umat from(K, T, arma::fill::zeros);
  for (size_t t = 1; t < T; ++t)
  {
    const arma::mat logP = arma::log(transitions[t]);
    arma::colvec next(K);
    for (size_t j = 0; j < K; ++j)
    {
      double best = -arma::datum::inf;
      arma::uword arg = 0;
      for (size_t i = 0; i < K; ++i)
      {
        const double value = delta(i) + logP(i, j);
        if (value > best)
        {
          best = value;
          arg = i;
        }
      }
      next(j) = best + log_terms[t](j);
      from(j, t) = arg;
    }
    delta = next;
  }
  arma::colvec path(T);
  arma::uword state = delta.index_max();
  path(T - 1) = double(state + 1);
  for (size_t t = T - 1; t > 0; --t)
  {
    state = from(state, t);
    path(t - 1) = double(state + 1);
  }
  return path;
}

}

#endif
