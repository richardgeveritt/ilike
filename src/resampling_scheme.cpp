#include "resampling_scheme.h"
#include <algorithm>
#include <cmath>

namespace ilike
{

ResamplingScheme resampling_scheme_from_name(const std::string &name, const std::string &who)
{
  if (name == "multinomial")
    return ResamplingScheme::multinomial;
  if (name == "stratified")
    return ResamplingScheme::stratified;
  if (name == "systematic")
    return ResamplingScheme::systematic;
  if (name == "residual")
    return ResamplingScheme::residual;
  Rcpp::stop(who + ": resampling_scheme = " + name + " is not a resampling scheme; use multinomial, stratified, systematic or residual.");
}

std::string resampling_scheme_name(ResamplingScheme scheme)
{
  switch (scheme)
  {
    case ResamplingScheme::multinomial: return "multinomial";
    case ResamplingScheme::stratified: return "stratified";
    case ResamplingScheme::systematic: return "systematic";
    case ResamplingScheme::residual: return "residual";
  }
  return "stratified";
}

// the first index j with cumulative[j] >= v (the last if rounding leaves the
// cumulative sum below v)
static size_t first_at_least(const arma::colvec &cumulative, double v)
{
  const size_t N = cumulative.n_elem;
  size_t j = size_t(std::lower_bound(cumulative.begin(), cumulative.end(), v) - cumulative.begin());
  return std::min(j, N - 1);
}

// increasing points v[0] <= v[1] <= ... matched to ancestors in one pass
static void ancestors_of_sorted_points(const arma::colvec &cumulative, const std::vector<double> &v, std::vector<size_t> &ancestors)
{
  const size_t N = cumulative.n_elem;
  ancestors.resize(v.size());
  size_t j = 0;
  for (size_t i = 0; i < v.size(); ++i)
  {
    while ((j + 1 < N) && (cumulative[j] < v[i]))
      j = j + 1;
    ancestors[i] = j;
  }
}

// the residual scheme's fixed copies, floor(M W^m) of each m in order, and
// the remainders M W^m - floor(M W^m) (which sum to the number still to draw)
static void residual_parts(const arma::colvec &W, size_t M, std::vector<size_t> &fixed, arma::colvec &remainders)
{
  const size_t N = W.n_elem;
  fixed.clear();
  fixed.reserve(M);
  remainders.set_size(N);
  for (size_t m = 0; m < N; ++m)
  {
    const double nw = double(M)*W[m];
    const double copies = std::floor(nw);
    remainders[m] = nw - copies;
    for (size_t c = 0; (c < size_t(copies)) && (fixed.size() < M); ++c)
      fixed.push_back(m);
  }
}

std::vector<size_t> resample_ancestors(ResamplingScheme scheme,
                                       const arma::colvec &W,
                                       const arma::colvec &u,
                                       size_t M)
{
  const arma::colvec cumulative = arma::cumsum(W);
  std::vector<size_t> ancestors;
  switch (scheme)
  {
    case ResamplingScheme::multinomial:
    {
      ancestors.resize(M);
      for (size_t i = 0; i < M; ++i)
        ancestors[i] = first_at_least(cumulative, u[i]);
      return ancestors;
    }
    case ResamplingScheme::stratified:
    {
      std::vector<double> v(M);
      for (size_t i = 0; i < M; ++i)
        v[i] = (u[i] + double(i))/double(M);
      ancestors_of_sorted_points(cumulative, v, ancestors);
      return ancestors;
    }
    case ResamplingScheme::systematic:
    {
      std::vector<double> v(M);
      for (size_t i = 0; i < M; ++i)
        v[i] = (u[0] + double(i))/double(M);
      ancestors_of_sorted_points(cumulative, v, ancestors);
      return ancestors;
    }
    case ResamplingScheme::residual:
    {
      arma::colvec remainders;
      residual_parts(W, M, ancestors, remainders);
      const size_t R = M - ancestors.size();
      if (R > 0)
      {
        const arma::colvec r_cumulative = arma::cumsum(remainders/arma::accu(remainders));
        for (size_t i = 0; i < R; ++i)
          ancestors.push_back(first_at_least(r_cumulative, u[i]));
      }
      return ancestors;
    }
  }
  return ancestors;
}

// (stratified and systematic, conditional) the uniform of the stratum that
// decides whether the reference's ancestor 0 gets its last copy, drawn given
// that the reference is one of 0's copies: the probability of each outcome is
// tilted by the number of copies it gives (Chopin & Singh 2015, Algorithm 4).
// With n1 = N W^0 <= 1 the stratum is the first and must give the copy:
// U ~ U[0, n1]. Otherwise, with k = floor(n1) and r = n1 - k, stratum k gives
// a copy iff U < r (k + 1 copies, else k): U ~ U[0, r] with probability
// r (k + 1)/n1, else U ~ U[r, 1].
static double tilted_uniform(RandomNumberGenerator &rng, double n1)
{
  if (n1 <= 1.0)
    return n1*runif(rng);
  const double k = std::floor(n1), r = n1 - k;
  if (runif(rng) < r*(k + 1.0)/n1)
    return r*runif(rng);
  return r + (1.0 - r)*runif(rng);
}

// the reference put at position 0: a copy of ancestor 0 chosen uniformly and
// the labels cycled to bring it to the front (the other positions' order is
// not read later)
static void cycle_reference_to_front(RandomNumberGenerator &rng, std::vector<size_t> &ancestors)
{
  const size_t N = ancestors.size();
  size_t copies = 0;
  while ((copies < N) && (ancestors[copies] == 0))
    ++copies;
  if (copies == 0)
  {
    // (rounding at the edge of 0's interval, of probability zero)
    ancestors[0] = 0;
    copies = 1;
  }
  const size_t j = std::min(size_t(runif(rng)*double(copies)), copies - 1);
  if (j == 0)
    return;
  std::vector<size_t> cycled(N);
  for (size_t i = 0; i < N; ++i)
    cycled[i] = ancestors[(j + i) % N];
  ancestors.swap(cycled);
}

void conditional_resample_ancestors(ResamplingScheme scheme,
                                    const arma::colvec &W,
                                    RandomNumberGenerator &rng,
                                    std::vector<size_t> &ancestors)
{
  const size_t N = W.n_elem;
  const arma::colvec cumulative = arma::cumsum(W);
  ancestors.assign(N, 0);
  if (N == 0)
    return;
  const double n1 = double(N)*W[0];
  switch (scheme)
  {
    case ResamplingScheme::multinomial:
    {
      // (CS2) the others independently by the weights
      for (size_t i = 1; i < N; ++i)
      {
        double v = runif(rng);
        size_t k = 0;
        while ((k + 1 < N) && (v >= cumulative[k]))
          ++k;
        ancestors[i] = k;
      }
      return;
    }
    case ResamplingScheme::systematic:
    {
      const double U = tilted_uniform(rng, n1);
      std::vector<double> v(N);
      for (size_t i = 0; i < N; ++i)
        v[i] = (U + double(i))/double(N);
      ancestors_of_sorted_points(cumulative, v, ancestors);
      cycle_reference_to_front(rng, ancestors);
      return;
    }
    case ResamplingScheme::stratified:
    {
      // only the stratum at the edge of 0's interval is tilted (strata
      // before it lie inside the interval, those after it outside)
      const size_t edge = (n1 <= 1.0) ? 0 : size_t(std::floor(n1));
      std::vector<double> v(N);
      for (size_t i = 0; i < N; ++i)
        v[i] = (((i == edge) ? tilted_uniform(rng, n1) : runif(rng)) + double(i))/double(N);
      ancestors_of_sorted_points(cumulative, v, ancestors);
      cycle_reference_to_front(rng, ancestors);
      return;
    }
    case ResamplingScheme::residual:
    {
      // (Chopin & Singh 2015, Algorithm 2) the reference is one of 0's fixed
      // copies with probability floor(N W^0)/(N W^0), else one of the drawn
      // ones; the rest as residual resampling, one copy fewer
      std::vector<size_t> fixed;
      arma::colvec remainders;
      residual_parts(W, N, fixed, remainders);
      const size_t f0 = size_t(std::count(fixed.begin(), fixed.end(), size_t(0)));
      const bool reference_fixed = (runif(rng)*n1 < double(f0));
      size_t draws = N - fixed.size();
      std::vector<size_t> rest;
      rest.reserve(N - 1);
      bool removed = false;
      for (size_t a : fixed)
      {
        if (reference_fixed && !removed && (a == 0))
        {
          removed = true;
          continue;
        }
        rest.push_back(a);
      }
      if (!reference_fixed)
        draws = (draws > 0) ? draws - 1 : 0;
      if (draws > 0)
      {
        const arma::colvec r_cumulative = arma::cumsum(remainders/arma::accu(remainders));
        for (size_t i = 0; i < draws; ++i)
          rest.push_back(first_at_least(r_cumulative, runif(rng)));
      }
      for (size_t i = 1; i < N; ++i)
        ancestors[i] = (i - 1 < rest.size()) ? rest[i - 1] : 0;
      return;
    }
  }
}

}
