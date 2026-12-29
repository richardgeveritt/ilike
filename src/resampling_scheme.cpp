#include "resampling_scheme.h"
#include "hooks.h"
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
  ilike::stop(who + ": resampling_scheme = " + name + " is not a resampling scheme; use multinomial, stratified, systematic or residual.");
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
                                    std::vector<size_t> &ancestors,
                                    size_t draws_in)
{
  // (C385) M draws from the N weights (M = N unless given: waste-free
  // chains draw M ancestors for their M chains); with M = N exactly as before
  const size_t N = W.n_elem;
  const size_t M = (draws_in == 0) ? N : draws_in;
  const arma::colvec cumulative = arma::cumsum(W);
  ancestors.assign(M, 0);
  if ((N == 0) || (M == 0))
    return;
  const double n1 = double(M)*W[0];
  switch (scheme)
  {
    case ResamplingScheme::multinomial:
    {
      // (CS2) the others independently by the weights
      for (size_t i = 1; i < M; ++i)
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
      std::vector<double> v(M);
      for (size_t i = 0; i < M; ++i)
        v[i] = (U + double(i))/double(M);
      ancestors_of_sorted_points(cumulative, v, ancestors);
      cycle_reference_to_front(rng, ancestors);
      return;
    }
    case ResamplingScheme::stratified:
    {
      // only the stratum at the edge of 0's interval is tilted (strata
      // before it lie inside the interval, those after it outside)
      const size_t edge = (n1 <= 1.0) ? 0 : size_t(std::floor(n1));
      std::vector<double> v(M);
      for (size_t i = 0; i < M; ++i)
        v[i] = (((i == edge) ? tilted_uniform(rng, n1) : runif(rng)) + double(i))/double(M);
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
      residual_parts(W, M, fixed, remainders);
      const size_t f0 = size_t(std::count(fixed.begin(), fixed.end(), size_t(0)));
      const bool reference_fixed = (runif(rng)*n1 < double(f0));
      size_t draws = M - fixed.size();
      std::vector<size_t> rest;
      rest.reserve(M - 1);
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
      for (size_t i = 1; i < M; ++i)
        ancestors[i] = (i - 1 < rest.size()) ? rest[i - 1] : 0;
      return;
    }
  }
}


// (UM-20) tilted_uniform with its two uniforms given: c chooses the part,
// u places the point in it (the same law)
static double tilted_uniform_of(double c, double u, double n1)
{
  if (n1 <= 1.0)
    return n1*u;
  const double k = std::floor(n1), r = n1 - k;
  if (c < r*(k + 1.0)/n1)
    return r*u;
  return r + (1.0 - r)*u;
}

void coupled_conditional_resample_ancestors(ResamplingScheme scheme,
                                            const arma::colvec &W,
                                            RandomNumberGenerator &common,
                                            RandomNumberGenerator &extra,
                                            std::vector<size_t> &ancestors,
                                            size_t draws_in)
{
  // (UM-21) M draws from the N weights (M = N unless given)
  const size_t N = W.n_elem;
  const size_t M = (draws_in == 0) ? N : draws_in;
  ancestors.assign(M, 0);
  if ((N == 0) || (M == 0))
    return;
  const arma::colvec cumulative = arma::cumsum(W);
  const double n1 = double(M)*W[0];
  std::vector<size_t> all;
  switch (scheme)
  {
    case ResamplingScheme::multinomial:
    {
      for (size_t i = 1; i < M; ++i)
        ancestors[i] = first_at_least(cumulative, runif(common));
      std::sort(ancestors.begin() + 1, ancestors.end());
      return;
    }
    case ResamplingScheme::systematic:
    {
      const double u = runif(common), c = runif(extra);
      const double U = tilted_uniform_of(c, u, n1);
      std::vector<double> v(M);
      for (size_t i = 0; i < M; ++i)
        v[i] = (U + double(i))/double(M);
      ancestors_of_sorted_points(cumulative, v, all);
      break;
    }
    case ResamplingScheme::stratified:
    {
      // one uniform per stratum from common, in order; the stratum at the
      // edge of 0's interval tilted, its choice from extra
      const size_t edge = (n1 <= 1.0) ? 0 : size_t(std::floor(n1));
      const double c = runif(extra);
      std::vector<double> v(M);
      for (size_t i = 0; i < M; ++i)
      {
        const double u = runif(common);
        v[i] = (((i == edge) ? tilted_uniform_of(c, u, n1) : u) + double(i))/double(M);
      }
      ancestors_of_sorted_points(cumulative, v, all);
      break;
    }
    case ResamplingScheme::residual:
    {
      // (as conditional_resample_ancestors) the reference one of 0's fixed
      // copies with probability floor(N W^0)/(N W^0), else one of the drawn
      // ones; the drawn ones from common, in order
      arma::colvec remainders;
      residual_parts(W, M, all, remainders);
      const size_t f0 = size_t(std::count(all.begin(), all.end(), size_t(0)));
      const bool reference_fixed = (runif(extra)*n1 < double(f0));
      size_t draws = M - all.size();
      if (!reference_fixed)
        draws = (draws > 0) ? draws - 1 : 0;
      if (draws > 0)
      {
        const arma::colvec r_cumulative = arma::cumsum(remainders/arma::accu(remainders));
        for (size_t i = 0; i < draws; ++i)
          all.push_back(first_at_least(r_cumulative, runif(common)));
      }
      // the reference's copy of 0 (removed below) added when it is a drawn one
      if (!reference_fixed)
        all.push_back(0);
      break;
    }
  }
  // the others: every ancestor but one copy of 0 (the reference's), sorted
  std::sort(all.begin(), all.end());
  if (all.empty() || (all[0] != 0))
  {
    // (rounding at the edge of 0's interval, of probability zero)
    if (all.empty())
      all.push_back(0);
    else
      all[0] = 0;
    std::sort(all.begin(), all.end());
  }
  all.resize(M, all.back());
  for (size_t i = 1; i < M; ++i)
    ancestors[i] = all[i];
}

// (UM-21) as conditional_resample_ancestors_at, with the uniforms of the
// points from common (in a fixed order) and the choices from extra; the law
// of the multiset is that function's (a uniform that the tilted draw would
// have replaced by a fresh one is used to place the point instead: it is
// uniform and used for nothing else)
void coupled_conditional_resample_ancestors_at(ResamplingScheme scheme,
                                               const arma::colvec &W,
                                               size_t reference,
                                               RandomNumberGenerator &common,
                                               RandomNumberGenerator &extra,
                                               std::vector<size_t> &ancestors,
                                               size_t draws_in)
{
  const size_t N = W.n_elem;
  const size_t M = (draws_in == 0) ? N : draws_in;
  const size_t r = reference;
  if ((N == 0) || (M == 0))
  {
    ancestors.assign(M, 0);
    return;
  }
  if ((r == 0) || (scheme == ResamplingScheme::multinomial) || (scheme == ResamplingScheme::residual))
  {
    // (as conditional_resample_ancestors_at: r and 0 swap labels, which these
    // schemes do not see; with r = 0 any scheme is the version above)
    arma::colvec swapped = W;
    std::swap(swapped[0], swapped[r]);
    std::vector<size_t> drawn;
    coupled_conditional_resample_ancestors(scheme, swapped, common, extra, drawn, M);
    ancestors.resize(M);
    for (size_t m = 0; m < M; ++m)
      ancestors[m] = (drawn[m] == 0) ? r : ((drawn[m] == r) ? 0 : drawn[m]);
    std::sort(ancestors.begin() + 1, ancestors.end());
    return;
  }
  const arma::colvec cumulative = arma::cumsum(W);
  const double L = double(M)*cumulative[r - 1];
  const double R = double(M)*cumulative[r];
  std::vector<double> v(M);
  if (scheme == ResamplingScheme::systematic)
  {
    auto copies = [&](double U) { return std::ceil(R - U) - std::ceil(L - U); };
    std::vector<double> cuts = {0.0, L - std::floor(L), R - std::floor(R), 1.0};
    std::sort(cuts.begin(), cuts.end());
    std::vector<double> mass(3);
    double total = 0.0;
    for (size_t j = 0; j < 3; ++j)
    {
      const double length = cuts[j + 1] - cuts[j];
      mass[j] = (length > 0.0) ? length*std::max(0.0, copies(0.5*(cuts[j] + cuts[j + 1]))) : 0.0;
      total += mass[j];
    }
    const double u = runif(common);
    double pick = runif(extra)*total;
    size_t j = 0;
    while ((j < 2) && (pick >= mass[j]))
    {
      pick -= mass[j];
      ++j;
    }
    const double U = cuts[j] + (cuts[j + 1] - cuts[j])*u;
    for (size_t i = 0; i < M; ++i)
      v[i] = (U + double(i))/double(M);
  }
  else
  {
    // stratified
    std::vector<double> u(M);
    for (size_t i = 0; i < M; ++i)
      u[i] = runif(common);
    const double pick_uniform = runif(extra);
    const size_t a = size_t(std::floor(L));
    const size_t b = size_t(std::floor(R));
    if (a == b)
    {
      if (a < M)
        u[a] = (L - double(a)) + (R - L)*u[a];
    }
    else
    {
      const bool left_partial = (L != std::floor(L));
      const bool right_partial = (R != std::floor(R)) && (b < M);
      const double first_full = left_partial ? double(a + 1) : double(a);
      const double k = std::max(0.0, double(b) - first_full);
      const double p_l = left_partial ? 1.0 - (L - double(a)) : 0.0;
      const double p_r = right_partial ? (R - double(b)) : 0.0;
      double mass[4];
      for (int xl = 0; xl < 2; ++xl)
        for (int xr = 0; xr < 2; ++xr)
          mass[2*xl + xr] = (k + xl + xr)*(xl ? p_l : 1.0 - p_l)*(xr ? p_r : 1.0 - p_r);
      const double total = mass[0] + mass[1] + mass[2] + mass[3];
      double pick = pick_uniform*total;
      int c = 0;
      while ((c < 3) && (pick >= mass[c]))
      {
        pick -= mass[c];
        ++c;
      }
      const int xl = c/2, xr = c % 2;
      if (left_partial)
        u[a] = xl ? (L - double(a)) + p_l*u[a] : (L - double(a))*u[a];
      if (right_partial)
        u[b] = xr ? p_r*u[b] : p_r + (1.0 - p_r)*u[b];
    }
    for (size_t i = 0; i < M; ++i)
      v[i] = (u[i] + double(i))/double(M);
  }
  std::vector<size_t> all;
  ancestors_of_sorted_points(cumulative, v, all);
  // draw 0 is r; the others every ancestor but one copy of r, sorted
  ancestors.assign(M, r);
  bool removed = false;
  size_t i = 1;
  for (size_t m = 0; m < M; ++m)
  {
    if (!removed && (all[m] == r))
    {
      removed = true;
      continue;
    }
    if (i < M)
      ancestors[i++] = all[m];
  }
  std::sort(ancestors.begin() + 1, ancestors.end());
}

// (C385, dev/algorithms/conditional-smc.md D1) the conditional version with
// the reference at any position r of the weights' order, for a population
// whose order is not the reference's (waste-free chains: the reference's row
// is wherever the reference chain put it). The scheme is the unconditional
// one on the given order; conditioning on "draw 0's ancestor is r" tilts its
// randomness by the number of copies of r it gives, and draw 0 is then one of
// those copies, chosen uniformly (the other draws are exchangeable: their
// positions are put in a uniformly random order). Multinomial and residual do not depend on the
// order: r and 0 swap labels and the version with the reference first is
// used. Systematic: U has density proportional to the number of copies of r,
// n(U) = ceil(R - U) - ceil(L - U) with [L, R) = M [C_{r-1}, C_r), piecewise
// constant between the fractional parts of L and R. Stratified: the strata
// inside [L, R) always give a copy; the stratum straddling L gives one with
// probability p_l = 1 - (L - floor(L)), the one straddling R with p_r =
// R - floor(R), independently; (x_l, x_r) are drawn with probabilities
// proportional to (k + x_l + x_r) P(x_l) P(x_r), k the inner count (when L and
// R fall in one stratum, its uniform is drawn in [L, R)), and the edge
// uniforms in the parts their outcomes give.
// the draws after the first put in a uniformly random order: the
// population's order is the next generation's (waste-free chains fill its
// rows in turn), which an order-dependent scheme reads there; the theory
// takes the labels to be uniformly permuted (Chopin & Singh's cycle). Without
// it, stratified waste-free conditional runs came out biased (u's mean 0.8%
// low, z about -3 pooled over seven runs).
static void shuffle_after_first(RandomNumberGenerator &rng, std::vector<size_t> &ancestors)
{
  const size_t M = ancestors.size();
  for (size_t i = M; i > 2; --i)
  {
    const size_t j = 1 + std::min(size_t(runif(rng)*double(i - 1)), i - 2);
    std::swap(ancestors[i - 1], ancestors[j]);
  }
}

void conditional_resample_ancestors_at(ResamplingScheme scheme,
                                       const arma::colvec &W,
                                       size_t reference,
                                       RandomNumberGenerator &rng,
                                       std::vector<size_t> &ancestors,
                                       size_t draws_in)
{
  const size_t N = W.n_elem;
  const size_t M = (draws_in == 0) ? N : draws_in;
  const size_t r = reference;
  if ((scheme == ResamplingScheme::multinomial) || (scheme == ResamplingScheme::residual))
  {
    arma::colvec swapped = W;
    std::swap(swapped[0], swapped[r]);
    std::vector<size_t> drawn;
    conditional_resample_ancestors(scheme, swapped, rng, drawn, M);
    ancestors.resize(M);
    for (size_t m = 0; m < M; ++m)
      ancestors[m] = (drawn[m] == 0) ? r : ((drawn[m] == r) ? 0 : drawn[m]);
    shuffle_after_first(rng, ancestors);
    return;
  }
  const arma::colvec cumulative = arma::cumsum(W);
  const double L = double(M)*((r == 0) ? 0.0 : cumulative[r - 1]);
  const double R = double(M)*cumulative[r];
  std::vector<double> v(M);
  if (scheme == ResamplingScheme::systematic)
  {
    auto copies = [&](double U) { return std::ceil(R - U) - std::ceil(L - U); };
    std::vector<double> cuts = {0.0, L - std::floor(L), R - std::floor(R), 1.0};
    std::sort(cuts.begin(), cuts.end());
    std::vector<double> mass(3);
    double total = 0.0;
    for (size_t j = 0; j < 3; ++j)
    {
      const double length = cuts[j + 1] - cuts[j];
      mass[j] = (length > 0.0) ? length*std::max(0.0, copies(0.5*(cuts[j] + cuts[j + 1]))) : 0.0;
      total += mass[j];
    }
    double pick = runif(rng)*total;
    size_t j = 0;
    while ((j < 2) && (pick >= mass[j]))
    {
      pick -= mass[j];
      ++j;
    }
    const double U = cuts[j] + (cuts[j + 1] - cuts[j])*runif(rng);
    for (size_t i = 0; i < M; ++i)
      v[i] = (U + double(i))/double(M);
  }
  else
  {
    // stratified
    std::vector<double> u(M);
    for (size_t i = 0; i < M; ++i)
      u[i] = runif(rng);
    const size_t a = size_t(std::floor(L));
    const size_t b = size_t(std::floor(R));
    if (a == b)
    {
      // [L, R) inside stratum a: its uniform in [L - a, R - a)
      u[a] = (L - double(a)) + (R - L)*runif(rng);
    }
    else
    {
      const bool left_partial = (L != std::floor(L));
      const bool right_partial = (R != std::floor(R)) && (b < M);
      const double first_full = left_partial ? double(a + 1) : double(a);
      const double k = std::max(0.0, double(b) - first_full);
      const double p_l = left_partial ? 1.0 - (L - double(a)) : 0.0;
      const double p_r = right_partial ? (R - double(b)) : 0.0;
      // (x_l, x_r) with probabilities proportional to (k + x_l + x_r) P(x_l) P(x_r)
      double mass[4];
      for (int xl = 0; xl < 2; ++xl)
        for (int xr = 0; xr < 2; ++xr)
          mass[2*xl + xr] = (k + xl + xr)*(xl ? p_l : 1.0 - p_l)*(xr ? p_r : 1.0 - p_r);
      const double total = mass[0] + mass[1] + mass[2] + mass[3];
      double pick = runif(rng)*total;
      int c = 0;
      while ((c < 3) && (pick >= mass[c]))
      {
        pick -= mass[c];
        ++c;
      }
      const int xl = c/2, xr = c % 2;
      if (left_partial)
        u[a] = xl ? (L - double(a)) + p_l*runif(rng) : (L - double(a))*runif(rng);
      if (right_partial)
        u[b] = xr ? p_r*runif(rng) : p_r + (1.0 - p_r)*runif(rng);
    }
    for (size_t i = 0; i < M; ++i)
      v[i] = (u[i] + double(i))/double(M);
  }
  ancestors_of_sorted_points(cumulative, v, ancestors);
  // draw 0: one of r's copies, chosen uniformly
  std::vector<size_t> positions;
  for (size_t m = 0; m < M; ++m)
    if (ancestors[m] == r)
      positions.push_back(m);
  if (positions.empty())
  {
    // (rounding at the edge of r's interval, of probability zero)
    ancestors[0] = r;
    return;
  }
  const size_t j = positions[std::min(size_t(runif(rng)*double(positions.size())), positions.size() - 1)];
  std::swap(ancestors[0], ancestors[j]);
  shuffle_after_first(rng, ancestors);
}

}
