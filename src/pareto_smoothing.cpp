#include "pareto_smoothing.h"
#include "hooks.h"
#include <algorithm>
#include <functional>
#include <cmath>
#include <vector>
#include <utility>
#include <limits>

namespace ilike
{

// Zhang & Stephens (2009), as in the PSIS paper's reference code: the
// profile log-likelihood of theta = -k/sigma at m grid points spread by the
// first quartile and the largest exceedance; theta's posterior mean on the
// grid; k given theta; then k shrunk towards 0.5 by the weakly informative
// prior (as if 10 more observations had k = 0.5). x: exceedances, ascending.
// v: their weights, summing to 1, or empty for equal weights; n: the sample
// size (the number of exceedances, or their effective number when weighted).
// sigma (if not NULL): the scale, -k/theta with k before the prior's
// shrinkage, as the reference code's gpdfit gives it (for smoothing).
static double generalised_pareto_shape(const std::vector<double> &x,
                                       const std::vector<double> &v,
                                       double n,
                                       double *sigma = NULL)
{
  const size_t count = x.size();
  const bool weighted = !v.empty();
  // the mean of log1p(a x) over the exceedances
  auto mean_log1p = [&](double a) {
    double k = 0.0;
    if (weighted)
    {
      for (size_t i = 0; i < count; ++i)
        k += v[i]*std::log1p(a*x[i]);
    }
    else
    {
      for (size_t i = 0; i < count; ++i)
        k += std::log1p(a*x[i]);
      k /= double(count);
    }
    return k;
  };
  const double prior = 3.0;
  const size_t m = 30 + size_t(std::floor(std::sqrt(n)));
  // the first quartile: the floor(n/4 + 0.5)-th of n (by weight, when weighted)
  const size_t quartile = size_t(std::floor(n/4.0 + 0.5));
  if (quartile < 1)
    return arma::datum::nan;
  size_t star = quartile - 1;
  if (weighted)
  {
    const double target = (double(quartile)/n)*(1.0 - 1e-10);
    double cumulative = 0.0;
    star = count - 1;
    for (size_t i = 0; i < count; ++i)
    {
      cumulative += v[i];
      if (cumulative >= target)
      {
        star = i;
        break;
      }
    }
  }
  const double x_star = x[star];
  std::vector<double> theta(m), log_likelihood(m);
  double largest = -arma::datum::inf;
  for (size_t j = 0; j < m; ++j)
  {
    theta[j] = 1.0/x[count-1] + (1.0 - std::sqrt(double(m)/(double(j+1) - 0.5)))/prior/x_star;
    const double a = -theta[j];
    const double k = mean_log1p(a);
    log_likelihood[j] = n*(std::log(a/k) - k - 1.0);
    if (log_likelihood[j] > largest)
      largest = log_likelihood[j];
  }
  if (!std::isfinite(largest))
    return arma::datum::nan;
  double total = 0.0, theta_hat = 0.0;
  for (size_t j = 0; j < m; ++j)
  {
    const double w = std::exp(log_likelihood[j] - largest);
    total += w;
    theta_hat += theta[j]*w;
  }
  theta_hat /= total;
  double k = mean_log1p(-theta_hat);
  if (sigma != NULL)
    *sigma = -k/theta_hat;
  k = (n*k + 0.5*10.0)/(n + 10.0);
  return std::isfinite(k) ? k : arma::datum::nan;
}

double pareto_k_hat(const arma::colvec &log_weights)
{
  std::vector<double> finite;
  finite.reserve(log_weights.n_elem);
  for (arma::uword i = 0; i < log_weights.n_elem; ++i)
  {
    const double lw = log_weights[i];
    if (std::isnan(lw) || (lw == arma::datum::inf))
      return arma::datum::nan;
    if (lw != -arma::datum::inf)
      finite.push_back(lw);
  }
  const double S = double(finite.size());
  const size_t M = size_t(std::ceil(std::min(0.2*S, 3.0*std::sqrt(S))));
  if ((M < 5) || (M + 1 > finite.size()))
    return arma::datum::nan;
  // the M + 1 largest, in decreasing order: the tail, then the cut-off
  std::partial_sort(finite.begin(), finite.begin() + M + 1, finite.end(), std::greater<double>());
  const double largest = finite[0];
  const double cutoff = std::exp(finite[M] - largest);
  std::vector<double> x(M);
  for (size_t i = 0; i < M; ++i)
    x[M - 1 - i] = std::exp(finite[i] - largest) - cutoff;
  if (x[M-1] <= 0.0)
    return -arma::datum::inf;
  return generalised_pareto_shape(x, std::vector<double>(), double(M));
}

double pareto_smooth_log_weights(arma::colvec &log_weights)
{
  // the finite weights, by index
  std::vector<arma::uword> finite;
  finite.reserve(log_weights.n_elem);
  double largest = -arma::datum::inf;
  for (arma::uword i = 0; i < log_weights.n_elem; ++i)
  {
    const double lw = log_weights[i];
    if (std::isnan(lw) || (lw == arma::datum::inf))
      return arma::datum::nan;
    if (lw != -arma::datum::inf)
    {
      finite.push_back(i);
      if (lw > largest)
        largest = lw;
    }
  }
  const double S = double(finite.size());
  const size_t M = size_t(std::ceil(std::min(0.2*S, 3.0*std::sqrt(S))));
  if ((M < 5) || (M + 1 > finite.size()))
    return arma::datum::nan;
  // the M + 1 largest, in decreasing order: the tail, then the cut-off
  std::partial_sort(finite.begin(), finite.begin() + M + 1, finite.end(),
                    [&](arma::uword l, arma::uword r) { return log_weights[l] > log_weights[r]; });
  // on the scale of the largest weight (whose log is 0), the cut-off at least
  // the smallest normal double, as in the reference code
  const double log_cutoff = std::max(log_weights[finite[M]] - largest, std::log(std::numeric_limits<double>::min()));
  const double cutoff = std::exp(log_cutoff);
  std::vector<double> x(M);
  for (size_t i = 0; i < M; ++i)
    x[M - 1 - i] = std::exp(log_weights[finite[i]] - largest) - cutoff;
  if (x[M-1] <= 0.0)
    return -arma::datum::inf;
  double sigma = arma::datum::nan;
  const double k = generalised_pareto_shape(x, std::vector<double>(), double(M), &sigma);
  if (!std::isfinite(k) || !std::isfinite(sigma) || !(sigma > 0.0))
    return k;
  // the tail's weights, in increasing order, become the fitted distribution's
  // quantiles at (z - 1/2)/M, z = 1, ..., M, above the cut-off, and none above
  // the largest raw weight
  for (size_t z = 1; z <= M; ++z)
  {
    const double p = (double(z) - 0.5)/double(M);
    const double q = (std::abs(k) < 1e-12) ? -sigma*std::log1p(-p) : sigma*std::expm1(-k*std::log1p(-p))/k;
    const double smoothed = std::min(std::log(q + cutoff), 0.0);
    // finite[M - z] is the z-th smallest of the tail
    log_weights[finite[M - z]] = largest + smoothed;
  }
  return k;
}

double weighted_pareto_k_hat(const arma::colvec &log_values,
                             const arma::colvec &log_particle_weights)
{
  if (log_values.n_elem != log_particle_weights.n_elem)
    ilike::stop("weighted_pareto_k_hat: the values and the particle weights differ in length.");
  // (value, log probability) of the particles that count
  std::vector<std::pair<double, double>> kept;
  kept.reserve(log_values.n_elem);
  double largest_log_p = -arma::datum::inf;
  for (arma::uword i = 0; i < log_values.n_elem; ++i)
  {
    const double lv = log_values[i];
    const double lp = log_particle_weights[i];
    if (lp == -arma::datum::inf)
      continue;
    if (std::isnan(lv) || (lv == arma::datum::inf) || std::isnan(lp))
      return arma::datum::nan;
    if (lv == -arma::datum::inf)
      continue;
    kept.push_back(std::make_pair(lv, lp));
    if (lp > largest_log_p)
      largest_log_p = lp;
  }
  if (kept.size() < 2)
    return arma::datum::nan;
  // normalised probabilities, and N_eff = 1/sum p^2
  std::vector<double> p(kept.size());
  double total = 0.0;
  for (size_t i = 0; i < kept.size(); ++i)
  {
    p[i] = std::exp(kept[i].second - largest_log_p);
    total += p[i];
  }
  double sum_of_squares = 0.0;
  for (size_t i = 0; i < kept.size(); ++i)
  {
    p[i] /= total;
    kept[i].second = p[i];
    sum_of_squares += p[i]*p[i];
  }
  const double N_eff = 1.0/sum_of_squares;
  // (rounding in N_eff must not move M past an integer: with equal p, N_eff
  // is the count up to rounding)
  const size_t M = size_t(std::ceil(std::min(0.2*N_eff, 3.0*std::sqrt(N_eff))*(1.0 - 1e-12)));
  if (M < 5)
    return arma::datum::nan;
  // the tail: the largest values holding probability M/N_eff (with equal p,
  // the M largest); the cut-off is the next value
  std::sort(kept.begin(), kept.end(), [](const std::pair<double, double> &l, const std::pair<double, double> &r) {
    return l.first > r.first; });
  const double tail_probability = (double(M)/N_eff)*(1.0 - 1e-10);
  double cumulative = 0.0;
  size_t n = 0;
  while ((n < kept.size()) && (cumulative < tail_probability))
  {
    cumulative += kept[n].second;
    ++n;
  }
  if (n + 1 > kept.size())
    return arma::datum::nan;
  const double largest = kept[0].first;
  const double cutoff = std::exp(kept[n].first - largest);
  std::vector<double> x(n), v(n);
  double tail_sum_of_squares = 0.0;
  for (size_t i = 0; i < n; ++i)
  {
    x[n - 1 - i] = std::exp(kept[i].first - largest) - cutoff;
    v[n - 1 - i] = kept[i].second/cumulative;
    tail_sum_of_squares += kept[i].second*kept[i].second;
  }
  if (x[n-1] <= 0.0)
    return -arma::datum::inf;
  const double n_eff = cumulative*cumulative/tail_sum_of_squares;
  return generalised_pareto_shape(x, v, n_eff);
}

}

namespace ilike
{

double pareto_smooth_log_weights_above(arma::colvec &log_weights, double above)
{
  if (above == -arma::datum::inf)
    return pareto_smooth_log_weights(log_weights);
  // (the fit once to decide, and again to smooth when the tail is heavy enough)
  const double k = pareto_k_hat(log_weights);
  if (!std::isnan(k) && (k >= above))
    pareto_smooth_log_weights(log_weights);
  return k;
}

}

// (P7) for R: load_smc_output's ParetoK column, and the tests
// [[Rcpp::export]]
double do_pareto_k_hat(const arma::colvec &log_weights)
{
  return ilike::pareto_k_hat(log_weights);
}

// (P7 stage 3) for the tests: the smoothed log weights
// [[Rcpp::export]]
arma::colvec do_pareto_smooth_log_weights(arma::colvec log_weights)
{
  ilike::pareto_smooth_log_weights(log_weights);
  return log_weights;
}

// (P7 stage 2) for the tests: the weighted fit the target role of khat(c) uses
// [[Rcpp::export]]
double do_weighted_pareto_k_hat(const arma::colvec &log_values, const arma::colvec &log_particle_weights)
{
  return ilike::weighted_pareto_k_hat(log_values, log_particle_weights);
}
