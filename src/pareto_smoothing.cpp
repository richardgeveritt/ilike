#include "pareto_smoothing.h"
#include <algorithm>
#include <functional>
#include <cmath>
#include <vector>

namespace ilike
{

// Zhang & Stephens (2009), as in the PSIS paper's reference code: the
// profile log-likelihood of theta = -k/sigma at m grid points spread by the
// first quartile and the largest exceedance; theta's posterior mean on the
// grid; k given theta; then k shrunk towards 0.5 by the weakly informative
// prior (as if 10 more observations had k = 0.5). x: exceedances, ascending.
static double generalised_pareto_shape(const std::vector<double> &x)
{
  const size_t n = x.size();
  const double prior = 3.0;
  const size_t m = 30 + size_t(std::floor(std::sqrt(double(n))));
  const double x_star = x[size_t(std::floor(double(n)/4.0 + 0.5)) - 1];
  std::vector<double> theta(m), log_likelihood(m);
  double largest = -arma::datum::inf;
  for (size_t j = 0; j < m; ++j)
  {
    theta[j] = 1.0/x[n-1] + (1.0 - std::sqrt(double(m)/(double(j+1) - 0.5)))/prior/x_star;
    const double a = -theta[j];
    double k = 0.0;
    for (size_t i = 0; i < n; ++i)
      k += std::log1p(a*x[i]);
    k /= double(n);
    log_likelihood[j] = double(n)*(std::log(a/k) - k - 1.0);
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
  double k = 0.0;
  for (size_t i = 0; i < n; ++i)
    k += std::log1p(-theta_hat*x[i]);
  k /= double(n);
  k = (double(n)*k + 0.5*10.0)/(double(n) + 10.0);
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
  return generalised_pareto_shape(x);
}

}

// (P7) for R: load_smc_output's ParetoK column, and the tests
// [[Rcpp::export]]
double do_pareto_k_hat(const arma::colvec &log_weights)
{
  return ilike::pareto_k_hat(log_weights);
}
