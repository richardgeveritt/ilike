#ifndef ILIKE_DISTRIBUTIONS_H
#define ILIKE_DISTRIBUTIONS_H

// The distributions of model statements that are not in distributions.h: log
// densities and draws, as the C++ made from a model's statements calls them. A
// density of a value outside the support, or with a parameter that is not valid,
// is minus infinity.

#include "ilike_base.h"
#include "distributions.h"
#include <algorithm>
#include <boost/random/binomial_distribution.hpp>
#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

namespace ilike
{

// an element read by a model statement, checked: outside the variable, an
// index that reads parameters (a proposed value outside its range) makes the
// log density -Inf (ilike_model_outside, caught by the log density's
// function), and any other index is an error in the model
struct ilike_model_outside : public std::runtime_error
{
  ilike_model_outside(const std::string &what) : std::runtime_error(what) {}
};
inline double ilike_model_dbeta(double x, double a, double b)
{
  if (!(a > 0.0) || !(b > 0.0)) return -std::numeric_limits<double>::infinity();
  if (x == 0.0 && a == 1.0) return std::log(b); // (the density is finite at these edges)
  if (x == 1.0 && b == 1.0) return std::log(a);
  if (x <= 0.0 || x >= 1.0) return -std::numeric_limits<double>::infinity();
  return std::lgamma(a + b) - std::lgamma(a) - std::lgamma(b) + (a - 1.0)*std::log(x) + (b - 1.0)*std::log(1.0 - x);
}
// The logs of gamma draws, given that every one of them is too small for a double (so
// that their shares, a beta or Dirichlet draw, were 0/0). A gamma draw of shape a is
// one of shape a + 1 times U^(1/a), whose log is no trouble; draws are made until all
// are that small, which gives their distribution given that they are. (That takes
// 1/P tries on average, and it is asked for with probability P.)
inline arma::colvec ilike_model_small_log_gammas(RandomNumberGenerator &rng, const arma::colvec &shapes)
{
  const double smallest = std::log(std::numeric_limits<double>::denorm_min()) - std::log(2.0);
  arma::colvec logs(shapes.n_elem);
  bool all;
  do
  {
    all = true;
    for (arma::uword k = 0; k < shapes.n_elem; ++k)
    {
      logs(k) = std::log(rgamma(rng, shapes(k) + 1.0, 1.0)) + std::log(runif(rng))/shapes(k);
      all = all && !(logs(k) >= smallest);
    }
  } while (!all);
  return logs;
}
inline double ilike_model_rbeta(RandomNumberGenerator &rng, double a, double b)
{
  double x = rgamma(rng, a, 1.0), y = rgamma(rng, b, 1.0);
  if ((x + y > 0.0) || !(a > 0.0) || !(b > 0.0)) return x/(x + y);
  const arma::colvec logs = ilike_model_small_log_gammas(rng, {a, b});
  return 1.0/(1.0 + std::exp(logs(1) - logs(0)));
}
inline double ilike_model_rbern(RandomNumberGenerator &rng, double p)
{
  return (runif(rng) < p) ? 1.0 : 0.0;
}
inline double ilike_model_rbinom(RandomNumberGenerator &rng, double n, double p)
{
  // (a sum of coins is the faster up to about 30 of them)
  if ((n <= 30.0) || !(p > 0.0) || !(p < 1.0))
  {
    if (n > 30.0) return (p >= 1.0) ? std::floor(n) : 0.0;
    double count = 0.0;
    for (int k = 0; k < (int)n; ++k)
      if (runif(rng) < p) count = count + 1.0;
    return count;
  }
  return double(boost::random::binomial_distribution<long long, double>((long long)n, p)(rng));
}
inline double ilike_model_dbern(double x, double p)
{
  if (x == 1.0) return std::log(p);
  if (x == 0.0) return std::log(1.0 - p);
  return -std::numeric_limits<double>::infinity();
}
// bern(inv_logit(eta)) from eta: log p = -log(1 + e^-eta), log(1 - p) =
// -log(1 + e^eta), each as -(max(t, 0) + log1p(e^-|t|)), exact for any eta
inline double ilike_model_log1p_exp(double t)
{
  return std::max(t, 0.0) + std::log1p(std::exp(-std::abs(t)));
}
inline double ilike_model_dbern_logit(double x, double eta)
{
  if (x == 1.0) return -ilike_model_log1p_exp(-eta);
  if (x == 0.0) return -ilike_model_log1p_exp(eta);
  return -std::numeric_limits<double>::infinity();
}
// invgamma(a, b): density b^a / Gamma(a) x^(-a-1) exp(-b/x), x > 0
// (1/x ~ gamma(a, rate b)); t(nu, m, s): Student t, location m, scale s;
// cauchy(m, s); halfnorm(s), halfcauchy(s), halft(nu, s): twice the
// density of the zero-centred distribution on x >= 0
inline double ilike_model_dinvgamma(double x, double a, double b)
{
  if (x <= 0.0 || a <= 0.0 || b <= 0.0) return -std::numeric_limits<double>::infinity();
  return a*std::log(b) - std::lgamma(a) - (a + 1.0)*std::log(x) - b/x;
}
inline double ilike_model_dt(double x, double nu, double m, double s)
{
  if (nu <= 0.0 || s <= 0.0) return -std::numeric_limits<double>::infinity();
  double z = (x - m)/s;
  return std::lgamma((nu + 1.0)/2.0) - std::lgamma(nu/2.0) - 0.5*std::log(nu*3.14159265358979323846) - std::log(s) -
         0.5*(nu + 1.0)*std::log1p(z*z/nu);
}
inline double ilike_model_dcauchy(double x, double m, double s)
{
  if (s <= 0.0) return -std::numeric_limits<double>::infinity();
  double z = (x - m)/s;
  return -std::log(3.14159265358979323846*s) - std::log1p(z*z);
}
inline double ilike_model_dhalfnorm(double x, double s)
{
  if (x < 0.0 || s <= 0.0) return -std::numeric_limits<double>::infinity();
  return std::log(2.0) + dnorm(x, 0.0, s);
}
inline double ilike_model_dhalfcauchy(double x, double s)
{
  if (x < 0.0) return -std::numeric_limits<double>::infinity();
  return std::log(2.0) + ilike_model_dcauchy(x, 0.0, s);
}
inline double ilike_model_dhalft(double x, double nu, double s)
{
  if (x < 0.0) return -std::numeric_limits<double>::infinity();
  return std::log(2.0) + ilike_model_dt(x, nu, 0.0, s);
}
inline double ilike_model_rinvgamma(RandomNumberGenerator &rng, double a, double b)
{
  return 1.0/rgamma(rng, a, b);
}
inline double ilike_model_rt(RandomNumberGenerator &rng, double nu, double m, double s)
{
  // a normal over the square root of a chi-squared on nu degrees of freedom, divided by nu
  double z = rnorm(rng, 0.0, 1.0), w = rgamma(rng, nu/2.0, 0.5);
  return m + s*z/std::sqrt(w/nu);
}
inline double ilike_model_rcauchy(RandomNumberGenerator &rng, double m, double s)
{
  return m + s*std::tan(3.14159265358979323846*(runif(rng) - 0.5));
}
inline double ilike_model_rhalfnorm(RandomNumberGenerator &rng, double s)
{
  return std::abs(rnorm(rng, 0.0, s));
}
inline double ilike_model_rhalfcauchy(RandomNumberGenerator &rng, double s)
{
  return std::abs(ilike_model_rcauchy(rng, 0.0, s));
}
inline double ilike_model_rhalft(RandomNumberGenerator &rng, double nu, double s)
{
  return std::abs(ilike_model_rt(rng, nu, 0.0, s));
}
// negbinom(size, prob) (R's), geom(prob) (failures before the first
// success, R's), categorical(p) (x in 1, ..., K, p the probabilities),
// vonmises(mu, kappa); the vector and matrix distributions multinom(n, p),
// dirichlet(alpha), mvt(df, location, scale), wishart(df, S),
// invwishart(df, S) (R's parameterisations, as MCMCpack's riwish) and
// lkj(eta) (correlation matrices, Lewandowski, Kurowicka & Joe 2009)
// chisq(df), weibull(shape, scale), logis(location, scale) (R's);
// laplace(location, scale)
inline double ilike_model_dchisq(double x, double k)
{
  if (x == 0.0 && k == 2.0) return -std::log(2.0); // (the density is finite at the edge)
  if (!(x > 0.0) || !(k > 0.0)) return -std::numeric_limits<double>::infinity();
  return (0.5*k - 1.0)*std::log(x) - 0.5*x - 0.5*k*std::log(2.0) - std::lgamma(0.5*k);
}
inline double ilike_model_rchisq(RandomNumberGenerator &rng, double k)
{
  return rgamma(rng, 0.5*k, 0.5);
}
inline double ilike_model_dweibull(double x, double k, double l)
{
  if (x == 0.0 && k == 1.0 && l > 0.0) return -std::log(l); // (the density is finite at the edge)
  if (!(x > 0.0) || !(k > 0.0) || !(l > 0.0)) return -std::numeric_limits<double>::infinity();
  double z = x/l;
  return std::log(k/l) + (k - 1.0)*std::log(z) - std::pow(z, k);
}
inline double ilike_model_rweibull(RandomNumberGenerator &rng, double k, double l)
{
  return l*std::pow(-std::log(runif(rng)), 1.0/k);
}
inline double ilike_model_dlaplace(double x, double m, double b)
{
  if (!(b > 0.0)) return -std::numeric_limits<double>::infinity();
  return -std::log(2.0*b) - std::abs(x - m)/b;
}
inline double ilike_model_rlaplace(RandomNumberGenerator &rng, double m, double b)
{
  // the difference of two exponentials
  return m + b*(std::log(runif(rng)) - std::log(runif(rng)));
}
inline double ilike_model_dlogis(double x, double m, double s)
{
  if (!(s > 0.0)) return -std::numeric_limits<double>::infinity();
  double z = std::abs((x - m)/s);
  return -std::log(s) - z - 2.0*std::log1p(std::exp(-z));
}
inline double ilike_model_rlogis(RandomNumberGenerator &rng, double m, double s)
{
  double u = runif(rng);
  return m + s*(std::log(u) - std::log1p(-u));
}
inline double ilike_model_dnbinom(double x, double n, double p)
{
  if (x < 0.0 || x != std::floor(x) || !(n > 0.0) || !(p > 0.0) || p > 1.0) return -std::numeric_limits<double>::infinity();
  return std::lgamma(x + n) - std::lgamma(n) - std::lgamma(x + 1.0) + n*std::log(p) + ((x > 0.0) ? x*std::log1p(-p) : 0.0);
}
inline double ilike_model_rnbinom(RandomNumberGenerator &rng, double n, double p)
{
  // a Poisson with a gamma-distributed mean
  if (p >= 1.0) return 0.0;
  return (double)rpois(rng, rgamma(rng, n, p/(1.0 - p)));
}
inline double ilike_model_dgeom(double x, double p)
{
  if (x < 0.0 || x != std::floor(x) || !(p > 0.0) || p > 1.0) return -std::numeric_limits<double>::infinity();
  return std::log(p) + ((x > 0.0) ? x*std::log1p(-p) : 0.0);
}
inline double ilike_model_rgeom(RandomNumberGenerator &rng, double p)
{
  if (p >= 1.0) return 0.0;
  return std::floor(std::log(runif(rng))/std::log1p(-p));
}
// log of the sum of the weights p of categorical and multinom, which are divided
// by it, as their simulators do: 0 when they sum to 1 up to rounding (their
// densities are then those of p as given), NaN when p is not a distribution's
// weights (a negative one, or none above 0)
inline double ilike_model_log_total(double total, size_t n)
{
  if (!(total > 0.0) || !std::isfinite(total)) return std::numeric_limits<double>::quiet_NaN();
  return (std::abs(total - 1.0) <= 1e-12*double(n + 1)) ? 0.0 : std::log(total);
}
inline double ilike_model_log_total(const arma::colvec &p)
{
  double total = 0.0;
  for (arma::uword k = 0; k < p.n_elem; ++k)
  {
    if (!(p[k] >= -1e-10)) return std::numeric_limits<double>::quiet_NaN(); // (1 - a - b may be 0 up to rounding)
    total += p[k];
  }
  return ilike_model_log_total(total, p.n_elem);
}
inline double ilike_model_dcategorical(double x, const arma::colvec &p)
{
  if (x < 1.0 || x > double(p.n_elem) || x != std::floor(x)) return -std::numeric_limits<double>::infinity();
  const double log_total = ilike_model_log_total(p), chosen = p[(arma::uword)(x - 1.0)];
  if (std::isnan(log_total) || !(chosen > 0.0)) return -std::numeric_limits<double>::infinity();
  return std::log(chosen) - log_total;
}
inline double ilike_model_rcategorical(RandomNumberGenerator &rng, const arma::colvec &p)
{
  double u = runif(rng)*arma::accu(p), cumulative = 0.0;
  for (arma::uword k = 0; k < p.n_elem; ++k)
  {
    cumulative = cumulative + p[k];
    if (u < cumulative) return double(k + 1);
  }
  return double(p.n_elem);
}
inline double ilike_model_dvonmises(double x, double mu, double kappa)
{
  if (!(kappa >= 0.0)) return -std::numeric_limits<double>::infinity();
  // log I0(kappa) from the exponentially scaled Bessel function
  return kappa*(std::cos(x - mu) - 1.0) - std::log(2.0*3.14159265358979323846*ilike::maths::bessel_i_scaled(0, kappa));
}
inline double ilike_model_rvonmises(RandomNumberGenerator &rng, double mu, double kappa)
{
  // Best & Fisher (1979)
  const double pi = 3.14159265358979323846;
  if (kappa < 1e-8) return mu + pi*(2.0*runif(rng) - 1.0);
  // (so concentrated, it is the normal distribution, and below r would round to 1: from
  // about 1e16 on nothing would be accepted, and the loop not end. A NaN gives NaN)
  if (!(kappa <= 1e14)) return rnorm(rng, mu, 1.0/std::sqrt(kappa));
  double tau = 1.0 + std::sqrt(1.0 + 4.0*kappa*kappa);
  double rho = (tau - std::sqrt(2.0*tau))/(2.0*kappa);
  double r = (1.0 + rho*rho)/(2.0*rho);
  double f;
  while (true)
  {
    double u1 = runif(rng), u2 = runif(rng);
    double z = std::cos(pi*u1);
    f = (1.0 + r*z)/(r + z);
    double c = kappa*(r - f);
    if ((c*(2.0 - c) - u2 > 0.0) || (std::log(c/u2) + 1.0 - c >= 0.0)) break;
  }
  double u3 = runif(rng);
  return mu + ((u3 > 0.5) ? 1.0 : -1.0)*std::acos(std::max(-1.0, std::min(1.0, f)));
}
inline double ilike_model_dmultinom(const arma::colvec &x, double n, const arma::colvec &p)
{
  if (x.n_elem != p.n_elem) stop_in_header("multinom: the counts and the probabilities differ in length.");
  const double log_total = ilike_model_log_total(p);
  if (std::isnan(log_total)) return -std::numeric_limits<double>::infinity();
  double total = 0.0, value = std::lgamma(n + 1.0);
  for (arma::uword k = 0; k < x.n_elem; ++k)
  {
    if (x[k] < 0.0 || x[k] != std::floor(x[k]) || (x[k] > 0.0 && !(p[k] > 0.0))) return -std::numeric_limits<double>::infinity();
    total = total + x[k];
    value = value - std::lgamma(x[k] + 1.0) + ((x[k] > 0.0) ? x[k]*std::log(p[k]) : 0.0);
  }
  return (total == n) ? value - n*log_total : -std::numeric_limits<double>::infinity();
}
inline arma::mat ilike_model_rmultinom(RandomNumberGenerator &rng, double n, const arma::colvec &p)
{
  arma::colvec x(p.n_elem, arma::fill::zeros);
  double total = arma::accu(p);
  if ((n > 30.0) && (total > 0.0) && std::isfinite(total))
  {
    // each count given those before it: a binomial
    double left = std::floor(n), rest = total;
    for (arma::uword k = 0; (k + 1 < p.n_elem) && (left > 0.0); ++k)
    {
      x[k] = ilike_model_rbinom(rng, left, p[k]/rest);
      left -= x[k];
      rest -= p[k];
      // (what is left of the probabilities after the last that is not 0 is rounding)
      if (!arma::any(p.subvec(k + 1, p.n_elem - 1) > 0.0)) { x[k] += left; left = 0.0; }
    }
    if (p.n_elem > 0) x[p.n_elem - 1] += left;
    return x;
  }
  for (int i = 0; i < (int)n; ++i)
    x[(arma::uword)(ilike_model_rcategorical(rng, p/total) - 1.0)] += 1.0;
  return x;
}
inline double ilike_model_ddirichlet(const arma::colvec &x, const arma::colvec &alpha)
{
  if (x.n_elem != alpha.n_elem) stop_in_header("dirichlet: the vector and the concentrations differ in length.");
  if (arma::any(x <= 0.0) || std::abs(arma::accu(x) - 1.0) > 1e-8) return -std::numeric_limits<double>::infinity();
  double value = std::lgamma(arma::accu(alpha));
  for (arma::uword k = 0; k < x.n_elem; ++k)
    value = value - std::lgamma(alpha[k]) + (alpha[k] - 1.0)*std::log(x[k]);
  return value;
}
inline arma::mat ilike_model_rdirichlet(RandomNumberGenerator &rng, const arma::colvec &alpha)
{
  arma::colvec x(alpha.n_elem);
  for (arma::uword k = 0; k < alpha.n_elem; ++k) x[k] = rgamma(rng, alpha[k], 1.0);
  const double total = arma::accu(x);
  if ((total > 0.0) || !arma::all(alpha > 0.0)) return x/total;
  x = ilike_model_small_log_gammas(rng, alpha);
  x = arma::exp(x - x.max());
  return x/arma::accu(x);
}
inline double ilike_model_dmvt(const arma::colvec &x, double nu, const arma::colvec &m, const arma::mat &S)
{
  double p = double(x.n_elem), log_det, sign;
  arma::log_det(log_det, sign, S);
  if (!(nu > 0.0) || !(sign > 0.0)) return -std::numeric_limits<double>::infinity();
  arma::colvec r = arma::solve(S, x - m, arma::solve_opts::likely_sympd);
  double q = arma::dot(x - m, r);
  return std::lgamma(0.5*(nu + p)) - std::lgamma(0.5*nu) - 0.5*p*std::log(nu*3.14159265358979323846) - 0.5*log_det -
         0.5*(nu + p)*std::log1p(q/nu);
}
// mvnorm and mvt with a covariance or scale matrix that reads
// parameters: one that is not positive definite (to machine precision, as a
// leapfrog step far out may propose) makes the log density -Inf there, as a
// singular A in solve does. A fixed one is an error in the model, and stops.
inline arma::mat ilike_model_inv_sympd(const arma::mat &S)
{
  arma::mat inverse;
  if (!S.is_finite() || (S.n_rows != S.n_cols) || !arma::inv_sympd(inverse, S))
    throw ilike_model_outside("a covariance matrix that is not positive definite");
  return inverse;
}
inline double ilike_model_dmvnorm(const arma::colvec &x, const arma::colvec &m, const arma::mat &S)
{
  if (!S.is_finite()) return -std::numeric_limits<double>::infinity();
  try
  {
    return dmvnorm(x, m, S);
  }
  catch (const std::runtime_error &) // (Armadillo's, from the factorisation; sizes that do not conform are a logic_error)
  {
    return -std::numeric_limits<double>::infinity();
  }
}
inline double ilike_model_dmvt_inside(const arma::colvec &x, double nu, const arma::colvec &m, const arma::mat &S)
{
  double log_det;
  if (S.n_rows == S.n_cols && (!S.is_finite() || !arma::log_det_sympd(log_det, S))) return -std::numeric_limits<double>::infinity();
  return ilike_model_dmvt(x, nu, m, S);
}
inline arma::mat ilike_model_rmvt(RandomNumberGenerator &rng, double nu, const arma::colvec &m, const arma::mat &S)
{
  arma::colvec z(m.n_elem);
  for (arma::uword k = 0; k < m.n_elem; ++k) z[k] = rnorm(rng, 0.0, 1.0);
  double w = rgamma(rng, 0.5*nu, 0.5);
  return m + arma::chol(S, "lower")*z/std::sqrt(w/nu);
}
// log of the multivariate gamma function Gamma_p(a)
inline double ilike_model_lmvgamma(double a, double p)
{
  double value = 0.25*p*(p - 1.0)*std::log(3.14159265358979323846);
  for (int j = 1; j <= (int)p; ++j) value = value + std::lgamma(a + 0.5*(1.0 - j));
  return value;
}
inline bool ilike_model_sympd(const arma::mat &X)
{
  return (X.n_rows == X.n_cols) && X.is_symmetric(1e-10*(1.0 + arma::abs(X).max())) && arma::mat(X).is_sympd();
}
// matnorm(M, U, V, v): vec(Y) ~ N(vec(M), V (x) U + v I), from the
// eigenvalues of U (rows) and V (columns): r^3 + c^3 operations, not (r c)^3.
// Its derivatives in M (in Y with the sign changed), U, V and v if asked for
inline double ilike_model_matnorm(const arma::mat &Y, const arma::mat &M, const arma::mat &U, const arma::mat &V, double v,
                                  arma::mat *dM = NULL, arma::mat *dU = NULL, arma::mat *dV = NULL, double *dv = NULL)
{
  if ((U.n_rows != Y.n_rows) || (U.n_cols != Y.n_rows) || (V.n_rows != Y.n_cols) || (V.n_cols != Y.n_cols) ||
      ((M.n_elem != 1) && ((M.n_rows != Y.n_rows) || (M.n_cols != Y.n_cols))))
    stop_in_header("matnorm(M, U, V, v): for a target of " + std::to_string(Y.n_rows) + " rows and " + std::to_string(Y.n_cols) + " columns, M has that size (or is one number), U is " +
               std::to_string(Y.n_rows) + " x " + std::to_string(Y.n_rows) + " and V is " + std::to_string(Y.n_cols) + " x " + std::to_string(Y.n_cols) + ".");
  auto outside = [&]() {
    const double none = arma::datum::nan;
    if (dM != NULL) { dM->set_size(arma::size(Y)); dM->fill(none); dU->set_size(arma::size(U)); dU->fill(none); dV->set_size(arma::size(V)); dV->fill(none); *dv = none; }
    return -std::numeric_limits<double>::infinity(); };
  arma::colvec p, q;
  arma::mat P, Q;
  if (!U.is_finite() || !V.is_finite() || !(v >= 0.0) || !arma::eig_sym(p, P, arma::mat(0.5*(U + U.t()))) || !arma::eig_sym(q, Q, arma::mat(0.5*(V + V.t()))))
    return outside();
  const double p_most = arma::abs(p).max(), q_most = arma::abs(q).max();
  if ((p.min() < -1e-10*p_most) || (q.min() < -1e-10*q_most)) // (a covariance: no eigenvalue below 0, but for rounding)
    return outside();
  p.transform([](double a) { return std::max(a, 0.0); });
  q.transform([](double a) { return std::max(a, 0.0); });
  arma::mat E = p*q.t();
  E += v;
  if (!(E.min() > 0.0))
    return outside();
  const arma::mat residual = (M.n_elem == 1) ? arma::mat(Y - M(0)) : arma::mat(Y - M);
  const arma::mat Z = P.t()*residual*Q, W = Z/E;
  if (dM != NULL)
  {
    const arma::mat A = P*W*Q.t(), inverse = 1.0/E;
    *dM = A;
    *dU = 0.5*(A*V*A.t() - P*arma::diagmat(arma::colvec(inverse*q))*P.t());
    *dV = 0.5*(A.t()*U*A - Q*arma::diagmat(arma::colvec(inverse.t()*p))*Q.t());
    *dv = 0.5*(arma::accu(arma::square(A)) - arma::accu(inverse));
  }
  return -0.5*arma::accu(Z % W) - 0.5*arma::accu(arma::log(E)) - 0.5*double(Y.n_elem)*std::log(2.0*arma::datum::pi);
}
inline double ilike_model_dmatnorm(const arma::mat &Y, const arma::mat &M, const arma::mat &U, const arma::mat &V, double v) { return ilike_model_matnorm(Y, M, U, V, v); }
inline arma::mat ilike_model_rmatnorm(RandomNumberGenerator &rng, const arma::mat &M, const arma::mat &U, const arma::mat &V, double v)
{
  auto root = [](const arma::mat &S) {
    arma::colvec e;
    arma::mat B;
    arma::eig_sym(e, B, arma::mat(0.5*(S + S.t())));
    return arma::mat(B*arma::diagmat(arma::sqrt(arma::clamp(e, 0.0, arma::datum::inf)))); };
  arma::mat Z(U.n_rows, V.n_rows), E(U.n_rows, V.n_rows);
  for (double &z : Z) z = rnorm(rng, 0.0, 1.0);
  for (double &e : E) e = rnorm(rng, 0.0, 1.0);
  arma::mat Y = root(U)*Z*root(V).t() + std::sqrt(v)*E;
  return (M.n_elem == 1) ? arma::mat(Y + M(0)) : arma::mat(Y + M);
}
inline double ilike_model_dwishart(const arma::mat &X, double nu, const arma::mat &S)
{
  double p = double(X.n_rows), log_det_X, log_det_S, sign;
  if (!ilike_model_sympd(X) || !(nu > p - 1.0)) return -std::numeric_limits<double>::infinity();
  arma::log_det(log_det_X, sign, X);
  arma::log_det(log_det_S, sign, S);
  return 0.5*(nu - p - 1.0)*log_det_X - 0.5*arma::trace(arma::solve(S, X)) - 0.5*nu*p*std::log(2.0) - 0.5*nu*log_det_S -
         ilike_model_lmvgamma(0.5*nu, p);
}
inline arma::mat ilike_model_rwishart(RandomNumberGenerator &rng, double nu, const arma::mat &S)
{
  // Bartlett: A lower triangular, A_ii^2 ~ chisq(nu - i + 1), A_ij ~ N(0, 1)
  arma::uword p = S.n_rows;
  arma::mat A(p, p, arma::fill::zeros);
  for (arma::uword i = 0; i < p; ++i)
  {
    A(i, i) = std::sqrt(rgamma(rng, 0.5*(nu - double(i)), 0.5));
    for (arma::uword j = 0; j < i; ++j) A(i, j) = rnorm(rng, 0.0, 1.0);
  }
  arma::mat LA = arma::chol(S, "lower")*A;
  return LA*LA.t();
}
inline double ilike_model_dinvwishart(const arma::mat &X, double nu, const arma::mat &Psi)
{
  double p = double(X.n_rows), log_det_X, log_det_Psi, sign;
  if (!ilike_model_sympd(X) || !(nu > p - 1.0)) return -std::numeric_limits<double>::infinity();
  arma::log_det(log_det_X, sign, X);
  arma::log_det(log_det_Psi, sign, Psi);
  return 0.5*nu*log_det_Psi - 0.5*nu*p*std::log(2.0) - ilike_model_lmvgamma(0.5*nu, p) - 0.5*(nu + p + 1.0)*log_det_X -
         0.5*arma::trace(arma::solve(X, Psi));
}
inline arma::mat ilike_model_rinvwishart(RandomNumberGenerator &rng, double nu, const arma::mat &Psi)
{
  arma::mat W = ilike_model_rwishart(rng, nu, arma::inv_sympd(Psi));
  return arma::inv_sympd(W);
}
inline double ilike_model_dlkj(const arma::mat &R, double eta)
{
  // density det(R)^(eta - 1)/c_d(eta), Lewandowski, Kurowicka & Joe (2009):
  // c_d = 2^(sum_k (2 eta - 2 + d - k)(d - k)) prod_k B(b_k, b_k)^(d - k),
  // b_k = eta + (d - k - 1)/2, k = 1, ..., d - 1
  double d = double(R.n_rows), log_det, sign;
  if (!(eta > 0.0) || !ilike_model_sympd(R) || arma::any(arma::abs(R.diag() - 1.0) > 1e-10))
    return -std::numeric_limits<double>::infinity();
  arma::log_det(log_det, sign, R);
  double log_c = 0.0;
  for (int k = 1; k < (int)d; ++k)
  {
    double b = eta + 0.5*(d - k - 1.0);
    log_c = log_c + (2.0*eta - 2.0 + d - k)*(d - k)*std::log(2.0) + (d - k)*(2.0*std::lgamma(b) - std::lgamma(2.0*b));
  }
  return (eta - 1.0)*log_det - log_c;
}
inline arma::mat ilike_model_rlkj(RandomNumberGenerator &rng, double eta, size_t d)
{
  // the C-vine method of Lewandowski, Kurowicka & Joe (2009): partial
  // correlations P[k][i] ~ 2 Beta(b_k, b_k) - 1, b_k = eta + (d - 1 - k)/2
  // (k = 1, ..., d - 1), turned into correlations
  arma::mat P(d, d, arma::fill::zeros), S(d, d, arma::fill::eye);
  for (size_t k = 0; k + 1 < d; ++k)
  {
    double b = eta + 0.5*(double(d) - 2.0 - double(k));
    for (size_t i = k + 1; i < d; ++i)
    {
      P(k, i) = 2.0*ilike_model_rbeta(rng, b, b) - 1.0;
      double p = P(k, i);
      for (int l = int(k) - 1; l >= 0; --l)
        p = p*std::sqrt((1.0 - P(l, i)*P(l, i))*(1.0 - P(l, k)*P(l, k))) + P(l, i)*P(l, k);
      S(k, i) = p;
      S(i, k) = p;
    }
  }
  return S;
}
inline double ilike_model_dbinom(double x, double n, double p)
{
  if (x < 0.0 || x > n || x != std::floor(x)) return -std::numeric_limits<double>::infinity();
  return std::lgamma(n + 1.0) - std::lgamma(x + 1.0) - std::lgamma(n - x + 1.0) + ((x > 0.0) ? x*std::log(p) : 0.0) +
         ((x < n) ? (n - x)*std::log(1.0 - p) : 0.0); // (p may be 0 at x = 0, or 1 at x = n)
}
// binom(n, inv_logit(eta)) from eta: x log p + (n - x) log(1 - p) = x eta - n log(1 + e^eta)
inline double ilike_model_dbinom_logit(double x, double n, double eta)
{
  if (x < 0.0 || x > n || x != std::floor(x)) return -std::numeric_limits<double>::infinity();
  return std::lgamma(n + 1.0) - std::lgamma(x + 1.0) - std::lgamma(n - x + 1.0) + x*eta - n*ilike_model_log1p_exp(eta);
}

}

#endif
