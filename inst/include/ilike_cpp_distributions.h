#ifndef ILIKE_CPP_DISTRIBUTIONS_H
#define ILIKE_CPP_DISTRIBUTIONS_H

// Distributions for the C++ of a model, beside those of distributions.h: draws
// r...(rng, ...), and n of them r...(rng, n, ...), and LOG densities d...(x, ...).
// The formulas are those of model statements (ilike_distributions.h).
//
// A density is minus infinity outside the support (and at an edge of it where the
// density is infinite). With a parameter that is not valid, or a value that is NaN,
// it is NaN; so is a draw with a parameter that is not valid. Vectors or matrices
// whose sizes do not fit together are an error.
//
// A model may have a function of its own with one of these names. Its own is then
// the one called, whatever its arguments are and whether or not it is a template:
// the functions here take their arguments as AnyNumber, AnyVector and AnyMatrix, which
// C++ considers only where nothing fits better, and are templates, which lose a tie.

#include "ilike_distributions.h"
#include <initializer_list>
#include <type_traits>
#include <utility>

namespace ilike
{

// What the functions below share (a namespace of its own: a model sees the names of ilike)
namespace given
{

class AnyNumber
{
public:
  template <class T, class = typename std::enable_if<std::is_convertible<T, double>::value && !std::is_same<typename std::decay<T>::type, AnyNumber>::value>::type>
  AnyNumber(T &&x) : value(static_cast<double>(std::forward<T>(x))) {}
  operator double() const { return value; }
private:
  double value;
};

// (a vector or matrix is referred to, not copied; an expression is computed once)
template <class Matrix>
class AnyArray
{
public:
  AnyArray(const Matrix &x) : value(x) {}
  template <class T, class = typename std::enable_if<std::is_convertible<T, Matrix>::value && !std::is_same<typename std::decay<T>::type, Matrix>::value &&
                                                     !std::is_same<typename std::decay<T>::type, AnyArray>::value>::type>
  AnyArray(T &&x) : made(std::forward<T>(x)), value(made) {}
  AnyArray(std::initializer_list<double> x) : made(arma::colvec(x)), value(made) {}
  AnyArray(std::initializer_list<std::initializer_list<double>> x) : made(x), value(made) {}
  AnyArray(const AnyArray &) = delete;
  AnyArray &operator=(const AnyArray &) = delete;
private:
  Matrix made;
public:
  const Matrix &value;
};

using AnyVector = AnyArray<arma::colvec>;
using AnyMatrix = AnyArray<arma::mat>;

// The value of a formula where the parameters are valid, and NaN where they are not
template <class Formula>
inline double where_valid(bool valid, const Formula &formula)
{
  return valid ? formula() : std::numeric_limits<double>::quiet_NaN();
}

// The same for the density of a number x, which is NaN for a NaN and minus infinity
// for an infinite x
template <class Formula>
inline double density_where_valid(double x, bool valid, const Formula &formula)
{
  if (!valid || std::isnan(x)) return std::numeric_limits<double>::quiet_NaN();
  return std::isinf(x) ? -std::numeric_limits<double>::infinity() : formula();
}

// n draws
template <class Draw>
inline arma::colvec draws(double n, const Draw &draw)
{
  arma::colvec x((n > 0.0) ? (arma::uword)n : 0);
  for (double &value : x) value = draw();
  return x;
}

inline bool is_finite(double x) { return std::isfinite(x); }
inline bool is_above_0(double x) { return (x > 0.0) && std::isfinite(x); }
inline bool is_probability(double p) { return (p >= 0.0) && (p <= 1.0); }
inline bool is_count(double n) { return (n >= 0.0) && std::isfinite(n) && (n == std::floor(n)); }
inline bool is_covariance(const arma::mat &S) { return S.is_finite() && (S.n_elem > 0) && ilike_model_sympd(S); }
inline bool are_weights(const arma::colvec &p) { return !std::isnan(ilike_model_log_total(p)); }
inline arma::mat not_valid(arma::uword rows, arma::uword columns)
{
  arma::mat x(rows, columns);
  x.fill(std::numeric_limits<double>::quiet_NaN());
  return x;
}
inline void sizes_fit(bool fit, const char *function, const char *what)
{
  if (!fit) stop_in_header(std::string(function) + ": " + what);
}

}

// Beta: shapes a and b
template <int = 0>
inline double dbeta(given::AnyNumber x, given::AnyNumber a, given::AnyNumber b)
{
  return given::density_where_valid(x, given::is_above_0(a) && given::is_above_0(b), [&]() { return ilike_model_dbeta(x, a, b); });
}
template <int = 0>
inline double rbeta(RandomNumberGenerator &rng, given::AnyNumber a, given::AnyNumber b)
{
  return given::where_valid(given::is_above_0(a) && given::is_above_0(b), [&]() { return ilike_model_rbeta(rng, a, b); });
}
template <int = 0>
inline arma::colvec rbeta(RandomNumberGenerator &rng, given::AnyNumber n, given::AnyNumber a, given::AnyNumber b)
{
  return given::draws(n, [&]() { return ilike::rbeta(rng, a, b); });
}

// Bernoulli: 1 with probability p, otherwise 0
template <int = 0>
inline double dbern(given::AnyNumber x, given::AnyNumber p)
{
  return given::density_where_valid(x, given::is_probability(p), [&]() { return ilike_model_dbern(x, p); });
}
template <int = 0>
inline double rbern(RandomNumberGenerator &rng, given::AnyNumber p)
{
  return given::where_valid(given::is_probability(p), [&]() { return ilike_model_rbern(rng, p); });
}
template <int = 0>
inline arma::colvec rbern(RandomNumberGenerator &rng, given::AnyNumber n, given::AnyNumber p)
{
  return given::draws(n, [&]() { return ilike::rbern(rng, p); });
}

// Binomial: the successes in size trials, each of probability p
template <int = 0>
inline double dbinom(given::AnyNumber x, given::AnyNumber size, given::AnyNumber p)
{
  return given::density_where_valid(x, given::is_count(size) && given::is_probability(p), [&]() { return ilike_model_dbinom(x, size, p); });
}
template <int = 0>
inline double rbinom(RandomNumberGenerator &rng, given::AnyNumber size, given::AnyNumber p)
{
  return given::where_valid(given::is_count(size) && given::is_probability(p), [&]() { return ilike_model_rbinom(rng, size, p); });
}
template <int = 0>
inline arma::colvec rbinom(RandomNumberGenerator &rng, given::AnyNumber n, given::AnyNumber size, given::AnyNumber p)
{
  return given::draws(n, [&]() { return ilike::rbinom(rng, size, p); });
}

// Negative binomial: the failures before the size-th success (size > 0, not only whole
// numbers)
template <int = 0>
inline double dnbinom(given::AnyNumber x, given::AnyNumber size, given::AnyNumber p)
{
  return given::density_where_valid(x, given::is_above_0(size) && (p > 0.0) && (p <= 1.0), [&]() { return ilike_model_dnbinom(x, size, p); });
}
template <int = 0>
inline double rnbinom(RandomNumberGenerator &rng, given::AnyNumber size, given::AnyNumber p)
{
  return given::where_valid(given::is_above_0(size) && (p > 0.0) && (p <= 1.0), [&]() { return ilike_model_rnbinom(rng, size, p); });
}
template <int = 0>
inline arma::colvec rnbinom(RandomNumberGenerator &rng, given::AnyNumber n, given::AnyNumber size, given::AnyNumber p)
{
  return given::draws(n, [&]() { return ilike::rnbinom(rng, size, p); });
}

// Geometric: the failures before the first success
template <int = 0>
inline double dgeom(given::AnyNumber x, given::AnyNumber p)
{
  return given::density_where_valid(x, (p > 0.0) && (p <= 1.0), [&]() { return ilike_model_dgeom(x, p); });
}
template <int = 0>
inline double rgeom(RandomNumberGenerator &rng, given::AnyNumber p)
{
  return given::where_valid((p > 0.0) && (p <= 1.0), [&]() { return ilike_model_rgeom(rng, p); });
}
template <int = 0>
inline arma::colvec rgeom(RandomNumberGenerator &rng, given::AnyNumber n, given::AnyNumber p)
{
  return given::draws(n, [&]() { return ilike::rgeom(rng, p); });
}

// Student's t, with df degrees of freedom
template <int = 0>
inline double dt(given::AnyNumber x, given::AnyNumber df)
{
  return given::density_where_valid(x, given::is_above_0(df), [&]() { return ilike_model_dt(x, df, 0.0, 1.0); });
}
template <int = 0>
inline double rt(RandomNumberGenerator &rng, given::AnyNumber df)
{
  return given::where_valid(given::is_above_0(df), [&]() { return ilike_model_rt(rng, df, 0.0, 1.0); });
}
template <int = 0>
inline arma::colvec rt(RandomNumberGenerator &rng, given::AnyNumber n, given::AnyNumber df)
{
  return given::draws(n, [&]() { return ilike::rt(rng, df); });
}

// Student's t, moved and scaled: location + scale*t
template <int = 0>
inline double dt(given::AnyNumber x, given::AnyNumber df, given::AnyNumber location, given::AnyNumber scale)
{
  return given::density_where_valid(x, given::is_above_0(df) && given::is_finite(location) && given::is_above_0(scale), [&]() { return ilike_model_dt(x, df, location, scale); });
}
template <int = 0>
inline double rt(RandomNumberGenerator &rng, given::AnyNumber df, given::AnyNumber location, given::AnyNumber scale)
{
  return given::where_valid(given::is_above_0(df) && given::is_finite(location) && given::is_above_0(scale), [&]() { return ilike_model_rt(rng, df, location, scale); });
}
template <int = 0>
inline arma::colvec rt(RandomNumberGenerator &rng, given::AnyNumber n, given::AnyNumber df, given::AnyNumber location, given::AnyNumber scale)
{
  return given::draws(n, [&]() { return ilike::rt(rng, df, location, scale); });
}

// Cauchy
template <int = 0>
inline double dcauchy(given::AnyNumber x, given::AnyNumber location, given::AnyNumber scale)
{
  return given::density_where_valid(x, given::is_finite(location) && given::is_above_0(scale), [&]() { return ilike_model_dcauchy(x, location, scale); });
}
template <int = 0>
inline double rcauchy(RandomNumberGenerator &rng, given::AnyNumber location, given::AnyNumber scale)
{
  return given::where_valid(given::is_finite(location) && given::is_above_0(scale), [&]() { return ilike_model_rcauchy(rng, location, scale); });
}
template <int = 0>
inline arma::colvec rcauchy(RandomNumberGenerator &rng, given::AnyNumber n, given::AnyNumber location, given::AnyNumber scale)
{
  return given::draws(n, [&]() { return ilike::rcauchy(rng, location, scale); });
}

// Chi-squared, with df degrees of freedom
template <int = 0>
inline double dchisq(given::AnyNumber x, given::AnyNumber df)
{
  return given::density_where_valid(x, given::is_above_0(df), [&]() { return ilike_model_dchisq(x, df); });
}
template <int = 0>
inline double rchisq(RandomNumberGenerator &rng, given::AnyNumber df)
{
  return given::where_valid(given::is_above_0(df), [&]() { return ilike_model_rchisq(rng, df); });
}
template <int = 0>
inline arma::colvec rchisq(RandomNumberGenerator &rng, given::AnyNumber n, given::AnyNumber df)
{
  return given::draws(n, [&]() { return ilike::rchisq(rng, df); });
}

// Inverse gamma: 1/x is gamma with this shape, and rate equal to scale
template <int = 0>
inline double dinvgamma(given::AnyNumber x, given::AnyNumber shape, given::AnyNumber scale)
{
  return given::density_where_valid(x, given::is_above_0(shape) && given::is_above_0(scale), [&]() { return ilike_model_dinvgamma(x, shape, scale); });
}
template <int = 0>
inline double rinvgamma(RandomNumberGenerator &rng, given::AnyNumber shape, given::AnyNumber scale)
{
  return given::where_valid(given::is_above_0(shape) && given::is_above_0(scale), [&]() { return ilike_model_rinvgamma(rng, shape, scale); });
}
template <int = 0>
inline arma::colvec rinvgamma(RandomNumberGenerator &rng, given::AnyNumber n, given::AnyNumber shape, given::AnyNumber scale)
{
  return given::draws(n, [&]() { return ilike::rinvgamma(rng, shape, scale); });
}

// Weibull
template <int = 0>
inline double dweibull(given::AnyNumber x, given::AnyNumber shape, given::AnyNumber scale)
{
  return given::density_where_valid(x, given::is_above_0(shape) && given::is_above_0(scale), [&]() { return ilike_model_dweibull(x, shape, scale); });
}
template <int = 0>
inline double rweibull(RandomNumberGenerator &rng, given::AnyNumber shape, given::AnyNumber scale)
{
  return given::where_valid(given::is_above_0(shape) && given::is_above_0(scale), [&]() { return ilike_model_rweibull(rng, shape, scale); });
}
template <int = 0>
inline arma::colvec rweibull(RandomNumberGenerator &rng, given::AnyNumber n, given::AnyNumber shape, given::AnyNumber scale)
{
  return given::draws(n, [&]() { return ilike::rweibull(rng, shape, scale); });
}

// Laplace (double exponential)
template <int = 0>
inline double dlaplace(given::AnyNumber x, given::AnyNumber location, given::AnyNumber scale)
{
  return given::density_where_valid(x, given::is_finite(location) && given::is_above_0(scale), [&]() { return ilike_model_dlaplace(x, location, scale); });
}
template <int = 0>
inline double rlaplace(RandomNumberGenerator &rng, given::AnyNumber location, given::AnyNumber scale)
{
  return given::where_valid(given::is_finite(location) && given::is_above_0(scale), [&]() { return ilike_model_rlaplace(rng, location, scale); });
}
template <int = 0>
inline arma::colvec rlaplace(RandomNumberGenerator &rng, given::AnyNumber n, given::AnyNumber location, given::AnyNumber scale)
{
  return given::draws(n, [&]() { return ilike::rlaplace(rng, location, scale); });
}

// Logistic
template <int = 0>
inline double dlogis(given::AnyNumber x, given::AnyNumber location, given::AnyNumber scale)
{
  return given::density_where_valid(x, given::is_finite(location) && given::is_above_0(scale), [&]() { return ilike_model_dlogis(x, location, scale); });
}
template <int = 0>
inline double rlogis(RandomNumberGenerator &rng, given::AnyNumber location, given::AnyNumber scale)
{
  return given::where_valid(given::is_finite(location) && given::is_above_0(scale), [&]() { return ilike_model_rlogis(rng, location, scale); });
}
template <int = 0>
inline arma::colvec rlogis(RandomNumberGenerator &rng, given::AnyNumber n, given::AnyNumber location, given::AnyNumber scale)
{
  return given::draws(n, [&]() { return ilike::rlogis(rng, location, scale); });
}

// Half-normal: the absolute value of a normal with mean 0 and standard deviation scale
template <int = 0>
inline double dhalfnorm(given::AnyNumber x, given::AnyNumber scale)
{
  return given::density_where_valid(x, given::is_above_0(scale), [&]() { return ilike_model_dhalfnorm(x, scale); });
}
template <int = 0>
inline double rhalfnorm(RandomNumberGenerator &rng, given::AnyNumber scale)
{
  return given::where_valid(given::is_above_0(scale), [&]() { return ilike_model_rhalfnorm(rng, scale); });
}
template <int = 0>
inline arma::colvec rhalfnorm(RandomNumberGenerator &rng, given::AnyNumber n, given::AnyNumber scale)
{
  return given::draws(n, [&]() { return ilike::rhalfnorm(rng, scale); });
}

// Half-Cauchy: the absolute value of a Cauchy with location 0
template <int = 0>
inline double dhalfcauchy(given::AnyNumber x, given::AnyNumber scale)
{
  return given::density_where_valid(x, given::is_above_0(scale), [&]() { return ilike_model_dhalfcauchy(x, scale); });
}
template <int = 0>
inline double rhalfcauchy(RandomNumberGenerator &rng, given::AnyNumber scale)
{
  return given::where_valid(given::is_above_0(scale), [&]() { return ilike_model_rhalfcauchy(rng, scale); });
}
template <int = 0>
inline arma::colvec rhalfcauchy(RandomNumberGenerator &rng, given::AnyNumber n, given::AnyNumber scale)
{
  return given::draws(n, [&]() { return ilike::rhalfcauchy(rng, scale); });
}

// Half-t: the absolute value of scale times a Student's t
template <int = 0>
inline double dhalft(given::AnyNumber x, given::AnyNumber df, given::AnyNumber scale)
{
  return given::density_where_valid(x, given::is_above_0(df) && given::is_above_0(scale), [&]() { return ilike_model_dhalft(x, df, scale); });
}
template <int = 0>
inline double rhalft(RandomNumberGenerator &rng, given::AnyNumber df, given::AnyNumber scale)
{
  return given::where_valid(given::is_above_0(df) && given::is_above_0(scale), [&]() { return ilike_model_rhalft(rng, df, scale); });
}
template <int = 0>
inline arma::colvec rhalft(RandomNumberGenerator &rng, given::AnyNumber n, given::AnyNumber df, given::AnyNumber scale)
{
  return given::draws(n, [&]() { return ilike::rhalft(rng, df, scale); });
}

// Von Mises, for an angle in radians: mean direction mu, concentration kappa. Draws are
// between mu - pi and mu + pi; the density repeats every 2 pi
template <int = 0>
inline double dvonmises(given::AnyNumber x, given::AnyNumber mu, given::AnyNumber kappa)
{
  return given::density_where_valid(x, given::is_finite(mu) && (kappa >= 0.0) && given::is_finite(kappa), [&]() { return ilike_model_dvonmises(x, mu, kappa); });
}
template <int = 0>
inline double rvonmises(RandomNumberGenerator &rng, given::AnyNumber mu, given::AnyNumber kappa)
{
  return given::where_valid(given::is_finite(mu) && (kappa >= 0.0) && given::is_finite(kappa), [&]() { return ilike_model_rvonmises(rng, mu, kappa); });
}
template <int = 0>
inline arma::colvec rvonmises(RandomNumberGenerator &rng, given::AnyNumber n, given::AnyNumber mu, given::AnyNumber kappa)
{
  return given::draws(n, [&]() { return ilike::rvonmises(rng, mu, kappa); });
}

// The log density of rdis: x is 0, 1, ..., and probabilities need not sum to 1
template <int = 0>
inline double ddis(given::AnyNumber x, const given::AnyVector &probabilities)
{
  return given::density_where_valid(x, given::are_weights(probabilities.value), [&]() { return ilike_model_dcategorical(x + 1.0, probabilities.value); });
}

// Multinomial: how many of size trials fall in each category (probabilities need not sum to 1)
template <int = 0>
inline double dmultinom(const given::AnyVector &x, given::AnyNumber size, const given::AnyVector &probabilities)
{
  given::sizes_fit(x.value.n_elem == probabilities.value.n_elem, "dmultinom", "the counts and the probabilities differ in length.");
  return given::where_valid(!x.value.has_nan() && given::is_count(size) && given::are_weights(probabilities.value), [&]() { return ilike_model_dmultinom(x.value, size, probabilities.value); });
}
template <int = 0>
inline arma::colvec rmultinom(RandomNumberGenerator &rng, given::AnyNumber size, const given::AnyVector &probabilities)
{
  if (!given::is_count(size) || !given::are_weights(probabilities.value)) return given::not_valid(probabilities.value.n_elem, 1);
  return ilike_model_rmultinom(rng, size, probabilities.value);
}

// Dirichlet, with concentrations alpha
template <int = 0>
inline double ddirichlet(const given::AnyVector &x, const given::AnyVector &alpha)
{
  given::sizes_fit(x.value.n_elem == alpha.value.n_elem, "ddirichlet", "the vector and the concentrations differ in length.");
  return given::where_valid(!x.value.has_nan() && alpha.value.is_finite() && arma::all(alpha.value > 0.0), [&]() { return ilike_model_ddirichlet(x.value, alpha.value); });
}
template <int = 0>
inline arma::colvec rdirichlet(RandomNumberGenerator &rng, const given::AnyVector &alpha)
{
  if (!alpha.value.is_finite() || !arma::all(alpha.value > 0.0)) return given::not_valid(alpha.value.n_elem, 1);
  return ilike_model_rdirichlet(rng, alpha.value);
}

// Multivariate Student's t: df degrees of freedom, location mu, scale matrix Sigma
template <int = 0>
inline double dmvt(const given::AnyVector &x, given::AnyNumber df, const given::AnyVector &mu, const given::AnyMatrix &Sigma)
{
  given::sizes_fit((x.value.n_elem == mu.value.n_elem) && (Sigma.value.n_rows == mu.value.n_elem) && (Sigma.value.n_cols == mu.value.n_elem), "dmvt", "the sizes of x, mu and Sigma do not fit together.");
  return given::where_valid(!x.value.has_nan() && given::is_above_0(df) && mu.value.is_finite() && given::is_covariance(Sigma.value), [&]() { return ilike_model_dmvt(x.value, df, mu.value, Sigma.value); });
}
template <int = 0>
inline arma::colvec rmvt(RandomNumberGenerator &rng, given::AnyNumber df, const given::AnyVector &mu, const given::AnyMatrix &Sigma)
{
  given::sizes_fit((Sigma.value.n_rows == mu.value.n_elem) && (Sigma.value.n_cols == mu.value.n_elem), "rmvt", "the sizes of mu and Sigma do not fit together.");
  if (!given::is_above_0(df) || !given::is_covariance(Sigma.value)) return given::not_valid(mu.value.n_elem, 1);
  return ilike_model_rmvt(rng, df, mu.value, Sigma.value);
}

// Wishart: df degrees of freedom (above the number of rows - 1), scale matrix S; the
// mean is df*S
template <int = 0>
inline double dwishart(const given::AnyMatrix &x, given::AnyNumber df, const given::AnyMatrix &S)
{
  given::sizes_fit((x.value.n_rows == S.value.n_rows) && (x.value.n_cols == S.value.n_cols) && S.value.is_square(), "dwishart", "x and S must be square matrices of one size.");
  return given::where_valid(!x.value.has_nan() && given::is_finite(df) && (df > double(S.value.n_rows) - 1.0) && given::is_covariance(S.value), [&]() { return ilike_model_dwishart(x.value, df, S.value); });
}
template <int = 0>
inline arma::mat rwishart(RandomNumberGenerator &rng, given::AnyNumber df, const given::AnyMatrix &S)
{
  given::sizes_fit(S.value.is_square(), "rwishart", "S must be a square matrix.");
  if (!given::is_finite(df) || !(df > double(S.value.n_rows) - 1.0) || !given::is_covariance(S.value)) return given::not_valid(S.value.n_rows, S.value.n_cols);
  return ilike_model_rwishart(rng, df, S.value);
}

// Inverse Wishart: the inverse of x is Wishart with df degrees of freedom and scale
// matrix S^-1
template <int = 0>
inline double dinvwishart(const given::AnyMatrix &x, given::AnyNumber df, const given::AnyMatrix &S)
{
  given::sizes_fit((x.value.n_rows == S.value.n_rows) && (x.value.n_cols == S.value.n_cols) && S.value.is_square(), "dinvwishart", "x and S must be square matrices of one size.");
  return given::where_valid(!x.value.has_nan() && given::is_finite(df) && (df > double(S.value.n_rows) - 1.0) && given::is_covariance(S.value), [&]() { return ilike_model_dinvwishart(x.value, df, S.value); });
}
template <int = 0>
inline arma::mat rinvwishart(RandomNumberGenerator &rng, given::AnyNumber df, const given::AnyMatrix &S)
{
  given::sizes_fit(S.value.is_square(), "rinvwishart", "S must be a square matrix.");
  if (!given::is_finite(df) || !(df > double(S.value.n_rows) - 1.0) || !given::is_covariance(S.value)) return given::not_valid(S.value.n_rows, S.value.n_cols);
  return ilike_model_rinvwishart(rng, df, S.value);
}

// Matrix normal: mean M, covariance U between rows and V between columns
template <int = 0>
inline double dmatnorm(const given::AnyMatrix &x, const given::AnyMatrix &M, const given::AnyMatrix &U, const given::AnyMatrix &V)
{
  given::sizes_fit((x.value.n_rows == M.value.n_rows) && (x.value.n_cols == M.value.n_cols) && U.value.is_square() && (U.value.n_rows == M.value.n_rows) && V.value.is_square() && (V.value.n_rows == M.value.n_cols),
            "dmatnorm", "x and M must have one size, U a row and a column for each of their rows, and V for each of their columns.");
  return given::where_valid(!x.value.has_nan() && M.value.is_finite() && given::is_covariance(U.value) && given::is_covariance(V.value), [&]() { return ilike_model_dmatnorm(x.value, M.value, U.value, V.value, 0.0); });
}
template <int = 0>
inline arma::mat rmatnorm(RandomNumberGenerator &rng, const given::AnyMatrix &M, const given::AnyMatrix &U, const given::AnyMatrix &V)
{
  given::sizes_fit(U.value.is_square() && (U.value.n_rows == M.value.n_rows) && V.value.is_square() && (V.value.n_rows == M.value.n_cols),
            "rmatnorm", "U must have a row and a column for each row of M, and V for each of its columns.");
  if (!given::is_covariance(U.value) || !given::is_covariance(V.value)) return given::not_valid(M.value.n_rows, M.value.n_cols);
  return ilike_model_rmatnorm(rng, M.value, U.value, V.value, 0.0);
}

// LKJ: a correlation matrix x, with density proportional to det(x)^(eta - 1); a draw has
// d rows and columns
template <int = 0>
inline double dlkj(const given::AnyMatrix &x, given::AnyNumber eta)
{
  given::sizes_fit(x.value.is_square(), "dlkj", "x must be a square matrix.");
  return given::where_valid(!x.value.has_nan() && given::is_above_0(eta), [&]() { return ilike_model_dlkj(x.value, eta); });
}
template <int = 0>
inline arma::mat rlkj(RandomNumberGenerator &rng, given::AnyNumber d, given::AnyNumber eta)
{
  given::sizes_fit(given::is_count(d), "rlkj", "d, the number of rows, must be a whole number.");
  if (!given::is_above_0(eta)) return given::not_valid((arma::uword)d, (arma::uword)d);
  return ilike_model_rlkj(rng, eta, (size_t)d);
}

}

#endif
