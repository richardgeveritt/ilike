#ifndef ILIKE_MATHS_H
#define ILIKE_MATHS_H

#include <boost/math/special_functions/bessel.hpp>
#include <boost/math/special_functions/digamma.hpp>
#include <boost/math/special_functions/erf.hpp>
#include <cmath>
#include <limits>

// The special functions that ilike and the C++ made from a model use, mostly by Boost, so
// that they are the same in every language and on every platform. They never raise
// an error: outside its domain a function is NaN, and beyond the range of numbers
// it takes its limit. (Their own namespace, so that a model's C++ may have functions
// of these names.)
namespace ilike {
namespace maths {

namespace policies = boost::math::policies;
typedef policies::policy<
    policies::promote_double<false>, // (long double is not the same type everywhere)
    policies::domain_error<policies::ignore_error>,
    policies::pole_error<policies::ignore_error>,
    policies::overflow_error<policies::ignore_error>,
    policies::underflow_error<policies::ignore_error>,
    policies::evaluation_error<policies::ignore_error>>
    Quiet;

// P(Z > z) for a standard normal Z, accurate far in the tail. erfc(t) magnifies the
// rounding of t = z/sqrt(2) by 2t^2 (800 units in the last place at z = 37), so what
// was rounded off is put back by the derivative of log erfc(t), about
// -(t + sqrt(t^2 + 2)).
inline double normal_upper_tail(double z) {
  const double t = z * 0.70710678118654752440;
  const double p = 0.5 * boost::math::erfc(t, Quiet());
  if (!((t > 0.5) && (t < 27.0)))
    return p;
  // 1/sqrt(2) = c + c_rest and z = first + rest, with first * c exact
  const double c = 0x1.6a09e60000000p-1, c_rest = 1.210161710447897e-08;
  const double first = double(float(z)), rest = z - first;
  const double lost = ((first * c - t) + rest * c) + z * c_rest;
  return p - p * lost * (t + std::sqrt(t * t + 2.0));
}

// the log density of a standard normal at x
inline double log_normal_density(double x) {
  return -(0.91893853320467274178 + 0.5 * x * x);
}

// P(Z <= x)
inline double normal_cdf(double x) { return normal_upper_tail(-x); }

// log P(Z <= x), also where the probability is too small for a number
inline double log_normal_cdf(double x) {
  if (x > 0.0)
    return std::log1p(-normal_upper_tail(x));
  if (!(x < -12.0)) // (also NaN)
    return std::log(normal_upper_tail(-x));
  // phi(x)/|x| (1 - 1/x^2 + 3/x^4 - 15/x^6 + ...)
  const double u = 1.0 / (x * x);
  double series = 0.0;
  for (int k = 14; k > 0; --k)
    series = -(2 * k - 1) * u * (1.0 + series);
  return -0.5 * x * x - std::log(-x) - 0.91893853320467274178 +
         std::log1p(series);
}

// the x with P(Z <= x) = p, by Wichura (1988), "Algorithm AS 241: the percentage
// points of the normal distribution", Applied Statistics 37, 477-484 (PPND16), which
// is accurate to about 1e-16. Boost's erfc_inv needs a logarithm and a square root for
// half of all p, not 15% of them, and so takes over twice as long: quasi-random points
// call this once for each number.
inline double normal_quantile(double p) {
  if (!((p >= 0.0) && (p <= 1.0)))
    return std::numeric_limits<double>::quiet_NaN();
  if ((p == 0.0) || (p == 1.0))
    return (p == 0.0) ? -std::numeric_limits<double>::infinity()
                      : std::numeric_limits<double>::infinity();
  const double q = p - 0.5;
  if (std::fabs(q) <= 0.425) {
    const double r = 0.180625 - q * q;
    return q * (((((((r * 2509.0809287301226727 + 33430.575583588128105) * r + 67265.770927008700853) * r + 45921.953931549871457) * r + 13731.693765509461125) * r + 1971.5909503065514427) * r + 133.14166789178437745) * r + 3.387132872796366608) /
      (((((((r * 5226.495278852854561 + 28729.085735721942674) * r + 39307.89580009271061) * r + 21213.794301586595867) * r + 5394.1960214247511077) * r + 687.1870074920579083) * r + 42.313330701600911252) * r + 1.0);
  }
  double r = std::sqrt(-std::log(q < 0.0 ? p : 1.0 - p)), v;
  if (r <= 5.0) {
    r -= 1.6;
    v = (((((((r * 7.7454501427834140764e-4 + 0.0227238449892691845833) * r + 0.24178072517745061177) * r + 1.27045825245236838258) * r + 3.64784832476320460504) * r + 5.7694972214606914055) * r + 4.6303378461565452959) * r + 1.42343711074968357734) /
      (((((((r * 1.05075007164441684324e-9 + 5.475938084995344946e-4) * r + 0.0151986665636164571966) * r + 0.14810397642748007459) * r + 0.68976733498510000455) * r + 1.6763848301838038494) * r + 2.05319162663775882187) * r + 1.0);
  } else {
    r -= 5.0;
    v = (((((((r * 2.01033439929228813265e-7 + 2.71155556874348757815e-5) * r + 0.0012426609473880784386) * r + 0.026532189526576123093) * r + 0.29656057182850489123) * r + 1.7848265399172913358) * r + 5.4637849111641143699) * r + 6.6579046435011037772) /
      (((((((r * 2.04426310338993978564e-15 + 1.4215117583164458887e-7) * r + 1.8463183175100546818e-5) * r + 7.868691311456132591e-4) * r + 0.0148753612908506148525) * r + 0.13692988092273580531) * r + 0.59983220655588793769) * r + 1.0);
  }
  return q < 0.0 ? -v : v;
}

// the derivative of log gamma(x); NaN at 0, -1, -2, ..., and so close above 0 that
// its size nears the largest number (as in R)
inline double digamma(double x) {
  if ((x >= 0.0) && (x < 6e-305))
    return std::numeric_limits<double>::quiet_NaN();
  return boost::math::digamma(x, Quiet());
}

// exp(-x) I_order(x) for order 0 or 1 and x >= 0; 0 for x above 1e5 (as in R)
inline double bessel_i_scaled(int order, double x) {
  if (!(x >= 0.0))
    return std::numeric_limits<double>::quiet_NaN();
  if (x > 1e5)
    return 0.0;
  if (x < 50.0)
    return boost::math::cyl_bessel_i(order, x, Quiet()) * std::exp(-x);
  // 1/sqrt(2 pi x) (1 - (m - 1)/(8x) + (m - 1)(m - 9)/(2! (8x)^2) - ...), m = 4 order^2
  const double m = 4.0 * order * order;
  double term = 1.0, sum = 1.0;
  for (int k = 1; k <= 14; ++k) {
    term *= -(m - (2 * k - 1) * (2 * k - 1)) / (8.0 * k * x);
    sum += term;
  }
  return sum / std::sqrt(6.28318530717958647693 * x);
}

} // namespace maths
} // namespace ilike

#endif
