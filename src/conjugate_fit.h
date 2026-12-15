#ifndef CONJUGATEFIT_H
#define CONJUGATEFIT_H

#include <RcppArmadillo.h>
#include <cmath>

namespace ilike
{

// The fits of a scalar's log full conditional to an exponential family, from
// evaluations of the log target as a function of the scalar alone. Shared by
// the gibbs element scan (C206, C215: draws from the fitted conditional) and
// SAEM (ML2, dev/algorithms/optimisation.md: the fitted coefficients,
// averaged over particles and iterations, and their mode). In each family the
// log target is exactly a phi1(v) + b phi2(v) + c, with (phi1, phi2):
// normal (v^2, v), gamma (log v, v), inverse gamma (log v, 1/v), beta
// (log v, log(1 - v)). The coefficients are linear in the complete data's
// sufficient statistics, so averaging them averages the statistics.
enum class ConjugateFamily { normal, gamma, invgamma, beta };

// the normal family's fit (C206): f(v) = A v^2 + B v + C from f at old - h,
// old and old + h (centre = f(old)); h starts at 1% of max(1, |old|) and is
// set to the conditional's sd, and the fit repeated once, if they differ by
// more than a factor of 10 (the second difference's relative error is about
// eps |f| / (|A| h^2)). Returns 0 with A and slope = f'(old) = 2 A old + B
// set; 1 if f is -inf at all three points (the target is zero there); 2 if
// f is not a concave quadratic (A not negative, or not finite).
template <class F>
inline int fit_normal_conditional(F target_at, double old_value, double centre, double &A, double &slope)
{
  double h = std::max(1.0, std::abs(old_value))*1e-2;
  for (int pass = 0; pass < 2; ++pass)
  {
    double below = target_at(old_value - h), above = target_at(old_value + h);
    if ((centre == -arma::datum::inf) && (below == -arma::datum::inf) && (above == -arma::datum::inf))
      return 1;
    A = (above - 2.0*centre + below)/(2.0*h*h);
    slope = (above - below)/(2.0*h); // f'(old) = 2 A old + B
    if (!(A < 0.0) || !std::isfinite(A) || !std::isfinite(slope))
      return 2;
    double sd = std::sqrt(-1.0/(2.0*A));
    if ((sd < 10.0*h) && (sd > 0.1*h))
      break;
    h = sd;
  }
  return 0;
}

inline void conjugate_phi(ConjugateFamily family, double v, double &p1, double &p2)
{
  if (family == ConjugateFamily::normal)
  {
    p1 = v*v;
    p2 = v;
    return;
  }
  p1 = std::log(v);
  p2 = (family == ConjugateFamily::beta) ? std::log1p(-v) : ((family == ConjugateFamily::invgamma) ? 1.0/v : v);
}

// the gamma, inverse gamma and beta fits (C215): three values inside the
// support, around old_value on the log (logit, for beta) scale with step 0.5
// (around 1, or 0 on the logit scale, when old_value is outside the support)
inline bool conjugate_inside(ConjugateFamily family, double v)
{
  return (family == ConjugateFamily::beta) ? ((v > 0.0) && (v < 1.0)) : (v > 0.0);
}

inline void conjugate_trial_points(ConjugateFamily family, double old_value, double v[3])
{
  const double h = 0.5;
  bool inside = conjugate_inside(family, old_value);
  if (family == ConjugateFamily::beta)
  {
    double centre = inside ? std::log(old_value) - std::log1p(-old_value) : 0.0;
    for (int k = 0; k < 3; ++k)
      v[k] = 1.0/(1.0 + std::exp(-(centre + double(k - 1)*h)));
  }
  else
  {
    double centre = inside ? old_value : 1.0;
    for (int k = 0; k < 3; ++k)
      v[k] = centre*std::exp(double(k - 1)*h);
  }
}

// a and b from f at the three values v (a 2 x 2 solve, differences from the
// middle value)
inline void conjugate_coefficients(ConjugateFamily family, const double v[3], const double f[3], double &a, double &b)
{
  double p[3][2];
  for (int k = 0; k < 3; ++k)
    conjugate_phi(family, v[k], p[k][0], p[k][1]);
  double m00 = p[0][0] - p[1][0], m01 = p[0][1] - p[1][1], m10 = p[2][0] - p[1][0], m11 = p[2][1] - p[1][1];
  double r0 = f[0] - f[1], r1 = f[2] - f[1];
  double determinant = m00*m11 - m01*m10;
  a = (r0*m11 - m01*r1)/determinant;
  b = (m00*r1 - r0*m10)/determinant;
}

// (ML2) the mode of exp(a phi1(v) + b phi2(v)) in its support: false when it
// has none there (normal: a must be negative; gamma: a >= 0, b < 0; inverse
// gamma: a < 0, b < 0; beta: a, b >= 0, not both 0)
inline bool conjugate_mode(ConjugateFamily family, double a, double b, double &mode)
{
  switch (family)
  {
    case ConjugateFamily::normal:
      if (!(a < 0.0) || !std::isfinite(b))
        return false;
      mode = -b/(2.0*a);
      return std::isfinite(mode);
    case ConjugateFamily::gamma:
      if (!(a >= 0.0) || !(b < 0.0))
        return false;
      mode = a/(-b);
      return std::isfinite(mode);
    case ConjugateFamily::invgamma:
      if (!(a < 0.0) || !(b < 0.0))
        return false;
      mode = b/a;
      return std::isfinite(mode);
    default:
      if (!(a >= 0.0) || !(b >= 0.0) || !(a + b > 0.0))
        return false;
      mode = a/(a + b);
      return std::isfinite(mode);
  }
}

inline const char* conjugate_family_name(ConjugateFamily family)
{
  switch (family)
  {
    case ConjugateFamily::normal: return "normal";
    case ConjugateFamily::gamma: return "gamma";
    case ConjugateFamily::invgamma: return "inverse gamma";
    default: return "beta";
  }
}

}

#endif
