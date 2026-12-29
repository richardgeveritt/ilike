#ifndef ZEROTARGET_H
#define ZEROTARGET_H

#include "linear_algebra.h"

namespace ilike
{

// (C364) The Metropolis-Hastings decision at a current point of zero target
// (log target -inf, the denominator of the ratio): the ratio
// pi(x') q(x | x') / (pi(x) q(x' | x)) is then +inf for any proposal of
// positive target, so the proposal is accepted whatever the other terms. Such
// points have probability zero under the target, so a chain in its stationary
// regime never visits one: they arise only as starting values, or as a
// pseudo-marginal chain's start with an estimate of zero (e.g. all of an ABC
// estimate's simulations outside the tolerance). Rejecting there (the old
// convention) left such a chain at its start for ever. (C570) A NaN current
// target counts as zero too (e.g. a prior of -inf plus a factor that is NaN
// there): the ratio would be NaN for every proposal, and log_u < NaN is false,
// so the chain never moved.
inline bool leaves_zero_target(double numerator, double denominator)
{
  return ((denominator == -arma::datum::inf) || std::isnan(denominator)) &&
         (numerator > -arma::datum::inf); // (false for a NaN numerator)
}

// (C572) A log target as a move with its own accept rule should read it: NaN
// (e.g. a prior of -inf plus a factor that is NaN there) is zero density, -inf,
// so that rules testing == -inf (leave a point of zero target, never enter
// one) cover it. Without this, delayed rejection and bouncy left a point of
// -inf for a NaN one and then stayed there for ever.
inline double nan_as_zero_target(double log_target)
{
  return std::isnan(log_target) ? -arma::datum::inf : log_target;
}

}

#endif
