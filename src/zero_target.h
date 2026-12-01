#ifndef ZEROTARGET_H
#define ZEROTARGET_H

#include <RcppArmadillo.h>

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
// convention) left such a chain at its start for ever.
inline bool leaves_zero_target(double numerator, double denominator)
{
  return (denominator == -arma::datum::inf) && (numerator > -arma::datum::inf); // (false for a NaN numerator)
}

}

#endif
