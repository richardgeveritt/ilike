#ifndef PARETOSMOOTHING_H
#define PARETOSMOOTHING_H

#include <RcppArmadillo.h>

namespace ilike
{

// (dev/algorithms/smc.md P7) Pareto-smoothed importance sampling's
// diagnostic (Vehtari, Simpson, Gelman, Yao & Gabry, "Pareto smoothed
// importance sampling", JMLR 2024): the shape k of a generalised Pareto
// distribution fitted to the largest M = ceil(min(N/5, 3 sqrt N)) weights,
// as exceedances over the next largest, by Zhang & Stephens' (2009)
// estimator with the weakly informative prior on k that the paper uses.
// Large k means a heavy right tail of the weights: k > 0.7 flags an
// estimate that is not reliable. Of log weights (unnormalised: the shape
// does not depend on the scale). Weights of -inf are left out (zero
// weight). NaN if any weight is NaN or +inf, or if fewer than 5 are in the
// tail; -inf if the tail's weights are all equal (no tail at all, as with
// equal weights).
double pareto_k_hat(const arma::colvec &log_weights);

}

#endif
