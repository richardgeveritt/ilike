#ifndef NANWEIGHTS_H
#define NANWEIGHTS_H

#include "linear_algebra.h"
#include <atomic>

namespace ilike
{

// (C570) A target that is NaN (e.g. a prior of -inf plus a factor that is NaN
// outside the prior's support: -inf + NaN = NaN) is taken as zero density,
// as Metropolis-Hastings already does (log_u < NaN is false). A NaN weight
// left in place would make log_sum_exp, and so the normalising constant, the
// ESS and every normalised weight, NaN, and an ESS of NaN stops resampling.
//
// The weights so replaced in the current run (nested estimators' runs
// included) are counted here, so that the R entry points can warn once after
// the run that it happened (algorithm_interface.cpp). Only weights of points
// that were alive count: a point already at weight zero stays at zero and
// does not count again. The count is of weights computed, not of points (a
// bisection for the next target reweights a generation at every trial
// value), so only whether it is zero is reported. One counter for the
// process: R runs one algorithm at a time, and an atomic is safe for nested
// estimators run in parallel.
inline std::atomic<size_t>& nan_weight_count()
{
  static std::atomic<size_t> count(0);
  return count;
}

// Replace NaN entries of the new log weights (previous + incremental) by -inf,
// and NaN incremental weights too (the CESS uses them). previous may be empty
// (weights set directly).
inline void replace_nan_weights(arma::colvec &log_weights,
                                arma::colvec &incremental,
                                const arma::colvec &previous)
{
  if (!log_weights.has_nan())
    return; // (the usual case: one pass, nothing else)
  size_t replaced = 0;
  for (arma::uword i = 0; i < log_weights.n_elem; ++i)
  {
    if (std::isnan(log_weights[i]))
    {
      // (C1029) a point already dead does not count: its previous normalised
      // weight is -inf, or NaN when every weight of the previous generation
      // was -inf (normalising them gives -inf - (-inf)), as for the single
      // particle of an annealed path whose estimate was zero at an earlier
      // bridge: that is not a NaN target
      if ((previous.n_elem != log_weights.n_elem) || ((previous[i] != -arma::datum::inf) && !std::isnan(previous[i])))
        ++replaced;
      log_weights[i] = -arma::datum::inf;
      if ((incremental.n_elem == log_weights.n_elem) && std::isnan(incremental[i]))
        incremental[i] = -arma::datum::inf;
    }
  }
  nan_weight_count() += replaced;
}

}

#endif
