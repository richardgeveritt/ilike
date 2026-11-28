#ifndef PATHAVERAGING_H
#define PATHAVERAGING_H

#include <RcppArmadillo.h>
using namespace Rcpp;

#include <vector>
#include "distributions.h"

namespace ilike
{

// (dev/algorithms/conditional-smc.md U8; 2101.01253 §4, Theorem 4.1 and
// Algorithm 7) The average over all M^T paths of a stored run, of a ratio
// that factorises over times, under the backward-sampling law of the run.
// With log_w[t] the run's log weights at time t, log_f_from[t](i, j) the
// transition density (from i at t to j at t + 1) at the parameters the run
// was made at, and the "to" terms at other parameters: the backward law is
//   b(k) = w_{T-1}(k_{T-1})/W_{T-1} prod_{t<T-1} w_t(k_t) f_from(k_t, k_{t+1}) / N_t(k_{t+1}),
//   N_t(j) = sum_i w_t(i) f_from(i, j),
// and the returned log of sum_k b(k) exp(sum_t [state_to - state_from](k_t)
// + sum_t [log f_to - log f_from](k_t, k_{t+1})) is computed by a forward
// (sum-product) pass in O(M^2 T). With chosen != NULL, k is drawn with
// probability proportional to its term by the same quantities backwards
// (forward filtering, backward sampling).
double averaged_path_log_sum(const std::vector<arma::colvec> &log_w,
                             const std::vector<arma::mat> &log_f_from,
                             const std::vector<arma::colvec> &state_from,
                             const std::vector<arma::colvec> &state_to,
                             const std::vector<arma::mat> &log_f_to,
                             RandomNumberGenerator* rng,
                             std::vector<size_t>* chosen);

}

#endif
