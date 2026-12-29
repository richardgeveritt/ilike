#include <cmath>
#include "hooks.h"
#include "path_averaging.h"
#include "latent_candidates.h"

namespace ilike
{

static double log_sum_exp_col(const arma::colvec &v)
{
  const double largest = v.max();
  if (!std::isfinite(largest))
    return largest;
  return largest + std::log(arma::accu(arma::exp(v - largest)));
}

double averaged_path_log_sum(const std::vector<arma::colvec> &log_w,
                             const std::vector<arma::mat> &log_f_from,
                             const std::vector<arma::colvec> &state_from,
                             const std::vector<arma::colvec> &state_to,
                             const std::vector<arma::mat> &log_f_to,
                             RandomNumberGenerator* rng,
                             std::vector<size_t>* chosen)
{
  const size_t T = log_w.size();
  if (T == 0)
    ilike::stop("averaged_path_log_sum: no times.");
  // alpha[t](j): the log of the sum over k_0..k_t of the terms up to the
  // transition into j at time t + 1 (t = 0, ..., T - 2)
  std::vector<arma::colvec> alpha(T > 0 ? T - 1 : 0);
  for (size_t t = 0; t + 1 < T; ++t)
  {
    const size_t M = log_w[t].n_elem, M_next = log_w[t + 1].n_elem;
    arma::colvec base = log_w[t] + state_to[t] - state_from[t];
    if (t > 0)
      base += alpha[t - 1];
    alpha[t].set_size(M_next);
    for (size_t j = 0; j < M_next; ++j)
    {
      arma::colvec numerator = base + log_f_to[t].col(j);
      arma::colvec normaliser = log_w[t] + log_f_from[t].col(j);
      alpha[t](j) = log_sum_exp_col(numerator) - log_sum_exp_col(normaliser);
    }
    (void)M;
  }
  arma::colvec last = log_w[T - 1] + state_to[T - 1] - state_from[T - 1];
  if (T > 1)
    last += alpha[T - 2];
  const double result = log_sum_exp_col(last) - log_sum_exp_col(log_w[T - 1]);
  if (chosen != NULL)
  {
    chosen->assign(T, 0);
    (*chosen)[T - 1] = LatentCandidates::draw_from(*rng, arma::rowvec(last.t()));
    for (size_t t = T - 1; t > 0; --t)
    {
      arma::colvec weights = log_w[t - 1] + state_to[t - 1] - state_from[t - 1] + log_f_to[t - 1].col((*chosen)[t]);
      if (t > 1)
        weights += alpha[t - 2];
      (*chosen)[t - 1] = LatentCandidates::draw_from(*rng, arma::rowvec(weights.t()));
    }
  }
  return result;
}

}
