#ifndef BLOCKPOISSON_H
#define BLOCKPOISSON_H

#include "linear_algebra.h"
#include <cstdint>
#include <vector>
#include "distributions.h"

namespace ilike
{

// (GB6, dev/algorithms/generalised-bayes.md; shared by the estimated
// normalising constants, C304, and the scoring rules) the block-Poisson
// estimate of exp(-X) from independent unbiased estimates of X (Quiroz,
// Tran, Villani & Kohn 2021; Yang, Quiroz, Kohn & Sisson, arXiv 2210.02734,
// Definition 1): L blocks, block l with chi_l ~ Pois(m) estimates Xhat_{l,h},
//   Lhat = prod_l [ exp(a/L + m) prod_{h <= chi_l} (-Xhat_{l,h} - a) / (m L) ],
// unbiased for exp(-X) for any lower point a chosen independently of the
// blocks' estimates; possibly negative (where some Xhat > -a).

// the blocks' seeds: drawn when there are none, or (correlated, after
// carrying the current estimate's seeds over) one of them replaced
void block_poisson_seeds(std::vector<uint64_t> &seeds, bool &refresh_one, size_t blocks, RandomNumberGenerator &rng);

// log |Lhat| from the blocks' estimates of X (one vector per block), with its
// sign in sign
double block_poisson_log_abs(const std::vector<std::vector<double>> &estimates, double mean, double lower, double &sign);

}

#endif
