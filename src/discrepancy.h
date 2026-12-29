#ifndef DISCREPANCY_H
#define DISCREPANCY_H

#include "linear_algebra.h"
#include <string>
#include <vector>

namespace ilike
{

// (GB7, dev/algorithms/generalised-bayes.md GB-8) discrepancies between two
// data sets given as rows (n x d), for ABC on whole data sets (Bernton,
// Jacob, Gerber & Robert, arXiv 1905.03747; Park, Jitkrittum & Sejdinovic's
// K2-ABC) and for time series by an embedding of the rows (Alquier,
// Fermanian & Poignard, arXiv 2601.11233; the WABC paper's reconstructions).

struct DiscrepancySpec
{
  std::string kind = "wasserstein";   // wasserstein or mmd
  double p = 1.0;                     // (wasserstein) the order
  std::string method = "exact";       // (wasserstein) sort, hilbert, swapping or exact
  std::vector<unsigned> lags;         // delay embedding: row t is (x_t, x_{t - l_1}, …); empty: none
  double curve = -1.0;                // curve matching: lambda >= 0 adds lambda |t - s| to the ground cost; < 0: none
  double bandwidth = -1.0;            // (mmd) the Gaussian kernel's bandwidth; <= 0: not set
};

// the rows after the embedding: lags give rows from max(lags) + 1 on
arma::mat embed_rows(const arma::mat &rows, const DiscrepancySpec &spec);

// the discrepancy between two sets of rows (embedded already): for
// wasserstein (with equal numbers of rows), W_p = (n^-1 sum_i c(y_i,
// z_sigma(i)))^(1/p), c the ground cost |y - z|^p (plus lambda |t - s| for
// curve matching, the times being the rows' positions), sigma the optimal
// assignment (exact: Hungarian algorithm, O(n^3)), the Hilbert curve's
// (hilbert: both sets ordered along one curve, a common map; an upper bound),
// that improved by pairwise swaps (swapping; between the two), or the
// sorted order (sort: one dimension, where it is exact); for mmd, the
// V-statistic MMD, sqrt(mean k(x, x') + mean k(y, y') - 2 mean k(x, y))
double discrepancy(const arma::mat &x, const arma::mat &y, const DiscrepancySpec &spec);

// (generalised-bayes.md GB-19 S2) its derivative in the rows of x, and the
// adjoint of embed_rows (a derivative in the embedded rows back to the rows)
arma::mat discrepancy_gradient(const arma::mat &x, const arma::mat &y, const DiscrepancySpec &spec);
arma::mat embed_rows_adjoint(const arma::mat &embedded_gradient, arma::uword rows, arma::uword columns, const DiscrepancySpec &spec);

// the median distance between the rows (the first 1000), for a bandwidth
double median_row_distance(const arma::mat &rows);

}

#endif
