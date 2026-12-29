#include <algorithm>
#include "hooks.h"
#include <cmath>
#include <limits>
#include "discrepancy.h"
#include "hilbert_sort.h"

namespace ilike
{

arma::mat embed_rows(const arma::mat &rows, const DiscrepancySpec &spec)
{
  if (spec.lags.empty())
    return rows;
  const unsigned largest = *std::max_element(spec.lags.begin(), spec.lags.end());
  if (rows.n_rows <= largest)
    ilike::stop("a delay embedding with lag " + std::to_string(largest) + " needs more than " + std::to_string(largest) + " rows.");
  const arma::uword n = rows.n_rows - largest, d = rows.n_cols;
  arma::mat out(n, d*spec.lags.size());
  for (size_t k = 0; k < spec.lags.size(); ++k)
    out.cols(k*d, (k + 1)*d - 1) = rows.rows(largest - spec.lags[k], largest - spec.lags[k] + n - 1);
  return out;
}

double median_row_distance(const arma::mat &rows)
{
  const arma::uword used = std::min<arma::uword>(rows.n_rows, 1000);
  std::vector<double> distances;
  for (arma::uword i = 0; i < used; ++i)
    for (arma::uword j = i + 1; j < used; ++j)
      distances.push_back(arma::norm(rows.row(i) - rows.row(j), 2));
  if (distances.empty())
    return 0.0;
  const size_t half = distances.size()/2;
  std::nth_element(distances.begin(), distances.begin() + half, distances.end());
  double median = distances[half];
  if (distances.size() % 2 == 0)
    median = 0.5*(median + *std::max_element(distances.begin(), distances.begin() + half));
  return median;
}

// the ground cost between row i of x and row j of y
static inline double ground_cost(const arma::mat &x, const arma::mat &y, arma::uword i, arma::uword j, const DiscrepancySpec &spec)
{
  double rho = arma::norm(x.row(i) - y.row(j), 2);
  if (spec.curve >= 0.0)
    rho += spec.curve*std::abs(double(i) - double(j));
  return std::pow(rho, spec.p);
}

// the optimal assignment for the cost matrix (n x n): Hungarian algorithm
// with potentials (O(n^3)); assignment[i] = the column of row i
static std::vector<arma::uword> hungarian(const arma::mat &cost)
{
  const arma::uword n = cost.n_rows;
  const double inf = std::numeric_limits<double>::infinity();
  std::vector<double> u(n + 1, 0.0), v(n + 1, 0.0), minv(n + 1);
  std::vector<arma::uword> p(n + 1, 0), way(n + 1, 0);
  std::vector<char> used(n + 1);
  for (arma::uword i = 1; i <= n; ++i)
  {
    p[0] = i;
    arma::uword j0 = 0;
    std::fill(minv.begin(), minv.end(), inf);
    std::fill(used.begin(), used.end(), 0);
    do
    {
      used[j0] = 1;
      const arma::uword i0 = p[j0];
      double delta = inf;
      arma::uword j1 = 0;
      for (arma::uword j = 1; j <= n; ++j)
        if (!used[j])
        {
          const double current = cost(i0 - 1, j - 1) - u[i0] - v[j];
          if (current < minv[j])
          {
            minv[j] = current;
            way[j] = j0;
          }
          if (minv[j] < delta)
          {
            delta = minv[j];
            j1 = j;
          }
        }
      for (arma::uword j = 0; j <= n; ++j)
        if (used[j])
        {
          u[p[j]] += delta;
          v[j] -= delta;
        }
        else
          minv[j] -= delta;
      j0 = j1;
    } while (p[j0] != 0);
    do
    {
      const arma::uword j1 = way[j0];
      p[j0] = p[j1];
      j0 = j1;
    } while (j0 != 0);
  }
  std::vector<arma::uword> assignment(n);
  for (arma::uword j = 1; j <= n; ++j)
    assignment[p[j] - 1] = j - 1;
  return assignment;
}

// the orders of x's and y's rows along one Hilbert curve (the two sets
// stacked, so that they share the curve's map); with curve matching, each
// row's time lambda t is a coordinate
static void hilbert_ranks(const arma::mat &x, const arma::mat &y, const DiscrepancySpec &spec,
                          std::vector<arma::uword> &x_order, std::vector<arma::uword> &y_order)
{
  arma::mat stacked = arma::join_cols(x, y);
  if (spec.curve >= 0.0)
  {
    arma::colvec times(stacked.n_rows);
    for (arma::uword i = 0; i < x.n_rows; ++i)
      times(i) = spec.curve*double(i);
    for (arma::uword j = 0; j < y.n_rows; ++j)
      times(x.n_rows + j) = spec.curve*double(j);
    stacked = arma::join_rows(stacked, times);
  }
  std::vector<size_t> order = hilbert_order(stacked);
  x_order.clear();
  y_order.clear();
  for (size_t k : order)
  {
    if (k < x.n_rows)
      x_order.push_back(arma::uword(k));
    else
      y_order.push_back(arma::uword(k - x.n_rows));
  }
}

// (generalised-bayes.md GB-19 S2) the assignment of the Wasserstein distance
// between the rows of x and y (equal numbers): row i of x to row
// assignment[i] of y, by the method of spec
static std::vector<arma::uword> wasserstein_assignment(const arma::mat &x, const arma::mat &y, const DiscrepancySpec &spec)
{
  const arma::uword n = x.n_rows;
  std::vector<arma::uword> assignment(n);
  if (spec.method == "sort")
  {
    if ((x.n_cols != 1) || (spec.curve >= 0.0))
      ilike::stop("wasserstein(method = sort) is for one-dimensional rows without curve matching (method = hilbert, swapping or exact otherwise).");
    arma::uvec ox = arma::sort_index(x.col(0)), oy = arma::sort_index(y.col(0));
    for (arma::uword k = 0; k < n; ++k)
      assignment[ox(k)] = oy(k);
  }
  else if ((spec.method == "hilbert") || (spec.method == "swapping"))
  {
    std::vector<arma::uword> ox, oy;
    hilbert_ranks(x, y, spec, ox, oy);
    for (arma::uword k = 0; k < n; ++k)
      assignment[ox[k]] = oy[k];
    if (spec.method == "swapping")
    {
      // pairwise swaps that lower the cost, sweep after sweep, until none does
      for (int sweep = 0; sweep < 1000; ++sweep)
      {
        bool changed = false;
        for (arma::uword i = 0; i < n; ++i)
          for (arma::uword j = i + 1; j < n; ++j)
          {
            const double now = ground_cost(x, y, i, assignment[i], spec) + ground_cost(x, y, j, assignment[j], spec);
            const double swapped = ground_cost(x, y, i, assignment[j], spec) + ground_cost(x, y, j, assignment[i], spec);
            if (swapped < now - 1e-12*std::max(1.0, now))
            {
              std::swap(assignment[i], assignment[j]);
              changed = true;
            }
          }
        if (!changed)
          break;
      }
    }
  }
  else if (spec.method == "exact")
  {
    arma::mat cost(n, n);
    for (arma::uword i = 0; i < n; ++i)
      for (arma::uword j = 0; j < n; ++j)
        cost(i, j) = ground_cost(x, y, i, j, spec);
    assignment = hungarian(cost);
  }
  else
    ilike::stop("wasserstein(method = …): sort, hilbert, swapping or exact.");
  return assignment;
}

double discrepancy(const arma::mat &x, const arma::mat &y, const DiscrepancySpec &spec)
{
  if (x.n_cols != y.n_cols)
    ilike::stop("a discrepancy between data sets: the simulated rows have " + std::to_string(x.n_cols) + " elements, the observed " +
               std::to_string(y.n_cols) + ".");
  if (spec.kind == "mmd")
  {
    if (!(spec.bandwidth > 0.0))
      ilike::stop("mmd: the bandwidth is not set.");
    const double h2 = spec.bandwidth*spec.bandwidth;
    auto mean_kernel = [&](const arma::mat &a, const arma::mat &b) {
      double total = 0.0;
      for (arma::uword i = 0; i < a.n_rows; ++i)
        for (arma::uword j = 0; j < b.n_rows; ++j)
          total += std::exp(-0.5*arma::accu(arma::square(a.row(i) - b.row(j)))/h2);
      return total/(double(a.n_rows)*double(b.n_rows));
    };
    return std::sqrt(std::max(0.0, mean_kernel(x, x) + mean_kernel(y, y) - 2.0*mean_kernel(x, y)));
  }
  if (spec.kind != "wasserstein")
    ilike::stop("unknown discrepancy " + spec.kind + ".");
  const arma::uword n = x.n_rows;
  if (y.n_rows != n)
    ilike::stop("a Wasserstein distance between data sets: the simulated data have " + std::to_string(n) + " rows (after any "
               "embedding), the observed " + std::to_string(y.n_rows) + "; the simulator gives a data set of the observed size.");
  if (n == 0)
    return 0.0;
  const std::vector<arma::uword> assignment = wasserstein_assignment(x, y, spec);
  double total = 0.0;
  for (arma::uword i = 0; i < n; ++i)
    total += ground_cost(x, y, i, assignment[i], spec);
  return std::pow(total/double(n), 1.0/spec.p);
}

// (generalised-bayes.md GB-19 S2) the derivative of the discrepancy in the
// rows of x (embedded already): for the Wasserstein distance with the
// assignment held fixed, d/dx_i of (n^-1 sum_i rho_i^p)^(1/p), rho_i the
// distance of row i to its partner (plus the curve term, which x does not
// change), which is the gradient of the distance for the exact assignment
// (envelope theorem) and of the value computed for the others, almost
// everywhere; for the MMD, of sqrt(mean k(x, x') + mean k(y, y') - 2 mean k(x, y))
arma::mat discrepancy_gradient(const arma::mat &x, const arma::mat &y, const DiscrepancySpec &spec)
{
  arma::mat gradient(arma::size(x), arma::fill::zeros);
  if (spec.kind == "mmd")
  {
    const double h2 = spec.bandwidth*spec.bandwidth;
    const double value = discrepancy(x, y, spec);
    if (!(value > 0.0))
      return gradient;
    const double nx = double(x.n_rows), ny = double(y.n_rows);
    for (arma::uword i = 0; i < x.n_rows; ++i)
    {
      arma::rowvec g(x.n_cols, arma::fill::zeros);
      for (arma::uword j = 0; j < x.n_rows; ++j)
      {
        const arma::rowvec d = x.row(i) - x.row(j);
        g += (2.0/(nx*nx))*(-std::exp(-0.5*arma::accu(arma::square(d))/h2)/h2)*d;
      }
      for (arma::uword j = 0; j < y.n_rows; ++j)
      {
        const arma::rowvec d = x.row(i) - y.row(j);
        g -= (2.0/(nx*ny))*(-std::exp(-0.5*arma::accu(arma::square(d))/h2)/h2)*d;
      }
      gradient.row(i) = g/(2.0*value);
    }
    return gradient;
  }
  const arma::uword n = x.n_rows;
  if (n == 0)
    return gradient;
  const std::vector<arma::uword> assignment = wasserstein_assignment(x, y, spec);
  double total = 0.0;
  for (arma::uword i = 0; i < n; ++i)
    total += ground_cost(x, y, i, assignment[i], spec);
  if (!(total > 0.0))
    return gradient;
  // dW/dT = (1/p) (T/n)^(1/p - 1) / n
  const double outer = std::pow(total/double(n), 1.0/spec.p - 1.0)/(spec.p*double(n));
  for (arma::uword i = 0; i < n; ++i)
  {
    const arma::rowvec d = x.row(i) - y.row(assignment[i]);
    const double distance = arma::norm(d, 2);
    if (!(distance > 0.0))
      continue;
    double rho = distance;
    if (spec.curve >= 0.0)
      rho += spec.curve*std::abs(double(i) - double(assignment[i]));
    gradient.row(i) = outer*spec.p*std::pow(rho, spec.p - 1.0)*d/distance;
  }
  return gradient;
}

// (GB-19 S2) the adjoint of embed_rows: a derivative in the embedded rows
// taken back to the rows (each row's contributions added)
arma::mat embed_rows_adjoint(const arma::mat &embedded_gradient, arma::uword rows, arma::uword columns, const DiscrepancySpec &spec)
{
  if (spec.lags.empty())
    return embedded_gradient;
  const unsigned largest = *std::max_element(spec.lags.begin(), spec.lags.end());
  const arma::uword n = rows - largest, d = columns;
  arma::mat gradient(rows, columns, arma::fill::zeros);
  for (size_t k = 0; k < spec.lags.size(); ++k)
    gradient.rows(largest - spec.lags[k], largest - spec.lags[k] + n - 1) += embedded_gradient.cols(k*d, (k + 1)*d - 1);
  return gradient;
}

}
