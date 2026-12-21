#include "transport_plan.h"
#include <limits>
#include <vector>

namespace ilike
{

arma::mat transport_plan(const arma::colvec &mu, const arma::colvec &nu, const arma::mat &D)
{
  const arma::uword n = mu.n_elem, m = nu.n_elem;
  arma::mat F(n, m, arma::fill::zeros);
  if ((n == 0) || (m == 0))
    return F;
  const double infinity = std::numeric_limits<double>::infinity();
  // (amounts below this are rounding, not mass)
  const double tiny = 1e-14;
  arma::colvec supply = mu, demand = nu;
  // potentials of the sources (0, …, n - 1) and the sinks (n, …, n + m - 1)
  std::vector<double> potential(n + m, 0.0), distance(n + m);
  std::vector<int> previous(n + m);
  std::vector<char> done(n + m);
  for (size_t round = 0; round < 4*(n + m)*(n + m) + 16; ++round)
  {
    if ((arma::accu(supply) <= tiny) || (arma::accu(demand) <= tiny))
      break;
    // Dijkstra from every source with supply left, on reduced costs: a source
    // reaches every sink (cost D_ij), a sink reaches the sources that send it
    // flow (cost -D_ij)
    std::fill(distance.begin(), distance.end(), infinity);
    std::fill(previous.begin(), previous.end(), -1);
    std::fill(done.begin(), done.end(), 0);
    for (arma::uword i = 0; i < n; ++i)
      if (supply[i] > tiny)
        distance[i] = 0.0;
    for (;;)
    {
      int u = -1;
      for (arma::uword k = 0; k < n + m; ++k)
        if (!done[k] && (distance[k] < infinity) && ((u < 0) || (distance[k] < distance[u])))
          u = int(k);
      if (u < 0)
        break;
      done[u] = 1;
      if (arma::uword(u) < n)
      {
        for (arma::uword j = 0; j < m; ++j)
        {
          const double d = distance[u] + D(u, j) + potential[u] - potential[n + j];
          if (!done[n + j] && (d < distance[n + j]))
          {
            distance[n + j] = d;
            previous[n + j] = u;
          }
        }
      }
      else
      {
        const arma::uword j = arma::uword(u) - n;
        for (arma::uword i = 0; i < n; ++i)
          if (F(i, j) > tiny)
          {
            const double d = distance[u] - D(i, j) + potential[u] - potential[i];
            if (!done[i] && (d < distance[i]))
            {
              distance[i] = d;
              previous[i] = u;
            }
          }
      }
    }
    // the nearest sink with demand left
    int sink = -1;
    for (arma::uword j = 0; j < m; ++j)
      if ((demand[j] > tiny) && (distance[n + j] < infinity) && ((sink < 0) || (distance[n + j] < distance[sink])))
        sink = int(n + j);
    if (sink < 0)
      break;
    // the path back to its source, and how much it can carry
    double amount = demand[sink - n];
    int v = sink, source = -1;
    while (v >= 0)
    {
      const int u = previous[v];
      if (u < 0)
      {
        source = v;
        break;
      }
      if (arma::uword(u) >= n)
        amount = std::min(amount, F(v, u - n));
      v = u;
    }
    if ((source < 0) || (arma::uword(source) >= n))
      break;
    amount = std::min(amount, supply[source]);
    v = sink;
    while (previous[v] >= 0)
    {
      const int u = previous[v];
      if (arma::uword(u) < n)
        F(u, v - n) += amount;
      else
        F(v, u - n) -= amount;
      v = u;
    }
    supply[source] -= amount;
    demand[sink - n] -= amount;
    // the potentials, so that reduced costs stay non-negative
    double largest = 0.0;
    for (arma::uword k = 0; k < n + m; ++k)
      if (distance[k] < infinity)
        largest = std::max(largest, distance[k]);
    for (arma::uword k = 0; k < n + m; ++k)
      potential[k] += (distance[k] < infinity) ? distance[k] : largest;
  }
  F.elem(arma::find(F < 0.0)).zeros();
  return F;
}

}
