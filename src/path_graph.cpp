#include <queue>
#include <algorithm>
#include "path_graph.h"
#include "core_functions.h"

namespace ilike
{

void PathTree::build(const arma::mat &nodes_in, const arma::rowvec &root_in, const arma::mat &V_in, size_t neighbours_in)
{
  this->nodes = nodes_in;
  this->root = root_in;
  this->neighbours = std::max(neighbours_in, size_t(1));
  const size_t d = root_in.n_elem;

  // V = U^T U (a small ridge if V is not positive definite, e.g. from few
  // draws or a statistic that did not vary): the score ||(b - a) U^T||^2
  arma::mat V = 0.5 * (V_in + V_in.t());
  arma::mat U;
  double ridge = 1e-10 * std::max(1.0, arma::trace(V) / double(std::max(d, size_t(1))));
  while (!arma::chol(U, V + ridge * arma::eye(d, d)))
    ridge = (ridge > 0.0) ? 10.0 * ridge : 1e-10;
  this->factor = U.t();
  this->scaled_nodes = this->nodes * this->factor;
  this->scaled_root = this->scaled(this->root);

  // the graph: the points 0..N-1 and the root N, each joined to its k
  // nearest, both ways (brute force: O(N^2 d))
  const size_t N = this->nodes.n_rows;
  arma::mat all = arma::join_cols(this->scaled_nodes, this->scaled_root);
  std::vector<std::vector<std::pair<size_t, double>>> edges(N + 1);
  std::vector<std::pair<double, size_t>> row;
  for (size_t i = 0; i <= N; ++i)
  {
    row.clear();
    // (C478) the nearest point inside the sphere whose diameter is the hop
    // from i to the root: the points that lower that hop's score (the paper's
    // property of the score); joined to i whatever k is, so that every point
    // has a chain to the root that always gains (k nearest alone can leave a
    // tight cluster joined only to itself)
    double nearest_inside = arma::datum::inf;
    size_t inside = N;
    for (size_t j = 0; j <= N; ++j)
      if (j != i)
      {
        double distance = arma::accu(arma::square(all.row(j) - all.row(i)));
        row.push_back(std::make_pair(distance, j));
        if ((i < N) && (j < N) && (distance < nearest_inside) &&
            (arma::dot(all.row(j) - all.row(i), this->scaled_root - all.row(j)) > 0.0))
        {
          nearest_inside = distance;
          inside = j;
        }
      }
    if ((i < N) && (inside < N))
    {
      edges[i].push_back(std::make_pair(inside, nearest_inside));
      edges[inside].push_back(std::make_pair(i, nearest_inside));
    }
    size_t k = std::min(this->neighbours, row.size());
    std::partial_sort(row.begin(), row.begin() + k, row.end());
    for (size_t m = 0; m < k; ++m)
    {
      edges[i].push_back(std::make_pair(row[m].second, row[m].first));
      edges[row[m].second].push_back(std::make_pair(i, row[m].first));
    }
  }
  // every point also hops straight to the root (C477): its best path may be
  // the direct hop when nothing useful lies between, and the root need not
  // be among its k nearest (a duplicate of a neighbour edge is harmless)
  for (size_t i = 0; i < N; ++i)
  {
    double direct = arma::accu(arma::square(this->scaled_root - this->scaled_nodes.row(i)));
    edges[i].push_back(std::make_pair(N, direct));
    edges[N].push_back(std::make_pair(i, direct));
  }

  // Dijkstra from the root
  this->cost = arma::colvec(N + 1, arma::fill::value(arma::datum::inf));
  std::vector<int> previous(N + 1, -2);
  typedef std::pair<double, size_t> Entry;
  std::priority_queue<Entry, std::vector<Entry>, std::greater<Entry>> queue;
  this->cost[N] = 0.0;
  previous[N] = -1;
  queue.push(std::make_pair(0.0, N));
  while (!queue.empty())
  {
    Entry top = queue.top();
    queue.pop();
    if (top.first > this->cost[top.second])
      continue;
    for (const auto &edge : edges[top.second])
    {
      double candidate = top.first + edge.second;
      if (candidate < this->cost[edge.first])
      {
        this->cost[edge.first] = candidate;
        previous[edge.first] = int(top.second);
        queue.push(std::make_pair(candidate, edge.first));
      }
    }
  }
  // parents of the points: -1 is the root
  this->parents.assign(N, -1);
  for (size_t i = 0; i < N; ++i)
    this->parents[i] = (previous[i] == int(N)) ? -1 : previous[i];
  this->cost.resize(N);
  this->is_built = true;
}

double PathTree::score(const arma::rowvec &a, const arma::rowvec &b) const
{
  return arma::accu(arma::square(this->scaled(b) - this->scaled(a)));
}

int PathTree::first_node(const arma::rowvec &theta, double &total) const
{
  arma::rowvec s = this->scaled(theta);
  total = arma::accu(arma::square(this->scaled_root - s));
  int best = -1;
  const size_t N = this->scaled_nodes.n_rows;
  if (N == 0)
    return best;
  std::vector<std::pair<double, size_t>> row(N);
  for (size_t j = 0; j < N; ++j)
    row[j] = std::make_pair(arma::accu(arma::square(this->scaled_nodes.row(j) - s)), j);
  size_t k = std::min(this->neighbours, N);
  // (C478) and the nearest point inside the sphere on the hop to the root
  double nearest_inside = arma::datum::inf;
  size_t inside = N;
  for (size_t j = 0; j < N; ++j)
    if ((row[j].first < nearest_inside) &&
        (arma::dot(this->scaled_nodes.row(j) - s, this->scaled_root - this->scaled_nodes.row(j)) > 0.0))
    {
      nearest_inside = row[j].first;
      inside = j;
    }
  if ((inside < N) && (nearest_inside + this->cost[inside] < total))
  {
    total = nearest_inside + this->cost[inside];
    best = int(inside);
  }
  std::partial_sort(row.begin(), row.begin() + k, row.end());
  for (size_t m = 0; m < k; ++m)
  {
    double candidate = row[m].first + this->cost[row[m].second];
    if (candidate < total)
    {
      total = candidate;
      best = int(row[m].second);
    }
  }
  return best;
}

}

// (M2) for the tests: the tree on the points (rows of nodes), rooted at root,
// with the score's matrix V and k neighbours, and the best path of each
// point of queries. Parents and first points are 1-based, 0 for the root.
ilike::RecipeValue ilike::path_tree_check(const arma::mat &nodes, const arma::rowvec &root, const arma::mat &V, size_t neighbours,
                                          const arma::mat &queries)
{
  ilike::PathTree tree;
  tree.build(nodes, root, V, neighbours);
  std::vector<int> parent(nodes.n_rows);
  std::vector<double> cost(nodes.n_rows);
  for (size_t n = 0; n < nodes.n_rows; ++n)
  {
    parent[n] = tree.parent(n) + 1;
    cost[n] = tree.cost_to_root(n);
  }
  std::vector<int> first(queries.n_rows);
  std::vector<double> total(queries.n_rows);
  for (size_t q = 0; q < queries.n_rows; ++q)
  {
    double t = 0.0;
    first[q] = tree.first_node(queries.row(q), t) + 1;
    total[q] = t;
  }
  RecipeValue result = RecipeValue::list();
  result.push_back(parent, "parent");
  result.push_back(cost, "cost");
  result.push_back(first, "first");
  result.push_back(total, "total");
  return result;
}
