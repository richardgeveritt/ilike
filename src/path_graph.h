#ifndef PATHGRAPH_H
#define PATHGRAPH_H

#include "linear_algebra.h"
#include <vector>

namespace ilike
{

// (M2, dev/algorithms/unnormalised.md) The search for the path of the path
// estimator of Everitt, Prangle, Maybank & Bell (2017, arXiv 1710.04382,
// section 2.4): the score of a path theta = Pi_0, Pi_1, ..., Pi_l = root is
// sum_i (Pi_{i+1} - Pi_i)^T V (Pi_{i+1} - Pi_i) (their eq. 11 with one V), the
// variance of the log of the estimate along it. The points (the cache's
// nodes) and the root (theta_hat) form a graph in which each point is joined
// to its k nearest (in the score's metric), both ways, to the root
// directly (C477), and to its nearest point inside the sphere whose diameter
// is its hop to the root (C478: the points that lower the score); one Dijkstra from the
// root gives every point its least score to the root and its next point on
// that path (its parent). A new point theta then takes the best of the
// direct hop and its k nearest points' hop plus their score to the root:
// the least score over the graph's paths, for all particles from one search.
class PathTree
{
public:

  PathTree() {}

  // nodes: one row per point; root: the end of every path; V: the score's
  // matrix (made positive definite by a small ridge if it is not)
  void build(const arma::mat &nodes_in, const arma::rowvec &root_in, const arma::mat &V_in, size_t neighbours_in);

  bool built() const { return this->is_built; }
  size_t size() const { return this->nodes.n_rows; }

  // the score of the hop from a to b
  double score(const arma::rowvec &a, const arma::rowvec &b) const;

  // for a new point: its first point on the best path (-1: straight to the
  // root) and that path's score
  int first_node(const arma::rowvec &theta, double &total) const;

  // a point's next point towards the root (-1: the root) and its score to the root
  int parent(size_t n) const { return this->parents[n]; }
  double cost_to_root(size_t n) const { return this->cost[n]; }

  const arma::rowvec &get_root() const { return this->root; }
  arma::rowvec node(size_t n) const { return this->nodes.row(n); }

private:

  // the points on the scale where the score is the squared Euclidean distance
  arma::rowvec scaled(const arma::rowvec &point) const { return point * this->factor; }

  arma::mat nodes;
  arma::mat scaled_nodes;
  arma::rowvec root;
  arma::rowvec scaled_root;
  arma::mat factor; // (R with V = R R^T: the score is ||(b - a) R||^2)
  size_t neighbours = 10;
  std::vector<int> parents;
  arma::colvec cost;
  bool is_built = false;
};

}

#endif
