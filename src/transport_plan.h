#ifndef TRANSPORTPLAN_H
#define TRANSPORTPLAN_H

#include "linear_algebra.h"

namespace ilike
{

// (unbiased-mcmc.md UM-26) An optimal transport plan between two discrete
// distributions: P >= 0 with row sums mu and column sums nu minimising
// sum_ij P_ij D_ij, for a cost matrix D >= 0 (mu.n_elem x nu.n_elem). Exact
// (up to rounding), by successive shortest paths on the bipartite network
// (sources the rows, sinks the columns), with Dijkstra on costs reduced by
// node potentials; O(K^3) for K points on each side, meant for small K (the
// points of an HMC trajectory, Xu et al. 2021's W2 coupling). Entries of mu
// or nu that are 0 get no mass.
arma::mat transport_plan(const arma::colvec &mu, const arma::colvec &nu, const arma::mat &D);

}

#endif
