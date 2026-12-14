#ifndef AVERAGEDPATHSTEP_H
#define AVERAGEDPATHSTEP_H

#include <RcppArmadillo.h>
using namespace Rcpp;

#include <memory>
#include <string>
#include "ratio_step.h"

namespace ilike
{

class Index;
class ParticleFilter;
class CompleteDataSSMFactor;

// MHAAR-RB for state-space models as a state step of the ratio-estimating
// moves (dev/algorithms/conditional-smc.md U8; Andrieu, Yildirim, Doucet &
// Chopin, arXiv 2101.01253, §4 and Algorithm 7): move m = averaged(proposal,
// latent = x, points = M, refresh = true) when x is the path of a factor
// ssm(inner, path = x). Given (theta, z) and the proposed vartheta, with the
// direction c drawn by the move (probability 1/2 each) and zeta_1 = theta,
// zeta_2 = vartheta: a conditional SMC with M particles at zeta_c,
// conditionally on z; with s_phi the complete-data log density and L the
// move's factors,
//   c = 1: log r = [L(vartheta, z) - L(theta, z)] - [s_vartheta(z) - s_theta(z)]
//                  + log sum_k b_theta(k | v) exp(s_vartheta(v^k) - s_theta(v^k)),
//          the new path drawn with probability proportional to its term;
//   c = 2: log r = [L(vartheta, z) - L(theta, z)] - [s_vartheta(z) - s_theta(z)]
//                  - log sum_k b_vartheta(k | v) exp(s_theta(v^k) - s_vartheta(v^k)),
//          the new path drawn by backward sampling at vartheta,
// (C378) at = midpoint: the run at zeta = (theta + vartheta)/2 in both
// directions; with the noisy ratio r_{z,z'} = [prior ratio] p_vartheta(z')
// p_zeta(z) / (p_zeta(z') p_theta(z)) (the paper's, general zeta),
//   c = 1: log r = [L(vartheta, z) - L(theta, z)] - [s_vartheta(z) - s_theta(z)]
//                  + [s_zeta(z) - s_theta(z)]
//                  + log sum_k b_zeta(k | v) exp(s_vartheta(v^k) - s_zeta(v^k)),
//   c = 2: log r = [L(vartheta, z) - L(theta, z)] - [s_vartheta(z) - s_theta(z)]
//                  + [s_vartheta(z') - s_zeta(z')]
//                  - log sum_k b_zeta(k | v) exp(s_theta(v^k) - s_zeta(v^k)),
// z' the new path (c = 2: drawn by backward sampling at zeta); with zeta =
// theta (c = 1) and zeta = vartheta (c = 2) the added brackets are zero.
// the averages over all M^T paths of the run by a sum-product pass in
// O(M^2 T) (averaged_path_log_sum). With refresh, a rejection with c = 1
// sets z to a path drawn by backward sampling from the same run (the paper's
// optional stage, at no further cost). With M = 1 the move is a plain
// Metropolis-Hastings move on theta with z fixed.
//
// paths = N: MHAAR-S for SSM (2101.01253 Algorithm 8, O(NMT)): N paths u^(i)
// drawn by backward sampling from the run at zeta_c; c = 1: (with refresh)
// z first swapped with a u^(j), j uniform (before the decision: it changes
// the set of paths); log r = the same bracket + log mean_i exp(s_vartheta(u^i)
// - s_theta(u^i)), the new path u^(k) with probability proportional to its
// term, a rejection keeping the (swapped) z; c = 2: the new path u^(k), k
// uniform, z put in its place; log r = the bracket - log mean_i
// exp(s_theta(u^i) - s_vartheta(u^i)).
class AveragedPathStep : public RatioStep
{
public:

  // factor_in: the (0-based) factor ssm(inner, path = variable_in)
  // paths_in: 0 for MHAAR-RB (all M^T paths); N > 0 for MHAAR-S (N backward-sampled paths)
  // midpoint_in: (C378) the conditional run at zeta = (theta + vartheta)/2
  // in both directions (2101.01253 §4: any zeta_1(theta, vartheta) =
  // zeta_2(vartheta, theta)) instead of zeta_1 = theta, zeta_2 = vartheta;
  // then no refresh (the free refresh needs the run at theta)
  AveragedPathStep(const std::string &variable_in, size_t factor_in, size_t points_in, bool refresh_in, size_t paths_in = 0,
                   bool midpoint_in = false);
  AveragedPathStep(const AveragedPathStep &another);
  virtual ~AveragedPathStep();
  RatioStep* duplicate() const;

  double draw(RandomNumberGenerator &rng, const Parameters &from, const Parameters &to) const;
  bool changes_state() const { return true; }
  bool uses_direction() const { return true; }
  bool refreshes() const { return this->refresh; }
  double draw_state(RandomNumberGenerator &rng, const Index* index, const Particle &current, Particle &proposed) const;
  double draw_state(RandomNumberGenerator &rng, const Index* index, const Particle &current, Particle &proposed,
                    int direction, Particle* refreshed, bool* refreshed_made) const;

protected:

  const CompleteDataSSMFactor* find_factor(const Particle &particle) const;

  std::string variable;
  size_t factor = 0;
  size_t points = 2;
  bool refresh = true;
  size_t paths = 0;
  bool midpoint = false;
  // (a copy of the factor's filter, made at the first move; a run changes it)
  mutable std::unique_ptr<ParticleFilter> filter;
};

}

#endif
