#ifndef AVERAGEDLATENTSTEP_H
#define AVERAGEDLATENTSTEP_H

#include <RcppArmadillo.h>
using namespace Rcpp;

#include <memory>
#include <string>
#include <vector>
#include "ratio_step.h"
#include "latent_candidates.h"
#include "ilike_header.h"

namespace ilike
{

class Index;

// MHAAR-RB as a state step of the ratio-estimating moves (dev/plan.md 3.22
// U5b, C312; Andrieu, Yildirim, Doucet & Chopin, arXiv 2101.01253, section
// 3.2 and Algorithm 4), for a model pi(theta, z) proportional to
// eta(theta) prod_t gamma_{t,theta}(z_t): every term reads at most one
// element z_t of the latent variable z. The default MHAAR-RB-0 (gamma_{t,theta,vartheta}
// = gamma_{t,theta}), with q_t the latent's own distribution (its statement)
// at the proposed parameters for the direction c = 1 and at the current ones
// for c = 2. With L the log target, Delta_{t,phi}(v) the change in L when
// z_t alone is set to v (at parameters phi), D_t(v) the same change in the
// factor that holds z's statement at q's parameters, and candidates
// v_t^(1) = z_t, v_t^(2..M) drawn from q, both directions give
//   log r = L(vartheta, z) - L(theta, z)
//           + sum_t [lse_i(Delta_{t,vartheta}(v_t^(i)) - D_t(v_t^(i)))
//                    - lse_i(Delta_{t,theta}(v_t^(i)) - D_t(v_t^(i)))]
// (the move adds the proposal's own terms), and the new latent z'_t =
// v_t^(k_t), k_t drawn with probabilities proportional to
// exp(Delta_{t,vartheta} - D_t). With refresh, a rejection sets z_t =
// v_t^(l_t), l_t with probabilities proportional to exp(Delta_{t,theta} - D_t)
// (the paper's optional stage, never rejected in the RB-0 case). The changes
// at each element are made in place (plates recompute only the terms reading
// it): O(MT) term evaluations at each of theta and vartheta.
// (C379) at = midpoint: MHAAR-RB-1 (2101.01253 §3.2), the intermediate
// gamma_{t,theta,vartheta} = gamma_{t,zeta}, zeta = (theta + vartheta)/2, in
// both directions (RB-0 is gamma_{t,theta} for c = 1 and, the move being the
// reverse one's, gamma_{t,vartheta} for c = 2). With Dbar the change at zeta,
//   c = 1: log r = L(vartheta, z) - L(theta, z)
//                  + sum_t [lse_i(Delta_{t,vartheta} - D_t) - lse_i(Dbar_t - D_t)],
//          z'_t drawn with probabilities proportional to exp(Delta_{t,vartheta} - D_t);
//   c = 2: log r = L(vartheta, z) - L(theta, z)
//                  + sum_t [lse_i(Dbar_t - D_t) - lse_i(Delta_{t,theta} - D_t)
//                           + Delta_{t,vartheta}(z'_t) - Dbar_t(z'_t)],
//          z'_t drawn with probabilities proportional to exp(Dbar_t - D_t)
// (at RB-0's intermediates both are the formula above). No refresh: it is
// the conditional importance sampler at gamma_{t,theta}, valid only for RB-0.
class AveragedLatentStep : public RatioStep
{
public:

  // latent_factors: the factors reading z (0-based); own_log: z's own log
  // density given the other parameters, element by element (B4a); simulate:
  // z drawn from its own distribution given the other parameters
  // midpoint_in: (C379) MHAAR-RB-1, the intermediate gamma_{t,theta,vartheta}
  // = gamma_{t,(theta + vartheta)/2} in both directions (then no refresh)
  AveragedLatentStep(const std::string &variable_in, size_t points_in, bool refresh_in,
                     SimulateIndependentProposalPtr simulate_in,
                     const std::vector<size_t> &latent_factors_in, GetMatrixPtr own_log_in,
                     bool midpoint_in = false);
  AveragedLatentStep(const AveragedLatentStep &another);
  virtual ~AveragedLatentStep();
  RatioStep* duplicate() const;

  double draw(RandomNumberGenerator &rng, const Parameters &from, const Parameters &to) const;
  bool changes_state() const { return true; }
  bool uses_direction() const { return true; }
  bool refreshes() const { return this->refresh; }
  double draw_state(RandomNumberGenerator &rng, const Index* index, const Particle &current, Particle &proposed) const;
  double draw_state(RandomNumberGenerator &rng, const Index* index, const Particle &current, Particle &proposed,
                    int direction, Particle* refreshed, bool* refreshed_made) const;

protected:

  // the candidates and their weights (shared with conditional_is, CS1)
  LatentCandidates latent;
  bool refresh = true;
  bool midpoint = false;
};

}

#endif
