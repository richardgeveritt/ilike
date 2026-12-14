#ifndef SCOREFITADAPTOR_H
#define SCOREFITADAPTOR_H

#include <RcppArmadillo.h>
using namespace Rcpp;

#include <memory>
#include "mcmc_adaptor.h"
#include "gaussian_mcmc_adaptor.h"
#include "smc_adaptor.h"

namespace ilike
{

class HMCProposalKernel;
class HierarchicalMetricKernel;

// adapt = score_fit(…) (dev/algorithms/hmc.md V2, stage HR2, C509; Kailas,
// Vihola & Wallin, arXiv:2604.09832, Section 4 and Algorithm 4): learns the
// hierarchical metric of hmc(…, metric = hierarchical(…)) from the scores
// g = grad log pi at the chain's states. Under pi the lower variables' score
// given the upper ones has mean 0 and variance their conditional information,
// so the masses are fitted as the variances of a Gaussian model of g given
// x_A, by stochastic gradient descent on the loss sum_i (log M_i + g_i^2 / M_i):
//   phi_ti <- phi_ti - eta_k (1 - g_i^2 / M_i) w_ti features_ti(x_A)
// (w_ti = exp(eta_ti) / M_i; one phi per lower element), and the upper
// variables' masses likewise without x_A: log m_a <- log m_a - eta_k (1 - g_a^2 / m_a).
// Gains eta_k = (k + n0)^-rate. Two stabilisers, as in the paper: the score
// less its running mean (centre), and its norm capped at a running estimate
// of its quantile (clip). The step is adapted by the scale recursion (a
// GaussianMCMCAdaptor with method SCALE, held here: one adaptor per move).
// (C511, owner's HR2-Q2) centring is off by default: on a chain that mixes
// slowly the running mean follows the chain, the centred scores are too small,
// and the masses shrink until the chain sticks; and the step has a floor.
class ScoreFitAdaptor : public MCMCAdaptor
{
public:

  ScoreFitAdaptor();
  ScoreFitAdaptor(GaussianMCMCAdaptor* step_in, bool upper_in, bool centre_in, bool clip_in,
                  double quantile_in, double n0_in, double rate_in, double step_floor_in);
  // (C512) the paper's step rule instead of the scale recursion: target alpha0
  void set_kesten_step(double target_in) { this->kesten = true; this->kesten_target = target_in; }
  void set_precondition(bool precondition_in) { this->precondition = precondition_in; }
  // (C542, mcmc-kernels.md L5) a fresh start of the gains and running
  // estimates (phi kept): score_fit in SMC, at each target
  void restart() { this->k = 0; this->threshold = -1.0; this->mean_score.reset(); this->feature_moments.clear(); }
  virtual ~ScoreFitAdaptor();

  ScoreFitAdaptor(const ScoreFitAdaptor &another);
  void operator=(const ScoreFitAdaptor &another);
  MCMCAdaptor* duplicate() const;

  void set_proposal(ProposalKernel* proposal_in);
  void adapt(const AdaptationStep &step);
  void prepare_for_move();
  void append_state(std::vector<std::string> *names,
                    std::vector<double> *values,
                    bool final,
                    const std::string &prefix) const;
  std::string state_label() const { return "phi"; }

protected:

  void make_copy(const ScoreFitAdaptor &another);
  HierarchicalMetricKernel* kernel() const;

  std::unique_ptr<GaussianMCMCAdaptor> step_adaptor; // (NULL: the step is not adapted)
  bool upper = true;
  bool centre = false;
  bool clip = true;
  double quantile = 0.9;
  double n0 = 5.0;
  double rate = 0.75;
  // (C511, HR2-Q2) the step is kept at or above step_floor times its value at
  // the first adaptation: while the metric is still poor, zero acceptance
  // would otherwise drive the scale recursion's step towards 0, from which
  // its decaying gain cannot bring it back (algorithms/hmc.md)
  double step_floor = 0.01;
  double first_scale = -1.0;
  // (C512, step_rule = kesten; Kailas, Vihola & Wallin, appendix D.5) Polyak-
  // averaged accelerated (Kesten) Robbins-Monro on x = log eps, from the mean
  // acceptance H over the last doubling of the nuts tree:
  //   xhat <- xhat - eta1 (alpha0 - H);  x <- (1 - eta0) x + eta0 xhat;
  //   eta0 = (n0 + k)^-rate, eta1 = (n0 + N_eff)^-rate, N_eff counting the
  //   changes of sign of alpha0 - H
  // (C513, HR2-Q4) the phi update preconditioned by S_t, a running estimate of
  // E[x x'] for term t's features (Fisher scoring: the loss's curvature in phi
  // at its optimum is E[(g^2 / M) x x'] = E[x x']): phi_ti <- phi_ti - eta S_t^-1
  // (1 - g_i^2 / M_i) w_ti x_ti. Plain gradient steps overshoot along features
  // with large values (v on the funnel); preconditioned, the curvature is about
  // 1 in every direction, so any gain below 2 is stable.
  bool precondition = true;
  std::vector<std::vector<arma::mat>> feature_moments; // [block][term] (C514)
  bool kesten = false;
  double kesten_target = 0.8;
  double log_step = 0.0, log_step_hat = 0.0, n_eff = 0.0, last_sign = 0.0;
  size_t step_k = 0;

  size_t k = 0;
  arma::colvec mean_score;
  double threshold = -1.0; // (the clipping level C; set from the first score)
};


// (C542, mcmc-kernels.md L5) smc_adapt = score_fit(…): before each move of an
// SMC sampler, the hierarchical metric fitted to the current generation's
// scores at the current (tempered) target, by score_fit's own update
// (ScoreFitAdaptor, restarted at each target, phi kept from the last), fed
// the particles `passes` times in an order that takes each in proportion to
// its weight (systematic, with a fixed offset: no random numbers). The step
// is not adapted here (esjd(step = …) or pretune do that in SMC).
class ScoreFitSMCAdaptor : public SMCAdaptor
{
public:
  ScoreFitSMCAdaptor(ScoreFitAdaptor* fit_in, size_t passes_in) : fit(fit_in), passes(passes_in) {}
  ScoreFitSMCAdaptor(const ScoreFitSMCAdaptor &another)
  :SMCAdaptor(another), fit((another.fit != NULL) ? static_cast<ScoreFitAdaptor*>(another.fit->duplicate()) : NULL), passes(another.passes) {}
  virtual ~ScoreFitSMCAdaptor() {}
  SMCAdaptor* duplicate() const { return new ScoreFitSMCAdaptor(*this); }
  void set_proposal(ProposalKernel* proposal_in);
  void smc_adapt(SMCOutput* current_state);
  void ensemble_adapt(EnsembleKalmanOutput* current_state);
protected:
  std::unique_ptr<ScoreFitAdaptor> fit;
  size_t passes = 3;
};
}

#endif
