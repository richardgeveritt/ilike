#ifndef UNNORMALISEDNORMALISERESTIMATOR_H
#define UNNORMALISEDNORMALISERESTIMATOR_H

#include <RcppArmadillo.h>
using namespace Rcpp;

#include <string>
#include <vector>
#include <map>
#include "likelihood_estimator.h"
#include "annealed_path.h"
#include "smc_path.h"
#include "resampling_scheme.h"
#include "path_graph.h"

namespace ilike
{

// An estimate of 1/Z(theta), the normalising constant of an unnormalised
// distribution gamma(x | theta)/Z(theta) (dev/plan.md 3.20, S4): the single
// (and multiple) auxiliary variable methods of Moller et al. (2006) and
// Murray et al. (2006). With u_1, ..., u_M drawn from the distribution at
// theta, (1/M) sum_m gamma(u_m | theta_hat)/gamma(u_m | theta) has
// expectation Z(theta_hat)/Z(theta): an unbiased estimate of 1/Z(theta) up to
// the constant Z(theta_hat), which cancels in every ratio. The draws are this
// factor's auxiliary variables (pseudo-marginal: they are kept with the
// state, and their density cancels with their simulation).

class UnnormalisedNormaliserEstimatorOutput;

class UnnormalisedNormaliserEstimator : public LikelihoodEstimator
{
public:
  bool is_estimate() const { return true; } // (dev/plan.md 3.21 (c3))
  bool gives_gradient() const { return false; } // (C2990)


  UnnormalisedNormaliserEstimator();
  UnnormalisedNormaliserEstimator(RandomNumberGenerator* rng_in,
                                  size_t* seed_in,
                                  Data* data_in,
                                  const std::string &variable_in,
                                  UnnormalisedPotentialPtr potential_in,
                                  UnnormalisedExactFunctionPtr exact_in,
                                  UnnormalisedSweepFunctionPtr sweep_in,
                                  size_t sweeps_in,
                                  size_t points_in,
                                  const std::vector<std::string> &normaliser_in,
                                  const std::vector<double> &at_in,
                                  bool smcfixed_flag_in);
  virtual ~UnnormalisedNormaliserEstimator();

  UnnormalisedNormaliserEstimator(const UnnormalisedNormaliserEstimator &another);
  void operator=(const UnnormalisedNormaliserEstimator &another);
  LikelihoodEstimator* duplicate() const;
  bool defers_simulation() const { return true; }

  LikelihoodEstimatorOutput* initialise();
  LikelihoodEstimatorOutput* initialise(const Parameters &parameters);
  void setup();
  void setup(const Parameters &parameters);

  // (dev/plan.md 3.22 U0) the annealed estimate (Murray, Ghahramani & MacKay
  // 2006): each point is an annealed importance sampling run from the field
  // at theta to the auxiliary distribution at theta_hat, through `bridges`
  // distributions on the straight path between them, with `bridge_sweeps`
  // sweeps at each. 0 bridges: the importance sampling estimate.
  void set_bridges(size_t bridges_in, size_t bridge_sweeps_in);
  // (dev/plan.md 3.22 U3c) resampling = ess(p): the M annealed runs moved
  // together, resampled when their effective sample size falls below p M
  // (as SMC's resampling = ess(p)); 0: independent runs
  void set_resampling(double threshold_in) { this->resampling_threshold = threshold_in; }
  // (C384, conditional-smc.md D1) the resampling schemes of the field's own
  // populations: sav(…)'s runs moved together, normalise = smc(…)'s and
  // estimate(smc(…))'s SMC from the base measure (stratified unless set, owner);
  // the general engine's paths take them too
  void set_resampling_schemes(ResamplingScheme population_in, ResamplingScheme normalise_in, ResamplingScheme plugin_in);

  // (dev/plan.md 3.22 U3b) normalise = smc(particles, steps, sweeps): log
  // Z(theta_hat) estimated once, by SMC on the field from its base measure
  // (where Z = 1) along beta_t = (t/T) theta_hat, and subtracted from every
  // estimate, so that importance sampling and SMC report the evidence itself
  // (Everitt, Johansen, Rowing & Evdemon-Hogan 2017, section 2.6). The SMC
  // has its own generator, seeded from seed_value.
  void set_normalise(size_t particles_in, size_t steps_in, size_t sweeps_in, size_t seed_value, double resampling_threshold_in = 1.0);
  double get_log_normaliser_at() const { return this->log_normaliser_at; }

  // (M1, dev/algorithms/unnormalised.md) at = adaptive: theta_hat set by
  // smc_adapt to the weighted mean of the constant's parameters over an SMC
  // generation (SMC_marginal); used before it is set, the estimate stops. With
  // normalise, log Z(theta_hat) is estimated again at each new theta_hat.
  void set_at_adaptive() { this->at_adaptive = true; this->at_set = false; }
  void smc_adapt(const Particles &generation);

  // (M2, dev/algorithms/unnormalised.md) path = nodes(neighbours = k,
  // generations = L): the estimate of Z(theta_hat)/Z(theta) along a path
  // through the points of the last L generations' draws (Everitt, Prangle,
  // Maybank & Bell 2017, Algorithm 2): the particle's own draw for the first
  // hop, then each point's draw for its hop, exp((next - point)^T S(x)), S the
  // sufficient statistic (the constant's log density linear in its
  // parameters). The path: the least score over a k-nearest-neighbour graph
  // (PathTree), built at each smc_adapt. Cached: the points' draws from the
  // run (the paper's; free; not exact, as they were in earlier weights).
  // Fresh (set_path_fresh): one new draw at each point a path uses, once per
  // step, shared (unbiased given the history).
  void set_path(size_t neighbours_in, size_t generations_in);
  void set_path_fresh(bool fresh_in) { this->path_fresh = fresh_in; this->fresh_statistics.clear(); }
  // (M3) path = nodes(…, exact = true): the last step of SMC_marginal remakes
  // its paths' tails with fresh draws (set_final_step), so that its weights
  // are importance weights given the history
  void set_path_exact(bool exact_in) { this->path_exact = exact_in; }
  bool redraws_on_final_step() const { return this->path_on && this->path_exact; }
  // (M4) set from the population (at = adaptive), and whether its outputs can
  // be re-evaluated at their own draws when it changes (path = nodes(…))
  bool adapts_from_population() const { return this->at_adaptive; }
  bool refreshes_after_adapt() const { return this->at_adaptive && this->path_on; }
  void set_final_step(bool final_in) { if (this->path_on) this->set_path_fresh(final_in); }
  bool path_used() const { return this->path_on; }
  // (for the tests) the cache from given points, each with a new draw, and the
  // tree to theta_hat = root with the score's matrix V
  void set_path_cache(const arma::mat &points, const arma::rowvec &root, const arma::mat &V, const Parameters &base);
  // the sufficient statistic of a field, from the potential (linear in the
  // constant's parameters: checked at the first call)
  arma::rowvec statistic(const arma::mat &field, const Parameters &parameters) const;
  // (for the tests) the path's score at these parameters, and its number of hops
  double path_score(const Parameters &parameters, size_t &hops) const;
  // (for the tests) one estimate of log Z(theta_hat)/Z(theta) along the path
  double path_estimate_for_test(const Parameters &parameters) const { return this->path_log_estimate(parameters); }

  // (dev/plan.md 3.22 U9 R1) normaliser = estimate(smc(…)): the value is
  // -log Zhat(theta), Zhat an SMC estimate from the base measure at the
  // current parameters (the same SMC as normalise's), kept with the state as
  // any estimated factor. exp(-log Zhat) is not unbiased for 1/Z, so the
  // posterior is approximate (the noisy plug-in; the debiasing estimators of
  // U9 R2-R4 remove the bias).
  void set_plugin(size_t particles_in, size_t steps_in, size_t sweeps_in, double resampling_threshold_in);
  // (dev/plan.md 3.22 U9 R2) debias = roulette(continue = q, scale = k): each
  // replicate's value an unbiased, possibly negative, estimate of 1/Z(theta),
  // Lyne, Girolami, Atchadé, Strathmann & Simpson's (2015) geometric series
  //   1/Z = c sum_{n >= 0} (1 - cZ)^n,  c = 1/(k Zhat_0(theta)),
  // Zhat_0 an independent pilot estimate (so that cZ is near 1/k wherever theta
  // is), each (1 - cZ)^n estimated by prod_{i <= n} (1 - c Zhat_i), and the
  // series truncated at random: continued with probability q, the n-th term
  // divided by q^n. Its log absolute value is the factor's value, and its sign
  // the output's (signed pseudo-marginal MCMC).
  void set_roulette(double continue_in, double scale_in);
  // (dev/plan.md 3.22 U9 R3a) debias = block_poisson(blocks = lambda, mean =
  // m, lower = a, correlated): the block-Poisson estimate of exp(-nu Z(theta))
  // (Yang, Quiroz, Kohn & Sisson, arXiv 2210.02734, Definition 1), with nu an
  // auxiliary variable drawn from Exp(Zhat_P(theta)): the output holds the
  // block seeds and nu, and the value is
  //   log |Lhat_B| - log Zhat_P + nu Zhat_P,
  // so that a Metropolis(-Hastings) move on theta is the paper's Algorithm 1
  // (UnnormalisedNormaliserEstimatorOutput::block_poisson_log_estimate).
  void set_block_poisson(size_t blocks_in, double mean_in, double lower_in, bool correlated_in);
  // (dev/plan.md 3.22 U9 R4) debias = taylor(cycling, pilot, level, tuning,
  // continue, joint): the randomly truncated Taylor-series ("sum") estimate
  // of Z^-n (Chopin et al., arXiv 2403.20313; for n replicates jointly,
  // arXiv 2510.03587), with its expansion point and truncation chosen from
  // pilot estimates at each value of the parameters
  // (taylor_log_estimate). alpha <= 0: 2403.20313's bootstrap rule;
  // otherwise 2510.03587's x0 = mhat/alpha. continue_probability < 0: p from
  // the rule.
  void set_taylor(bool cycling_in, size_t pilot_in, double level_in, double alpha_in, double continue_in, bool joint_in);
  bool may_be_negative() const { return this->roulette || this->block_poisson || this->taylor; }
  // (C382, conditional-smc.md C2) for the estimate-carrying moves: under data
  // tempering the replicates are drawn as they enter the target; a correlated
  // block-Poisson estimate carries its blocks' seeds between iterations
  bool tempered() const { return !this->tempering_variable.empty(); }
  bool carries_seeds() const { return this->block_poisson && this->block_poisson_correlated; }

  // (dev/plan.md 3.22 U3b) replicates = R: R independent estimates, one per
  // replicate; the value is the sum of their logs. Under data tempering
  // (variable: the sequence's fraction), the value counts the replicates in
  // the target, and each replicate's estimate is drawn when it is first
  // needed and then kept: so between two steps of the sequence a particle's
  // value changes by the log estimates of the replicates added, drawn fresh
  // at its current parameters, which makes the SMC's incremental weight a
  // random weight (Everitt, Johansen, Rowing & Evdemon-Hogan 2017,
  // Algorithm 1) and the target at whole replicates the exact posterior.
  void set_replicates(size_t replicates_in) { this->replicates = std::max(replicates_in, size_t(1)); }
  // (dev/plan.md 3.22 U4) the general engine, for a distribution written as
  // a block: its draws (draw_sweeps iterations of its kernel, from a base
  // draw or the latent field), its annealed paths (one particle, and the
  // population's), and the SMC of normalise. Owned; any may be NULL.
  void set_engine(SMCPath* single_in, SMCPath* population_in, SMCPath* normalise_in, size_t draw_sweeps_in);
  void set_data_tempering(const std::string &variable_in) { this->tempering_variable = variable_in; }

  // log of the mean of exp(log_weights) (also used by the exchange move)
  static double log_mean_exp(const std::vector<double> &log_weights);

protected:

  friend UnnormalisedNormaliserEstimatorOutput;

  // (generalised-bayes.md GB-16c) each written particle's estimate, buffered
  // for one write per generation (continue_SMC's exchange step reads them)
  std::vector<double> pending_values;
  std::string record_path;

  void specific_change_data(Data* new_data);

  // log Zhat(end) relative to the base measure: an SMC from the base measure
  // (the general engine's, or the fast engine's along beta from 0 to end)
  double base_log_evidence(RandomNumberGenerator &rng, const Parameters &end, size_t particles, size_t steps,
                           size_t sweeps_in, double resampling_threshold_in,
                           ResamplingScheme scheme_in = ResamplingScheme::stratified) const;
  // a draw of the field at these parameters
  arma::mat draw(const Parameters &parameters) const;
  // one replicate's log estimate: M fresh draws at the parameters (annealed
  // with bridges), less the estimate of log Z(theta_hat) (normalise)
  double draw_replicate_log_estimate(const Parameters &parameters, double *sign = NULL) const;
  // the number of replicates in the target at these parameters
  size_t active_replicates(const Parameters &parameters) const;
  // the log weight of one annealed run started from field (drawn at parameters)
  double annealed_log_weight(const arma::mat &field, const Parameters &parameters) const;
  // (dev/plan.md 3.22 U3c) the path to theta_hat, through the shared fast engine
  FieldPath path() const;
  Parameters at_parameters() const;

  std::string variable;
  UnnormalisedPotentialPtr potential;
  UnnormalisedExactFunctionPtr exact;   // (NULL: sweeps)
  UnnormalisedSweepFunctionPtr sweep;
  size_t sweeps;
  size_t points;
  std::vector<std::string> normaliser;  // the parameters the normaliser depends on
  std::vector<double> at;               // theta_hat, one value per parameter in normaliser
  size_t bridges = 0;
  size_t bridge_sweeps = 1;
  double resampling_threshold = 0.0;
  ResamplingScheme population_scheme = ResamplingScheme::stratified;
  ResamplingScheme normalise_scheme = ResamplingScheme::stratified;
  ResamplingScheme plugin_scheme = ResamplingScheme::stratified;
  double log_normaliser_at = 0.0;   // (normalise: the estimate of log Z(theta_hat); 0 otherwise)
  bool at_adaptive = false;         // (at = adaptive: theta_hat from smc_adapt)
  bool at_set = true;               // (false until smc_adapt has set theta_hat, at = adaptive)
  size_t adaptations = 0;           // (at = adaptive: how many times theta_hat was set; seeds normalise)
  // (normalise, kept for at = adaptive's estimates at each new theta_hat)
  bool normalise_on = false;
  size_t normalise_particles = 0, normalise_steps = 0, normalise_sweeps = 0, normalise_seed = 0;
  double normalise_threshold = 1.0;
  // (M2) the path estimate
  bool path_on = false;
  size_t path_neighbours = 10, path_generations = 3;
  arma::mat cache_points, cache_statistics;  // one row per draw kept: the constant's parameters, S(x)
  std::vector<size_t> cache_generations;     // the adaptation each row was kept at
  mutable std::vector<arma::rowvec> pending_points, pending_statistics; // this step's draws, kept at the next smc_adapt
  arma::mat path_V;                          // the score's matrix: the covariance of S over the last generation's draws
  PathTree tree;
  bool path_fresh = false;
  bool path_exact = true;
  mutable std::map<int, arma::rowvec> fresh_statistics; // (fresh: the step's new draw at each point used)
  mutable bool linearity_checked = false;
  double path_log_estimate(const Parameters &parameters) const;
  double path_log_estimate(const Parameters &parameters, int &node, double &first, arma::rowvec *own_statistic = NULL) const;
  // (M4) a particle's first point and first hop again, from its own draw's
  // statistic, under the current cache and tree (the cache changed between
  // steps of SMC with MCMC moves); returns the log estimate as path_log_estimate
  double path_refresh(const Parameters &parameters, const arma::rowvec &own_statistic, int &node, double &first) const;
  double path_tail(int node, const Parameters &parameters) const;
  Parameters with_constant(const Parameters &parameters, const arma::rowvec &values) const;
  arma::rowvec constant_of(const Parameters &parameters) const;
  void build_tree();
  size_t replicates = 1;
  std::string tempering_variable;   // (data tempering: the sequence's variable; empty otherwise)
  ClonePtr<SMCPath> engine_single, engine_population, engine_normalise;
  bool plugin = false;
  size_t plugin_particles = 200, plugin_steps = 100, plugin_sweeps = 1;
  double plugin_resampling = 1.0;
  bool roulette = false;
  double roulette_continue = 0.5, roulette_scale = 1.0;
  bool block_poisson = false;
  size_t block_poisson_blocks = 10;
  double block_poisson_mean = 1.0, block_poisson_lower = -11.0;
  bool block_poisson_correlated = true;
  bool taylor = false;
  bool taylor_cycling = true;
  size_t taylor_pilot = 10;
  double taylor_level = 0.01, taylor_alpha = 0.0, taylor_continue = -1.0;
  bool taylor_joint = false;
  // (R4) the Taylor-series estimate of Z^-n (log of its absolute value; its sign in *sign)
  double taylor_log_estimate(const Parameters &parameters, size_t n, double *sign) const;
  // (block-Poisson) one SMC estimate of log Z(theta) relative to the base
  // measure, from the generator given (the plug-in's SMC)
  double plugin_log_z(RandomNumberGenerator &rng, const Parameters &parameters) const;

  void make_copy(const UnnormalisedNormaliserEstimator &another);
};

}

#endif
