#ifndef LANGEVINPROPOSALKERNEL_H
#define LANGEVINPROPOSALKERNEL_H

#include <RcppArmadillo.h>
#include <memory>
#include <map>
using namespace Rcpp;

#include <vector>

#include "proposal_kernel.h"
#include "particle.h"
#include "distributions.h"
#include "ilike_header.h"
#include "gaussian_proposal_info.h"
#include "subsampled_gradient.h"
#include "hierarchical_metric.h"
#include "stochastic_approximation.h"

namespace ilike
{

class GradientEstimator;
class Index;

class LangevinProposalKernel : public ProposalKernel, public SubsamplingKernel, public HierarchicalMetricKernel
{
  
public:
  virtual std::string kernel_name() const { return "langevin"; } // (C2990) in messages
  
  LangevinProposalKernel();
  virtual ~LangevinProposalKernel();
  
  // make cov_names from var_names and find cov adaptively
  LangevinProposalKernel(const std::vector<std::string> &variable_names_in,
                         GradientEstimator* gradient_estimator_in);
  
  // make cov_names from var_names
  LangevinProposalKernel(const std::vector<std::string> &variable_names_in,
                         const std::vector<arma::mat> &covariances_in,
                         GradientEstimator* gradient_estimator_in);
  
  LangevinProposalKernel(const std::string &variable_name_in,
                         const arma::mat &covariance_in,
                         GradientEstimator* gradient_estimator_in);
  
  LangevinProposalKernel(const std::string &variable_name_in,
                         const arma::mat &covariance_in,
                         double scale_in,
                         GradientEstimator* gradient_estimator_in);
  
  LangevinProposalKernel(const std::string &variable_name_in,
                         const double &sd_in,
                         GradientEstimator* gradient_estimator_in);
  
  LangevinProposalKernel(const LangevinProposalKernel &another);
  
  void operator=(const LangevinProposalKernel &another);
  Kernel* duplicate() const;
  ProposalKernel* proposal_kernel_duplicate() const;
  
  void set_proposal_parameters(Parameters* proposal_parameters_in);
  
  GradientEstimatorOutput* simulate_gradient_estimator_output() const;

  // (C532, mcmc-kernels.md Q4 T2) subsample = m: the gradient a minibatch
  // estimate (each likelihood plate's from m of its terms); under unadjusted
  // moves only (langevin is then stochastic gradient Langevin dynamics)
  void set_subsample(size_t subsample_in) { this->subsampled.subsample = subsample_in; }
  // (O2, dev/algorithms/optimisation.md) gradient = spsa(…): the gradient's
  // simultaneous-perturbation estimate from evaluations of the factors
  void set_spsa(const SimultaneousPerturbation &spsa_in) { this->spsa = spsa_in; }
  // (TW-S3) N(x + (s^2/2) C grad log pi(x), s^2 C) for each variable, from
  // the exact gradient at the current target; false with a transform, a
  // position-dependent metric, or an estimated gradient (spsa, minibatches)
  bool gaussian_moments(const Particle &from, std::vector<std::string> &variables,
                        arma::colvec &mean, arma::mat &covariance) const; // (TW-S3)
  const SimultaneousPerturbation& get_spsa() const { return this->spsa; }
  // (C2130) marginal SMC's whitened mixture (as GaussianRandomWalkProposalKernel's,
  // C2120): when the kernel's log density at x' given x is exactly
  // sum_v log N(x'_v; c_v(x), t(x)^2 s_v C_v), c the drift and t the
  // particle's own multiplier of the step (1 without), gives the variables,
  // W_v with W_v^T W_v = (s_v C_v)^{-1}, and the sum of the log normalising
  // constants at t = 1; false for this class's subclasses, a transform, fresh
  // inactive parts, an active indicator, a position-dependent metric, an
  // estimated gradient (spsa, minibatches) or a stacked block
  bool gaussian_whitening(const Parameters &example,
                          std::vector<std::string> &variables,
                          std::vector<arma::mat> &whitening,
                          double &log_constant) const;
  // (C2130) c_v(x) for the step from old_particle, as the density computes
  // it, and t^2 in tuning_squared
  arma::colvec step_centre(const Particle &old_particle, const std::string &variable, double &tuning_squared) const;
  // (C534, Q4 T4) zero_variance = true: each move records, in the moved
  // particle's state, the point it started from and the gradient it used
  // there, for zero-variance post-processing (gradients = "stored")
  void set_record_gradient(bool record_in) { this->record_gradient = record_in; }
  // (P) the gradient estimate the move would use at the particle (minibatch or
  // control variate), for adaptors that learn from it (precondition)
  arma::colvec gradient_estimate(RandomNumberGenerator &rng, const Particle &particle, const std::string &variable) const
  { return this->gradient_for(rng, particle, variable); }
  // (C534) with zero_variance = true, one diagnostics column (the recorded
  // gradient's norm), so that the chain's output keeps the records
  void diagnostic_names(std::vector<std::string> &names) const;
  void fill_diagnostics(const Particle &moved, double* row) const;
  Particle move(RandomNumberGenerator &rng,
                const Particle &particle,
                const Index* new_outputs_index) const;
  // (C533, C535) control variates: set by the control_variate adaptor at the
  // end of its warm-up (each chain's kernel its own), NULL before; through
  // the shared SubsampledGradient (subsampled_gradient.h)
  size_t get_subsample() const { return this->subsampled.subsample; }
  void set_control_variate(std::shared_ptr<const ControlVariate> control_variate_in) { this->subsampled.control_variate = control_variate_in; }
  std::vector<std::string> moved_variables() const;
  const Index* gradient_index() const { return this->index.get(); }
  
  std::vector<const ProposalKernel*> get_proposals() const;
  
  void factor_needs(std::vector<FactorNeed> &needs) const; // (C2990)
  void set_index(Index* index_in);
  void set_index_if_null(Index* index_in);
  
  bool can_be_evaluated() const;
  
  // (unbiased MCMC, unbiased-mcmc.md UM-2) by exact class: a subclass does not inherit it
  
  CouplingKind natural_coupling() const { return (typeid(*this) == typeid(LangevinProposalKernel)) ? CouplingKind::reflection : CouplingKind::none; }
  
  void set_data(Data* data_in);
  
  // Mh has its own parameters.
  // Stochastic has some weights.
  // MH has sim prop and eval prop, take in params. Use current value in acceptance, Set current value if accepted.
  // Proposal needs to call simulate in all llhdoutputs

  GaussianProposalInfo* get_gaussian_proposal_info(const std::string &variable);

  // (C1766, owner: "Active block of mass") on a whole variable in loops to a
  // model indicator, the step moves only the active entries, with the active
  // block of the mass: by exact class, and not with a position-dependent
  // metric (hierarchical, expanded_mean)
  bool set_active_indicator(const std::string &variable, const std::string &indicator, size_t dimension);

  // (C590, RL in dev/algorithms/mcmc-kernels.md) langevin(…, metric =
  // hierarchical(…)): Riemannian MALA (under metropolis_hastings) and SGLD
  // (under unadjusted) with V2's metric, whose masses are diagonal and depend
  // only on the other blocks, so the Riemannian correction is 0: the step is
  // x + (s/2) M(x)^-1 g + sqrt(s) M(x)^-1/2 xi, M at the current point
  void set_hierarchical_metric(const HierarchicalMetric &metric_in) { this->hierarchical = true; this->hierarchical_metric = metric_in; }
  // (C591, RS in dev/algorithms/mcmc-kernels.md) metric = expanded_mean
  // (Patterson & Teh 2013): G^-1 = diag(x) for a positive x, whose Riemannian
  // correction is 1 in every coordinate; the step x + (s/2)(x g + 1) +
  // sqrt(s x) xi, mirrored at 0 (its density the reflected normal's)
  void set_expanded_mean(bool expanded_mean_in) { this->expanded_mean = expanded_mean_in; }
  bool get_hierarchical() const { return this->hierarchical; }
  // (C3880) its covariance is then not used, so there is none to adapt
  bool uses_local_metric() const { return this->position_metric(); }
  HierarchicalMetric &adapted_hierarchical_metric() { return this->hierarchical_metric; }
  HierarchicalMetric hierarchical_layout(const Parameters &base) const;
  const std::string &metric_block() const { return this->proposal_info.begin()->first; }
  arma::colvec metric_score(const Particle &current, const Parameters &base, const arma::colvec &x) const;

protected:
  
  double specific_evaluate_kernel(const Particle &proposed_particle,
                                  const Particle &old_particle) const;

  double specific_subsample_evaluate_kernel(const Particle &proposed_particle,
                                            const Particle &old_particle) const;

  Parameters simulate(RandomNumberGenerator &rng,
                      const Particle &particle) const;
  
  void simulate_into(RandomNumberGenerator &rng,
                     const Particle &particle,
                     ProposalTarget &target) const;

  Parameters subsample_simulate(RandomNumberGenerator &rng,
                                const Particle &particle) const;

  Parameters subsample_simulate(RandomNumberGenerator &rng,
                                const std::string &variable,
                                const Particle &particle) const;

  arma::mat specific_gradient_of_log(const std::string &variable,
                                     const Particle &proposed_particle,
                                     const Particle &old_particle);
  
  arma::mat specific_subsample_gradient_of_log(const std::string &variable,
                                               const Particle &proposed_particle,
                                               const Particle &old_particle);

  void make_copy(const LangevinProposalKernel &another);

  // (C539, mcmc-kernels.md Q1) the proposal's mean from the point x (on the
  // proposal's scale), the step scale*cov and the gradient of log pi there:
  // MALA's x + scale cov g / 2; the proximal kernel passes it through a prox
  // map (ProximalLangevinProposalKernel). particle: where x is, for the prox
  virtual arma::colvec drift(const Particle &particle, const std::string &variable, const arma::colvec &x,
                             double scale, const arma::mat &cov, const arma::colvec &gradient) const
  {
    return x + scale*cov*gradient/2.0;
  }

  // the gradient of log pi with respect to variable at the particle: from the
  // gradient estimator, or with subsample = m a fresh minibatch estimate
  arma::colvec gradient_for(RandomNumberGenerator &rng, const Particle &particle, const std::string &variable) const;
  bool record_gradient = false; // (C534)
  // (C534) keep (count, point, gradient) under the variable's name in the moved particle's state
  void keep_gradient(Particle &moved, const Particle &from, const std::string &variable,
                     const arma::colvec &point, const arma::colvec &gradient) const;
  SubsampledGradient subsampled; // (C532, C533; shared with the PDMP moves, C535)
  bool hierarchical = false;     // (C590)
  bool expanded_mean = false;    // (C591)
  bool position_metric() const { return this->hierarchical || this->expanded_mean; }
  // (C1766) the gradient with its inactive entries zero (they are in no
  // factor, so it is zero there already; made exact, so that the drift of the
  // active entries uses only the active block of the mass), and the step's log
  // density over the active entries alone, N(drift_a, scale M_aa)
  arma::colvec active_gradient(const Particle &particle, const std::string &variable, arma::colvec gradient) const;
  double step_log_density(const Particle &old_particle, const std::string &variable, const arma::colvec &proposed,
                          const arma::colvec &mean, double scale, const GaussianProposalInfo &info) const;
  HierarchicalMetric hierarchical_metric;
  // (C590) M(x)^-1's diagonal for the block at x (laid out at base)
  arma::colvec inverse_masses(const std::string &variable, const Parameters &base, const arma::colvec &x) const;
  // (C590) a draw of the step, and its log density, with the metric
  // ((C1771) inactive: the entries beyond a model indicator; the metric is
  // diagonal, so the step factorises over the entries given x: the draw puts
  // those entries back, and the density is over the others)
  arma::colvec hierarchical_draw(RandomNumberGenerator &rng, const std::string &variable, const Parameters &base,
                                 const arma::colvec &x, double scale, const arma::colvec &gradient,
                                 const arma::uvec &inactive = arma::uvec()) const;
  double hierarchical_log_density(const std::string &variable, const Parameters &base, const arma::colvec &x, double scale,
                                  const arma::colvec &gradient, const arma::colvec &proposed,
                                  const arma::uvec &inactive = arma::uvec()) const;
  SimultaneousPerturbation spsa; // (O2) inactive while spsa.c = 0
  // (O2) the log of the kernel's factors at the point z of variable (a new
  // particle there); (Z2) of the factors of index, if given
  double spsa_objective_at(const Particle &particle, const Parameters &current,
                           const std::string &variable, const arma::colvec &point, const Index* index = NULL) const;
  // (Z2) the kernel's factors split into those without an exact gradient of
  // variable (estimated) and those with one (exact); both NULL when none has
  // one (all differenced, as before Z2). Refused when all have one.
  void split_zeroth_order_factors(const Particle &particle, const std::string &variable,
                                  std::unique_ptr<Index> &estimated, std::unique_ptr<Index> &exact) const;
  // (Z2) the exact gradient of the factors of index on the step's scale z,
  // without the gradient of log|dx/dz| (as the differenced part has none)
  arma::colvec exact_part_gradient(const Particle &particle, const std::string &variable, const Index* index) const;
  // (TE) whether a zeroth-order estimate on a transformed scale adds the
  // gradient of log|dx/dz|: a sampler's target has it; an optimiser's
  // objective does not (OptimiserProposalKernel)
  virtual bool zeroth_order_jacobian() const { return true; }
  // (O2) the SPSA estimate of the gradient at the particle, with perturbation c
  // (Z1) per_direction: each direction's estimate (Z6); points: the points (Z5)
  arma::colvec spsa_gradient(RandomNumberGenerator &rng, const Particle &particle,
                             const std::string &variable, double c, arma::mat* per_direction = NULL,
                             PerturbationPoints* points = NULL, const arma::mat* given = NULL) const;
  // (Z3) the gradient in the proposal's density at a particle: the model's
  // (the gradient estimator's), or under an accept step the zeroth-order
  // estimate with the directions this iteration drew
  arma::colvec density_gradient(const Particle &particle, const std::string &variable) const;
  
  boost::unordered_map< std::string, GaussianProposalInfo> proposal_info;

  // stored here
  std::unique_ptr<GradientEstimator> gradient_estimator;
  
  // stored here
  std::unique_ptr<Index> index;
  
};
}

#endif
