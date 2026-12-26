#ifndef ProposalKernel_H
#define ProposalKernel_H

#include "factor_needs.h"
#include <RcppArmadillo.h>
#include <memory>
using namespace Rcpp;

#include <vector>

#include "kernel.h"
#include "particle.h"
#include "distributions.h"
#include "ilike_header.h"
#include "proposal_target.h"
#include "coupling.h"

namespace ilike
{

class MCMCAdaptor;
struct AdaptationStep;
class GaussianProposalInfo;
struct PrincipalComponentsInfo;
class SMCAdaptor;
class Transform;
class SubspaceBasis;

class SMCOutput;

class CompositeProposalKernel;
class CompositeIndependentProposalKernel;
class ReinforceGradientEstimator;
class DirectGradientEstimatorOutput;

// log N(x; mu, scale * Sigma) from Sigma^{-1} and log|Sigma|: the expression
// the Gaussian kernels used, dmvnorm_using_precomp(x, mu, (1/scale)*inv,
// dim*log(scale)+logdet), without building the scaled d x d inverse when the
// scale is 1 (multiplying by 1.0 is exact, so the value is the same).
inline double dmvnorm_scaled_precomp(const arma::colvec &x,
                                     const arma::colvec &mu,
                                     const arma::mat &inv,
                                     double scale,
                                     double logdet)
{
  double dim = double(mu.n_rows);
  if (scale == 1.0)
    return dmvnorm_using_precomp(x, mu, inv, dim*log(scale)+logdet);
  else
    return dmvnorm_using_precomp(x, mu, (1.0/scale)*inv, dim*log(scale)+logdet);
}

class ProposalKernel;
// (C2) a copied estimator's proposal, which pointed at the original
// estimator's parameters (from), pointed at the copy's (to); other
// pointers are left as they are
void repoint_proposal_parameters(ProposalKernel* kernel, const Parameters* from, Parameters* to);

// (unbiased MCMC, UM-8.4) the coupled proposals of one step of a pair of chains
struct CoupledCategoricalDraws;

struct CoupledProposals
{
  // (UM-25) with common random numbers, the record by which a kernel that
  // couples a choice of its own (couples_by_choice) couples it (NULL else)
  std::shared_ptr<CoupledCategoricalDraws> choice;
  Parameters x_star;
  Parameters y_star;
  // y's proposal is x's
  bool same = false;
  // common random numbers: each chain's proposal made by move_into from a
  // stream seeded with seed
  bool common = false;
  size_t seed = 0;
};

class ProposalKernel : public Kernel
{
  
public:

  bool has_mcmc_adaptor() const { return this->mcmc_adaptor!=NULL; }
  // (dev/algorithms/active-subspaces.md AS12) fresh = s.inactive on a move of
  // the active block of a points variable T: after the move, every row's
  // inactive part is drawn from theta's prior given the new active part, and
  // the density of that draw joins the proposal's (the pseudo-marginal step:
  // a' and fresh points in one proposal)
  // (C458) rho > 0: each new point's inactive part a pCN step from the
  // current point's (correlated pseudo-marginal); 0: fresh draws (AS12)
  void set_fresh_inactive(std::shared_ptr<SubspaceBasis> basis_in, double rho_in = 0.0);
  // (C460) esjd(fresh = [lower, upper]) in SMC: each particle's own
  // beta = sqrt(1 - rho^2) for the step above, value number index of the
  // particle's tuning values for this kernel
  bool has_fresh_inactive() const { return this->fresh_inactive != NULL; }
  std::string fresh_variable() const;
  void set_fresh_tuning_index(int index_in) { this->fresh_tuning_index = index_in; }
  // adapting with until = and not yet stopped (C212)
  bool mcmc_warming_up() const;
  
  ProposalKernel();
  virtual ~ProposalKernel();
  
  ProposalKernel(const Parameters &proposal_parameters_in);
  
  ProposalKernel(const ProposalKernel &another);
  
  void operator=(const ProposalKernel &another);
  virtual ProposalKernel* proposal_kernel_duplicate() const=0;
  
  Particle move(RandomNumberGenerator &rng,
                const Particle &particle) const;

  // As above, but only the factors in new_outputs_index get new outputs in the
  // proposed particle; the others are copied from particle with their cached
  // values (see FactorVariables::copy_with_new_outputs). NULL means all
  // factors get new outputs (the behaviour of the overload above).
  // (virtual: the HMC proposal builds its particle with its momenta's
  // energies, C208)
  // (dev/plan.md 3.21) as a measurement model: the largest log density of
  // its variables given the others, over the others (+inf if not known)
  virtual double log_density_maximum(const Parameters &parameters) const { return arma::datum::inf; }

  // (TW2, dev/algorithms/state-space.md) the kernel's law from `from` when it
  // is Gaussian: the new values of `variables`, stacked in that order (each
  // matrix by its elements), are N(mean, covariance). False (the default)
  // when the kernel is not Gaussian or proposes on a transformed scale. Used
  // by look-aheads and, later, by twisting (a Gaussian twisted by a
  // log-quadratic function is Gaussian).
  // (SD3, dev/algorithms/state-space.md) a filter tells its transition
  // proposal whether the step it makes lands on an observation time (a
  // proposal for exact observations conditions on the data there)
  virtual void set_observation_step(bool observing) {}
  // (SD3b) the observed values at the step's observation time, and the
  // step conditioned on them: false unless the kernel is at such a step;
  // else the fixed and free elements of the stacked state, the fixed ones'
  // values, the free ones' Gaussian moments
  virtual void set_observed_values(const Data* values) {}
  virtual bool observed_step(const Particle &from, arma::uvec &fixed, arma::uvec &free, arma::colvec &y,
                             arma::colvec &mean, arma::mat &covariance) const { return false; }

  virtual bool gaussian_moments(const Particle &from, std::vector<std::string> &variables,
                                arma::colvec &mean, arma::mat &covariance) const { return false; }

  // (FN1b, dev/algorithms/state-space.md) the coordinates w in which the step
  // is Gaussian, x' = to_state(w) (both stacked); the identity by default,
  // so these are gaussian_moments. Twisting works in them: a policy at a
  // step after the first is a function of w (the Strang scheme's
  // w = flow_{h/2}^{-1}(x')). coordinates_log_jacobian: log|det dx'/dw| at
  // w, on all elements or on the latent ones only (exact observations)
  virtual bool coordinate_moments(const Particle &from, std::vector<std::string> &variables,
                                  arma::colvec &mean, arma::mat &covariance) const
  {
    return this->gaussian_moments(from, variables, mean, covariance);
  }
  virtual arma::colvec to_coordinates(const arma::colvec &x, const Parameters &like) const { return x; }
  virtual arma::colvec to_state(const arma::colvec &w, const Parameters &like) const { return w; }
  virtual double coordinates_log_jacobian(const arma::colvec &w, const Parameters &like, bool latent_only) const { return 0.0; }

  virtual Particle move(RandomNumberGenerator &rng,
                        const Particle &particle,
                        const Index* new_outputs_index) const;

  // (C531) per-iteration diagnostics of a kernel in an unadjusted move (the
  // adaptive Langevin thermostat's xi): none by default, so other moves pay
  // nothing; fill_diagnostics reads them from the moved particle
  virtual void diagnostic_names(std::vector<std::string> &names) const {}
  // (C533) its adaptor needs an acceptance probability (false without one)
  bool adaptor_needs_acceptance() const;
  virtual void fill_diagnostics(const Particle &moved, double* row) const {}

  // (T1 stage b) a conditional run of SMCGeneric: the move that continues the
  // reference path, from its point at the last generation (particle) to its
  // point at this one; only proposals that add a coordinate drawn from the
  // particle have it (RestrictedGibbsProposalKernel)
  virtual Particle move_to(const Particle &particle, const Parameters &point) const;

  // As move(rng, particle, new_outputs_index), but the proposal is built in
  // scratch, reusing its objects where possible (dev/plan.md, Stage 3 (a)).
  // Same random numbers and the same result as move.
  virtual void move_into(RandomNumberGenerator &rng,
                         const Particle &particle,
                         const Index* new_outputs_index,
                         Particle &scratch) const;
  
  Particle subsample_move(RandomNumberGenerator &rng,
                          const Particle &particle) const;
  Particle subsample_move(RandomNumberGenerator &rng,
                          const Particle &particle,
                          const Index* new_outputs_index) const; // (C2300)
  
  Particle subsample_move(RandomNumberGenerator &rng,
                          const std::string &variable,
                          const Particle &particle) const;

  void ensemble_adapt(EnsembleKalmanOutput* current_state);
  
  void smc_adapt(SMCOutput* current_state);
  
  void mcmc_adapt(const Particle &current_particle,
                  size_t iteration_counter);

  // Adaptation (dev/plan.md 3.2): attaches an adaptor (owned) and points it
  // at this kernel; one adaptation step from a Metropolis(-Hastings) move.
  void set_mcmc_adaptor(MCMCAdaptor* adaptor_in);
  // adaptation from the SMC particles (dev/plan.md 3.2, B2): owned
  void set_smc_adaptor(SMCAdaptor* adaptor_in);
  SMCAdaptor* get_smc_adaptor() const { return this->smc_adaptor.get(); }
  void mcmc_adapt(const AdaptationStep &step);
  void prepare_mcmc_adaptation();
  void append_adaptation_state(std::vector<std::string> *names,
                               std::vector<double> *values,
                               bool final,
                               const std::string &prefix) const;

  // The proposal parameters of kernels written by the user (NULL otherwise).
  virtual Parameters* get_proposal_parameters() const;

  // Whether the Gaussian mean is part of the proposal (mirror), so that an
  // adaptor sets it to its running estimate of the target's mean.
  virtual bool proposal_uses_gaussian_mean() const;
  // (C504) true for a kernel whose covariance is local (made from the
  // Hessian at each point: hug and hop with metric = hessian), so adaptors
  // of a global covariance do not apply to it
  virtual bool uses_local_metric() const { return false; }
  // (C3890) the last proposal is to count as rejected for an adaptor that
  // aims at an acceptance rate (hug's, when its trajectory came back)
  virtual bool turned_back() const { return false; }

  // The Gaussian parameters (mean, covariance, scale) of a variable, for
  // kernels that have them (random walk, Langevin, Barker); NULL otherwise.
  virtual GaussianProposalInfo* get_gaussian_proposal_info(const std::string &variable);

  // Per-component scales of a componentwise kernel (Algorithm 5); NULL otherwise.
  virtual arma::colvec* get_component_scales(const std::string &variable);

  // The principal directions of a principal-components kernel (Algorithm 8); NULL otherwise.
  virtual PrincipalComponentsInfo* get_principal_components(const std::string &variable);

  double evaluate_kernel(const Particle &proposed_particle,
                         const Particle &old_particle) const;
  // The same for two sets of parameters (e.g. a data model evaluated at the
  // data given a particle's state). Before this overload existed, such calls
  // converted both arguments to Particles; that is still what happens by
  // default (specific_evaluate_kernel_from_parameters), unless the kernel
  // evaluates the parameters directly.
  double evaluate_kernel(const Parameters &proposed_parameters,
                         const Parameters &old_parameters) const;
  double subsample_evaluate_kernel(const Particle &proposed_particle,
                                   const Particle &old_particle) const;

  arma::mat gradient_of_log(const std::string &variable,
                            const Particle &proposed_particle,
                            const Particle &old_particle);

  arma::mat subsample_gradient_of_log(const std::string &variable,
                                      const Particle &proposed_particle,
                                      const Particle &old_particle);

  virtual Parameters simulate(RandomNumberGenerator &rng,
                              const Particle &particle) const=0;

  // simulate, writing each proposed variable into target.matrix(name) instead
  // of returning a new Parameters (used by move_into when there is no
  // transform). Default: target.write_all(simulate(rng, particle)). Kernels
  // override it with the body of their simulate, writing into the target;
  // the random numbers and the values must be those of simulate.
  // (C269, PMMH P1) called at the start of a filter run with the run's
  // parameters, at a sequential point: a kernel may keep what depends only on
  // declared variables (see GaussianProposalFunctionsInfo::prepare); nothing
  // by default
  virtual void prepare_for_parameters(const Parameters &parameters) {}
  virtual void simulate_into(RandomNumberGenerator &rng,
                             const Particle &particle,
                             ProposalTarget &target) const;

  virtual Parameters subsample_simulate(RandomNumberGenerator &rng,
                                        const Particle &particle) const=0;

  virtual Parameters subsample_simulate(RandomNumberGenerator &rng,
                                        const std::string &variable,
                                        const Particle &particle) const=0;

  Transform* get_transform() const;
  // the scale the kernel proposes on (takes ownership; C209)
  void set_transform(Transform* transform_in);
  
  virtual void set_proposal_parameters(Parameters* proposal_parameters_in)=0;
  
  virtual GradientEstimatorOutput* simulate_gradient_estimator_output() const=0;
  
  virtual std::vector<const ProposalKernel*> get_proposals() const=0;
  // the kernels this proposal uses for a move from the particle (choose uses
  // one of its components, C224); by default all of them
  virtual std::vector<const ProposalKernel*> proposals_used(const Particle &particle) const { return this->get_proposals(); }
  
  // (C2990) what a move with this proposal needs of its factors (factor_needs.h);
  // own needs only: those of proposals inside come through get_proposals
  virtual void factor_needs(std::vector<FactorNeed> &needs) const {}

  virtual void set_index(Index* index_in)=0;
  
  virtual void set_index_if_null(Index* index_in)=0;

  // (C1765) the moved variable's entries beyond a model indicator's value
  // (variable in loops to k) are in no factor: a kernel that can leaves them
  // unchanged, and returns true; by default the kernel moves them as before
  // (valid, since they are in no factor, but they drift)
  virtual bool set_active_indicator(const std::string &variable, const std::string &indicator, size_t dimension) { return false; }
  // (C1810) whether set_active_indicator took effect; and, for coupled
  // proposals drawn from the kernel's unmasked law (coupled_proposals), each
  // chain's proposal masked by its own indicator (y's proposal made explicit
  // when the masks part it from x's)
  // ((C1766) shared by the kernels that take an indicator: the random walk
  // and Langevin; they call enable_active_indicator)
  bool has_active_indicator() const { return !this->active_indicator.empty(); }
  void mask_coupled(const Particle &x, const Particle &y, CoupledProposals &proposals) const;
  
  int get_instance_index() const;
  // a particle's own tuning values for this kernel (esjd in SMC, C211), or
  // NULL: what they mean is the kernel's
  const double* tuning_values(const Particle &particle) const
  {
    if (particle.tuning != NULL)
      if (const double* values = particle.tuning->for_kernel(this->get_instance_index()))
        return values;
    return this->own_tuning;
  }
  // (SA (c), C549) the kernel's own tuning values, the same for every
  // particle: set by the spsa adaptor of this chain's copy (not copied with
  // the kernel; the adaptor sets it on the copy). A particle's own values (esjd
  // in SMC) come first.
  void set_own_tuning(const double* values_in) { this->own_tuning = values_in; }
  
  virtual bool can_be_evaluated() const=0;

  // (C375, dev/algorithms/conditional-smc.md E (b)) the gradient of the log
  // kernel density in a variable read on the conditioned (old) side (a
  // parameter of a state-space model's transition or Gaussian data model, or
  // the state a measurement is conditioned on), at given values: available
  // only where the kernel can give it exactly (has_parameter_gradient); old
  // holds the variable. Used by the complete-data density's gradient and by
  // factors whose measurement is a kernel.
  virtual bool has_parameter_gradient(const std::string &variable) const { return false; }
  virtual arma::mat parameter_gradient_of_log(const std::string &variable,
                                              const Parameters &proposed_parameters,
                                              const Parameters &old_parameters) const;
  
  virtual void set_data(Data* data_in)=0;

  // (unbiased MCMC, dev/algorithms/unbiased-mcmc.md UM-2) Coupled proposals
  // for a pair of chains. natural_coupling: how the kernel's proposals are
  // coupled when the move asks for automatic (none: the kernel cannot be
  // coupled; kernels say so by their exact class, so that a subclass with
  // another simulate does not inherit a coupling that would be wrong for it).
  virtual CouplingKind natural_coupling() const { return CouplingKind::none; }
  // whether the coupling asked for can be made (why not, in why, if not), and
  // the kind that will be made
  bool can_couple(const Coupling &coupling, std::string &why) const;
  CouplingKind resolved_coupling(const Coupling &coupling) const;
  // (UM-19) the kernel's Gaussian law from `from` on its own (possibly
  // transformed) scale, for the reflection coupling of proposals made there;
  // gaussian_moments without a transform by default (kernels whose moments
  // on the transformed scale are known say so)
  virtual bool proposal_scale_gaussian_moments(const Particle &from, std::vector<std::string> &variables,
                                               arma::colvec &mean, arma::mat &covariance) const
  {
    return (this->transform == NULL) && this->gaussian_moments(from, variables, mean, covariance);
  }
  // (UM-19) for a kernel with a transform: the point whose simulated values
  // (on the kernel's scale) are `simulated`, on the model's scale, from
  // `particle`; and the log density of the kernel's draw on its own scale
  // (no Jacobian), from `old` to `proposed` (both on the model's scale)
  Parameters coupled_model_point(const Particle &particle, const Parameters &simulated) const;
  double proposal_scale_log_density(const Parameters &proposed, const Particle &old) const;
  // (UM-8.4) proposals from x and from y, drawn jointly (each from this
  // kernel's law from its own chain), in two parts: coupled_proposals draws
  // them (for common random numbers, only the seed of the step's stream), and
  // build_coupled builds one chain's proposal in its scratch particle as
  // move_into does (second: y's). When they coincide, y's proposal is x's
  // (the same values).
  // (UM-25) whether, with common random numbers, the kernel also couples a
  // choice of its own maximally (multinomial HMC's point of the trajectory)
  virtual bool couples_by_choice() const { return false; }
  // (UM-27.2) whether the kernel takes the couplings along the target's
  // gradient (gcrn, gcrefl): a Gaussian random walk
  virtual bool couples_by_gradient() const { return false; }
  // (UM-27.3) whether, with common random numbers, two different chains can
  // still meet through this kernel: an exact draw from a full conditional
  // that depends only on the other variables (a Gibbs block), coupled
  // maximally once the two chains' conditionals agree
  virtual bool common_can_meet() const { return false; }
  // (UM-35) whether, with a model indicator, the kernel draws on the active
  // block alone (hop), rather than drawing the whole vector and putting the
  // inactive entries back: two chains with different active blocks then have
  // proposals on different coordinates, and are drawn independently
  virtual bool draws_on_active_block() const { return false; }
  // (UM-27.2) target_index: the factors of the move's target, whose gradient
  // gcrn and gcrefl use (NULL for other couplings)
  void coupled_proposals(RandomNumberGenerator &rng,
                         const Particle &x,
                         const Particle &y,
                         const Coupling &coupling,
                         CoupledProposals &proposals,
                         const Index* target_index = NULL) const;
  // (UM-27.2) for accept = maximal: r = q_m/q at each chain's own proposal
  // (q_m the smaller of the two chains' proposal densities there), from the
  // kernel's densities on its own scale
  void maximal_accept_ratios(const Particle &x, const Particle &y, const CoupledProposals &proposals,
                             double &ratio_x, double &ratio_y) const;
  void build_coupled(const CoupledProposals &proposals,
                     bool second,
                     const Particle &from,
                     const Index* new_outputs_index,
                     Particle &scratch) const;

  // Mh has its own parameters.
  // Stochastic has some weights.
  // MH has sim prop and eval prop, take in params. Use current value in acceptance, Set current value if accepted.
  // Proposal needs to call simulate in all llhdoutputs
  
protected:

  // (C1765, C1766) the indicator set by set_active_indicator, and the masks
  // that read it: the entries of the active variable (on the kernel's scale,
  // stacked as get_colvec) at or beyond the indicator's value in its rows
  // (dimension 0) or columns (1); empty if none, or if the shapes do not
  // match (a transform that changes the size)
  void enable_active_indicator(const std::string &variable, const std::string &indicator, size_t dimension);
  arma::uvec inactive_entries(const Particle &particle, const std::string &variable, arma::uword size) const;
  // the inactive entries of proposed set back to current (not while
  // coupled_proposals draws from the unmasked law)
  void keep_inactive(const Particle &particle, const std::string &variable,
                     arma::colvec &proposed, const arma::colvec &current) const;
  // (C1768) the entries of 0, …, n - 1 not in inactive; and log N(x; mean,
  // covariance) over those entries alone (the marginal of a Gaussian step
  // whose inactive entries are then put back)
  static arma::uvec active_complement(arma::uword n, const arma::uvec &inactive);
  static double active_gaussian_log_density(const arma::colvec &x, const arma::colvec &mean,
                                            const arma::mat &covariance, const arma::uvec &inactive);
  std::string active_variable;
  std::string active_indicator;
  size_t active_dimension = 0;

  
  friend CompositeProposalKernel;
  friend CompositeIndependentProposalKernel;
  friend ReinforceGradientEstimator;
  friend DirectGradientEstimatorOutput;
  
  // the steps of move and move_into after the simulation, for parameters
  // simulated by the kernel on its own space
  // (R2a) simulated parameters, from the proposal's scale to the model's
  Parameters on_model_scale(const Particle &particle, const Parameters &simulated) const;
  // (AS12: on_model, the parameters are already on the model's scale)
  Particle proposed_from(const Particle &particle,
                         const Parameters &simulated,
                         const Index* new_outputs_index,
                         bool on_model = false) const;
  void into_from(const Particle &particle,
                 const Parameters &simulated,
                 const Index* new_outputs_index,
                 Particle &scratch) const;
  void finish_into(const Particle &particle,
                   const Index* new_outputs_index,
                   Particle &scratch) const;

  virtual double specific_evaluate_kernel(const Particle &proposed_particle,
                                          const Particle &old_particle) const=0;

  // Called by evaluate_kernel(Parameters, Parameters) when the kernel has no
  // transform. Default: build the two Particles and call
  // specific_evaluate_kernel. Kernels whose density depends only on the
  // (untransformed) parameters override it to skip building the Particles.
  virtual double specific_evaluate_kernel_from_parameters(const Parameters &proposed_parameters,
                                                          const Parameters &old_parameters) const;

  virtual double specific_subsample_evaluate_kernel(const Particle &proposed_particle,
                                                    const Particle &old_particle) const=0;

  virtual arma::mat specific_gradient_of_log(const std::string &variable,
                                             const Particle &proposed_particle,
                                             const Particle &old_particle)=0;

  virtual arma::mat specific_subsample_gradient_of_log(const std::string &variable,
                                                       const Particle &proposed_particle,
                                                       const Particle &old_particle)=0;

  void make_copy(const ProposalKernel &another);

  // stored here
  // owned (dev/plan.md 3.5, CH3)
  std::unique_ptr<MCMCAdaptor> mcmc_adaptor;
  const double* own_tuning = NULL; // (C549) not owned; see set_own_tuning
  
  // stored here
  // owned (dev/plan.md 3.5, CH3)
  std::unique_ptr<SMCAdaptor> smc_adaptor;
  
  // stored here
  // owned (dev/plan.md 3.5, CH3)
  std::unique_ptr<Transform> transform;

  // (AS12) shared with the algorithm; NULL for every other proposal
  std::shared_ptr<SubspaceBasis> fresh_inactive;
  double fresh_rho = 0.0;
  int fresh_tuning_index = -1; // (C460; -1: fresh_rho for every particle)
  // the changed variables on the model's scale with the fresh inactive parts
  Parameters with_fresh_inactive(RandomNumberGenerator &rng, const Particle &particle, const Parameters &simulated) const;
  // log of the fresh draw's density at the proposed point
  double fresh_inactive_log_density(const Parameters &proposed) const;
  
  static int instance_counter; // Static member variable to track instances
  int instance_index; // Instance-specific index

};
}

#endif
