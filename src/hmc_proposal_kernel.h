#ifndef HMCPROPOSALKERNEL_H
#define HMCPROPOSALKERNEL_H

#include <RcppArmadillo.h>
using namespace Rcpp;

#include <memory>
#include <vector>

#include "proposal_kernel.h"
#include "particle.h"
#include "distributions.h"
#include "ilike_header.h"
#include "gaussian_proposal_info.h"
#include "hmc_gradient_cache.h"
#include "local_metric.h"
#include "hierarchical_metric.h"
#include "stochastic_approximation.h"

namespace ilike
{

class Index;

// (C3890) How far the contour turns between two bounces of hug: the angle
// between the gradients at them, in the metric of the bounces. On a contour
// that is a sphere in the metric, a bounce moves the point round it by this
// angle, 2 atan(eps |u|/(2 |x|)) with u the velocity along the contour: small
// for a short step, and nearing a half turn for a long one, where a second
// bounce brings the point back. (The turn of the velocity itself would not do:
// in few dimensions much of it is across the contour, and is reversed by a
// bounce of any length.) Too far: more than a right angle, on average over the
// pairs of neighbouring bounces; with a single bounce, more than half of that
// from the start to the bounce, which is half way
struct ContourTurn
{
  arma::colvec previous;   // the gradient at the bounce before (empty: none yet)
  bool from_start = false; // the first pair is the start and the first bounce
  double total = 0.0;
  size_t pairs = 0;
  // g the gradient, Sg the metric's matrix times it, S that matrix's product
  template <class Times>
  void add(const arma::colvec &g, const arma::colvec &Sg, const Times &S)
  {
    if (this->previous.n_elem == g.n_elem)
    {
      const double here = arma::dot(g, Sg), before = arma::dot(this->previous, S(this->previous));
      this->total += ((here > 0.0) && (before > 0.0)) ? arma::dot(this->previous, Sg)/std::sqrt(here)/std::sqrt(before) : 1.0;
      this->pairs += 1;
    }
    this->previous = g;
  }
  bool too_far() const { return (this->pairs > 0) && (this->total/double(this->pairs) < (this->from_start ? std::sqrt(0.5) : 0.0)); }
};

// Hamiltonian Monte Carlo (Neal 2011; Hoffman & Gelman, arXiv:1111.4246,
// Algorithm 1), as a proposal (dev/plan.md 3.18, C208). On the block x (a
// variable, or a stack of them), with C the "mass" argument (the inverse mass
// matrix M^-1, a covariance-scale matrix; 1 x 1 means c I) and step size
// eps (eps^2 is the GaussianProposalInfo's scale, so the existing adaptors
// adapt it): draw the momentum r ~ N(0, C^-1), make L leapfrog steps
//   r <- r + (eps/2) grad log pi(x);  x <- x + eps C r;  r <- r + (eps/2) grad log pi(x)
// with the gradients of the move's factors at each point, and propose x.
// The kinetic energy is K(r) = r' C r / 2. In a Metropolis-Hastings move the
// acceptance ratio is pi(x*)/pi(x) exp(K(r) - K(r*)): the proposed particle
// carries K(r) - K(r*) (its proposal_log_ratio) and a serial one more than
// the current particle's, and evaluate_kernel returns that difference as
// log q(old | new) and 0 as log q(new | old). In an unadjusted move the
// proposal is taken as it is (biased, as the unadjusted Langevin algorithm).
// With one step this is the Langevin (MALA) proposal with scale eps^2.
class HMCProposalKernel : public ProposalKernel, public HierarchicalMetricKernel
{

public:
  virtual std::string kernel_name() const { return this->bounce ? "hug" : (this->tree ? "nuts" : "hmc"); } // (C2990) in messages

  HMCProposalKernel();
  virtual ~HMCProposalKernel();

  HMCProposalKernel(const std::string &variable_in,
                    const arma::mat &covariance_in,
                    double step_in,
                    size_t steps_in);

  HMCProposalKernel(const HMCProposalKernel &another);
  void operator=(const HMCProposalKernel &another);
  Kernel* duplicate() const;
  ProposalKernel* proposal_kernel_duplicate() const;

  Particle move(RandomNumberGenerator &rng,
                const Particle &particle,
                const Index* new_outputs_index) const;
  void move_into(RandomNumberGenerator &rng,
                 const Particle &particle,
                 const Index* new_outputs_index,
                 Particle &scratch) const;

  void set_proposal_parameters(Parameters* proposal_parameters_in);
  GradientEstimatorOutput* simulate_gradient_estimator_output() const;
  std::vector<const ProposalKernel*> get_proposals() const;
  void factor_needs(std::vector<FactorNeed> &needs) const; // (C2990)
  // what a trajectory with an accept step needs beside a gradient: exact factors
  virtual void trajectory_needs(std::vector<FactorNeed> &needs) const;
  void set_index(Index* index_in);
  void set_index_if_null(Index* index_in);
  bool can_be_evaluated() const;
  // (unbiased MCMC, unbiased-mcmc.md UM-8.3) a common momentum (Heng & Jacob 2019,
  // Algorithm 1): common random numbers; by exact class (not the Gibbs blocks
  // built on this one)
  CouplingKind natural_coupling() const { return (typeid(*this) == typeid(HMCProposalKernel)) ? CouplingKind::common : CouplingKind::none; }
  void set_data(Data* data_in);

  GaussianProposalInfo* get_gaussian_proposal_info(const std::string &variable);

  // one trajectory from the particle: the proposed block's parameters, and
  // K(r) - K(r*) (minus infinity when the trajectory left the support)
  // (virtual: gibbs on a vector draws its normal conditional instead, C216)
  virtual Parameters trajectory(RandomNumberGenerator &rng,
                                const Particle &particle,
                                double &log_ratio) const;
  // (C496) hmc's own trajectory, with the starting gradient taken from the
  // particle's cache when it holds it, and the end point and its gradient in
  // `end` (not filled if the trajectory left the support); `end` may be NULL
  Parameters leapfrog_trajectory(RandomNumberGenerator &rng,
                                 const Particle &particle,
                                 double &log_ratio,
                                 HMCGradientCache* end) const;
  // the particle's cache for this kernel (NULL if it has none)
  HMCGradientCache* gradient_cache(const Particle &particle) const;
  // the trajectory move and move_into make: hmc's own (keeping its end in
  // `end`), or a subclass's trajectory (keeping nothing)
  Parameters proposal_trajectory(RandomNumberGenerator &rng,
                                 const Particle &particle,
                                 double &log_ratio,
                                 HMCGradientCache &end) const;
  // the end gradient into the proposed particle's cache
  void keep_end_gradient(Particle &proposed, const HMCGradientCache &end) const;

  // The Hamiltonian system, for the No-U-Turn sampler (C210). On the
  // kernel's scale (transformed, with a transform): the block's name, the
  // step size, momenta r ~ N(0, C^-1), the velocity C r, K(r) = r' C r / 2.
  const std::string &block() const { return this->variable; }
  // (C590) HierarchicalMetricKernel
  const std::string &metric_block() const { return this->variable; }
  arma::colvec metric_score(const Particle &current, const Parameters &base, const arma::colvec &x) const;
  double step_size() const { return std::sqrt(this->info.get_double_scale()); }
  size_t get_max_depth() const { return this->max_depth; }
  size_t get_steps() const { return this->steps; }
  const Index* get_index() const { return this->index.get(); }
  void set_max_depth(size_t max_depth_in) { this->tree = true; this->max_depth = max_depth_in; }
  // (hmc(…, jitter = j)) each trajectory's step drawn uniformly from
  // [eps (1 - j), eps (1 + j)], independently of the state (Neal 2011;
  // Stan's stepsize_jitter): a mixture of reversible kernels, so still exact;
  // it breaks the near-periodic trajectories of a fixed integration time
  void set_jitter(double jitter_in) { this->jitter = jitter_in; }
  double get_jitter() const { return this->jitter; }
  // (hug, C498; Ludkin & Sherlock, arXiv:1907.13570, Hug and Hop) bounce
  // steps instead of leapfrog steps. With v = C r the velocity, a step of
  // size eps moves half a step, x <- x + (eps/2) C r, reflects the velocity
  // in the hyperplane tangent to the gradient g there, preconditioned by C,
  //   r <- r - 2 (g' C r)/(g' C g) g   (i.e. v <- v - 2 (v' g)/(g' C g) C g),
  // and moves the other half step. The reflection keeps K(r) = r' C r / 2,
  // so the acceptance ratio is pi(x*)/pi(x) up to rounding; each step and the
  // momentum flip make a volume-preserving involution, as for leapfrog, so
  // the same Metropolis-Hastings move is exact. Only the direction of g is
  // used. Where g' C g = 0 the velocity is not reflected.
  void set_bounce(bool bounce_in) { this->bounce = bounce_in; }
  bool get_bounce() const { return this->bounce; }
  // (C518, hmc(…, chances = c); Campos & Sanz-Serna 2015, "extra chance" HMC;
  // 2012.14881 section 6.3, deterministic delayed rejection on a slice) with
  // u0 ~ U(0, 1) drawn once: the first of the trajectory's end and up to c
  // continuations of the same length from it whose exp(H0 - H) >= u0 is
  // proposed with ratio +Inf (accepted), and none gives -Inf (the chain
  // stays). With c = 0 it is hmc. The kernel decides, so adaptors that read
  // the acceptance probability are refused with it.
  void set_chances(size_t chances_in) { this->chances = chances_in; }
  // (unbiased-mcmc.md UM-25; Betancourt 2017, Xu et al. 2021 section 2.2)
  // hmc(…, sampling = multinomial): the trajectory is L leapfrog steps with a
  // uniformly random number of them forward (0, …, L) and the rest backward
  // from the start, and the proposal is one of its L + 1 points, chosen with
  // probability proportional to exp(log pi - K) at it; the kernel is then
  // pi-invariant by itself, so the point is proposed with ratio +Inf
  // (accepted). A point past a divergence has weight 0.
  void set_multinomial(bool multinomial_in) { this->multinomial = multinomial_in; }
  bool get_multinomial() const { return this->multinomial; }
  // (UM-25) in unbiased MCMC its choice of point is coupled maximally between
  // the chains (Xu et al. 2021), by exact class
  bool couples_by_choice() const { return this->multinomial && (typeid(*this) == typeid(HMCProposalKernel)); }
  // (Z3, dev/algorithms/optimisation.md) gradient = zeroth_order(…) or
  // spsa(…): the gradient estimated from evaluations of the move's (exact)
  // factors, with directions drawn once per trajectory and used at every
  // leapfrog step: a fixed field, so the leapfrog map stays volume-preserving
  // and reversible and the accept step keeps the move exact
  void set_spsa(const SimultaneousPerturbation &spsa_in) { this->spsa = spsa_in; }
  const SimultaneousPerturbation& get_spsa() const { return this->spsa; }
  size_t get_chances() const { return this->chances; }
  // (C518, UM-25) the kernel decides acceptance itself (extra chances, or
  // multinomial sampling, always accepted)
  bool decides_acceptance() const { return (this->chances > 0) || this->multinomial; }
  // (C504, hug(…, metric = hessian, epsilon = e)) HugHess: the velocity drawn
  // from N(0, Sigma(x0)) and each reflection made with Sigma(x') at its point,
  // Sigma(x) from the Hessian (LocalMetric); the ratio then keeps
  // log N(v_B; 0, Sigma(x_B)) - log N(v_0; 0, Sigma(x_0)). B + 2 Hessians per
  // trajectory. Each reflection uses only its point, so the steps and the flip
  // are still a volume-preserving involution.
  void set_hessian_metric(double epsilon_in) { this->hessian_metric = true; this->metric_epsilon = epsilon_in; }
  bool uses_local_metric() const { return this->hessian_metric || this->hierarchical; }
  // (C508, hmc(…, metric = hierarchical(…)); dev/algorithms/hmc.md V2 HR1)
  // RMHMC with the hierarchical metric of Kailas, Vihola & Wallin: masses I
  // for the upper variables and M_i(x_A) for the lower ones (HierarchicalMetric),
  // the paper's explicit leapfrog (hierarchical_step), and the ratio
  // H(start) - H(end) with H's kinetic part p' M(x)^-1 p / 2 + log|M(x)| / 2
  void set_hierarchical_metric(const HierarchicalMetric &metric_in) { this->hierarchical = true; this->hierarchical_metric = metric_in; }
  bool get_hierarchical() const { return this->hierarchical; }
  // (C509) the metric score_fit adapts (not laid out)
  HierarchicalMetric &adapted_hierarchical_metric() { return this->hierarchical_metric; }
  // the metric laid out for this kernel's block at `base`
  HierarchicalMetric hierarchical_layout(const Parameters &base) const;
  // one step of size eps from (x, p) with g the gradient at x (both updated);
  // false if it reached a point that is not finite or whose gradient is not
  bool hierarchical_step(const Particle &particle, const Parameters &base, const HierarchicalMetric &metric,
                         arma::colvec &x, arma::colvec &p, arma::colvec &g, double eps) const;
  // (C510) the step in two halves, around the gradient at the new x (which
  // hmc takes with gradient_at and nuts with log_density_and_gradient_at):
  // the first kicks p and moves x (false if x is not finite); the second,
  // given g at the new x, kicks p again (false if p is not finite)
  static bool hierarchical_first_half(const HierarchicalMetric &metric, arma::colvec &x, arma::colvec &p, const arma::colvec &g, double eps);
  static bool hierarchical_second_half(const HierarchicalMetric &metric, const arma::colvec &x, arma::colvec &p, const arma::colvec &g, double eps);
  // the Hessian of the move's log density (with log|dx/dz| on a transform's
  // scale) at the block's value x, and the local metric from it
  arma::mat hessian_at(const Particle &particle, const Parameters &base, const arma::colvec &x) const;
  LocalMetric metric_at(const Particle &particle, const Parameters &base, const arma::colvec &x) const;
  // (C504, C3880) number_of_steps bounce steps of size eps with the Hessian
  // metric from x0, with the velocity made from z (drawn if empty): the end
  // point, and log N(v_B; 0, Sigma(x_B)) - log N(v_0; 0, Sigma(x_0)); false if
  // it reached a point where something is not finite
  bool local_bounces(RandomNumberGenerator &rng, const Particle &particle, const Parameters &current, const arma::colvec &x0,
                     const arma::uvec &inactive_entries, size_t number_of_steps, double eps,
                     arma::colvec &z, arma::colvec &x_end, double &log_ratio, ContourTurn* turn = NULL) const;
  // one bounce step of size eps from (x, r), on the kernel's scale; false if
  // it reached a point that is not finite or whose gradient is not
  // ((C1769) inactive: the entries beyond a model indicator, as for
  // velocity; the gradient 0 there, so the reflection is in the active block)
  bool bounce_step(const Particle &particle, const Parameters &base,
                   arma::colvec &x, arma::colvec &r, double eps, const arma::uvec* inactive = NULL, ContourTurn* turn = NULL) const;
  // (C3890) hug, adapted towards an acceptance rate: the last trajectory went
  // too far round the contour between bounces (ContourTurn), and counts as
  // rejected, in the adaptation only. On a target near normal in the metric
  // every proposal is accepted whatever the step, so the rate alone sets no
  // limit: the step grew until rounding stopped it, and an even number of
  // bounces then ended where it began
  bool turned_back() const { return this->came_back; }
  // nuts's variant (C221): false, the paper's (slice sampling, the U-turn
  // criterion on the end points); true, Stan's (multinomial sampling, the
  // generalised criterion)
  bool get_stan_variant() const { return this->stan_variant; }
  void set_stan_variant(bool stan_variant_in) { this->stan_variant = stan_variant_in; }
  void check_size(arma::uword n) const;
  // (C1767) with inactive (the entries beyond a model indicator, from
  // trajectory_inactive), on the active entries alone with the active block
  // C_aa of C: r_a ~ N(0, C_aa^-1) and r = 0 at the inactive entries, the
  // velocity C_aa r_a and 0 there (so they never move), K = r_a' C_aa r_a / 2
  arma::colvec draw_momentum(RandomNumberGenerator &rng, arma::uword n, const arma::uvec* inactive = NULL) const;
  arma::colvec velocity(const arma::colvec &r, const arma::uvec* inactive = NULL) const;
  double kinetic(const arma::colvec &r, const arma::uvec* inactive = NULL) const;
  // (C1767, owner: "make HMC and NUTS use only the active entries") the
  // block's entries beyond a model indicator at the particle; empty when there
  // is none, and with bounce steps (hug) or a position-dependent metric
  arma::uvec trajectory_inactive(const Particle &particle) const;
  bool set_active_indicator(const std::string &variable, const std::string &indicator, size_t dimension);
  // the gradient of the move's log density at the block's value x (on the
  // kernel's scale: with a transform, x is z, and the gradient is that of
  // log pi(x(z)) + log|dx/dz|); `base` is the particle's parameters on that scale
  arma::colvec gradient_at(const Particle &particle, const Parameters &base, const arma::colvec &x) const;
  // the move's log density at x (its factors in `index`, plus log|dx/dz|
  // with a transform), with the particle at that point (its factors in
  // new_outputs_index given new outputs); minus infinity if x is not finite
  double log_density_at(const Particle &particle,
                        const Parameters &base,
                        const arma::colvec &x,
                        const Index* index,
                        const Index* new_outputs_index,
                        std::shared_ptr<Particle> &point) const;
  // the move's log density at x in the kernel's own index (log_density_at
  // without keeping the particle; for FindReasonableEpsilon, C219)
  double target_at(const Particle &particle, const Parameters &base, const arma::colvec &x) const;
  // log_density_at and gradient_at together, with each factor's value and
  // gradients in one pass where it can (C222): the particle at x in `point`,
  // the gradient on the kernel's scale in `gradient`
  double log_density_and_gradient_at(const Particle &particle,
                                     const Parameters &base,
                                     const arma::colvec &x,
                                     const Index* index,
                                     const Index* new_outputs_index,
                                     std::shared_ptr<Particle> &point,
                                     arma::colvec &gradient) const;
  // log|dx/dz| at the particle's point (0 without a transform)
  double log_jacobian(const Parameters &base) const;

protected:

  double specific_evaluate_kernel(const Particle &proposed_particle,
                                  const Particle &old_particle) const;
  double specific_subsample_evaluate_kernel(const Particle &proposed_particle,
                                            const Particle &old_particle) const;
  Parameters simulate(RandomNumberGenerator &rng,
                      const Particle &particle) const;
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

  void make_copy(const HMCProposalKernel &another);
  // the model-scale gradients of the block's variables, stacked and taken to
  // the kernel's scale at `point` (the parameters on that scale)
  arma::colvec stacked_gradient(const std::vector<arma::mat> &gradients, const Parameters &point, arma::uword n) const;

  std::string variable;
  GaussianProposalInfo info;
  size_t steps;
  size_t max_depth = 10; // (NUTS)
  bool tree = false; // (C2990) nuts: for messages
  double jitter = 0.0; // (hmc(…, jitter = j))
  bool stan_variant = false; // (NUTS, C221)
  bool bounce = false; // (hug, C498: bounce steps instead of leapfrog steps)
  bool hessian_metric = false; // (C504)
  double metric_epsilon = 1e-3;
  mutable bool came_back = false; // (C3890) the last trajectory, while adapting (each chain has its own kernel then)
  bool hierarchical = false; // (C508)
  size_t chances = 0; // (C518)
  bool multinomial = false; // (UM-25)
  SimultaneousPerturbation spsa; // (Z3) inactive while spsa.c = 0
  HierarchicalMetric hierarchical_metric;
  std::unique_ptr<Index> index;
};

}

#endif
