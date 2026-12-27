#ifndef OPTIMISERPROPOSALKERNEL_H
#define OPTIMISERPROPOSALKERNEL_H

#include <RcppArmadillo.h>
using namespace Rcpp;

#include <string>
#include "langevin_proposal_kernel.h"
#include "stochastic_approximation.h"

namespace ilike
{

// (O1, O3, dev/algorithms/optimisation.md) stochastic optimisers, as
// proposals of unadjusted moves (gradient ascent is unadjusted Langevin
// without its noise):
//   move m = sgd(x, rate = a, offset = A, decay = kappa, mass = C)
//   move m = adam(x, rate = alpha, beta1, beta2, epsilon, decay)
//   move m = newton(x, rate = a, offset = A, decay = alpha, hessian = …)
//   move m = lbfgs(x, memory = 10)                        (E: exact models)
//   move m = robbins_monro(x, h = cpp::h, …)               (R: root-finding)
// (R) robbins_monro: the direction is a user's function h(x) (possibly noisy:
// it gets a generator) whose zero is sought, in place of the objective's
// gradient: z <- z + a_k C h(z) (sgd's recursion, C = scale), or with
// jacobian = spsa(c) Spall's root-finding 2SG: J from h(z +- c Delta) at
// common random numbers, Jbar their running mean, z <- z - a_k Jbar^-1 h(z)
// (newton's recursion with -J, not symmetrised; the map CurvatureMap::jacobian).
// written as moves of their own and lowered into unadjusted(…). The
// objective is the log l of the move's factors (the posterior's mode, or the
// likelihood's maximum without the prior). k counts this chain's iterations
// from 0, with gain a_k = a/(k + 1 + A)^kappa (Spall's form; adam's
// alpha/(k+1)^decay).
//   sgd:    z <- z + a_k C g                                  (1SG; 1SPSA with spsa)
//   adam:   Kingma & Ba, Algorithm 1, for ascent
//   newton: z <- z + a_k M(Hbar_k)^-1 g, Hbar_k the running mean of
//           per-iteration estimates of -grad^2 l (Spall 2000, (2.1)):
//           2SPSA with gradient = spsa, 2SG with the move's gradients, or
//           the exact Hessian (hessian = model); M a positive-definite map
//           of Hbar (sqrt, shift or diagonal; guideline 2)
// (E) Exact optimisers: newton with hessian = model and line_search = true,
// and lbfgs, take their step length t from a backtracking line search
// (stochastic_approximation.h, Armijo's condition with c1 = 1e-4) in place of
// the gain a_k: z <- z + t p, p newton's M(H)^-1 g or lbfgs's H g (the
// two-loop recursion over the last `memory` pairs (s, y), a pair kept only
// when s'y > 0). When no t raises l the chain stays and the move is
// "stalled" (state element 3 = 2), which termination = converged(…) takes as
// the end. They need the exact objective and gradient: refused with spsa,
// minibatches or estimated factors.
// Blocking (Spall 2000, guideline 5), for sgd, adam and stochastic newton: a step longer than
// block_step, or one that lowers l by more than block_objective, is not
// taken (z stays; the gradient statistics and Hbar still update).
// The state, under one key of the particle's move state:
//   [k, rate, |g|, blocked, curvature min, curvature max, m (n), v (n)]  adam
//   adam with amsgrad: as adam, then v_max (n)
//   [k, rate, |g|, blocked, curvature min, curvature max, Hbar (n^2)]   newton
//   [k, rate, |g|, blocked, curvature min, curvature max]               sgd
//   newton with line_search: as newton, then the halvings (1)
//   [k, t, |g|, stalled, -, -, halvings, pairs, last, g_last (n), s_last (n),
//    S (memory n), Y (memory n)]                                        lbfgs
// With a transform the step is on the transformed scale z, and g (and the
// Hessian) are those of log f(x(z)) without the terms of log|dx/dz| that a
// sampler's target has: the transform keeps x in its support without
// moving the optimum (the mode of x, not of z).
class OptimiserProposalKernel : public LangevinProposalKernel
{
public:
  void factor_needs(std::vector<FactorNeed> &needs) const; // (C2990)
  std::string kernel_name() const { return std::string(this->name()).substr(7); } // (C2990) in messages

  // (C1768) on a whole variable in loops to a model indicator: the step on the
  // active entries alone (the gradient 0 at the others, as an exact one is but
  // a zeroth-order estimate is not; the curvature's block there the identity,
  // so the Newton direction on the active block is unchanged; and those
  // entries kept; by exact class)
  bool set_active_indicator(const std::string &variable, const std::string &indicator, size_t dimension);

  enum class Method { sgd, adam, newton, lbfgs };
  typedef CurvatureMap HessianMap; // (stochastic_approximation.h)
  OptimiserProposalKernel(const std::string &variable_in, Method method_in, const arma::mat &mass_in,
                          double rate_in, double decay_in, double offset_in,
                          double beta1_in, double beta2_in, double epsilon_in,
                          GradientEstimator* gradient_estimator_in);
  OptimiserProposalKernel(const OptimiserProposalKernel &another);
  Kernel* duplicate() const;
  ProposalKernel* proposal_kernel_duplicate() const;

  // newton's Hessian (O3): hessian = spsa(c, decay, repeats) (the
  // perturbation of 2SPSA's one-sided gradients, or of 2SG's), or model
  void set_hessian(const SimultaneousPerturbation &perturbation_in, bool model_in,
                   HessianMap map_in, double regularise_in, double initial_in,
                   size_t warmup_in, double warmup_rate_in, double memory_in);
  // (Z5) hessian = stein(…): the Gaussian Stein estimate; reuses: from the
  // gradient's own points (gradient = zeroth_order(directions = gaussian,
  // difference = central)), else from the Hessian perturbation's own
  void set_stein(bool reuses_in) { this->hessian_stein = true; this->stein_reuses = reuses_in; }
  // (Z4) sgd(…, sign = true): the step along sign(g) (ZO-signSGD, signSGD)
  void set_sign(bool sign_in) { this->sign = sign_in; }
  // (AM) adam(…, amsgrad = true): the running maximum of v in the denominator
  void set_amsgrad(bool amsgrad_in) { this->amsgrad = amsgrad_in; }
  // guideline 5: block_step (<= 0: off), block_objective (NaN: off)
  void set_blocking(double step_in, double objective_in, size_t repeats_in);
  // (R) robbins_monro's function h
  void set_direction_function(SimulateIndependentProposalPtr direction_in) { this->direction_function = direction_in; }
  // robbins_monro's C, used as written: it need not be symmetric or positive
  // definite, as the covariance that holds an optimiser's mass is
  void set_root_scale(const arma::mat &scale_in) { this->root_scale = scale_in; }
  bool root_finding() const { return this->direction_function != NULL; }
  // (E) newton's line_search = true; lbfgs's memory (lbfgs always searches)
  void set_line_search(bool line_search_in) { this->line_search = line_search_in; }
  void set_lbfgs_memory(size_t memory_in) { this->lbfgs_memory = memory_in; }

  Particle move(RandomNumberGenerator &rng,
                const Particle &particle,
                const Index* new_outputs_index) const;

  // per iteration: the norm of the gradient used (on the step's scale), the
  // step's rate; blocked (with blocking); newton: the extreme eigenvalues of Hbar
  void diagnostic_names(std::vector<std::string> &names) const;
  void fill_diagnostics(const Particle &moved, double* row) const;

protected:
  std::string variable;
  Method method = Method::adam;
  double rate = 0.01;
  double decay = 0.0;
  double offset = 0.0;
  double beta1 = 0.9;
  double beta2 = 0.999;
  double epsilon = 1e-8;
  // newton
  SimultaneousPerturbation hessian_perturbation;
  bool hessian_model = false;
  bool hessian_stein = false; // (Z5)
  bool stein_reuses = false;
  bool sign = false; // (Z4)
  bool amsgrad = false; // (AM) adam only
  HessianMap hessian_map = HessianMap::sqrt;
  double regularise = 1e-4;
  double hessian_initial = 0.0; // 0: none
  size_t warmup = 0;
  double warmup_rate = 0.0; // the first-order steps' gain during warmup (its own: newton's rate 1 suits M^-1 g, not g)
  double memory = arma::datum::inf;
  // blocking
  double block_step = 0.0;
  double block_objective = arma::datum::nan;
  size_t block_repeats = 1;
  // (R) the function whose zero is sought (NULL: the objective's gradient)
  SimulateIndependentProposalPtr direction_function = NULL;
  arma::mat root_scale; // (empty: 1)
  // (E) the exact optimisers
  bool line_search = false;
  size_t lbfgs_memory = 10;
  std::string key; // its state in a particle's move state

  const char* name() const;
  double rate_at(double k) const;
  bool zeroth_order_jacobian() const { return false; } // (TE) the objective, without log|dx/dz|
  bool blocking() const { return (this->block_step > 0.0) || !std::isnan(this->block_objective); }
  bool searching() const { return this->line_search || (this->method == Method::lbfgs); }
  // (E) log f(x(z)) at a point (without log|dx/dz|; -inf where undefined)
  double objective_at(const Particle &particle, const Parameters &current, const arma::colvec &point) const;
  // (E) a line search needs exact values: refuses a factor whose value is an estimate
  // the gradient of log f(x(z)) on the step's scale, without log|dx/dz|, at
  // the particle (from the move's gradient source: the gradient estimator, a
  // minibatch, or spsa with c_k)
  arma::colvec objective_gradient(RandomNumberGenerator &rng, const Particle &particle, double k) const;
  // the same at another point z
  arma::colvec objective_gradient_at(RandomNumberGenerator &rng, const Particle &particle,
                                     const Parameters &current, const arma::colvec &point, double k) const;
  // -grad^2 l at the particle, exactly (hessian = model)
  arma::mat exact_curvature(const Particle &particle, const Parameters &current) const;
};

}

#endif
