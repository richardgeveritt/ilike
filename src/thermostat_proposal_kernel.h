#ifndef THERMOSTATPROPOSALKERNEL_H
#define THERMOSTATPROPOSALKERNEL_H

#include <RcppArmadillo.h>
using namespace Rcpp;

#include <string>
#include "langevin_proposal_kernel.h"

namespace ilike
{

// (C531, dev/algorithms/mcmc-kernels.md Q4) Leimkuhler & Shang's adaptive
// Langevin thermostat (Ad-Langevin; SGNHT, Ding et al., when sigma = 0), as a
// proposal of an unadjusted move:
//   move m = unadjusted(adaptive_langevin(x, step = h, sigma = s_A, mu = 10,
//                                         integrator = badodab | pad, mass = C,
//                                         gradient_noise = s))
// It is Langevin dynamics on (q, p) whose friction xi is itself a variable,
//   dq = M^-1 p dt,  dp = F(q) dt - xi p dt + s_A M^{1/2} dW,
//   dxi = mu^-1 (p' M^-1 p - d) dt  (kT = 1),
// with F a (possibly noisy) gradient of log pi and M = C^-1. xi settles where
// it dissipates the gradient's noise, at (s_A^2 + its variance times h)/2, so
// q is distributed as pi in the limit of small steps without knowing the noise
// (their (2.11)). Unadjusted: biased by O(h^2) with badodab, O(h) with pad.
// One step per iteration, with (p, xi) kept in the particle's move state.
// The gradient is the kernel's, through its gradient estimator at the current
// point (as langevin's): where a noisy estimate will come from (stage T2).
//   badodab (their SGNHT-S, B/2 A/2 D/2 O D/2 A/2 B/2 per step): over
//     iterations the last half-kick of one step and the first of the next
//     make one full kick with the gradient at the current point, so an
//     iteration is B (h; h/2 on the first) A/2 D/2 O D/2 A/2, the same chain in
//     q, with the momentum kept before the pending half-kick;
//     B: p <- p + c F(q);  A: q <- q + (h/2) M^-1 p;
//     D: xi <- xi + (h/2) mu^-1 (p' M^-1 p - d);
//     O: p <- e^{-xi h} p + s_A sqrt((1 - e^{-2 xi h})/(2 xi)) M^{1/2} R
//        (s_A sqrt(h) M^{1/2} R when xi h = 0).
//   pad (their SGNHT-N): p <- p + h F(q) - h xi p + sqrt(h) s_A M^{1/2} R,
//     q <- q + h M^-1 p, xi <- xi + h mu^-1 (p' M^-1 p - d).
class ThermostatProposalKernel : public LangevinProposalKernel
{
public:
  std::string kernel_name() const { return "thermostat"; } // (C2990) in messages

  // (C1768) on a whole variable in loops to a model indicator: the dynamics on
  // the active entries alone, with the active block of the inverse mass (the
  // momentum, the force and the noise 0 at the entries beyond the indicator,
  // which never move, and d their number in the friction's equation; by exact
  // class)
  bool set_active_indicator(const std::string &variable, const std::string &indicator, size_t dimension);

  enum class Integrator { badodab, pad };
  ThermostatProposalKernel(const std::string &variable_in, const arma::mat &mass_in, double step_in,
                           double sigma_in, double mu_in, Integrator integrator_in, double gradient_noise_in,
                           GradientEstimator* gradient_estimator_in);
  ThermostatProposalKernel(const ThermostatProposalKernel &another);
  Kernel* duplicate() const;
  ProposalKernel* proposal_kernel_duplicate() const;

  Particle move(RandomNumberGenerator &rng,
                const Particle &particle,
                const Index* new_outputs_index) const;

  // per iteration: xi, and the kinetic temperature p' M^-1 p / d (of the
  // momentum kept, before its pending half-kick)
  void diagnostic_names(std::vector<std::string> &names) const;
  void fill_diagnostics(const Particle &moved, double* row) const;

  // (C588, SH in dev/algorithms/mcmc-kernels.md) SGHMC (Chen, Fox & Guestrin
  // 2014): the friction held at C (no D steps) and the added noise's scale
  // sqrt(2 (C - B)), B the estimated gradient noise (B = h Var(F)/2): BAOAB
  // with integrator badodab, their Euler scheme with pad
  void set_fixed_friction(double friction_in, double noise_in);
  // (C589) noise = estimate: B estimated as the run goes, from two
  // independent half-minibatches at each step (their mean is the gradient
  // used; a quarter of their squared difference estimates its variance),
  // B = (h/2) mean_i C_ii Var(F_i) averaged over the iterations so far
  void set_estimate_noise(bool estimate_in) { this->estimate_noise = estimate_in; }

protected:
  std::string variable;
  double step = 0.1;
  double sigma = 1.0;
  double mu = 10.0;
  Integrator integrator = Integrator::badodab;
  double gradient_noise = 0.0; // s: s M^{1/2} R added to the gradient (Leimkuhler & Shang's tests)
  bool fixed_friction = false; // (C588) SGHMC: xi held at friction
  bool estimate_noise = false; // (C589)
  double friction = 0.0;
  std::string name = "adaptive_langevin";
  std::string key;             // its (p, xi) in a particle's move state

  arma::mat inverse_mass(arma::uword n) const;  // C, n x n
  arma::colvec draw_momentum(RandomNumberGenerator &rng, arma::uword n, const arma::uvec* inactive = NULL) const; // N(0, C^-1)
};

}

#endif
