#ifndef DISCRETEBOUNCYMCMC_H
#define DISCRETEBOUNCYMCMC_H

#include <RcppArmadillo.h>
using namespace Rcpp;

#include <string>
#include "metropolis_hastings_mcmc.h"
#include "hmc_proposal_kernel.h"

namespace ilike
{

// The settings of move m = bouncy(x, step = e, mass = C, persistence = rho)
// (C520, dev/algorithms/pdmp.md W1-7): hmc's kernel (its variable, step,
// inverse mass C and its density and gradient at a point) with rho. The move
// is a DiscreteBouncyMCMC.
class DiscreteBouncyProposalKernel : public HMCProposalKernel
{
public:
  std::string kernel_name() const { return "bouncy"; } // (C2990) in messages
  DiscreteBouncyProposalKernel(const std::string &variable_in, const arma::mat &mass_in, double step_in, double persistence_in)
  :HMCProposalKernel(variable_in, mass_in, step_in, 1), persistence(persistence_in) {}
  DiscreteBouncyProposalKernel(const DiscreteBouncyProposalKernel &another) = default;
  Kernel* duplicate() const { return new DiscreteBouncyProposalKernel(*this); }
  ProposalKernel* proposal_kernel_duplicate() const { return new DiscreteBouncyProposalKernel(*this); }
  double get_persistence() const { return this->persistence; }
  // (C1769) on a variable in loops to a model indicator: momentum, velocity
  // and gradient 0 at the entries beyond it, so they stay where they are and
  // the reflections are in the active block, with its block of C
  bool set_active_indicator(const std::string &variable_in, const std::string &indicator, size_t dimension)
  {
    if ((typeid(*this) != typeid(DiscreteBouncyProposalKernel)) || (variable_in != this->get_variable()))
      return false;
    this->enable_active_indicator(variable_in, indicator, dimension);
    return true;
  }
  // (C526) the second stage: normal (C520: 2012.14881's "Bouncy I" as
  // written, the reflection of -p at y1), outer (Sherlock & Thiery 2017:
  // the reflection of p at y1) or inner (Vanetti et al. 2017, "Bouncy II":
  // the reflection of p at x, no move)
  enum class Bounce { normal, outer, inner };
  Bounce bounce = Bounce::outer; // (C527: the default; normal before 0.0.3.64)
  const std::string &get_variable() const { return this->variable; }
protected:
  double persistence = 0.9;
};

// The discrete-time bouncy particle sampler (Sherlock & Thiery 2017; in
// Andrieu, Lee, Power & Wang, arXiv 2012.14881 section 6.4, "Bouncy I"), a
// delayed-rejection move on (x, p) with p ~ N(0, C^-1) kept between
// iterations in the particle's move_state. With v(p) = C p, one iteration:
//   1. refresh: p <- rho p + sqrt(1 - rho^2) xi, xi ~ N(0, C^-1);
//   2. y1 = x + e v(p), accepted with a1(x) = min(1, pi(y1)/pi(x)): (y1, p);
//   3. otherwise bounce (C526: bounce = …), with R_y(u) = u - 2 (g'Cu / g'Cg) g
//      the reflection in the gradient g of log pi at y:
//      normal (C520): w = R_y1(-p), y2 = y1 + e v(w), accepted with
//        min(1, pi(y2) (1 - a1(y2)) / (pi(x) (1 - a1(x)))),
//      a1(y2) = min(1, pi(y1)/pi(y2)) the first stage of the reverse path
//      (which passes y1 too): (y2, w). Its y2 - x is 2 e times p's component
//      along the gradient.
//      outer (Sherlock & Thiery; Vanetti et al.'s outer reflections):
//      w = R_y1(p), with the same y2, ratio and state; y2 - x is along the
//      contour (2 e times p's component across the gradient).
//      inner (Vanetti et al.'s inner reflections, "Bouncy II"): w = R_x(p),
//      no move, accepted with min(1, (1 - a1(x, -w)) / (1 - a1(x, p))),
//      a1(x, u) = min(1, pi(x + e v(u))/pi(x)): the state (x, w);
//   4. otherwise (x, -p).
// Each second stage is an involution followed by the flip, so each is exact
// (checked by simulation against exact moments, all three, C526).
// Stages 2 and 3 are delayed rejection with the involutions (x, p) ->
// (x + e v(p), -p) and its composition with the reflection, followed by the
// flip p -> -p; the flip, the reflection and the refreshment keep N(0, C^-1),
// so the move leaves pi(x) N(p; 0, C^-1) invariant. The paper's shortcut
// r1 o phi2 = r1 (dropping the (1 - a1) terms) does not hold in general, so
// the full delayed-rejection ratio is used. No bound and no rate: exact.
class DiscreteBouncyMCMC : public MetropolisHastingsMCMC
{
public:

  // (mcmc-kernels.md BA-1) Metropolis only
  bool takes_acceptance_rule(const AcceptanceTest &test, std::string &why) const
  {
    why = "the bouncy move's lifted accept step (a rejection reverses the direction) is built on the Metropolis rule";
    return false;
  }
  DiscreteBouncyMCMC();
  DiscreteBouncyMCMC(size_t number_of_iterations_in, DiscreteBouncyProposalKernel* proposal_in);
  DiscreteBouncyMCMC(MCMCTermination* termination_in, DiscreteBouncyProposalKernel* proposal_in);
  virtual ~DiscreteBouncyMCMC();
  DiscreteBouncyMCMC(const DiscreteBouncyMCMC &another);
  void operator=(const DiscreteBouncyMCMC &another);
  Kernel* duplicate() const;
  MCMC* mcmc_duplicate() const;
  MetropolisHastingsMCMC* metropolis_hastings_mcmc_duplicate() const;

  Particle move(RandomNumberGenerator &rng, const Particle &particle) const;
  void move_in_place(RandomNumberGenerator &rng, Particle &particle) const;
  void move_in_place(RandomNumberGenerator &rng, Particle &particle, Particle &scratch) const;
  void adaptive_move_in_place(RandomNumberGenerator &rng, Particle &particle, Particle &scratch);
  Particle subsample_move(RandomNumberGenerator &rng, const Particle &particle) const;
  void diagnostic_names(std::vector<std::string> &names) const {}

protected:
  void make_copy(const DiscreteBouncyMCMC &another);
  // the name of this move's momentum in a particle's move_state: one per
  // move made (its copies share it), so two moves never read each other's
  std::string key;
};

}

#endif
