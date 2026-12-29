#include "discrete_bouncy_mcmc.h"
#include "hooks.h"
#include "move_state.h"
#include "distributions.h"
#include "zero_target.h"

namespace ilike
{

DiscreteBouncyMCMC::DiscreteBouncyMCMC()
:MetropolisHastingsMCMC(), key(new_move_state_key("bouncy_momentum"))
{
}

DiscreteBouncyMCMC::DiscreteBouncyMCMC(size_t number_of_iterations_in, DiscreteBouncyProposalKernel* proposal_in)
:MetropolisHastingsMCMC(number_of_iterations_in, proposal_in), key(new_move_state_key("bouncy_momentum"))
{
}

DiscreteBouncyMCMC::DiscreteBouncyMCMC(MCMCTermination* termination_in, DiscreteBouncyProposalKernel* proposal_in)
:MetropolisHastingsMCMC(termination_in, proposal_in), key(new_move_state_key("bouncy_momentum"))
{
}

DiscreteBouncyMCMC::~DiscreteBouncyMCMC()
{
}

DiscreteBouncyMCMC::DiscreteBouncyMCMC(const DiscreteBouncyMCMC &another)
:MetropolisHastingsMCMC(another)
{
  this->make_copy(another);
}

void DiscreteBouncyMCMC::operator=(const DiscreteBouncyMCMC &another)
{
  if (this == &another)
    return;
  MetropolisHastingsMCMC::operator=(another);
  this->make_copy(another);
}

Kernel* DiscreteBouncyMCMC::duplicate() const
{
  return new DiscreteBouncyMCMC(*this);
}

MCMC* DiscreteBouncyMCMC::mcmc_duplicate() const
{
  return new DiscreteBouncyMCMC(*this);
}

MetropolisHastingsMCMC* DiscreteBouncyMCMC::metropolis_hastings_mcmc_duplicate() const
{
  return new DiscreteBouncyMCMC(*this);
}

void DiscreteBouncyMCMC::make_copy(const DiscreteBouncyMCMC &another)
{
  this->key = another.key;
}

// log min(1, exp(b - a)), with a point of zero target never left for
// (b = -inf) and always left from (a = -inf)
static double log_alpha(double log_pi_a, double log_pi_b)
{
  if (log_pi_b == -arma::datum::inf)
    return -arma::datum::inf;
  if (log_pi_a == -arma::datum::inf)
    return 0.0;
  const double r = log_pi_b - log_pi_a;
  return std::isnan(r) ? -arma::datum::inf : std::min(0.0, r);
}

// log(1 - exp(l)), l <= 0
static double log1m_exp(double l)
{
  if (l == -arma::datum::inf)
    return 0.0;
  if (l > -0.693147)
    return std::log(-std::expm1(l));
  return std::log1p(-std::exp(l));
}

Particle DiscreteBouncyMCMC::move(RandomNumberGenerator &rng,
                                  const Particle &particle) const
{
  const Index* index = this->index.get();
  const Index* new_outputs = this->get_new_outputs_index(index);
  const DiscreteBouncyProposalKernel* kernel = dynamic_cast<const DiscreteBouncyProposalKernel*>(this->proposal.get());
  if (kernel == NULL)
    ilike::stop("ilike::bouncy: the move's kernel is missing.");
  const std::string &variable = kernel->get_variable();
  const Parameters &current = particle.parameters;
  const arma::colvec x = current.get_colvec(variable);
  const arma::uword n = x.n_elem;
  kernel->check_size(n);
  const double eps = kernel->step_size();
  const double rho = kernel->get_persistence();
  // (C1769) the entries beyond a model indicator
  const arma::uvec inactive_entries = kernel->trajectory_inactive(particle);
  const arma::uvec* inactive = (inactive_entries.n_elem > 0) ? &inactive_entries : NULL;
  auto active_gradient = [&](arma::colvec g) -> arma::colvec {
    if (inactive != NULL)
      g.elem(inactive_entries).zeros();
    return g; };

  // the momentum kept from the last iteration, or a fresh one
  arma::colvec p;
  const bool found = find_move_state(particle, this->key, n, p);
  if (!found)
    p = kernel->draw_momentum(rng, n, inactive);
  // 1. refresh (keeps N(0, C^-1))
  if (rho < 1.0)
    p = rho*p + std::sqrt(1.0 - rho*rho)*kernel->draw_momentum(rng, n, inactive);

  const double log_pi_x = nan_as_zero_target(particle.get_cached_likelihoods(index)); // (C572) NaN is zero density

  // 2. y1 = x + e C p
  const arma::colvec y1 = x + eps*kernel->velocity(p, inactive);
  std::shared_ptr<Particle> point1;
  const double log_pi_y1 = nan_as_zero_target(kernel->log_density_at(particle, current, y1, index, new_outputs, point1));
  const double log_a1 = log_alpha(log_pi_x, log_pi_y1);
  if ((point1 != NULL) && (std::log(runif(rng)) < log_a1))
  {
    Particle accepted = *point1;
    accepted.set_acceptance(kernel, true);
    keep_move_state(accepted, this->key, p);
    this->refresh_cut_factors(accepted);
    this->check_carried_over_factors(accepted, index);
    return accepted;
  }

  // 3. the bounce at y1 (none where the target or its gradient is not
  // finite there: the reverse path passes y1 too, so the rule is symmetric)
  Particle rejected = particle;
  keep_move_state(rejected, this->key, arma::colvec(-p));
  if (kernel->bounce == DiscreteBouncyProposalKernel::Bounce::inner)
  {
    // (C526) the reflection of p at x itself: the state (x, w) if the
    // reverse path, from (x, -w), would have rejected x - e C w
    if ((log_pi_x == -arma::datum::inf) || (log_a1 == 0.0))
      return rejected;
    const arma::colvec gx = active_gradient(kernel->gradient_at(particle, current, x));
    if (!gx.is_finite())
      return rejected;
    arma::colvec w = p;
    const arma::colvec cgx = kernel->velocity(gx, inactive);
    const double gcgx = arma::dot(gx, cgx);
    if (gcgx > 0.0)
      w = w - (2.0*arma::dot(cgx, w)/gcgx)*gx;
    const arma::colvec back = x - eps*kernel->velocity(w, inactive);
    std::shared_ptr<Particle> point_back;
    const double log_pi_back = nan_as_zero_target(kernel->log_density_at(particle, current, back, index, new_outputs, point_back));
    const double log_u = std::log(runif(rng));
    const double log_rejected_reverse = log1m_exp(log_alpha(log_pi_x, log_pi_back));
    if (log_rejected_reverse == -arma::datum::inf)
      return rejected;
    const double log_ratio = log_rejected_reverse - log1m_exp(log_a1);
    if (std::isnan(log_ratio) || !(log_u < log_ratio))
      return rejected;
    Particle bounced = particle;
    keep_move_state(bounced, this->key, w);
    return bounced;
  }
  if ((log_pi_y1 == -arma::datum::inf) || !y1.is_finite())
    return rejected;
  const arma::colvec g = active_gradient(kernel->gradient_at(particle, current, y1));
  if (!g.is_finite())
    return rejected;
  // (C526) outer reflects p, normal (C520) -p
  arma::colvec w = (kernel->bounce == DiscreteBouncyProposalKernel::Bounce::outer) ? arma::colvec(p) : arma::colvec(-p);
  const arma::colvec cg = kernel->velocity(g, inactive);
  const double gcg = arma::dot(g, cg);
  if (gcg > 0.0)
    w = w - (2.0*arma::dot(cg, w)/gcg)*g;
  const arma::colvec y2 = y1 + eps*kernel->velocity(w, inactive);
  std::shared_ptr<Particle> point2;
  const double log_pi_y2 = nan_as_zero_target(kernel->log_density_at(particle, current, y2, index, new_outputs, point2));
  const double log_u = std::log(runif(rng));
  if ((point2 == NULL) || (log_pi_y2 == -arma::datum::inf))
    return rejected;
  double log_ratio;
  if (log_pi_x == -arma::datum::inf)
    log_ratio = arma::datum::inf;
  else
  {
    const double log_rejected_reverse = log1m_exp(log_alpha(log_pi_y2, log_pi_y1));
    if (log_rejected_reverse == -arma::datum::inf)
      return rejected; // (the reverse path would have accepted y1)
    log_ratio = log_pi_y2 - log_pi_x + log_rejected_reverse - log1m_exp(log_a1);
    if (std::isnan(log_ratio))
      return rejected;
  }
  if (log_u < log_ratio)
  {
    Particle accepted = *point2;
    accepted.set_acceptance(kernel, true);
    keep_move_state(accepted, this->key, w);
    this->refresh_cut_factors(accepted);
    this->check_carried_over_factors(accepted, index);
    return accepted;
  }
  // 4. (x, -p)
  return rejected;
}

void DiscreteBouncyMCMC::move_in_place(RandomNumberGenerator &rng, Particle &particle) const
{
  particle = this->move(rng, particle);
}

void DiscreteBouncyMCMC::move_in_place(RandomNumberGenerator &rng, Particle &particle, Particle &scratch) const
{
  particle = this->move(rng, particle);
}

void DiscreteBouncyMCMC::adaptive_move_in_place(RandomNumberGenerator &rng, Particle &particle, Particle &scratch)
{
  particle = this->move(rng, particle);
}

Particle DiscreteBouncyMCMC::subsample_move(RandomNumberGenerator &rng, const Particle &particle) const
{
  ilike::stop("ilike::bouncy with subsampling is not available.");
}

}
