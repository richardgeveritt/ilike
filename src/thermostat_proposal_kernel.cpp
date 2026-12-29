#include <cmath>
#include "hooks.h"
#include "thermostat_proposal_kernel.h"
#include "gradient_estimator.h"
#include "gradient_estimator_output.h"
#include "move_state.h"
#include "distributions.h"

namespace ilike
{

ThermostatProposalKernel::ThermostatProposalKernel(const std::string &variable_in, const arma::mat &mass_in, double step_in,
                                                   double sigma_in, double mu_in, Integrator integrator_in, double gradient_noise_in,
                                                   GradientEstimator* gradient_estimator_in)
:LangevinProposalKernel(variable_in, mass_in, gradient_estimator_in),
 variable(variable_in), step(step_in), sigma(sigma_in), mu(mu_in), integrator(integrator_in),
 gradient_noise(gradient_noise_in), key(new_move_state_key("thermostat"))
{
}

ThermostatProposalKernel::ThermostatProposalKernel(const ThermostatProposalKernel &another)
:LangevinProposalKernel(another),
 variable(another.variable), step(another.step), sigma(another.sigma), mu(another.mu), integrator(another.integrator),
 gradient_noise(another.gradient_noise), fixed_friction(another.fixed_friction), estimate_noise(another.estimate_noise),
 friction(another.friction), name(another.name), key(another.key)
{
}

void ThermostatProposalKernel::set_fixed_friction(double friction_in, double noise_in)
{
  if (!(friction_in > 0.0))
    ilike::stop("ilike::sghmc: friction must be positive.");
  if (!(noise_in >= 0.0) || !(noise_in < friction_in))
    ilike::stop("ilike::sghmc: noise (B, the estimated gradient noise) must be at least 0 and below the friction C, so that the added "
               "noise 2 (C - B) is positive.");
  this->fixed_friction = true;
  this->friction = friction_in;
  this->sigma = std::sqrt(2.0*(friction_in - noise_in));
  this->name = "sghmc";
}

Kernel* ThermostatProposalKernel::duplicate() const
{
  return new ThermostatProposalKernel(*this);
}

ProposalKernel* ThermostatProposalKernel::proposal_kernel_duplicate() const
{
  return new ThermostatProposalKernel(*this);
}

arma::mat ThermostatProposalKernel::inverse_mass(arma::uword n) const
{
  const arma::mat &C = this->proposal_info.begin()->second.get_covariance();
  if (C.n_rows == 1)
    return C(0, 0)*arma::eye(n, n);
  check_proposal_size(this->variable, n, C.n_rows, "mass (covariance)");
  return C;
}

arma::colvec ThermostatProposalKernel::draw_momentum(RandomNumberGenerator &rng, arma::uword n, const arma::uvec* inactive) const
{
  const GaussianProposalInfo &info = this->proposal_info.begin()->second;
  arma::colvec z = arma::vectorise(rnorm(rng, std::pair<size_t, size_t>(n, 1)));
  if (info.get_covariance().n_rows == 1)
  {
    arma::colvec r = z/std::sqrt(info.get_covariance()(0, 0));
    if (inactive != NULL)
      r.elem(*inactive).zeros(); // (C1768)
    return r;
  }
  // C = L L': L^-T z ~ N(0, C^-1)
  if (inactive == NULL)
    return arma::solve(arma::trimatu(info.get_chol_lower().t()), z);
  // (C1768) N(0, C_aa^-1) on the active entries, from their normals
  const arma::uvec active = active_complement(n, *inactive);
  arma::colvec r(n, arma::fill::zeros);
  if (active.n_elem == 0)
    return r;
  const arma::mat lower = arma::chol(arma::mat(info.get_covariance().submat(active, active)), "lower");
  r.elem(active) = arma::solve(arma::trimatu(lower.t()), arma::colvec(z.elem(active)));
  return r;
}

bool ThermostatProposalKernel::set_active_indicator(const std::string &variable, const std::string &indicator, size_t dimension)
{
  if ((typeid(*this) != typeid(ThermostatProposalKernel)) || (variable != this->variable))
    return false;
  this->enable_active_indicator(variable, indicator, dimension);
  return true;
}

Particle ThermostatProposalKernel::move(RandomNumberGenerator &rng,
                                        const Particle &particle,
                                        const Index* new_outputs_index) const
{
  const Parameters &current = particle.get_transformed_parameters(this);
  arma::colvec q = current.get_colvec(this->variable);
  const arma::uword n = q.n_elem;
  arma::mat C = this->inverse_mass(n);
  // (C1980) the mass's fingerprint, kept with the momentum: two sums of C
  // before the entries beyond a model indicator are zeroed (an unchanged
  // mass gives the same numbers exactly)
  const arma::colvec mass_stamp = {arma::accu(C), arma::accu(C.diag())};
  const double h = this->step;
  double d = double(n);
  // (C1768) the entries beyond a model indicator: C's rows and columns 0
  // there (no velocity), momentum, force and noise 0, d the active count
  const arma::uvec inactive_entries = this->inactive_entries(particle, this->variable, n);
  const arma::uvec* inactive = (inactive_entries.n_elem > 0) ? &inactive_entries : NULL;
  if (inactive != NULL)
  {
    C.rows(inactive_entries).zeros();
    C.cols(inactive_entries).zeros();
    d = double(n - inactive_entries.n_elem);
  }

  // (p, xi) kept from the last iteration; else p ~ N(0, M), xi at the value
  // it settles at with an exact gradient, sigma^2/2
  arma::colvec p, xi_kept, stamp_kept;
  bool fresh = !find_move_state(particle, this->key + "_p", n, p);
  // (C1980) momentum kept from a different mass (smc_adapt's new one at each
  // SMC step, or a preconditioner set at the end of a warm-up) is drawn
  // afresh from the current mass, as when a chain starts; the friction is kept
  if (!fresh && find_move_state(particle, this->key + "_mass", 2, stamp_kept) &&
      ((stamp_kept(0) != mass_stamp(0)) || (stamp_kept(1) != mass_stamp(1))))
    fresh = true;
  if (fresh)
    p = this->draw_momentum(rng, n, inactive);
  double xi = find_move_state(particle, this->key + "_xi", 1, xi_kept) ? xi_kept(0) : 0.5*this->sigma*this->sigma;
  if (this->fixed_friction)
    xi = this->friction; // (C588) SGHMC

  // F(q): the gradient of log pi at the current point, from the kernel's
  // gradient estimator (as langevin's), with the added noise if asked
  // (C532: with subsample = m, a minibatch estimate)
  arma::colvec F;
  double sigma_now = this->sigma;
  arma::colvec noise_state;
  if (this->estimate_noise)
  {
    // (C589) two independent halves: each with half the minibatch (or the
    // exact gradient), and each with sqrt(2) times the artificial noise, so
    // that their mean has the usual noise and their difference measures it
    auto half = [&]() {
      arma::colvec g;
      if (this->subsampled.active() && (this->subsampled.subsample >= 2) && !this->spsa.active())
      {
        SubsampledGradient smaller = this->subsampled;
        smaller.subsample = this->subsampled.subsample/2;
        if (this->get_transform() != NULL) // (TE) each half mapped to the transformed scale
          g = smaller.at_transformed(rng, particle.factor_variables.get(), this->index.get(), this->variable, this->get_transform(),
                                     particle.parameters, particle.get_transformed_parameters(this), "ilike::sghmc");
        else
          g = smaller.at(rng, particle.factor_variables.get(), this->index.get(), this->variable, particle.parameters);
      }
      else
        g = this->gradient_for(rng, particle, this->variable);
      if (this->gradient_noise > 0.0)
        g = g + (std::sqrt(2.0)*this->gradient_noise)*this->draw_momentum(rng, n, inactive);
      return g;
    };
    // (Z6) a zeroth-order gradient from b >= 2 random directions: the
    // directions' estimates are independent given the point, so the
    // variance of their mean is their sample variance over b, from the one
    // estimate (not two). The coordinates are not random: two estimates.
    arma::colvec variance;
    if (this->spsa.active() && (this->gradient_noise == 0.0) &&
        (this->spsa.directions != SimultaneousPerturbation::Directions::coordinates) &&
        (perturbation_count(this->spsa, n) >= 2))
    {
      arma::mat per_direction;
      F = this->spsa_gradient(rng, particle, this->variable, this->spsa.c, &per_direction);
      if (F.n_elem != n)
        ilike::stop("ilike::" + this->name + ": the gradient does not match the size of " + this->variable + ".");
      variance = arma::var(per_direction, 0, 1)/double(per_direction.n_cols);
    }
    else
    {
      const arma::colvec Fa = half(), Fb = half();
      if ((Fa.n_elem != n) || (Fb.n_elem != n))
        ilike::stop("ilike::" + this->name + ": the gradient does not match the size of " + this->variable + ".");
      F = 0.5*(Fa + Fb);
      variance = 0.25*arma::square(Fa - Fb);
    }
    const double b_draw = 0.5*h*arma::accu(C.diag() % variance)/d; // ((C1768) over the active entries: their mean)
    // the running mean (sum and count kept in the move state)
    if (!find_move_state(particle, this->key + "_b", 2, noise_state))
      noise_state = arma::zeros(2);
    noise_state(0) += b_draw;
    noise_state(1) += 1.0;
    const double b = noise_state(0)/noise_state(1);
    sigma_now = std::sqrt(2.0*std::max(this->friction - b, 0.0));
  }
  else
  {
    F = this->gradient_for(rng, particle, this->variable);
    if (F.n_elem != n)
      ilike::stop("ilike::" + this->name + ": the gradient does not match the size of " + this->variable + ".");
    if (this->gradient_noise > 0.0)
      F = F + this->gradient_noise*this->draw_momentum(rng, n, inactive);
  }
  if (!F.is_finite())
    ilike::stop("ilike::" + this->name + ": the gradient of the target is not finite (try a smaller step).");
  if (inactive != NULL)
  {
    F.elem(inactive_entries).zeros(); // (C1768)
    p.elem(inactive_entries).zeros();
  }
  const arma::colvec F_start = F; // (C534: recorded with zero_variance = true)
  auto kinetic2 = [&]() -> double { return arma::dot(p, C*p); }; // p' M^-1 p

  if (this->integrator == Integrator::badodab)
  {
    p = p + (fresh ? 0.5*h : h)*F;                       // B (the pending half and this step's first)
    q = q + (0.5*h)*(C*p);                               // A
    if (!this->fixed_friction)
      xi = xi + (0.5*h/this->mu)*(kinetic2() - d);       // D
    const double decay = std::exp(-xi*h);
    const double spread = (std::fabs(xi*h) > 1e-12) ? std::sqrt((1.0 - std::exp(-2.0*xi*h))/(2.0*xi)) : std::sqrt(h);
    p = decay*p + (sigma_now*spread)*this->draw_momentum(rng, n, inactive);   // O
    if (!this->fixed_friction)
      xi = xi + (0.5*h/this->mu)*(kinetic2() - d);       // D
    q = q + (0.5*h)*(C*p);                               // A
  }
  else
  {
    p = p + h*F - (h*xi)*p + (std::sqrt(h)*sigma_now)*this->draw_momentum(rng, n, inactive);
    q = q + h*(C*p);
    if (!this->fixed_friction)
      xi = xi + (h/this->mu)*(kinetic2() - d);
  }
  if (!q.is_finite() || !p.is_finite() || !std::isfinite(xi))
    ilike::stop("ilike::" + this->name + ": the path left the finite numbers (try a smaller step).");

  Parameters moved;
  moved.set_stacked(this->variable, q, current);
  Particle next = this->proposed_from(particle, moved, new_outputs_index);
  // (C534) zero_variance = true: the start point and the gradient used there
  if (this->record_gradient)
    this->keep_gradient(next, particle, this->variable, current.get_colvec(this->variable), F_start);
  keep_move_state(next, this->key + "_p", p);
  keep_move_state(next, this->key + "_mass", mass_stamp); // (C1980)
  keep_move_state(next, this->key + "_xi", arma::mat(1, 1, arma::fill::value(xi)));
  if (this->estimate_noise)
    keep_move_state(next, this->key + "_b", noise_state);
  return next;
}

void ThermostatProposalKernel::diagnostic_names(std::vector<std::string> &names) const
{
  names = {"xi", "temperature"};
  if (this->estimate_noise)
    names.push_back("noise"); // (C589) the running estimate of B
}

void ThermostatProposalKernel::fill_diagnostics(const Particle &moved, double* row) const
{
  row[0] = arma::datum::nan;
  row[1] = arma::datum::nan;
  if (moved.move_state == NULL)
    return;
  const std::vector<std::string> names = moved.move_state->get_vector_variables();
  if (std::find(names.begin(), names.end(), this->key + "_xi") != names.end())
    row[0] = (*moved.move_state)[this->key + "_xi"](0, 0);
  if (std::find(names.begin(), names.end(), this->key + "_p") != names.end())
  {
    const arma::colvec p = arma::vectorise((*moved.move_state)[this->key + "_p"]);
    // ((C1768) over the active entries: p is 0 at the others)
    const double active_count = double(p.n_elem - this->inactive_entries(moved, this->variable, p.n_elem).n_elem);
    arma::mat C = this->inverse_mass(p.n_elem);
    const arma::uvec inactive = this->inactive_entries(moved, this->variable, p.n_elem);
    if (inactive.n_elem > 0)
    {
      C.rows(inactive).zeros();
      C.cols(inactive).zeros();
    }
    row[1] = (active_count > 0.0) ? arma::dot(p, C*p)/active_count : arma::datum::nan;
  }
  if (this->estimate_noise)
  {
    row[2] = arma::datum::nan;
    if (std::find(names.begin(), names.end(), this->key + "_b") != names.end())
    {
      const arma::colvec b = arma::vectorise((*moved.move_state)[this->key + "_b"]);
      row[2] = b(0)/b(1);
    }
  }
}

}
