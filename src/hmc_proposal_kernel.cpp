#include <algorithm>
#include "hooks.h"
#include "coupled_draws.h"
#include "hmc_proposal_kernel.h"
#include "mcmc_adaptor.h"
#include "factor_variables.h"
#include "index.h"
#include "transform.h"
#include "zeroth_order.h"
#include <typeinfo>

namespace ilike
{

HMCProposalKernel::HMCProposalKernel()
:ProposalKernel(), steps(1)
{
}

HMCProposalKernel::~HMCProposalKernel()
{
}

HMCProposalKernel::HMCProposalKernel(const std::string &variable_in,
                                     const arma::mat &covariance_in,
                                     double step_in,
                                     size_t steps_in)
:ProposalKernel(), variable(variable_in), info(covariance_in, step_in*step_in), steps(steps_in)
{
  if (!(step_in > 0.0))
    ilike::stop("ilike::hmc: the step size is positive.");
  if (steps_in < 1)
    ilike::stop("ilike::hmc: at least one leapfrog step.");
}

HMCProposalKernel::HMCProposalKernel(const HMCProposalKernel &another)
:ProposalKernel(another)
{
  this->make_copy(another);
}

void HMCProposalKernel::operator=(const HMCProposalKernel &another)
{
  if (this == &another)
    return;
  ProposalKernel::operator=(another);
  this->make_copy(another);
}

Kernel* HMCProposalKernel::duplicate() const
{
  return new HMCProposalKernel(*this);
}

ProposalKernel* HMCProposalKernel::proposal_kernel_duplicate() const
{
  return new HMCProposalKernel(*this);
}

void HMCProposalKernel::make_copy(const HMCProposalKernel &another)
{
  this->variable = another.variable;
  this->info = another.info;
  this->steps = another.steps;
  this->max_depth = another.max_depth;
  this->tree = another.tree;
  this->stan_variant = another.stan_variant;
  this->jitter = another.jitter;
  this->bounce = another.bounce;
  this->hessian_metric = another.hessian_metric;
  this->metric_epsilon = another.metric_epsilon;
  this->hierarchical = another.hierarchical;
  this->hierarchical_metric = another.hierarchical_metric;
  this->chances = another.chances;
  this->multinomial = another.multinomial;
  this->spsa = another.spsa;
  if (another.index != NULL)
    this->index.reset(another.index->duplicate());
  else
    this->index.reset();
}

arma::colvec HMCProposalKernel::gradient_at(const Particle &particle, const Parameters &base, const arma::colvec &x) const
{
  if (particle.factor_variables == NULL)
    return arma::zeros<arma::colvec>(x.n_elem);
  if (this->index == NULL)
    ilike::stop("ilike::hmc: the move's factors are not known.");
  if (this->spsa.active())
  {
    // (Z3) the zeroth-order estimate at x with this trajectory's directions
    if (!has_zeroth_order_directions(this, this->variable))
      ilike::stop("ilike::hmc: a zeroth-order gradient is available along hmc's own trajectories only.");
    const ZerothOrderDirections &kept = zeroth_order_directions(this, this->variable);
    // (TE) the factors alone (log_density_at would add log|dx/dz|, which is
    // then added once, exactly, by zeroth_order_gradient)
    // A point of the trajectory where the density vanishes (a long leapfrog
    // step: in one dimension a Gaussian direction's estimate is g u^2, with a
    // heavy tail) gives a gradient that is not finite, so the trajectory
    // ends and is rejected, as with an exact gradient there; the field is
    // still a fixed function of x for this trajectory's directions
    auto objective = [&](const arma::colvec &point, const Index* factors) {
      if (!point.is_finite())
        return arma::datum::nan;
      Parameters moved;
      moved.set_stacked(this->variable, point, base);
      const double value = this->proposed_from(particle, moved, factors).evaluate_likelihoods(factors);
      return std::isfinite(value) ? value : arma::datum::nan; };
    // the point x on the kernel's scale, and on the model's
    Parameters block;
    block.set_stacked(this->variable, x, base);
    Parameters at = base;
    at.deep_overwrite_with_variables_in_argument(block);
    const Parameters model = (this->transform != NULL) ? this->transform->inverse_transform(at) : at;
    auto exact = [&](const Index* factors) {
      std::vector<std::string> names = split_stacked_name(this->variable);
      if (this->transform != NULL)
        for (std::string &name : names)
          this->transform->model_variable_of(name, name);
      std::vector<arma::mat> gradients = particle.factor_variables->direct_get_gradients_of_log_at(factors, names, model);
      arma::colvec g = this->stacked_gradient(gradients, at, x.n_elem);
      if (this->transform != NULL) // (TE) without log|dx/dz| (added once below)
        g = g - transform_jacobian_gradient(particle, this->transform.get(), this->variable, at, "ilike::hmc");
      return g; };
    thread_local RandomNumberGenerator unused; // (the directions are given: none is drawn)
    return zeroth_order_gradient(unused, this->spsa, particle, this->index.get(), this->transform.get(), this->variable, x, this->spsa.c,
                                 objective, exact, NULL, NULL, &kept.directions, (this->transform != NULL) ? &at : NULL);
  }
  // the particle's parameters with the block at x (new matrices: the
  // particle's are shared and must not change), on the model's scale
  Parameters block;
  block.set_stacked(this->variable, x, base);
  Parameters point = base;
  point.deep_overwrite_with_variables_in_argument(block);
  Parameters at = (this->transform != NULL) ? this->transform->inverse_transform(point) : point;
  std::vector<std::string> names = split_stacked_name(this->variable);
  // (R2a) variables made on the proposal's scale (a subspace's coordinates):
  // the gradient of the model variable they come from, mapped by
  // stacked_gradient
  if (this->transform != NULL)
    for (std::string &name : names)
      this->transform->model_variable_of(name, name);
  std::vector<arma::mat> gradients = particle.factor_variables->direct_get_gradients_of_log_at(this->index.get(), names, at);
  return this->stacked_gradient(gradients, point, x.n_elem);
}

arma::colvec HMCProposalKernel::stacked_gradient(const std::vector<arma::mat> &gradients, const Parameters &point, arma::uword n) const
{
  // the model-scale gradients, stacked (their total size may differ from n
  // on the transformed scale: simplex, cov, corr, C232)
  arma::uword total = 0;
  for (const arma::mat &gradient : gradients)
    total += gradient.n_elem;
  if ((this->transform == NULL) && (total != n))
    ilike::stop("ilike::hmc: the gradient does not match the size of " + stacked_display_name(this->variable) + ".");
  arma::colvec stacked(total);
  arma::uword offset = 0;
  for (const arma::mat &gradient : gradients)
  {
    if (gradient.n_elem > 0)
      stacked.subvec(offset, offset + gradient.n_elem - 1) = arma::vectorise(gradient);
    offset += gradient.n_elem;
  }
  // on the transformed scale (C209): the chain rule, with log|dx/dz|
  if (this->transform != NULL)
  {
    arma::mat transformed = stacked;
    if (!this->transform->gradient_to_transformed(this->variable, point, transformed))
      ilike::stop("ilike::hmc on a scale given by a transform written by the user is not available "
                 "(the built-in transforms are: transform = auto, or a list of log, logit, lower, upper, simplex, cov, corr).");
    if (transformed.n_elem != n)
      ilike::stop("ilike::hmc: the gradient does not match the size of " + stacked_display_name(this->variable) + ".");
    return arma::vectorise(transformed);
  }
  return stacked;
}

Parameters HMCProposalKernel::trajectory(RandomNumberGenerator &rng,
                                         const Particle &particle,
                                         double &log_ratio) const
{
  return this->leapfrog_trajectory(rng, particle, log_ratio, NULL);
}

HMCGradientCache* HMCProposalKernel::gradient_cache(const Particle &particle) const
{
  auto found = particle.current_proposal_store.find(this->get_instance_index());
  if (found == particle.current_proposal_store.end())
    return NULL;
  return dynamic_cast<HMCGradientCache*>(found->second.get_gradient_estimator_output());
}

Parameters HMCProposalKernel::leapfrog_trajectory(RandomNumberGenerator &rng,
                                                  const Particle &particle,
                                                  double &log_ratio,
                                                  HMCGradientCache* end) const
{
  // (on the kernel's scale: transformed, with a transform, C209)
  const Parameters &current = particle.get_transformed_parameters(this);
  arma::colvec x0 = current.get_colvec(this->variable);
  arma::uword n = x0.n_elem;
  this->check_size(n);
  double eps = this->step_size();
  size_t number_of_steps = this->steps;
  // a particle's own (step, steps) (esjd in SMC, C211)
  if (const double* tuning = this->tuning_values(particle))
  {
    eps = tuning[0];
    number_of_steps = size_t(std::max(1.0, std::round(tuning[1])));
  }
  // (jitter) the step of this trajectory, the number of steps fixed (as Stan's)
  if (this->jitter > 0.0)
    eps = eps * (1.0 + this->jitter * (2.0 * runif(rng) - 1.0));
  // (C508: a hierarchical metric draws its own momentum, from N(0, M(x0)))
  // (C1767) the entries beyond a model indicator: momentum and velocity 0 there
  const arma::uvec inactive_entries = this->trajectory_inactive(particle);
  const arma::uvec* inactive = (inactive_entries.n_elem > 0) ? &inactive_entries : NULL;
  arma::colvec r = this->hierarchical ? arma::colvec(n, arma::fill::zeros) : this->draw_momentum(rng, n, inactive);
  auto apply_c = [&](const arma::colvec &v) -> arma::colvec { return this->velocity(v, inactive); };
  auto kinetic = [&](const arma::colvec &v) -> double { return this->kinetic(v, inactive); };
  double start = kinetic(r);
  // (Z3) a zeroth-order gradient: this trajectory's directions, drawn once
  if (this->spsa.active())
  {
    zeroth_order_directions(this, this->variable).directions = draw_perturbation_directions(rng, this->spsa, n);
  }

  arma::colvec x = x0;
  // (C3890) while hug adapts, how far the contour turns between its bounces
  const bool watched = this->bounce && (this->mcmc_adaptor != NULL) && !this->mcmc_adaptor->has_stopped();
  ContourTurn turn;
  turn.from_start = (number_of_steps == 1);
  this->came_back = false;
  if (this->bounce && this->hessian_metric)
  {
    // (C504) HugHess (local_bounces)
    Parameters output;
    arma::colvec z;
    if (!this->local_bounces(rng, particle, current, x0, inactive_entries, number_of_steps, eps, z, x, log_ratio, watched ? &turn : NULL))
    {
      log_ratio = -arma::datum::inf;
      output.set_stacked(this->variable, x0, current);
      return output;
    }
    this->came_back = watched && turn.too_far();
    output.set_stacked(this->variable, x, current);
    return output;
  }
  if (this->bounce)
  {
    // (hug, C498) bounce steps: gradients only at the B midpoints, none at
    // x0 or at the end (so nothing for the cache, C496)
    bool finite_bounce = true;
    if (watched && turn.from_start)
      turn.previous = this->gradient_at(particle, current, x0);
    for (size_t l = 0; (l < number_of_steps) && finite_bounce; ++l)
      finite_bounce = this->bounce_step(particle, current, x, r, eps, inactive, watched ? &turn : NULL);
    this->came_back = watched && turn.too_far();
    Parameters output;
    // (C542, mcmc-kernels.md L4) extra chances, as hmc's (C518): the end,
    // then up to `chances` continuations of the same number of bounces, each
    // against the same u0; valid because the B bounces followed by a velocity
    // flip are a volume-preserving involution, as the leapfrog steps are
    if (this->chances > 0)
    {
      const double log_u0 = std::log(runif(rng));
      const double start_joint = this->target_at(particle, current, x0) - start;
      bool found = false;
      for (size_t chance = 0; finite_bounce; ++chance)
      {
        const double joint = this->target_at(particle, current, x) - kinetic(r);
        if (!std::isnan(joint) && (joint - start_joint >= log_u0))
        {
          found = true;
          break;
        }
        if (chance == this->chances)
          break;
        for (size_t l = 0; (l < number_of_steps) && finite_bounce; ++l)
          finite_bounce = this->bounce_step(particle, current, x, r, eps, inactive);
      }
      if (!found)
      {
        log_ratio = -arma::datum::inf;
        output.set_stacked(this->variable, x0, current);
        return output;
      }
      log_ratio = arma::datum::inf;
      output.set_stacked(this->variable, x, current);
      return output;
    }
    if (!finite_bounce)
    {
      log_ratio = -arma::datum::inf;
      output.set_stacked(this->variable, x0, current);
      return output;
    }
    log_ratio = start - kinetic(r);
    output.set_stacked(this->variable, x, current);
    return output;
  }
  // (C496) the gradient at x0, kept from the trajectory that made the particle
  const HMCGradientCache* cache = this->gradient_cache(particle);
  // ((Z3) not with a zeroth-order gradient: the cached one used other directions)
  arma::colvec g = ((cache != NULL) && !this->spsa.active() && cache->holds(x0)) ? cache->gradient : this->gradient_at(particle, current, x);
  bool finite = g.is_finite();
  // (UM-25) multinomial HMC: L steps split at random between forward and
  // backward, and a point of the trajectory chosen by its joint density
  if (this->multinomial)
  {
    if (this->hierarchical || (this->chances > 0))
      ilike::stop("ilike::hmc: sampling = multinomial does not go with chances or metric = hierarchical.");
    const size_t L = number_of_steps;
    const size_t forward = std::min(size_t(runif(rng)*double(L + 1)), L);
    const size_t backward = L - forward;
    // the points by time, -backward, …, forward, at positions 0, …, L;
    // a point not reached (past a divergence) keeps weight 0
    std::vector<arma::colvec> xs(L + 1), gs(L + 1);
    arma::colvec joint(L + 1);
    joint.fill(-arma::datum::inf);
    xs[backward] = x0;
    gs[backward] = g;
    if (finite)
      joint[backward] = this->target_at(particle, current, x0) - kinetic(r);
    auto integrate = [&](arma::colvec y, arma::colvec p, arma::colvec h, size_t count, int direction) {
      for (size_t l = 1; (l <= count) && h.is_finite(); ++l)
      {
        p = p + (0.5*eps)*h;
        y = y + eps*apply_c(p);
        double log_density;
        if (this->spsa.active())
        {
          log_density = y.is_finite() ? this->target_at(particle, current, y) : -arma::datum::inf;
          h = y.is_finite() ? this->gradient_at(particle, current, y) : arma::colvec();
        }
        else
        {
          std::shared_ptr<Particle> point;
          log_density = this->log_density_and_gradient_at(particle, current, y, this->index.get(), this->index.get(), point, h);
        }
        p = p + (0.5*eps)*h;
        if (!y.is_finite() || !h.is_finite() || !p.is_finite() || std::isnan(log_density))
          return;
        const size_t at = size_t(int(backward) + direction*int(l));
        xs[at] = y;
        gs[at] = h;
        joint[at] = log_density - kinetic(p);
      }
    };
    if (finite)
    {
      integrate(x0, r, g, forward, 1);
      integrate(x0, -r, g, backward, -1);
    }
    Parameters output;
    if (!std::isfinite(joint.max()))
    {
      log_ratio = -arma::datum::inf;
      output.set_stacked(this->variable, x0, current);
      return output;
    }
    const arma::colvec probabilities = probabilities_of_log_weights(joint);
    const double u = runif(rng);
    size_t k = 0;
    double total = probabilities[0];
    while ((k + 1 < L + 1) && (u >= total))
    {
      ++k;
      total += probabilities[k];
    }
    if (!(probabilities[k] > 0.0))
      k = backward;
    // (unbiased MCMC) the choice coupled maximally with the other chain's
    if (CoupledCategoricalDraws* coupled = coupled_proposal_choice())
    {
      // (UM-26) with coupling = w2, by optimal transport between the points
      arma::mat points;
      if (coupled->transport)
      {
        points.set_size(x0.n_elem, L + 1);
        for (size_t at = 0; at <= L; ++at)
          points.col(at) = xs[at].is_empty() ? x0 : xs[at];
      }
      k = coupled->couple_one_transport("hmc point", probabilities, points, k);
    }
    log_ratio = arma::datum::inf;
    output.set_stacked(this->variable, xs[k], current);
    if (end != NULL)
    {
      end->x = xs[k];
      end->gradient = gs[k];
      end->valid = true;
    }
    return output;
  }
  if (this->hierarchical)
  {
    // (C508) the hierarchical metric: p ~ N(0, M(x0)), its explicit leapfrog,
    // and the kinetic energy with log|M(x)| / 2 at each end
    HierarchicalMetric metric = this->hierarchical_layout(current);
    metric.set_inactive(n, inactive_entries); // (C1771)
    r = metric.draw_momentum(rng, x0);
    start = metric.kinetic(x0, r);
    for (size_t l = 0; (l < number_of_steps) && finite; ++l)
      finite = this->hierarchical_step(particle, current, metric, x, r, g, eps);
    if (finite)
    {
      const double end_kinetic = metric.kinetic(x, r);
      finite = std::isfinite(end_kinetic);
      start -= end_kinetic; // (start - K(end), read below as start - kinetic(r))
    }
  }
  else
  for (size_t l = 0; (l < number_of_steps) && finite; ++l)
  {
    r = r + (0.5*eps)*g;
    x = x + eps*apply_c(r);
    g = this->gradient_at(particle, current, x);
    r = r + (0.5*eps)*g;
    finite = x.is_finite() && g.is_finite() && r.is_finite();
  }
  // (C518) extra chances: the end, then up to `chances` continuations of
  // the same length, each tried against the same u0 (the slice of the joint
  // density at the start); the first that passes is accepted, else the chain stays
  if (this->chances > 0)
  {
    if (this->hierarchical)
      ilike::stop("ilike::hmc: chances with metric = hierarchical is not written yet.");
    const double log_u0 = std::log(runif(rng));
    const double start_joint = this->target_at(particle, current, x0) - start;
    bool found = false;
    for (size_t chance = 0; finite; ++chance)
    {
      const double joint = this->target_at(particle, current, x) - kinetic(r);
      if (!std::isnan(joint) && (joint - start_joint >= log_u0))
      {
        found = true;
        break;
      }
      if (chance == this->chances)
        break;
      for (size_t l = 0; (l < number_of_steps) && finite; ++l)
      {
        r = r + (0.5*eps)*g;
        x = x + eps*apply_c(r);
        g = this->gradient_at(particle, current, x);
        r = r + (0.5*eps)*g;
        finite = x.is_finite() && g.is_finite() && r.is_finite();
      }
    }
    Parameters output;
    if (!found)
    {
      log_ratio = -arma::datum::inf;
      output.set_stacked(this->variable, x0, current);
      return output;
    }
    log_ratio = arma::datum::inf;
    output.set_stacked(this->variable, x, current);
    if (end != NULL)
    {
      end->x = x;
      end->gradient = g;
      end->valid = true;
    }
    return output;
  }

  Parameters output;
  if (!finite)
  {
    // (the trajectory reached a point of density 0, or diverged: no move)
    log_ratio = -arma::datum::inf;
    output.set_stacked(this->variable, x0, current);
    return output;
  }
  log_ratio = this->hierarchical ? start : (start - kinetic(r));
  output.set_stacked(this->variable, x, current);
  if (end != NULL)
  {
    end->x = x;
    end->gradient = g;
    end->valid = true;
  }
  return output;
}

// (C590) the score at the chain's state: from the gradient cache when it holds
// the point (the end of an accepted trajectory, C496), else computed
arma::colvec HMCProposalKernel::metric_score(const Particle &current, const Parameters &base, const arma::colvec &x) const
{
  const HMCGradientCache* cache = this->gradient_cache(current);
  return ((cache != NULL) && cache->holds(x)) ? cache->gradient : this->gradient_at(current, base, x);
}

// (C504) HugHess: v0 ~ N(0, Sigma(x0)), reflections with Sigma at their points
// ((C1771) with entries beyond a model indicator: on the active sub-vector,
// the local metric from the Hessian's block for it at the whole point).
// (C3880) one function, for the trajectory and for the search for a first
// step, which makes it several times from the same z
bool HMCProposalKernel::local_bounces(RandomNumberGenerator &rng, const Particle &particle, const Parameters &current, const arma::colvec &x0,
                                      const arma::uvec &inactive_entries, size_t number_of_steps, double eps,
                                      arma::colvec &z, arma::colvec &x_end, double &log_ratio, ContourTurn* turn) const
{
  const arma::uword n = x0.n_elem;
  const bool masked = (inactive_entries.n_elem > 0);
  const arma::uvec act = masked ? active_complement(n, inactive_entries) : arma::uvec();
  auto full = [&](const arma::colvec &a) -> arma::colvec {
    if (!masked)
      return a;
    arma::colvec f = x0;
    f.elem(act) = a;
    return f; };
  auto sub = [&](const arma::colvec &f) -> arma::colvec { return masked ? arma::colvec(f.elem(act)) : f; };
  auto metric_of = [&](const arma::colvec &a) -> LocalMetric {
    if (!masked)
      return this->metric_at(particle, current, a);
    return LocalMetric::from_hessian(arma::mat(this->hessian_at(particle, current, full(a)).submat(act, act)), this->metric_epsilon); };
  if ((turn != NULL) && turn->from_start)
    turn->previous = sub(this->gradient_at(particle, current, x0));
  arma::colvec x = sub(x0);
  LocalMetric start_metric = metric_of(x);
  if (!start_metric.valid)
    return false;
  if (z.n_elem == 0)
    z = arma::vectorise(rnorm(rng, std::pair<size_t, size_t>(n, 1)));
  arma::colvec v = start_metric.root_times(sub(z));
  const double start_log_q = start_metric.log_density(v);
  for (size_t l = 0; l < number_of_steps; ++l)
  {
    x = x + (0.5*eps)*v;
    if (!x.is_finite())
      return false;
    arma::colvec g = sub(this->gradient_at(particle, current, full(x)));
    if (!g.is_finite())
      return false;
    LocalMetric metric = metric_of(x);
    if (!metric.valid)
      return false;
    arma::colvec sigma_g = metric.sigma_times(g);
    double g_sigma_g = arma::dot(g, sigma_g);
    if (turn != NULL) // (C3890)
      turn->add(g, sigma_g, [&](const arma::colvec &a) { return metric.sigma_times(a); });
    if (g_sigma_g > 0.0)
      v = v - (2.0*arma::dot(v, g)/g_sigma_g)*sigma_g;
    x = x + (0.5*eps)*v;
    if (!x.is_finite() || !v.is_finite())
      return false;
  }
  LocalMetric end_metric = metric_of(x);
  if (!end_metric.valid)
    return false;
  log_ratio = end_metric.log_density(v) - start_log_q;
  x_end = full(x);
  return true;
}

HierarchicalMetric HMCProposalKernel::hierarchical_layout(const Parameters &base) const
{
  HierarchicalMetric metric = this->hierarchical_metric;
  metric.setup(this->variable, split_stacked_name(this->variable), base);
  return metric;
}

// (C508, C514) one step of the hierarchical metric (HierarchicalMetric: the
// paper's Algorithm 5, which for two blocks is its Algorithm 3), in two halves
// around the gradient at the new point
bool HMCProposalKernel::hierarchical_first_half(const HierarchicalMetric &metric, arma::colvec &x, arma::colvec &p, const arma::colvec &g, double eps)
{
  // (C514) the paper's Algorithm 5: a half kick by H_0, then the blocks' flows
  p += (0.5*eps)*metric.force(x, g);
  metric.flows(eps, x, p);
  return x.is_finite() && p.is_finite();
}

bool HMCProposalKernel::hierarchical_second_half(const HierarchicalMetric &metric, const arma::colvec &x, arma::colvec &p, const arma::colvec &g, double eps)
{
  p += (0.5*eps)*metric.force(x, g);
  return p.is_finite();
}

bool HMCProposalKernel::hierarchical_step(const Particle &particle, const Parameters &base, const HierarchicalMetric &metric,
                                          arma::colvec &x, arma::colvec &p, arma::colvec &g, double eps) const
{
  if (!hierarchical_first_half(metric, x, p, g, eps))
    return false;
  g = this->gradient_at(particle, base, x);
  if (!g.is_finite())
    return false;
  return hierarchical_second_half(metric, x, p, g, eps);
}

arma::mat HMCProposalKernel::hessian_at(const Particle &particle, const Parameters &base, const arma::colvec &x) const
{
  if (particle.factor_variables == NULL)
    ilike::stop("ilike::hug with metric = hessian: the move's factors are not known.");
  Parameters block;
  block.set_stacked(this->variable, x, base);
  Parameters point = base;
  point.deep_overwrite_with_variables_in_argument(block);
  Parameters at = (this->transform != NULL) ? this->transform->inverse_transform(point) : point;
  std::vector<std::string> names = split_stacked_name(this->variable);
  arma::mat hessian = particle.factor_variables->direct_get_hessian_of_log_at(this->index.get(), names, at);
  if (this->transform != NULL)
  {
    // the model-scale gradient, stacked, for the chain rule's second term
    std::vector<arma::mat> gradients = particle.factor_variables->direct_get_gradients_of_log_at(this->index.get(), names, at);
    arma::colvec stacked;
    for (const arma::mat &gradient : gradients)
      stacked = arma::join_cols(stacked, arma::vectorise(gradient));
    if (!this->transform->hessian_to_transformed(this->variable, point, stacked, hessian))
      ilike::stop("metric = hessian on a transformed scale is available for the transforms log, logit, lower and upper "
                 "(not simplex, cov, corr, a subspace's or one written by the user).");
  }
  return hessian;
}

LocalMetric HMCProposalKernel::metric_at(const Particle &particle, const Parameters &base, const arma::colvec &x) const
{
  return LocalMetric::from_hessian(this->hessian_at(particle, base, x), this->metric_epsilon);
}

bool HMCProposalKernel::bounce_step(const Particle &particle, const Parameters &base,
                                    arma::colvec &x, arma::colvec &r, double eps, const arma::uvec* inactive, ContourTurn* turn) const
{
  x = x + (0.5*eps)*this->velocity(r, inactive);
  if (!x.is_finite())
    return false;
  arma::colvec g = this->gradient_at(particle, base, x);
  if (!g.is_finite())
    return false;
  if (inactive != NULL)
    g.elem(*inactive).zeros(); // (C1769)
  // C g, and g' C g; g' C r = (C g)' r, since C is symmetric
  arma::colvec cg = this->velocity(g, inactive);
  double gcg = arma::dot(g, cg);
  if (turn != NULL) // (C3890)
    turn->add(g, cg, [&](const arma::colvec &a) { return this->velocity(a, inactive); });
  if (gcg > 0.0)
    r = r - (2.0*arma::dot(cg, r)/gcg)*g;
  x = x + (0.5*eps)*this->velocity(r, inactive);
  return x.is_finite() && r.is_finite();
}

void HMCProposalKernel::check_size(arma::uword n) const
{
  if (this->info.get_diagonal() != NULL)
  {
    check_proposal_size(this->variable, n, this->info.get_diagonal()->n_elem, "mass (covariance)");
    return;
  }
  const arma::mat &covariance = this->info.get_covariance();
  if (covariance.n_rows != 1)
    check_proposal_size(this->variable, n, covariance.n_rows, "mass (covariance)");
}

// r ~ N(0, C^-1): r = L^-T z with C = L L' (c^-1/2 z for C = c I)
arma::colvec HMCProposalKernel::draw_momentum(RandomNumberGenerator &rng, arma::uword n, const arma::uvec* inactive) const
{
  arma::colvec z = arma::vectorise(rnorm(rng, std::pair<size_t, size_t>(n, 1)));
  if (const arma::colvec* variances = this->info.get_diagonal())
  {
    arma::colvec r = z/arma::sqrt(*variances);
    if (inactive != NULL)
      r.elem(*inactive).zeros();
    return r;
  }
  const arma::mat &covariance = this->info.get_covariance();
  if (covariance.n_rows == 1)
  {
    arma::colvec r = z/std::sqrt(covariance(0, 0));
    if (inactive != NULL)
      r.elem(*inactive).zeros(); // (C1767)
    return r;
  }
  if (inactive == NULL)
    return arma::solve(arma::trimatu(this->info.get_chol_lower().t()), z);
  // (C1767) r_a ~ N(0, C_aa^-1) from the same n normals' active entries
  const arma::uvec active = active_complement(n, *inactive);
  arma::colvec r(n, arma::fill::zeros);
  if (active.n_elem == 0)
    return r;
  const arma::mat lower = arma::chol(arma::mat(covariance.submat(active, active)), "lower");
  r.elem(active) = arma::solve(arma::trimatu(lower.t()), arma::colvec(z.elem(active)));
  return r;
}

arma::colvec HMCProposalKernel::velocity(const arma::colvec &r, const arma::uvec* inactive) const
{
  if (const arma::colvec* variances = this->info.get_diagonal())
  {
    arma::colvec v = (*variances) % r;
    if (inactive != NULL)
      v.elem(*inactive).zeros();
    return v;
  }
  const arma::mat &covariance = this->info.get_covariance();
  if (covariance.n_rows == 1)
  {
    arma::colvec v = covariance(0, 0)*r;
    if (inactive != NULL)
      v.elem(*inactive).zeros(); // (C1767)
    return v;
  }
  if (inactive == NULL)
    return arma::colvec(covariance*r);
  // (C1767) C_aa r_a, and 0 at the inactive entries
  const arma::uvec active = active_complement(r.n_elem, *inactive);
  arma::colvec v(r.n_elem, arma::fill::zeros);
  if (active.n_elem > 0)
    v.elem(active) = covariance.submat(active, active)*arma::colvec(r.elem(active));
  return v;
}

double HMCProposalKernel::kinetic(const arma::colvec &r, const arma::uvec* inactive) const
{
  const arma::colvec v = this->velocity(r, inactive);
  if (inactive == NULL)
    return 0.5*arma::dot(r, v);
  // (C1767) over the active entries (r there is not used: it is 0 at the
  // start and changes only by the gradient, which is 0 there)
  const arma::uvec active = active_complement(r.n_elem, *inactive);
  return 0.5*arma::dot(arma::colvec(r.elem(active)), arma::colvec(v.elem(active)));
}

bool HMCProposalKernel::set_active_indicator(const std::string &variable, const std::string &indicator, size_t dimension)
{
  // ((C1769) hug's bounce steps too; (C1771) and HugHess and the hierarchical metric)
  if ((typeid(*this) != typeid(HMCProposalKernel)) || (variable != this->variable))
    return false;
  this->enable_active_indicator(variable, indicator, dimension);
  return true;
}

arma::uvec HMCProposalKernel::trajectory_inactive(const Particle &particle) const
{
  // ((C1769) bounce steps (hug) are masked too; (C1771) and the hierarchical
  // metric, through HierarchicalMetric::set_inactive, and the Hessian metric)
  (void)0;
  const arma::mat* value = static_cast<const Parameters&>(particle.parameters).find_vector(this->variable);
  if (value == NULL)
    return arma::uvec();
  return this->inactive_entries(particle, this->variable, value->n_elem);
}

double HMCProposalKernel::log_density_at(const Particle &particle,
                                         const Parameters &base,
                                         const arma::colvec &x,
                                         const Index* index,
                                         const Index* new_outputs_index,
                                         std::shared_ptr<Particle> &point) const
{
  point.reset();
  if (!x.is_finite())
    return -arma::datum::inf;
  Parameters block;
  block.set_stacked(this->variable, x, base);
  point = std::make_shared<Particle>(this->proposed_from(particle, block, new_outputs_index));
  double log_density = point->evaluate_likelihoods(index);
  if (this->transform != NULL)
  {
    Parameters at = base;
    at.deep_overwrite_with_variables_in_argument(block);
    log_density = log_density + this->transform->log_abs_inverse_jacobian_determinant(at);
  }
  return log_density;
}

double HMCProposalKernel::log_density_and_gradient_at(const Particle &particle,
                                                       const Parameters &base,
                                                       const arma::colvec &x,
                                                       const Index* index,
                                                       const Index* new_outputs_index,
                                                       std::shared_ptr<Particle> &point,
                                                       arma::colvec &gradient) const
{
  point.reset();
  if (!x.is_finite() || (particle.factor_variables == NULL))
  {
    gradient = arma::zeros<arma::colvec>(x.n_elem);
    return x.is_finite() ? this->log_density_at(particle, base, x, index, new_outputs_index, point) : -arma::datum::inf;
  }
  Parameters block;
  block.set_stacked(this->variable, x, base);
  point = std::make_shared<Particle>(this->proposed_from(particle, block, new_outputs_index));
  std::vector<std::string> names = split_stacked_name(this->variable);
  // (R2a) a subspace's coordinates: the gradient of theta, mapped by stacked_gradient
  if (this->transform != NULL)
    for (std::string &name : names)
      this->transform->model_variable_of(name, name);
  std::vector<arma::mat> gradients;
  double log_density = point->factor_variables->evaluate_likelihoods_with_gradients(index, names, gradients);
  point->target_evaluated = log_density;
  Parameters at = base;
  at.deep_overwrite_with_variables_in_argument(block);
  if (this->transform != NULL)
    log_density = log_density + this->transform->log_abs_inverse_jacobian_determinant(at);
  if (std::isfinite(log_density))
    gradient = this->stacked_gradient(gradients, at, x.n_elem);
  else
    gradient = arma::zeros<arma::colvec>(x.n_elem);
  return log_density;
}

double HMCProposalKernel::target_at(const Particle &particle, const Parameters &base, const arma::colvec &x) const
{
  if (this->index == NULL)
    ilike::stop("ilike::hmc: the move's factors are not known.");
  std::shared_ptr<Particle> point;
  return this->log_density_at(particle, base, x, this->index.get(), this->index.get(), point);
}

double HMCProposalKernel::log_jacobian(const Parameters &base) const
{
  return (this->transform != NULL) ? this->transform->log_abs_inverse_jacobian_determinant(base) : 0.0;
}

// (C496) hmc's own trajectories keep their end gradient; the gibbs block
// kernels built on this class (C216, C228) override trajectory and keep none
Parameters HMCProposalKernel::proposal_trajectory(RandomNumberGenerator &rng,
                                                  const Particle &particle,
                                                  double &log_ratio,
                                                  HMCGradientCache &end) const
{
  if (typeid(*this) == typeid(HMCProposalKernel))
    return this->leapfrog_trajectory(rng, particle, log_ratio, &end);
  return this->trajectory(rng, particle, log_ratio);
}

void HMCProposalKernel::keep_end_gradient(Particle &proposed, const HMCGradientCache &end) const
{
  if (!end.valid || this->spsa.active())
    return;
  HMCGradientCache* cache = this->gradient_cache(proposed);
  if (cache != NULL)
  {
    cache->x = end.x;
    cache->gradient = end.gradient;
    cache->valid = true;
  }
}

Particle HMCProposalKernel::move(RandomNumberGenerator &rng,
                                 const Particle &particle,
                                 const Index* new_outputs_index) const
{
  double log_ratio;
  HMCGradientCache end;
  Parameters proposed = this->proposal_trajectory(rng, particle, log_ratio, end);
  Particle proposed_particle = this->proposed_from(particle, proposed, new_outputs_index);
  proposed_particle.proposal_serial = particle.proposal_serial + 1;
  proposed_particle.proposal_log_ratio = log_ratio;
  this->keep_end_gradient(proposed_particle, end);
  return proposed_particle;
}

void HMCProposalKernel::move_into(RandomNumberGenerator &rng,
                                  const Particle &particle,
                                  const Index* new_outputs_index,
                                  Particle &scratch) const
{
  double log_ratio;
  HMCGradientCache end;
  Parameters proposed = this->proposal_trajectory(rng, particle, log_ratio, end);
  this->into_from(particle, proposed, new_outputs_index, scratch);
  scratch.proposal_serial = particle.proposal_serial + 1;
  scratch.proposal_log_ratio = log_ratio;
  this->keep_end_gradient(scratch, end);
}

Parameters HMCProposalKernel::simulate(RandomNumberGenerator &rng,
                                       const Particle &particle) const
{
  double log_ratio;
  return this->trajectory(rng, particle, log_ratio);
}

Parameters HMCProposalKernel::subsample_simulate(RandomNumberGenerator &rng,
                                                 const Particle &particle) const
{
  ilike::stop("ilike::hmc with subsampling is not available.");
}

Parameters HMCProposalKernel::subsample_simulate(RandomNumberGenerator &rng,
                                                 const std::string &variable,
                                                 const Particle &particle) const
{
  ilike::stop("ilike::hmc with subsampling is not available.");
}

// log q(proposed | old), for the Metropolis-Hastings ratio: of the two
// particles, the one made by this proposal from the other has a serial one
// more; log q(new | old) is taken as 0 and log q(old | new) as K(r) - K(r*),
// so that the ratio's proposal term is exp(K(r) - K(r*)).
double HMCProposalKernel::specific_evaluate_kernel(const Particle &proposed_particle,
                                                   const Particle &old_particle) const
{
  if (proposed_particle.proposal_serial == old_particle.proposal_serial + 1)
    return 0.0;
  if (old_particle.proposal_serial == proposed_particle.proposal_serial + 1)
    return old_particle.proposal_log_ratio;
  ilike::stop("ilike::hmc: the density of the HMC proposal between two arbitrary points is not available "
             "(hmc is used in metropolis_hastings and unadjusted moves).");
}

double HMCProposalKernel::specific_subsample_evaluate_kernel(const Particle &proposed_particle,
                                                             const Particle &old_particle) const
{
  return this->specific_evaluate_kernel(proposed_particle, old_particle);
}

arma::mat HMCProposalKernel::specific_gradient_of_log(const std::string &variable,
                                                      const Particle &proposed_particle,
                                                      const Particle &old_particle)
{
  ilike::stop("ilike::hmc: the gradient of the proposal's density is not available.");
}

arma::mat HMCProposalKernel::specific_subsample_gradient_of_log(const std::string &variable,
                                                                const Particle &proposed_particle,
                                                                const Particle &old_particle)
{
  ilike::stop("ilike::hmc: the gradient of the proposal's density is not available.");
}

void HMCProposalKernel::set_proposal_parameters(Parameters* proposal_parameters_in)
{
}

GradientEstimatorOutput* HMCProposalKernel::simulate_gradient_estimator_output() const
{
  // (C496) the gradient at the end of the trajectory that made the particle
  // (hmc's own trajectories only: the gibbs block kernels built on this
  // class keep none, so their particles get no store)
  if (typeid(*this) != typeid(HMCProposalKernel))
    return NULL;
  return new HMCGradientCache();
}

std::vector<const ProposalKernel*> HMCProposalKernel::get_proposals() const
{
  std::vector<const ProposalKernel*> output;
  output.push_back(this);
  return output;
}

// a private copy of the index (the caller owns and deletes the one given)
void HMCProposalKernel::factor_needs(std::vector<FactorNeed> &needs) const
{
  const std::string who = this->kernel_name() + "(" + stacked_display_name(this->variable) + ")";
  gradient_kernel_needs(needs, this->index.get(), who, this->spsa.active(), true);
  if (this->multinomial)
  {
    FactorNeed need;
    need.kind = FactorNeed::Kind::no_random_value;
    need.who = who;
    need.because = "sampling = multinomial chooses a point of the trajectory by the target's exact values";
    if (this->index != NULL)
    {
      need.given_factors = true;
      need.factors = std::vector<size_t>(this->index->begin(), this->index->end());
    }
    needs.push_back(need);
  }
}

// The trajectory of hmc (and hug, and nuts's tree) follows the gradient of the current point's
// estimate, with its simulations; its end point has an estimate with new ones.
// Started there, the reverse trajectory would follow other gradients and not
// come back, so the accept step's ratio is not that of a reversible move.
void HMCProposalKernel::trajectory_needs(std::vector<FactorNeed> &needs) const
{
  if ((typeid(*this) != typeid(HMCProposalKernel)) || this->spsa.active())
    return;
  FactorNeed need;
  need.kind = FactorNeed::Kind::same_again;
  need.who = this->kernel_name() + "(" + stacked_display_name(this->variable) + ")";
  need.because = "its trajectory must be the same when followed back from its end, where an estimate would have new simulations";
  need.advice = "Use langevin or barker, which take the gradient at both ends, or a move without gradients.";
  if (this->index != NULL)
  {
    need.given_factors = true;
    need.factors = std::vector<size_t>(this->index->begin(), this->index->end());
  }
  needs.push_back(need);
}

void HMCProposalKernel::set_index(Index* index_in)
{
  if (index_in != NULL)
    this->index.reset(index_in->duplicate());
  else
    this->index.reset();
}

void HMCProposalKernel::set_index_if_null(Index* index_in)
{
  if ((this->index == NULL) && (index_in != NULL))
    this->index.reset(index_in->duplicate());
}

bool HMCProposalKernel::can_be_evaluated() const
{
  return true;
}

void HMCProposalKernel::set_data(Data* data_in)
{
}

GaussianProposalInfo* HMCProposalKernel::get_gaussian_proposal_info(const std::string &variable_in)
{
  return (variable_in == this->variable) ? &this->info : NULL;
}

}
