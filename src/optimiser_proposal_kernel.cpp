#include <cmath>
#include "optimiser_proposal_kernel.h"
#include "gradient_estimator.h"
#include "gradient_estimator_output.h"
#include "factor_variables.h"
#include "move_state.h"
#include "transform.h"
#include "utils.h"
#include "vector_factors.h"
#include "likelihood_estimator.h"
#include "index.h"

namespace ilike
{

// Spall's practical decay of the perturbation c_k = c/(k + 1)^gamma
static const double spsa_default_decay = 0.101;
// the state's fixed part: k, rate, |g|, blocked, curvature min, curvature max
static const arma::uword header = 6;

OptimiserProposalKernel::OptimiserProposalKernel(const std::string &variable_in, Method method_in, const arma::mat &mass_in,
                                                 double rate_in, double decay_in, double offset_in,
                                                 double beta1_in, double beta2_in, double epsilon_in,
                                                 GradientEstimator* gradient_estimator_in)
:LangevinProposalKernel(variable_in, mass_in, gradient_estimator_in),
 variable(variable_in), method(method_in), rate(rate_in), decay(decay_in), offset(offset_in),
 beta1(beta1_in), beta2(beta2_in), epsilon(epsilon_in), key(new_move_state_key("optimiser"))
{
}

OptimiserProposalKernel::OptimiserProposalKernel(const OptimiserProposalKernel &another)
:LangevinProposalKernel(another),
 variable(another.variable), method(another.method), rate(another.rate), decay(another.decay), offset(another.offset),
 beta1(another.beta1), beta2(another.beta2), epsilon(another.epsilon),
 hessian_perturbation(another.hessian_perturbation), hessian_model(another.hessian_model),
 hessian_stein(another.hessian_stein), stein_reuses(another.stein_reuses), sign(another.sign), amsgrad(another.amsgrad), hessian_map(another.hessian_map),
 regularise(another.regularise), hessian_initial(another.hessian_initial), warmup(another.warmup), warmup_rate(another.warmup_rate),
 memory(another.memory),
 block_step(another.block_step), block_objective(another.block_objective), block_repeats(another.block_repeats),
 direction_function(another.direction_function), line_search(another.line_search), lbfgs_memory(another.lbfgs_memory),
 key(another.key)
{
}

Kernel* OptimiserProposalKernel::duplicate() const
{
  return new OptimiserProposalKernel(*this);
}

ProposalKernel* OptimiserProposalKernel::proposal_kernel_duplicate() const
{
  return new OptimiserProposalKernel(*this);
}

void OptimiserProposalKernel::set_hessian(const SimultaneousPerturbation &perturbation_in, bool model_in,
                                          HessianMap map_in, double regularise_in, double initial_in,
                                          size_t warmup_in, double warmup_rate_in, double memory_in)
{
  this->hessian_perturbation = perturbation_in;
  this->hessian_model = model_in;
  this->hessian_map = map_in;
  this->regularise = regularise_in;
  this->hessian_initial = initial_in;
  this->warmup = warmup_in;
  this->warmup_rate = warmup_rate_in;
  this->memory = memory_in;
}

void OptimiserProposalKernel::set_blocking(double step_in, double objective_in, size_t repeats_in)
{
  this->block_step = step_in;
  this->block_objective = objective_in;
  this->block_repeats = repeats_in;
}

const char* OptimiserProposalKernel::name() const
{
  if (this->direction_function != NULL)
    return "ilike::robbins_monro";
  switch (this->method)
  {
    case Method::adam: return "ilike::adam";
    case Method::sgd: return "ilike::sgd";
    case Method::lbfgs: return "ilike::lbfgs";
    default: return "ilike::newton";
  }
}

double OptimiserProposalKernel::rate_at(double k) const
{
  // the shared gain (stochastic_approximation.h); adam's has no offset
  return Gain{this->rate, (this->method == Method::adam) ? 0.0 : this->offset, this->decay}.at(k);
}

arma::colvec OptimiserProposalKernel::objective_gradient(RandomNumberGenerator &rng, const Particle &particle, double k) const
{
  // (R) robbins_monro: the user's h at the particle (no transform: refused)
  if (this->direction_function != NULL)
  {
    const Parameters out = this->direction_function(rng, particle.parameters);
    const arma::mat* found = out.find_vector(this->variable);
    if ((found == NULL) && !is_stacked_name(this->variable))
      Rcpp::stop("ilike::robbins_monro: h must return its value under the variable's name, " + this->variable + ".");
    return (found != NULL) ? arma::colvec(arma::vectorise(*found)) : out.get_colvec(this->variable);
  }
  // (O2) spsa: f(x(z)) itself is perturbed, so there is no Jacobian's term
  if (this->spsa.active())
    return this->spsa_gradient(rng, particle, this->variable, this->spsa.c_at(k, spsa_default_decay));
  // the gradient a sampler would use: of log f(x(z)) + log|dx/dz| on z's scale
  arma::colvec g = this->gradient_for(rng, particle, this->variable);
  const Transform* transform = this->get_transform();
  if (transform != NULL)
  {
    // the built-in elementwise (and linear) transforms map a model-scale
    // gradient g_x to D g_x + grad log|dx/dz|: the image of a zero gradient
    // is the Jacobian's term, which an optimiser does not want. Other
    // transforms map through the inverse Jacobian alone (no such term).
    const Parameters &current = particle.get_transformed_parameters(this);
    std::string model_variable = this->variable;
    transform->model_variable_of(this->variable, model_variable);
    // (C567) a stacked name ([s, mu]: "s;mu") is not one variable of the
    // parameters: its size comes from the stacked vector (looking it up by
    // name failed for every optimiser on a stacked variable with a transform)
    arma::mat zero = is_stacked_name(model_variable) ? arma::mat(arma::zeros(particle.parameters.get_colvec(model_variable).n_elem, 1))
                                                     : arma::mat(arma::zeros(arma::size(static_cast<const Parameters&>(particle.parameters)[model_variable])));
    if (transform->gradient_to_transformed(this->variable, current, zero))
    {
      if (zero.n_elem != g.n_elem)
        Rcpp::stop(std::string(this->name()) + ": the transform's gradient does not match " + this->variable + ".");
      g = g - arma::vectorise(zero);
    }
  }
  return g;
}

arma::colvec OptimiserProposalKernel::objective_gradient_at(RandomNumberGenerator &rng, const Particle &particle,
                                                            const Parameters &current, const arma::colvec &point, double k) const
{
  Parameters moved;
  moved.set_stacked(this->variable, point, current);
  Particle at = this->proposed_from(particle, moved, NULL);
  return this->objective_gradient(rng, at, k);
}

double OptimiserProposalKernel::objective_at(const Particle &particle, const Parameters &current, const arma::colvec &point) const
{
  // as spsa_objective_at, but a point outside the support gives -inf (the
  // line search then halves the step) rather than an error
  if (!point.is_finite())
    return -arma::datum::inf;
  Parameters moved;
  moved.set_stacked(this->variable, point, current);
  Particle at = this->proposed_from(particle, moved, NULL);
  const double value = at.evaluate_likelihoods(this->index.get());
  return std::isnan(value) ? -arma::datum::inf : value;
}

void OptimiserProposalKernel::refuse_estimates(const Particle &particle) const
{
  if (particle.factor_variables == NULL)
    return;
  const VectorFactors* factors = dynamic_cast<const VectorFactors*>(particle.factor_variables->get_factors());
  if (factors == NULL)
    return;
  auto check = [&](size_t i) {
    const LikelihoodEstimator* estimator = factors->get_likelihood_estimator(i);
    if ((estimator != NULL) && estimator->value_is_estimated())
      Rcpp::stop(std::string(this->name()) + (this->line_search ? " with line_search = true" : "") +
                 ": a line search needs the objective's exact value, and factor " + std::to_string(i + 1) +
                 " is an estimate (a particle filter, ABC, a synthetic likelihood, …); use sgd, adam or newton without line_search, "
                 "whose decaying gain averages the noise out.");
  };
  if (this->index == NULL)
    for (size_t i = 0; i < factors->number_of_likelihood_estimators(); ++i)
      check(i);
  else
    for (auto i = this->index->begin(); i != this->index->end(); ++i)
      check(*i);
}

arma::mat OptimiserProposalKernel::exact_curvature(const Particle &particle, const Parameters &current) const
{
  // as hug's metric = hessian (C504): the model's Hessian at x(z), taken to
  // z's scale by the chain rule; without log|dx/dz|'s part, which
  // hessian_to_transformed adds as the image of a zero Hessian and gradient
  if (particle.factor_variables == NULL)
    Rcpp::stop("ilike::newton with hessian = model: the move's factors are not known.");
  const Transform* transform = this->get_transform();
  const Parameters &at = particle.parameters;
  std::vector<std::string> names = split_stacked_name(this->variable);
  arma::mat hessian = particle.factor_variables->direct_get_hessian_of_log_at(this->index.get(), names, at);
  if (transform != NULL)
  {
    std::vector<arma::mat> gradients = particle.factor_variables->direct_get_gradients_of_log_at(this->index.get(), names, at);
    arma::colvec stacked;
    for (const arma::mat &gradient : gradients)
      stacked = arma::join_cols(stacked, arma::vectorise(gradient));
    arma::mat jacobian_part = arma::zeros(hessian.n_rows, hessian.n_cols);
    if (!transform->hessian_to_transformed(this->variable, current, stacked, hessian) ||
        !transform->hessian_to_transformed(this->variable, current, arma::zeros(stacked.n_elem), jacobian_part))
      Rcpp::stop("ilike::newton: hessian = model on a transformed scale is available for the transforms log, logit, lower and upper "
                 "(not simplex, cov, corr, a subspace's or one written by the user).");
    hessian = hessian - jacobian_part;
  }
  if (!hessian.is_finite())
    Rcpp::stop("ilike::newton: the Hessian of the objective is not finite.");
  return -0.5*(hessian + hessian.t());
}

bool OptimiserProposalKernel::set_active_indicator(const std::string &variable, const std::string &indicator, size_t dimension)
{
  if ((typeid(*this) != typeid(OptimiserProposalKernel)) || (variable != this->variable))
    return false;
  this->enable_active_indicator(variable, indicator, dimension);
  return true;
}

Particle OptimiserProposalKernel::move(RandomNumberGenerator &rng,
                                       const Particle &particle,
                                       const Index* new_outputs_index) const
{
  const Parameters &current = particle.get_transformed_parameters(this);
  arma::colvec z = current.get_colvec(this->variable);
  const arma::uword n = z.n_elem;
  const bool adam = (this->method == Method::adam);
  const bool newton = (this->method == Method::newton);
  const bool lbfgs = (this->method == Method::lbfgs);
  const bool searching = this->searching();
  const arma::uword memory_size = this->lbfgs_memory;
  // (E) lbfgs: halvings, pairs, last, g_last, s_last, S, Y after the header
  const arma::uword lbfgs_base = header + 3;

  const arma::uword size = header + (adam ? (this->amsgrad ? 3*n : 2*n) : 0) + (newton ? n*n : 0) + ((newton && this->line_search) ? 1 : 0) +
    (lbfgs ? 3 + 2*n + 2*memory_size*n : 0);
  arma::colvec state;
  bool fresh = !find_move_state(particle, this->key, size, state);
  if (fresh)
    state = arma::zeros(size);
  const double k = state(0);
  if (searching)
    this->refuse_estimates(particle); // (E) before the gradient, which an estimated factor may not have

  // the gradient, and for newton this iteration's estimate of -grad^2 l
  CommonRandomNumbers common(particle, this->spsa.active() ? this->spsa.common : this->hessian_perturbation.common);
  arma::colvec g;
  arma::mat curvature;
  if (newton && this->hessian_stein)
  {
    // (Z5) the second-order Gaussian Stein estimate of grad^2 l (as -curvature),
    // from the gradient's own central points along Gaussian directions, or
    // from the Hessian perturbation's own (the gradient then from its source)
    PerturbationPoints points;
    points.centre_wanted = true;
    double c;
    if (this->stein_reuses)
    {
      c = this->spsa.c_at(k, spsa_default_decay);
      g = this->spsa_gradient(rng, particle, this->variable, c, NULL, &points);
    }
    else
    {
      g = this->objective_gradient(rng, particle, k);
      c = this->hessian_perturbation.c_at(k, spsa_default_decay);
      SimultaneousPerturbation own = this->hessian_perturbation;
      own.directions = SimultaneousPerturbation::Directions::gaussian;
      own.measurements = 2;
      own.forward = false;
      CommonRandomNumbers own_common(particle, own.common);
      auto objective = [&](const arma::colvec &point) { return this->spsa_objective_at(particle, current, this->variable, point); };
      perturbation_gradient(rng, own, z, c, objective, own_common, NULL, &points);
    }
    curvature = -stein_hessian(points, c);
  }
  else if (newton && this->spsa.active() && !this->hessian_model)
  {
    // (Z2) 2SPSA differences the whole objective for its Hessian
    if (this->spsa.estimated_only)
    {
      std::unique_ptr<Index> estimated, exact;
      this->split_zeroth_order_factors(particle, this->variable, estimated, exact);
      if (exact != NULL)
        Rcpp::stop("ilike::newton: 2SPSA (hessian = spsa(...) with a perturbed gradient) estimates the whole objective's Hessian, but some of "
                   "the move's factors have an exact gradient: give the gradient factors = all, or use hessian = stein(mu = ...).");
    }
    // 2SPSA (Spall 2000, (2.2), (2.3)): the gradient from f(z +- c Delta),
    // and the one-sided gradients at z +- c Delta from two more
    // measurements, f(z +- c Delta + ct Delta~), all at common random numbers
    const double c = this->spsa.c_at(k, spsa_default_decay);
    const double ct = this->hessian_perturbation.c_at(k, spsa_default_decay);
    g = arma::zeros(n);
    curvature = arma::zeros(n, n);
    for (size_t r = 0; r < this->spsa.repeats; ++r)
    {
      const arma::colvec delta = rademacher(rng, n);
      common.save();
      const double plus = this->spsa_objective_at(particle, current, this->variable, z + c*delta);
      common.restore();
      const double minus = this->spsa_objective_at(particle, current, this->variable, z - c*delta);
      g = g + ((plus - minus)/(2.0*c))*delta;
      for (size_t q = 0; q < this->hessian_perturbation.repeats; ++q)
      {
        const arma::colvec tilde = rademacher(rng, n);
        common.restore();
        const double plus_tilde = this->spsa_objective_at(particle, current, this->variable, z + c*delta + ct*tilde);
        common.restore();
        const double minus_tilde = this->spsa_objective_at(particle, current, this->variable, z - c*delta + ct*tilde);
        const arma::colvec change = ((plus_tilde - plus) - (minus_tilde - minus))/ct*tilde; // delta G
        const arma::mat one = change*(delta.t()/(2.0*c)); // (i, j): delta G_i/(2 c Delta_j)
        curvature = curvature - 0.5*(one + one.t());
      }
    }
    g = g/double(this->spsa.repeats);
    curvature = curvature/double(this->spsa.repeats*this->hessian_perturbation.repeats);
  }
  else
  {
    g = this->objective_gradient(rng, particle, k);
    if (newton && this->hessian_model)
      curvature = this->exact_curvature(particle, current);
    else if (newton)
    {
      // 2SG (Spall 2000, (2.2)): the gradients at z +- c Delta (a shared
      // minibatch with subsample = m; common random numbers)
      const double c = this->hessian_perturbation.c_at(k, spsa_default_decay);
      curvature = arma::zeros(n, n);
      for (size_t q = 0; q < this->hessian_perturbation.repeats; ++q)
      {
        const arma::colvec delta = rademacher(rng, n);
        RandomNumberGenerator shared = rng;
        common.save();
        const arma::colvec plus = this->objective_gradient_at(rng, particle, current, z + c*delta, k);
        common.restore();
        const arma::colvec minus = this->objective_gradient_at(shared, particle, current, z - c*delta, k);
        const arma::mat one = (plus - minus)*(delta.t()/(2.0*c));
        // (R) root-finding: -J itself, not symmetrised
        curvature = (this->direction_function != NULL) ? arma::mat(curvature - one) : arma::mat(curvature - 0.5*(one + one.t()));
      }
      curvature = curvature/double(this->hessian_perturbation.repeats);
    }
  }
  if (g.n_elem != n)
    Rcpp::stop(std::string(this->name()) + ": the gradient does not match the size of " + this->variable + ".");
  if (!g.is_finite())
    Rcpp::stop(std::string(this->name()) + ": the gradient of the objective is not finite" +
               (searching ? std::string(".") : std::string(" (try a smaller rate).")));
  // (C1768) the entries beyond a model indicator
  const arma::uvec inactive = this->inactive_entries(particle, this->variable, n);
  if (inactive.n_elem > 0)
  {
    g.elem(inactive).zeros();
    if (curvature.n_rows == n)
    {
      curvature.rows(inactive).zeros();
      curvature.cols(inactive).zeros();
      for (arma::uword j : inactive)
        curvature(j, j) = 1.0;
    }
  }
  auto keep = [&](arma::colvec &next) { if (inactive.n_elem > 0) next.elem(inactive) = z.elem(inactive); };

  // (E) the exact optimisers: a direction p, then its length by the line search
  if (searching)
  {
    arma::colvec p;
    if (newton)
    {
      // the direction of exact Newton, as fit's: the curvature made positive definite
      state.subvec(header, header + n*n - 1) = arma::vectorise(curvature);
      arma::colvec eigenvalues;
      if (arma::eig_sym(eigenvalues, curvature))
      {
        state(4) = eigenvalues.min();
        state(5) = eigenvalues.max();
      }
      if (!curvature_step(curvature, g, this->hessian_map, this->regularise, p))
        Rcpp::stop("ilike::newton: the Hessian of the objective is not finite, or (hessian_map = shift) not definite enough.");
    }
    else
    {
      // lbfgs: the pair from the last step (y = g_last - g, the change in
      // the gradient of -l), kept when s'y > 0, then the two-loop direction
      double pairs = state(lbfgs_base - 2);
      const bool have_last = (state(lbfgs_base - 1) > 0.0);
      arma::mat S = arma::reshape(state.subvec(lbfgs_base + 2*n, lbfgs_base + 2*n + memory_size*n - 1), n, memory_size);
      arma::mat Y = arma::reshape(state.subvec(lbfgs_base + 2*n + memory_size*n, lbfgs_base + 2*n + 2*memory_size*n - 1), n, memory_size);
      if (have_last)
      {
        const arma::colvec s_last = state.subvec(lbfgs_base + n, lbfgs_base + 2*n - 1);
        const arma::colvec y_last = state.subvec(lbfgs_base, lbfgs_base + n - 1) - g;
        if (arma::dot(s_last, y_last) > 1e-10*arma::norm(s_last)*arma::norm(y_last))
        {
          if (pairs >= double(memory_size))
          {
            if (memory_size > 1)
            {
              S.cols(0, memory_size - 2) = S.cols(1, memory_size - 1);
              Y.cols(0, memory_size - 2) = Y.cols(1, memory_size - 1);
            }
            pairs = double(memory_size) - 1.0;
          }
          S.col(arma::uword(pairs)) = s_last;
          Y.col(arma::uword(pairs)) = y_last;
          pairs = pairs + 1.0;
        }
      }
      const arma::uword used = arma::uword(pairs);
      if (used > 0)
        p = lbfgs_direction(S.cols(0, used - 1), Y.cols(0, used - 1), g);
      if ((used == 0) || !p.is_finite() || !(arma::dot(g, p) > 0.0))
      {
        // no pairs yet (or a direction that does not ascend): the gradient,
        // scaled to length 1 for the first trial
        pairs = 0.0;
        const double length = arma::norm(g);
        p = (length > 0.0) ? arma::colvec(g/length) : g;
      }
      state(lbfgs_base - 2) = pairs;
      state.subvec(lbfgs_base + 2*n, lbfgs_base + 2*n + memory_size*n - 1) = arma::vectorise(S);
      state.subvec(lbfgs_base + 2*n + memory_size*n, lbfgs_base + 2*n + 2*memory_size*n - 1) = arma::vectorise(Y);
    }
    const double f0 = this->objective_at(particle, current, z);
    if (!std::isfinite(f0))
      Rcpp::stop(std::string(this->name()) + ": the objective is not finite at the current point.");
    double t = 1.0, value = -arma::datum::inf;
    int halvings = 0;
    auto trial = [&](double s) { return this->objective_at(particle, current, z + s*p); };
    const bool found = (arma::norm(p) > 0.0) &&
      backtracking_search(trial, f0, arma::dot(g, p), 1e-4, 1e-12*std::fabs(f0), t, value, halvings);
    arma::colvec next_z = found ? arma::colvec(z + t*p) : z;
    keep(next_z); // (C1768)
    state(0) = k + 1.0;
    state(1) = found ? t : 0.0;
    state(2) = arma::norm(g);
    state(3) = found ? 0.0 : 2.0; // 2: stalled (no step raises l), the end for converged(…)
    if (newton)
      state(header + n*n) = double(halvings);
    else
    {
      state(header) = double(halvings);
      state(lbfgs_base - 1) = found ? 1.0 : 0.0;
      state.subvec(lbfgs_base, lbfgs_base + n - 1) = g;
      state.subvec(lbfgs_base + n, lbfgs_base + 2*n - 1) = next_z - z;
    }
    Parameters moved;
    moved.set_stacked(this->variable, next_z, current);
    Particle next = this->proposed_from(particle, moved, new_outputs_index);
    keep_move_state(next, this->key, state);
    return next;
  }

  const double a = this->rate_at(k);
  arma::colvec next_z;
  bool blocked = false;
  if (adam)
  {
    arma::colvec m = state.subvec(header, header + n - 1), v = state.subvec(header + n, header + 2*n - 1);
    if (this->amsgrad)
    {
      arma::colvec v_max = state.subvec(header + 2*n, header + 3*n - 1);
      next_z = z + a*adam_direction(m, v, g, k, this->beta1, this->beta2, this->epsilon, &v_max);
      state.subvec(header + 2*n, header + 3*n - 1) = v_max;
    }
    else
      next_z = z + a*adam_direction(m, v, g, k, this->beta1, this->beta2, this->epsilon);
    state.subvec(header, header + n - 1) = m;
    state.subvec(header + n, header + 2*n - 1) = v;
  }
  else if (newton)
  {
    // (2.1b) the running mean of the estimates (hessian_initial: h I as one
    // estimate; hessian_memory: weights 1/min(count, m)); exact: itself
    arma::mat mean = arma::reshape(state.subvec(header, header + n*n - 1), n, n);
    if (this->hessian_model)
      mean = curvature;
    else
    {
      double count = k + 1.0;
      if (this->hessian_initial > 0.0)
      {
        if (fresh)
          mean = this->hessian_initial*arma::eye(n, n);
        count = count + 1.0;
      }
      const double w = 1.0/std::min(count, this->memory);
      mean = (1.0 - w)*mean + w*curvature;
    }
    state.subvec(header, header + n*n - 1) = arma::vectorise(mean);
    arma::colvec eigenvalues;
    // (R) a Jacobian's mean is not symmetric: its extreme singular values
    if (this->hessian_map == HessianMap::jacobian)
    {
      if (arma::svd(eigenvalues, mean))
      {
        state(4) = eigenvalues.min();
        state(5) = eigenvalues.max();
      }
      else
        state(4) = state(5) = arma::datum::nan;
    }
    else if (arma::eig_sym(eigenvalues, mean))
    {
      state(4) = eigenvalues.min();
      state(5) = eigenvalues.max();
    }
    else
      state(4) = state(5) = arma::datum::nan;
    if (double(this->warmup) > k)
      next_z = z + Gain{this->warmup_rate, this->offset, this->decay}.at(k)*g; // guideline 1: first-order steps while Hbar accumulates
    else
    {
      // (2.1a) with the map M of guideline 2 (stochastic_approximation.h);
      // shift blocks the step when Hbar + delta I is not positive definite
      arma::colvec step;
      if (curvature_step(mean, g, this->hessian_map, this->regularise, step))
        next_z = z + a*step;
      else if (this->hessian_map == HessianMap::shift)
      {
        blocked = true;
        next_z = z;
      }
      else
        Rcpp::stop("ilike::newton: the Hessian estimate is not finite.");
    }
  }
  else
  {
    const arma::mat &C = this->proposal_info.begin()->second.get_covariance();
    // (Z4) sign = true: along sign(g), each element's step at most a C_ii
    const arma::colvec direction = this->sign ? arma::colvec(arma::sign(g)) : g;
    if (C.n_rows == 1)
      next_z = z + (a*C(0, 0))*direction;
    else
    {
      check_proposal_size(this->variable, n, C.n_rows, "mass");
      next_z = z + a*(C*direction);
    }
  }
  if (!next_z.is_finite())
    Rcpp::stop(std::string(this->name()) + ": the path left the finite numbers (try a smaller rate).");

  // guideline 5: 5a, a step too long; 5b, a step that lowers l by more
  // than block_objective (block_repeats pairs at common random numbers)
  if (!blocked && exceeds(next_z - z, this->block_step))
    blocked = true;
  if (!blocked && !std::isnan(this->block_objective))
  {
    CommonRandomNumbers pairs(particle, true);
    double difference = 0.0;
    for (size_t q = 0; q < this->block_repeats; ++q)
    {
      pairs.save();
      const double after = this->spsa_objective_at(particle, current, this->variable, next_z);
      pairs.restore();
      const double before = this->spsa_objective_at(particle, current, this->variable, z);
      difference = difference + (after - before);
    }
    if (difference/double(this->block_repeats) < -this->block_objective)
      blocked = true;
  }
  if (blocked)
    next_z = z;
  keep(next_z); // (C1768)

  state(0) = k + 1.0;
  state(1) = a;
  state(2) = arma::norm(g);
  state(3) = blocked ? 1.0 : 0.0;

  Parameters moved;
  moved.set_stacked(this->variable, next_z, current);
  Particle next = this->proposed_from(particle, moved, new_outputs_index);
  keep_move_state(next, this->key, state);
  return next;
}

void OptimiserProposalKernel::diagnostic_names(std::vector<std::string> &names) const
{
  if (this->searching())
  {
    // (E) the step length t, the line search's halvings, and whether stalled
    names = {"gradient_norm", "step", "halvings", "stalled"};
    if (this->method == Method::newton)
    {
      names.push_back("curvature_min");
      names.push_back("curvature_max");
    }
    return;
  }
  names = {"gradient_norm", "rate"};
  if (this->blocking() || ((this->method == Method::newton) && (this->hessian_map == HessianMap::shift)))
    names.push_back("blocked");
  if (this->method == Method::newton)
  {
    names.push_back("curvature_min");
    names.push_back("curvature_max");
  }
}

void OptimiserProposalKernel::fill_diagnostics(const Particle &moved, double* row) const
{
  std::vector<std::string> names;
  this->diagnostic_names(names);
  for (size_t i = 0; i < names.size(); ++i)
    row[i] = arma::datum::nan;
  if (moved.move_state == NULL)
    return;
  const std::vector<std::string> keys = moved.move_state->get_vector_variables();
  if (std::find(keys.begin(), keys.end(), this->key) == keys.end())
    return;
  const arma::mat &state = (*moved.move_state)[this->key];
  if (state.n_elem < header)
    return;
  size_t i = 0;
  if (this->searching())
  {
    const arma::uword n = (this->method == Method::newton) ? arma::uword(std::sqrt(double(state.n_elem - header - 1)) + 0.5) : 0;
    row[i++] = state(2);
    row[i++] = state(1);
    row[i++] = (this->method == Method::newton) ? state(header + n*n) : state(header);
    row[i++] = (state(3) == 2.0) ? 1.0 : 0.0;
    if (this->method == Method::newton)
    {
      row[i++] = state(4);
      row[i++] = state(5);
    }
    return;
  }
  row[i++] = state(2);
  row[i++] = state(1);
  if (names.size() > i && names[i] == "blocked")
    row[i++] = state(3);
  if (this->method == Method::newton)
  {
    row[i++] = state(4);
    row[i++] = state(5);
  }
}

}
