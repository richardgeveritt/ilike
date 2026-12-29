#include <cmath>
#include "hooks.h"
#include <algorithm>
#include "held_parameter_update.h"
#include "index.h"
#include "vector_index.h"
#include "particles.h"
#include "particle.h"
#include "move_output.h"
#include "factor_variables.h"
#include "local_metric.h"
#include "distributions.h"
#include "transform.h"
#include "chunk_parallel.h"
#include "subsampled_gradient.h"
#include "custom_distribution_factor.h"
#include "vector_factor_variables.h"
#include "likelihood_estimator_output.h"

namespace ilike
{

// --- the shared part: theta held, its start, its path ---------------------------

HeldParameterUpdate::HeldParameterUpdate(const std::vector<Element> &elements_in, Index* index_in)
  : elements(elements_in), index(index_in)
{
  for (const Element &e : this->elements)
    if (std::find(this->variable_names.begin(), this->variable_names.end(), e.variable) == this->variable_names.end())
      this->variable_names.push_back(e.variable);
}

HeldParameterUpdate::~HeldParameterUpdate()
{
}

HeldParameterUpdate::HeldParameterUpdate(const HeldParameterUpdate &another)
  : elements(another.elements), variable_names(another.variable_names),
    index(another.index ? another.index->duplicate() : NULL), step(another.step),
    path_rows(another.path_rows), gain_values(another.gain_values), burnin_steps(another.burnin_steps),
    maximum_steps(another.maximum_steps), information_generations(another.information_generations),
    stop_z(another.stop_z), stop_window(another.stop_window), window_means(another.window_means), window_variances(another.window_variances),
    holding(another.holding), done(another.done), score_stop_hit(another.score_stop_hit),
    held_value(another.held_value), information_sum(another.information_sum),
    information_estimates(another.information_estimates), held_calls(another.held_calls),
    information_message(another.information_message), ratio(another.ratio), ratio_cess(another.ratio_cess),
    log_evidence_values(another.log_evidence_values), schedule_values(another.schedule_values),
    fraction_values(another.fraction_values), averaged_information(another.averaged_information),
    louis_second(another.louis_second), louis_first(another.louis_first), louis_rows(another.louis_rows),
    information_terms(another.information_terms), information_error(another.information_error),
    standard_error_error(another.standard_error_error),
    parallel_population(another.parallel_population), threads(another.threads),
    transform(another.transform ? another.transform->duplicate() : NULL), stacked_name(another.stacked_name), shapes(another.shapes),
    transformed_shapes(another.transformed_shapes),
    left_out(another.left_out ? another.left_out->duplicate() : NULL), left_out_change(another.left_out_change),
    start_prior(another.start_prior), removed_prior(another.removed_prior), mirror(another.mirror)
{
}

void HeldParameterUpdate::set_theta(Parameters &schedule_parameters, const arma::rowvec &theta) const
{
  for (size_t j = 0; j < this->elements.size(); ++j)
  {
    const Element &e = this->elements[j];
    schedule_parameters[e.variable](e.row, e.column) = theta(j);
  }
}

arma::rowvec HeldParameterUpdate::average() const
{
  // (the rule maximise() used in R: the rows r = 0..steps with
  // r > burnin + (steps - burnin)/2, or the last row if there are none)
  const size_t rows = this->path_rows.size();
  if (rows == 0)
    return arma::rowvec();
  const double steps = double(rows - 1);
  const double from = double(this->burnin_steps) + (steps - double(this->burnin_steps))/2.0;
  // ((C916) on the transformed scale, of its size)
  arma::rowvec total((this->transform ? this->to_transformed(this->path_rows[0]) : this->path_rows[0]).n_elem, arma::fill::zeros);
  size_t count = 0;
  // ((ML1b) with a transform, the mean on the transformed scale, mapped back)
  for (size_t r = 0; r < rows; ++r)
    if (double(r) > from)
    {
      total = total + (this->transform ? this->to_transformed(this->path_rows[r]) : this->path_rows[r]);
      count = count + 1;
    }
  if (count == 0)
    return this->path_rows.back();
  return this->transform ? this->from_transformed(total/double(count)) : arma::rowvec(total/double(count));
}

// --- (ML1b) theta's elements on the transformed scale ------------------------

void HeldParameterUpdate::for_particles(size_t n, const std::function<void(size_t)> &body) const
{
  // (ML1c) body(i) for each particle: in chunks run in parallel when the
  // SMC's factors may be evaluated by several threads at once (set by
  // set_parallel); each i writes only its own results, so the order does not
  // matter
  if (!this->parallel_population || (n < 2))
  {
    for (size_t i = 0; i < n; ++i)
      body(i);
    return;
  }
  const size_t B = std::max<size_t>(1, std::min<size_t>(64, n/(4*std::max<size_t>(1, this->threads)) + 1));
  const size_t K = (n + B - 1)/B;
  run_chunk_groups(0, K, true, this->threads, [&](size_t group, size_t first_chunk, size_t end_chunk)
  {
    for (size_t k = first_chunk; k < end_chunk; ++k)
      for (size_t i = k*B; i < std::min(n, (k + 1)*B); ++i)
        body(i);
  });
}

void HeldParameterUpdate::set_transform(Transform* transform_in)
{
  this->transform.reset(transform_in);
  this->stacked_name.clear();
  for (const std::string &v : this->variable_names)
    this->stacked_name = this->stacked_name + (this->stacked_name.empty() ? "" : ";") + v;
}

Parameters HeldParameterUpdate::as_parameters(const arma::rowvec &theta) const
{
  return this->as_parameters_shaped(theta, this->shapes);
}

Parameters HeldParameterUpdate::as_parameters_shaped(const arma::rowvec &theta,
                                                     const std::vector<std::pair<arma::uword, arma::uword>> &shapes_in) const
{
  // (the elements are every element of each variable, the variables in
  // order, each column by column: the shapes kept at the start, on the
  // model's scale or (C916) the transformed one)
  Parameters out;
  arma::uword at = 0;
  for (size_t v = 0; v < this->variable_names.size(); ++v)
  {
    const arma::uword rows = shapes_in[v].first, cols = shapes_in[v].second;
    arma::mat value(rows, cols);
    for (arma::uword k = 0; k < rows*cols; ++k)
      value(k) = theta(at + k);
    at = at + rows*cols;
    out[this->variable_names[v]] = value;
  }
  return out;
}

arma::rowvec HeldParameterUpdate::as_row(const Parameters &parameters) const
{
  // ((C916) sized by the values: on a transformed scale a variable may have
  // fewer elements than on the model's)
  arma::uword total = 0;
  for (const std::string &v : this->variable_names)
    total = total + parameters.find_vector(v)->n_elem;
  arma::rowvec out(total);
  arma::uword at = 0;
  for (const std::string &v : this->variable_names)
  {
    const arma::mat* value = parameters.find_vector(v);
    for (arma::uword k = 0; k < value->n_elem; ++k)
      out(at + k) = (*value)(k);
    at = at + value->n_elem;
  }
  return out;
}

arma::rowvec HeldParameterUpdate::to_transformed(const arma::rowvec &theta) const
{
  return this->as_row(this->transform->transform(this->as_parameters(theta)));
}

arma::rowvec HeldParameterUpdate::from_transformed(const arma::rowvec &z) const
{
  return this->as_row(this->transform->inverse_transform(this->as_parameters_shaped(z, this->transformed_shapes)));
}

arma::rowvec HeldParameterUpdate::point_along(const arma::rowvec &from, const arma::rowvec &to, double t) const
{
  // (ML4) the ratio cap's path: a straight line, on the transformed scale
  // with a transform (so that it stays inside the support)
  // (C915) with a mirror map, the line in the dual coordinate
  if (!this->mirror.empty())
  {
    const arma::rowvec a = this->to_dual(from);
    return this->from_dual(a + t*(this->to_dual(to) - a));
  }
  if (!this->transform)
    return from + t*(to - from);
  const arma::rowvec a = this->to_transformed(from);
  return this->from_transformed(a + t*(this->to_transformed(to) - a));
}

std::vector<arma::uword> HeldParameterUpdate::element_positions(Parameters &schedule_parameters, arma::uword &total) const
{
  // the stacked gradient (each variable column-major, in the variables'
  // order) of a particle, and the elements' positions in it
  std::vector<arma::uword> offsets;
  total = 0;
  for (const std::string &name : this->variable_names)
  {
    offsets.push_back(total);
    total = total + schedule_parameters[name].n_elem;
  }
  std::vector<arma::uword> position(this->elements.size());
  for (arma::uword j = 0; j < this->elements.size(); ++j)
  {
    const Element &e = this->elements[j];
    size_t v = std::find(this->variable_names.begin(), this->variable_names.end(), e.variable) - this->variable_names.begin();
    const arma::mat &value = schedule_parameters[e.variable];
    position[j] = offsets[v] + e.column*value.n_rows + e.row;
  }
  return position;
}

void HeldParameterUpdate::population_derivatives(Particles &generation, Parameters &schedule_parameters, const arma::colvec &weights,
                                                 bool hessians, arma::mat &scores, arma::colvec &mean_score, arma::mat &mean_hessian,
                                                 const std::string &who, bool with_gradients) const
{
  const size_t n = generation.size();
  const arma::uword d = this->elements.size();
  arma::uword total = 0;
  std::vector<arma::uword> position = this->element_positions(schedule_parameters, total);
  scores = arma::mat(n, d, arma::fill::zeros);
  mean_score = arma::colvec(d, arma::fill::zeros);
  mean_hessian = arma::mat(d, d, arma::fill::zeros);
  for (size_t i = 0; i < n; ++i)
    if (!generation[i]->back().factor_variables)
      ilike::stop(who + ": a particle has no factors.");
  // (ML1c) each particle's gradient (and Hessian) evaluated, in parallel when
  // allowed; the weighted sums made afterwards in the particles' order, so
  // that the results do not depend on it
  std::vector<arma::mat> particle_hessians(hessians ? n : 0);
  this->for_particles(n, [&](size_t i)
  {
    Particle &particle = generation[i]->back();
    if (!with_gradients)
    {
      // ((ML1d) the Hessians only)
      if (hessians)
        particle_hessians[i] = particle.factor_variables->direct_get_hessian_of_log_at(this->index.get(), this->variable_names,
                                                                                       particle.parameters);
      return;
    }
    std::vector<arma::mat> gradients = particle.factor_variables->direct_get_gradients_of_log_at(this->index.get(), this->variable_names,
                                                                                                particle.parameters);
    arma::colvec stacked(total);
    arma::uword at = 0;
    for (const arma::mat &g : gradients)
    {
      stacked.subvec(at, at + g.n_elem - 1) = arma::vectorise(g);
      at = at + g.n_elem;
    }
    for (arma::uword j = 0; j < d; ++j)
      scores(i, j) = stacked(position[j]);
    if (hessians)
      particle_hessians[i] = particle.factor_variables->direct_get_hessian_of_log_at(this->index.get(), this->variable_names,
                                                                                     particle.parameters);
  });
  for (size_t i = 0; i < n; ++i)
  {
    for (arma::uword j = 0; j < d; ++j)
      mean_score(j) = mean_score(j) + weights(i)*scores(i, j);
    if (hessians)
    {
      const arma::mat &h = particle_hessians[i];
      for (arma::uword j = 0; j < d; ++j)
        for (arma::uword k = 0; k < d; ++k)
          mean_hessian(j, k) = mean_hessian(j, k) + weights(i)*h(position[j], position[k]);
    }
  }
  // (C896) objective = likelihood: the prior's derivatives taken from each
  // particle's (theta is shared, so the same for every particle: the scores'
  // spread, and so Louis' second term, is unchanged)
  if (this->removed_prior)
  {
    arma::colvec g;
    arma::mat h;
    this->removed_derivatives(schedule_parameters, position, total, hessians, g, h);
    if (with_gradients)
    {
      scores.each_row() -= g.t();
      mean_score = mean_score - g*arma::accu(weights);
    }
    if (hessians)
      mean_hessian = mean_hessian - h*arma::accu(weights);
  }
  if (!mean_score.is_finite())
    ilike::stop(who + ": the particles' gradient of the log density in " + this->elements[0].variable + " is not finite.");
}

bool HeldParameterUpdate::score_test(const arma::mat &scores, const arma::colvec &weights)
{
  // (ML3) each step: every element's weighted mean score and the square of
  // its standard error, sd_W / sqrt(ESS). The test is on the window of the
  // last m steps: the mean of their mean scores within z of its standard
  // error, sqrt(sum of the squared standard errors)/m (the steps taken as
  // independent: with moves that mix slowly the steps are correlated, the
  // standard error is too small, and the rule stops later). A test on each
  // step alone ("m in a row") almost never passes at the maximum: theta's own
  // jitter makes each step's statistic about N(0, 1.3).
  const double ess = 1.0/arma::accu(arma::square(weights));
  const arma::uword d = scores.n_cols;
  arma::colvec means(d), variances(d);
  for (arma::uword j = 0; j < d; ++j)
  {
    const arma::colvec s = scores.col(j);
    means(j) = arma::dot(weights, s);
    variances(j) = arma::dot(weights, arma::square(s - means(j)))/ess;
  }
  this->window_means.push_back(means);
  this->window_variances.push_back(variances);
  if (this->window_means.size() > this->stop_window)
  {
    this->window_means.erase(this->window_means.begin());
    this->window_variances.erase(this->window_variances.begin());
  }
  if (this->window_means.size() < this->stop_window)
    return false;
  const double m = double(this->stop_window);
  for (arma::uword j = 0; j < d; ++j)
  {
    double mean = 0.0, variance = 0.0;
    for (size_t k = 0; k < this->window_means.size(); ++k)
    {
      mean = mean + this->window_means[k](j);
      variance = variance + this->window_variances[k](j);
    }
    mean = mean/m;
    const double se = std::sqrt(variance)/m;
    if (!(std::abs(mean) < this->stop_z*se) && !((se == 0.0) && (mean == 0.0)))
      return false;
  }
  return true;
}

void HeldParameterUpdate::set_weighting_index(const Index* weighting)
{
  std::vector<size_t> outside;
  for (auto i = this->index->begin(); i != this->index->end(); ++i)
  {
    bool inside = false;
    if (weighting != NULL)
      for (auto j = weighting->begin(); j != weighting->end(); ++j)
        if (*j == *i)
          inside = true;
    if (!inside)
      outside.push_back(*i);
  }
  if (outside.empty())
    this->left_out.reset();
  else
    this->left_out.reset(new VectorIndex(outside));
}

// (C915) the mirror maps' dual coordinates, element by element (an
// entropic block: its consecutive elements, log p, and back by normalising)
arma::rowvec HeldParameterUpdate::to_dual(const arma::rowvec &theta) const
{
  arma::rowvec u = theta;
  for (size_t j = 0; j < this->mirror.size(); ++j)
  {
    const Mirror &m = this->mirror[j];
    const double t = theta(j);
    if (m.kind == 1)
      u(j) = (std::isfinite(m.upper) ? 1.0/(m.upper - t) : 0.0) - (std::isfinite(m.lower) ? 1.0/(t - m.lower) : 0.0);
    else if (m.kind == 2)
      u(j) = std::log(t);
  }
  return u;
}

arma::rowvec HeldParameterUpdate::from_dual(const arma::rowvec &u) const
{
  arma::rowvec theta = u;
  for (size_t j = 0; j < this->mirror.size(); ++j)
  {
    const Mirror &m = this->mirror[j];
    if (m.kind == 1)
    {
      const double v = u(j);
      const bool low = std::isfinite(m.lower), high = std::isfinite(m.upper);
      if (low && high)
      {
        // 1/(1 - q) - 1/q = w u for t = a + w q: q = 2/((2 - w u) + sqrt((w u)^2 + 4))
        // (the root in (0, 1), in a form without cancellation)
        const double w = m.upper - m.lower, x = w*v;
        theta(j) = m.lower + w*(2.0/((2.0 - x) + std::sqrt(x*x + 4.0)));
      }
      else if (low)
        theta(j) = (v < 0.0) ? m.lower - 1.0/v : arma::datum::nan; // (u = -1/(t - a) < 0)
      else if (high)
        theta(j) = (v > 0.0) ? m.upper - 1.0/v : arma::datum::nan; // (u = 1/(b - t) > 0)
    }
    else if (m.kind == 2)
    {
      size_t last = j;
      while ((last + 1 < this->mirror.size()) && (this->mirror[last + 1].kind == 2) &&
             (this->elements[last + 1].variable == this->elements[j].variable))
        ++last;
      const arma::rowvec block = u.subvec(j, last);
      const arma::rowvec e = arma::exp(block - block.max());
      theta.subvec(j, last) = e/arma::accu(e);
      j = last;
    }
  }
  return theta;
}

arma::rowvec HeldParameterUpdate::dual_scale(const arma::rowvec &theta) const
{
  arma::rowvec scale(theta.n_elem, arma::fill::ones);
  for (size_t j = 0; j < this->mirror.size(); ++j)
  {
    const Mirror &m = this->mirror[j];
    const double t = theta(j);
    if (m.kind == 1)
      scale(j) = (std::isfinite(m.upper) ? 1.0/((m.upper - t)*(m.upper - t)) : 0.0) +
                 (std::isfinite(m.lower) ? 1.0/((t - m.lower)*(t - m.lower)) : 0.0);
    else if (m.kind == 2)
      scale(j) = 1.0/t;
  }
  return scale;
}

// (C896) objective = likelihood: the held variables' own prior, left out
void HeldParameterUpdate::set_removed_prior(CustomDistributionFactor* prior_in)
{
  this->removed_prior.reset(prior_in);
}

double HeldParameterUpdate::removed_log_prior(const Parameters &at) const
{
  if (!this->removed_prior)
    return 0.0;
  return this->removed_prior->distribution_evaluate(at);
}

// its gradient in theta's elements (and, with hessian, its second
// derivatives), in the order of the elements
void HeldParameterUpdate::removed_derivatives(const Parameters &at, const std::vector<arma::uword> &position, arma::uword total,
                                              bool hessian, arma::colvec &gradient, arma::mat &second) const
{
  const arma::uword d = this->elements.size();
  gradient = arma::colvec(d, arma::fill::zeros);
  if (hessian)
    second = arma::mat(d, d, arma::fill::zeros);
  if (!this->removed_prior)
    return;
  std::vector<arma::uword> offsets;
  arma::colvec stacked(total);
  arma::uword offset = 0;
  for (const std::string &v : this->variable_names)
  {
    if (!this->removed_prior->gradient_available(v))
      ilike::stop("objective = likelihood: the gradient of the prior of " + v + " is not available, so it cannot be left out of the "
                 "gradient (write its prior with distributions whose gradients ilike generates).");
    const arma::mat g = this->removed_prior->distribution_evaluate_gradient(v, at);
    offsets.push_back(offset);
    stacked.subvec(offset, offset + g.n_elem - 1) = arma::vectorise(g);
    offset = offset + g.n_elem;
  }
  for (arma::uword j = 0; j < d; ++j)
    gradient(j) = stacked(position[j]);
  if (!hessian)
    return;
  arma::mat full(total, total);
  for (size_t a = 0; a < this->variable_names.size(); ++a)
    for (size_t b = 0; b < this->variable_names.size(); ++b)
    {
      const arma::mat block = this->removed_prior->evaluate_second_gradient(this->variable_names[a], this->variable_names[b], at);
      full.submat(offsets[a], offsets[b], offsets[a] + block.n_rows - 1, offsets[b] + block.n_cols - 1) = block;
    }
  for (arma::uword j = 0; j < d; ++j)
    for (arma::uword k = 0; k < d; ++k)
      second(j, k) = full(position[j], position[k]);
}

double HeldParameterUpdate::step_fraction(Particles &generation, Parameters &schedule_parameters, const arma::rowvec &from,
                                          const arma::rowvec &proposed)
{
  // (ML4) the whole increment of particle i at fraction t: the annealing's
  // (the generation's incremental log weight, at the current theta) plus
  // the change of the update's factors (the only ones reading theta) from
  // theta to theta + t (proposed - theta). Its conditional ESS, as a fraction
  // of the particles, with W the previous generation's normalised weights:
  // (sum W w)^2 / sum W w^2. t = 1 if that keeps it at least ratio_cess;
  // otherwise t is halved until it does, then bisected between t and 2t
  // (a halving first: the cap can be orders of magnitude below the gain, so
  // a bisection on [0, 1] alone would not reach it). 0 if even theta's
  // smallest step does not (the annealing's increment alone is below it).
  const size_t n = generation.size();
  arma::colvec previous = generation.previous_normalised_log_weights;
  arma::colvec increment = generation.incremental_log_weights;
  if ((previous.n_elem != n) || !previous.is_finite())
    previous = arma::colvec(n, arma::fill::zeros);
  if (increment.n_elem != n)
    increment = arma::colvec(n, arma::fill::zeros);
  {
    const double largest = previous.max();
    previous = previous - (largest + std::log(arma::accu(arma::exp(previous - largest))));
  }
  arma::colvec base(n);
  this->for_particles(n, [&](size_t i) { base(i) = generation[i]->back().evaluate_likelihoods(this->index.get()); });
  auto cess_at = [&](double t) {
    this->set_theta(schedule_parameters, this->point_along(from, proposed, t));
    arma::colvec log_w(n);
    this->for_particles(n, [&](size_t i)
    {
      log_w(i) = increment(i) + generation[i]->back().evaluate_likelihoods(this->index.get()) - base(i);
    });
    this->set_theta(schedule_parameters, from);
    // (non-finite: -inf for a particle the step leaves outside the support)
    for (size_t i = 0; i < n; ++i)
      if (std::isnan(log_w(i)))
        log_w(i) = -arma::datum::inf;
    const double largest = log_w.max();
    if (!std::isfinite(largest))
      return 0.0;
    const arma::colvec a = previous + (log_w - largest);
    const double first = arma::accu(arma::exp(a));
    const double second = arma::accu(arma::exp(a + (log_w - largest)));
    return (second > 0.0) ? first*first/second : 0.0;
  };
  const double c = this->ratio_cess;
  if (cess_at(1.0) >= c)
    return 1.0;
  double t = 0.5;
  bool found = false;
  for (size_t k = 0; k < 50; ++k, t = t/2.0)
    if (cess_at(t) >= c)
    {
      found = true;
      break;
    }
  if (!found)
    return 0.0;
  double low = t, high = 2.0*t;
  for (size_t k = 0; k < 12; ++k)
  {
    const double middle = (low + high)/2.0;
    if (cess_at(middle) >= c)
      low = middle;
    else
      high = middle;
  }
  return low;
}

void HeldParameterUpdate::finish_averaged_information()
{
  // (ML3b) I = -G + Delta Delta^T, from the steps' terms G_k = sum W (H + psi
  // psi^T) and Delta_k = psibar. SAEM (its gain averages): Delyon, Lavielle &
  // Moulines' recursion, G <- G + gamma_k (G_k - G), with SAEM's gains. The
  // score step (its gain is a step size): the plain mean over the rows of
  // theta's average (those after burnin + (steps - burnin)/2), or the last
  // row's terms if none is there.
  const size_t n = this->louis_rows.size();
  if (n == 0)
  {
    if (this->information_message.empty())
      this->information_message = "information = averaged: no step's particles were recorded.";
    return;
  }
  arma::mat G;
  arma::colvec Delta;
  size_t used = 0;
  arma::colvec weights(n, arma::fill::zeros); // (ML3c) each recorded step's weight in the estimate
  if (!this->gain_is_step())
  {
    for (size_t k = 0; k < n; ++k)
    {
      const double gamma = (k == 0) ? 1.0 : this->gain(this->louis_rows[k]);
      weights = (1.0 - gamma)*weights;
      weights(k) = gamma;
      if (k == 0)
      {
        G = this->louis_second[k];
        Delta = this->louis_first[k];
      }
      else
      {
        G = G + gamma*(this->louis_second[k] - G);
        Delta = Delta + gamma*(this->louis_first[k] - Delta);
      }
    }
    used = n;
  }
  else
  {
    const double steps = double(this->path_rows.size() - 1);
    const double from = double(this->burnin_steps) + (steps - double(this->burnin_steps))/2.0;
    for (size_t k = 0; k < n; ++k)
      if (double(this->louis_rows[k]) > from)
      {
        weights(k) = 1.0;
        if (used == 0)
        {
          G = this->louis_second[k];
          Delta = this->louis_first[k];
        }
        else
        {
          G = G + this->louis_second[k];
          Delta = Delta + this->louis_first[k];
        }
        used = used + 1;
      }
    if (used == 0)
    {
      G = this->louis_second.back();
      Delta = this->louis_first.back();
      weights(n - 1) = 1.0;
      used = 1;
    }
    else
    {
      G = G/double(used);
      Delta = Delta/double(used);
    }
    weights = weights/arma::accu(weights);
  }
  this->information_sum = -G + Delta*Delta.t();
  this->information_estimates = used;
  // (ML3c) the estimate linearised in each step's terms: dI_k = -(G_k - G) +
  // (Delta_k - Delta) Delta^T + Delta (Delta_k - Delta)^T, for the steps with
  // weight (SAEM's: none in the burn-in, where the gain 1 restarts the
  // average)
  std::vector<arma::mat> deviations;
  std::vector<double> kept;
  for (size_t k = 0; k < n; ++k)
    if (weights(k) > 0.0)
    {
      const arma::colvec d = this->louis_first[k] - Delta;
      deviations.push_back(-(this->louis_second[k] - G) + d*Delta.t() + Delta*d.t());
      kept.push_back(weights(k));
    }
  this->monte_carlo_error(deviations, arma::colvec(kept));
}

void HeldParameterUpdate::monte_carlo_error(const std::vector<arma::mat> &deviations, const arma::colvec &weights)
{
  // (ML3c) an estimate sum_k w_k z_k of a sequence z_k (here deviations,
  // linear in the terms): Var = sigma^2 sum w_k^2, sigma^2 the sequence's
  // long-run variance by batch means (batches of floor(sqrt(n)) terms when n
  // >= 16, else single terms, taken as independent): m times the variance of
  // the batch means. For I's elements, and, through I^-1 (when positive
  // definite), for the standard errors: d se_j = -(A dI A)_jj / (2 se_j), A =
  // I^-1. Empty when fewer than two batches.
  this->information_error.reset();
  this->standard_error_error.reset();
  const size_t n = deviations.size();
  if (n < 2)
    return;
  const size_t m = (n >= 16) ? size_t(std::floor(std::sqrt(double(n)))) : 1;
  const size_t B = n/m;
  if (B < 2)
    return;
  const double sum_w2 = arma::accu(arma::square(weights));
  auto long_run = [&](const std::vector<double> &z) {
    std::vector<double> means(B, 0.0);
    double all = 0.0;
    for (size_t b = 0; b < B; ++b)
    {
      for (size_t k = b*m; k < (b + 1)*m; ++k)
        means[b] = means[b] + z[k];
      means[b] = means[b]/double(m);
      all = all + means[b];
    }
    all = all/double(B);
    double v = 0.0;
    for (size_t b = 0; b < B; ++b)
      v = v + (means[b] - all)*(means[b] - all);
    return double(m)*v/double(B - 1);
  };
  const arma::uword d = this->information_sum.n_rows;
  this->information_error = arma::mat(d, d);
  std::vector<double> z(n);
  for (arma::uword i = 0; i < d; ++i)
    for (arma::uword j = 0; j < d; ++j)
    {
      for (size_t k = 0; k < n; ++k)
        z[k] = deviations[k](i, j);
      this->information_error(i, j) = std::sqrt(long_run(z)*sum_w2);
    }
  // A = J (J^T I J)^-1 J^T (J = I_d without constraints: A = I^-1); dA = -A
  // dI A as before, since J is fixed
  arma::mat A, restricted_inverse;
  const arma::mat J = this->constraint_basis();
  const arma::mat symmetric = 0.5*(this->information_sum + this->information_sum.t());
  const arma::mat restricted = J.t()*symmetric*J;
  arma::colvec eigenvalues = arma::eig_sym(0.5*(restricted + restricted.t()));
  if (!eigenvalues.is_finite() || (eigenvalues.min() <= 0.0) || !arma::inv_sympd(restricted_inverse, 0.5*(restricted + restricted.t())))
    return;
  A = J*restricted_inverse*J.t();
  this->standard_error_error = arma::colvec(d);
  for (arma::uword j = 0; j < d; ++j)
  {
    const double se = std::sqrt(A(j, j));
    for (size_t k = 0; k < n; ++k)
    {
      const arma::mat change = A*deviations[k]*A;
      z[k] = -change(j, j)/(2.0*se);
    }
    this->standard_error_error(j) = std::sqrt(long_run(z)*sum_w2);
  }
}

arma::mat HeldParameterUpdate::constraint_basis() const
{
  const arma::uword d = this->elements.size();
  std::vector<arma::colvec> columns;
  for (arma::uword j = 0; j < d; ++j)
  {
    if (this->elements[j].family != ConjugateFamily::dirichlet)
    {
      arma::colvec e(d, arma::fill::zeros);
      e(j) = 1.0;
      columns.push_back(e);
      continue;
    }
    arma::uword last = j;
    while ((last + 1 < d) && (this->elements[last + 1].family == ConjugateFamily::dirichlet) &&
           (this->elements[last + 1].variable == this->elements[j].variable))
      ++last;
    for (arma::uword k = j; k < last; ++k)
    {
      arma::colvec e(d, arma::fill::zeros);
      e(k) = 1.0;
      e(last) = -1.0;
      columns.push_back(e);
    }
    j = last;
  }
  arma::mat J(d, columns.size());
  for (size_t c = 0; c < columns.size(); ++c)
    J.col(c) = columns[c];
  return J;
}

std::vector<std::string> HeldParameterUpdate::labels() const
{
  std::vector<std::string> out;
  for (const Element &e : this->elements)
    out.push_back(e.label);
  return out;
}

arma::rowvec HeldParameterUpdate::current(const Parameters &schedule_parameters) const
{
  arma::rowvec row(this->elements.size());
  for (size_t j = 0; j < this->elements.size(); ++j)
  {
    const Element &e = this->elements[j];
    const arma::mat* value = schedule_parameters.find_vector(e.variable);
    row(j) = (*value)(e.row, e.column);
  }
  return row;
}

void HeldParameterUpdate::start(Parameters &schedule_parameters, const Parameters &start_values)
{
  for (const std::string &name : this->variable_names)
  {
    const arma::mat* value = start_values.find_vector(name);
    if (value == NULL)
      ilike::stop("no starting value for " + name + " (give it in maximise(…, initial_values = list(list(" + name + " = …))).");
    schedule_parameters[name] = *value;
  }
  for (const Element &e : this->elements)
  {
    const arma::mat &value = schedule_parameters[e.variable];
    if ((e.row >= value.n_rows) || (e.column >= value.n_cols))
      ilike::stop("the starting value of " + e.variable + " has too few elements for " + e.label + ".");
    this->check_start(e, value(e.row, e.column));
  }
  this->shapes.clear();
  for (const std::string &name : this->variable_names)
    this->shapes.emplace_back(schedule_parameters[name].n_rows, schedule_parameters[name].n_cols);
  // (C915) a mirror map's start: inside the bounds; a probability vector
  // positive, summing to 1
  if (!this->mirror.empty())
  {
    const arma::rowvec theta = this->current(schedule_parameters);
    for (size_t j = 0; j < this->mirror.size(); ++j)
    {
      const Mirror &m = this->mirror[j];
      if ((m.kind == 1) && !((theta(j) > m.lower) && (theta(j) < m.upper)))
        ilike::stop("pgd(…, mirror = log_barrier): the starting value of " + this->elements[j].label + " is not inside its bounds (" +
                   std::to_string(m.lower) + ", " + std::to_string(m.upper) + ").");
      if ((m.kind == 2) && !(theta(j) > 0.0))
        ilike::stop("pgd(…, mirror = entropic): the starting value of " + this->elements[j].label + " is not above 0.");
    }
    for (size_t j = 0; j < this->mirror.size(); ++j)
      if (this->mirror[j].kind == 2)
      {
        size_t last = j;
        while ((last + 1 < this->mirror.size()) && (this->mirror[last + 1].kind == 2) &&
               (this->elements[last + 1].variable == this->elements[j].variable))
          ++last;
        if (std::abs(arma::accu(theta.subvec(j, last)) - 1.0) > 1e-8)
          ilike::stop("pgd(…, mirror = entropic): the starting value of " + this->elements[j].variable + " does not sum to 1.");
        j = last;
      }
  }
  if (this->transform)
  {
    // (C916) the shapes on the transformed scale
    const Parameters transformed = this->transform->transform(this->as_parameters(this->current(schedule_parameters)));
    this->transformed_shapes.clear();
    for (const std::string &name : this->variable_names)
    {
      const arma::mat* value = transformed.find_vector(name);
      if (value == NULL)
        ilike::stop("pgd: the transform gives no value for " + name + ".");
      this->transformed_shapes.emplace_back(value->n_rows, value->n_cols);
    }
    const arma::rowvec z = this->to_transformed(this->current(schedule_parameters));
    if (!z.is_finite())
      ilike::stop("pgd: the starting values are outside the support the transform maps from (e.g. 0 or below for log).");
  }
  this->step = 0;
  this->path_rows.clear();
  this->gain_values.clear();
  this->path_rows.push_back(this->current(schedule_parameters));
  this->gain_values.push_back(arma::datum::nan);
}

void HeldParameterUpdate::update(RandomNumberGenerator &rng, Particles &generation, Parameters &schedule_parameters)
{
  if (!this->ratio)
  {
    this->update_theta(rng, generation, schedule_parameters);
    return;
  }
  // (ML4) with ratio weights: the change, for each particle, of the update's
  // factors that the SMC's weights leave out, from theta before the update to
  // theta after it (a step, or the move to the average after the steps)
  const size_t n = generation.size();
  const arma::rowvec before = this->current(schedule_parameters);
  this->update_theta(rng, generation, schedule_parameters);
  this->left_out_change = arma::colvec(n, arma::fill::zeros);
  const arma::rowvec after = this->current(schedule_parameters);
  if (arma::all(after == before))
    return;
  // (C896) objective = likelihood: the SMC's weights change with theta's
  // prior too (in its factors, or in the left-out change below); its change
  // taken off, the same for every particle, changes only the running
  // estimate of the normalising constant, to that of p(y | theta)
  if (this->removed_prior)
  {
    const double now = this->removed_log_prior(schedule_parameters);
    this->set_theta(schedule_parameters, before);
    const double then = this->removed_log_prior(schedule_parameters);
    this->set_theta(schedule_parameters, after);
    this->left_out_change.fill(-(now - then));
  }
  if (!this->left_out)
    return;
  std::vector<double> kept(n), kept_change(n);
  this->for_particles(n, [&](size_t i)
  {
    kept[i] = generation[i]->back().target_evaluated;
    kept_change[i] = generation[i]->back().evaluate_likelihoods(this->left_out.get());
  });
  this->set_theta(schedule_parameters, before);
  this->for_particles(n, [&](size_t i)
  {
    this->left_out_change(i) = this->left_out_change(i) + kept_change[i] - generation[i]->back().evaluate_likelihoods(this->left_out.get());
    generation[i]->back().target_evaluated = kept[i];
  });
  this->set_theta(schedule_parameters, after);
}

void HeldParameterUpdate::update_theta(RandomNumberGenerator &rng, Particles &generation, Parameters &schedule_parameters)
{
  const size_t n = generation.size();
  if ((n == 0) || this->done)
    return;
  // the population's normalised weights (equal: the generations are not
  // reweighted), and each particle's cached target, put back afterwards.
  // After resampling, the generation's normalised_log_weights are each 0
  // (weights summing to n, not 1), so the weights are divided by their sum
  // here: the score step's plain gradient is a mean, and was n times too
  // large without this (SAEM's mode and the Fisher-preconditioned step are
  // ratios, which the factor cancels in).
  // (ML4) with ratio weights the update is made after the next target's
  // weights (the annealing's increment, at the current theta): the
  // population then approximates that target with these
  arma::colvec weights;
  if (this->ratio && (generation.unnormalised_log_weights.n_elem == n))
  {
    const double largest = generation.unnormalised_log_weights.max();
    weights = std::isfinite(largest) ? arma::colvec(arma::exp(generation.unnormalised_log_weights - largest)) : arma::colvec();
  }
  else
    weights = arma::exp(generation.normalised_log_weights);
  const double sum = arma::accu(weights);
  if ( (weights.n_elem != n) || !std::isfinite(sum) || (sum <= 0.0) )
  {
    weights = arma::colvec(n);
    weights.fill(1.0/double(n));
  }
  else
    weights = weights/sum;
  std::vector<double> kept(n);
  for (size_t i = 0; i < n; ++i)
    kept[i] = generation[i]->back().target_evaluated;

  // (ML3) theta held at the average: a Louis estimate from each generation
  // but the first (whose particles were moved at the last step's theta)
  if (this->holding)
  {
    this->held_calls = this->held_calls + 1;
    if (this->held_calls > 1)
    {
      arma::mat scores, mean_hessian;
      arma::colvec mean_score;
      try
      {
        this->population_derivatives(generation, schedule_parameters, weights, true, scores, mean_score, mean_hessian,
                                     "the observed information");
      }
      catch (std::exception &problem)
      {
        // (no second derivatives, say: the run's answer stands, without
        // standard errors; maximise() warns with the message)
        this->information_message = problem.what();
        this->information_sum.reset();
        this->information_estimates = 0;
        this->done = true;
      }
      if (!this->done)
      {
        // I = -sum W H - [sum W psi psi^T - psibar psibar^T]
        arma::mat second = scores.t()*(scores.each_col() % weights) - mean_score*mean_score.t();
        arma::mat estimate = -mean_hessian - second;
        this->information_terms.push_back(estimate);
        if (this->information_estimates == 0)
          this->information_sum = estimate;
        else
          this->information_sum = this->information_sum + estimate;
        this->information_estimates = this->information_estimates + 1;
      }
    }
    this->set_theta(schedule_parameters, this->held_value);
    for (size_t i = 0; i < n; ++i)
      generation[i]->back().target_evaluated = kept[i];
    if (!this->done && (this->information_estimates >= this->information_generations))
    {
      this->information_sum = this->information_sum/double(this->information_estimates);
      this->done = true;
      // (ML3c) each generation's deviation from the mean, equal weights
      std::vector<arma::mat> deviations;
      for (const arma::mat &term : this->information_terms)
        deviations.push_back(term - this->information_sum);
      this->monte_carlo_error(deviations, arma::colvec(deviations.size(), arma::fill::value(1.0/double(deviations.size()))));
    }
    return;
  }

  // (ML3) converged(score = z, window = m): the test at the current theta,
  // from the population moved there (after SAEM's burn-in)
  // (ML3b) information = averaged: the two Louis terms of this population
  // (at the current theta, path row `step`), kept for the estimate at the end
  if (this->averaged_information && this->information_message.empty())
  {
    arma::mat scores, mean_hessian;
    arma::colvec mean_score;
    try
    {
      this->population_derivatives(generation, schedule_parameters, weights, true, scores, mean_score, mean_hessian,
                                   "the observed information");
      // sum W (H + psi psi^T) and psibar
      this->louis_second.push_back(mean_hessian + scores.t()*(scores.each_col() % weights));
      this->louis_first.push_back(mean_score);
      this->louis_rows.push_back(this->step);
    }
    catch (std::exception &problem)
    {
      this->information_message = problem.what();
      this->louis_second.clear();
      this->louis_first.clear();
      this->louis_rows.clear();
    }
  }
  bool stop_now = false;
  if ((this->stop_z > 0.0) && (this->step >= this->burnin_steps))
  {
    arma::mat scores, mean_hessian;
    arma::colvec mean_score;
    this->population_derivatives(generation, schedule_parameters, weights, false, scores, mean_score, mean_hessian, "converged(score = …)");
    if (this->score_test(scores, weights))
    {
      stop_now = true;
      this->score_stop_hit = true;
    }
  }

  if (!stop_now)
  {
    double gamma = this->gain(this->step);
    arma::rowvec proposed = this->propose(rng, generation, schedule_parameters, weights, gamma);
    // (ML4) the step shortened to keep the conditional ESS
    if (this->ratio)
    {
      const arma::rowvec from = this->current(schedule_parameters);
      const double t = this->step_fraction(generation, schedule_parameters, from, proposed);
      proposed = this->point_along(from, proposed, t);
      // (the score step's gain is the step's scale; SAEM's is the averaging's,
      // which the cap does not change: theta only lags the averaged mode)
      if (this->gain_is_step())
        gamma = t*gamma;
      this->fraction_values.push_back(t);
    }
    // all elements at once, from the same population
    this->set_theta(schedule_parameters, proposed);
    this->path_rows.push_back(proposed);
    this->gain_values.push_back(gamma);
    this->step = this->step + 1;
  }
  for (size_t i = 0; i < n; ++i)
    generation[i]->back().target_evaluated = kept[i];

  // (ML3) the end of the steps: the run ends, or theta is held at the average
  if (stop_now || ((this->maximum_steps > 0) && (this->step >= this->maximum_steps)))
  {
    if (this->averaged_information)
    {
      this->finish_averaged_information();
      this->done = true;
    }
    else if (this->information_generations == 0)
      this->done = true;
    else
    {
      this->holding = true;
      this->held_value = this->average();
      this->set_theta(schedule_parameters, this->held_value);
    }
  }
}

// --- (ML2) SAEM --------------------------------------------------------------

SAEMUpdate::SAEMUpdate(const std::vector<Element> &elements_in, Index* index_in, size_t burnin_in, double decay_in)
  : HeldParameterUpdate(elements_in, index_in), burnin(burnin_in), decay(decay_in)
{
  this->burnin_steps = burnin_in;
  this->averages.assign(this->elements.size(), arma::colvec());
}

double SAEMUpdate::gain(size_t k) const
{
  if (k < this->burnin)
    return 1.0;
  return std::pow(double(k - this->burnin) + 1.0, -this->decay);
}

void SAEMUpdate::check_start(const Element &e, double value) const
{
  if (e.family == ConjugateFamily::nig_mean)
    return;
  if ((e.family == ConjugateFamily::dirichlet) && !(value > 0.0))
    ilike::stop("saem: the starting value of " + e.label + " is not above 0 (an element of a probability vector).");
  if ((e.family == ConjugateFamily::nig_variance) && !(value > 0.0))
    ilike::stop("saem: the starting value of " + e.label + " is not above 0 (a variance).");
  if ((e.family != ConjugateFamily::normal) && !conjugate_inside(e.family, value))
    ilike::stop("saem: the starting value of " + e.label + " is outside its support (a " +
               std::string(conjugate_family_name(e.family)) + " parameter).");
}

arma::rowvec SAEMUpdate::propose(RandomNumberGenerator &rng, Particles &generation, Parameters &schedule_parameters,
                                 const arma::colvec &weights, double gamma)
{
  const size_t n = generation.size();
  arma::rowvec proposed = this->current(schedule_parameters);
  // (C905) the trial evaluations in place, as the gibbs element scans make
  // them: when every factor of a particle's update can change in place (the
  // plates of model statements, annealed or not), a trial value of an
  // element recomputes only the terms that read it, and is then undone (a
  // block's elements are changed in turn, and changed back after). The
  // terms are summed in the same tree as a whole evaluation, so the values
  // are the same. Otherwise the particle's factors are evaluated whole, as
  // before. The plates' terms are first made valid at the current theta.
  std::vector<std::vector<LikelihoodEstimatorOutput*>> outputs(n);
  std::vector<char> in_place(n, 0);
  this->for_particles(n, [&](size_t i)
  {
    Particle &particle = generation[i]->back();
    VectorFactorVariables* factor_variables = dynamic_cast<VectorFactorVariables*>(particle.factor_variables.get());
    if ((factor_variables == NULL) || (particle.ensemble_factor_variables != NULL) || this->elements.empty())
      return;
    const Element &e = this->elements[0];
    bool all = true;
    for (auto f = this->index->begin(); f != this->index->end(); ++f)
    {
      LikelihoodEstimatorOutput* output = factor_variables->get_output(*f);
      if (output == NULL)
        continue;
      output->prepare_in_place(particle.parameters);
      // (whether it can: a change to the element's own value, undone)
      if (!output->change_in_place(particle.parameters, e.variable, e.row, e.column))
      {
        all = false;
        break;
      }
      output->undo_in_place();
      outputs[i].push_back(output);
    }
    in_place[i] = all ? 1 : 0;
  });
  std::vector<char> failed(n, 0);
  // the population's mean log joint over the update's factors, with the
  // elements `changed` at their trial values (each fit changes the elements
  // it reads, then puts them back: every element is fitted at the current
  // theta)
  auto population_mean = [&](const std::vector<size_t> &changed) {
    std::vector<double> values(n);
    this->for_particles(n, [&](size_t i)
    {
      Particle &particle = generation[i]->back();
      if (!in_place[i])
      {
        values[i] = particle.evaluate_likelihoods(this->index.get());
        return;
      }
      double value = 0.0;
      for (LikelihoodEstimatorOutput* output : outputs[i])
      {
        for (size_t j : changed)
        {
          const Element &e = this->elements[j];
          if (!output->change_in_place(particle.parameters, e.variable, e.row, e.column))
            failed[i] = 1;
          if (changed.size() > 1)
            output->commit_in_place();
        }
        value = value + output->log_likelihood;
        if (changed.size() == 1)
          output->undo_in_place();
      }
      values[i] = value;
    });
    for (size_t i = 0; i < n; ++i)
      if (failed[i])
        ilike::stop("saem: a factor could not be changed in place for a trial value (please report this).");
    double total = 0.0;
    for (size_t i = 0; i < n; ++i)
      total = total + weights(i)*values[i];
    // (C896) objective = likelihood: theta's own prior left out (the weights sum to 1)
    return total - this->removed_log_prior(schedule_parameters);
  };
  // (C905) after a block's trial (its elements changed in turn and
  // committed), the elements back at their values: their terms recomputed
  auto put_back = [&](const std::vector<size_t> &changed) {
    if (changed.size() < 2)
      return;
    this->for_particles(n, [&](size_t i)
    {
      if (!in_place[i])
        return;
      Particle &particle = generation[i]->back();
      for (LikelihoodEstimatorOutput* output : outputs[i])
        for (size_t j : changed)
        {
          const Element &e = this->elements[j];
          if (!output->change_in_place(particle.parameters, e.variable, e.row, e.column))
            failed[i] = 1;
          output->commit_in_place();
        }
    });
    for (size_t i = 0; i < n; ++i)
      if (failed[i])
        ilike::stop("saem: a factor could not be changed in place for a trial value (please report this).");
  };
  // the stochastic-approximation average of an element's (or block's) coefficients
  auto average = [&](size_t j, const arma::colvec &fitted) {
    if ((this->step == 0) || (this->averages[j].n_elem != fitted.n_elem))
      this->averages[j] = fitted;
    else
      this->averages[j] = this->averages[j] + gamma*(fitted - this->averages[j]);
    return this->averages[j];
  };
  for (size_t j = 0; j < this->elements.size(); ++j)
  {
    const Element &e = this->elements[j];
    arma::mat &x = schedule_parameters[e.variable];
    if (e.family == ConjugateFamily::dirichlet)
    {
      // (ML2b) the block of a probability vector: its elements are consecutive
      size_t last = j;
      while ((last + 1 < this->elements.size()) && (this->elements[last + 1].family == ConjugateFamily::dirichlet) &&
             (this->elements[last + 1].variable == e.variable))
        ++last;
      const arma::uword K = last - j + 1;
      arma::colvec p(K);
      for (arma::uword k = 0; k < K; ++k)
        p[k] = x(this->elements[j + k].row, this->elements[j + k].column);
      if (std::abs(arma::accu(p) - 1.0) > 1e-8)
        ilike::stop("saem: " + e.variable + " does not sum to 1 (a probability vector).");
      std::vector<size_t> block;
      for (arma::uword k = 0; k < K; ++k)
        block.push_back(j + k);
      auto average_at = [&](const arma::colvec &q) {
        for (arma::uword k = 0; k < K; ++k)
          x(this->elements[j + k].row, this->elements[j + k].column) = q[k];
        double total = population_mean(block);
        for (arma::uword k = 0; k < K; ++k)
          x(this->elements[j + k].row, this->elements[j + k].column) = p[k];
        put_back(block);
        return total;
      };
      arma::colvec c = fit_dirichlet_conditional(average_at, p);
      if (!c.is_finite())
        ilike::stop("saem: the mean log density of the particles is not finite near " + e.variable + ".");
      arma::colvec mode;
      const arma::colvec s = average(j, c);
      if (!dirichlet_mode(s, mode))
        ilike::stop("saem: the averaged log density of " + e.variable + " has no maximum inside the simplex (fitted as "
                   "Dirichlet, an exponent not above 0); its maximum is at the boundary (an element 0).");
      for (arma::uword k = 0; k < K; ++k)
        proposed(j + k) = mode[k];
      j = last;
      continue;
    }
    if (e.family == ConjugateFamily::nig_mean)
    {
      // (ML2b) the normal-inverse-gamma pair: the mean, then its variance
      if ((j + 1 >= this->elements.size()) || (this->elements[j + 1].family != ConjugateFamily::nig_variance))
        ilike::stop("saem: the mean of a normal-inverse-gamma pair has no variance after it.");
      const Element &f = this->elements[j + 1];
      arma::mat &y = schedule_parameters[f.variable];
      const double mu0 = x(e.row, e.column), v0 = y(f.row, f.column);
      auto average_at = [&](double a, double b) {
        x(e.row, e.column) = a;
        y(f.row, f.column) = b;
        double total = population_mean({j, j + 1});
        x(e.row, e.column) = mu0;
        y(f.row, f.column) = v0;
        put_back({j, j + 1});
        return total;
      };
      arma::colvec coefficients;
      if (!fit_normal_invgamma_conditional(average_at, mu0, v0, coefficients) || !coefficients.is_finite())
        ilike::stop("saem: the mean log density of the particles is not finite near (" + e.label + ", " + f.label + ").");
      const arma::colvec s = average(j, coefficients);
      double mu = 0.0, v = 0.0;
      if (!normal_invgamma_mode(s, mu, v))
        ilike::stop("saem: the averaged log density of (" + e.label + ", " + f.label + ") has no maximum with the variance above 0 "
                   "(fitted as normal-inverse-gamma, coefficients " + std::to_string(s[0]) + ", " + std::to_string(s[1]) + ", " +
                   std::to_string(s[2]) + ", " + std::to_string(s[3]) + ").");
      proposed(j) = mu;
      proposed(j + 1) = v;
      ++j;
      continue;
    }
    const double old_value = x(e.row, e.column);
    // the population's mean log joint over the update's factors, at theta_j = v
    auto average_at = [&](double v) {
      x(e.row, e.column) = v;
      double total = population_mean({j});
      x(e.row, e.column) = old_value;
      return total;
    };
    double a = 0.0, b = 0.0;
    if (e.family == ConjugateFamily::normal)
    {
      double A = 0.0, slope = 0.0;
      int fitted = fit_normal_conditional(average_at, old_value, average_at(old_value), A, slope);
      if (fitted != 0)
        ilike::stop("saem: the mean log density of the particles is not a concave quadratic in " + e.label +
                   " (is every factor reading it normal in it?).");
      a = A;
      b = slope - 2.0*A*old_value; // f'(old) = 2 A old + B
    }
    else
    {
      double v[3], f[3];
      conjugate_trial_points(e.family, old_value, v);
      for (int k = 0; k < 3; ++k)
        f[k] = average_at(v[k]);
      if (!std::isfinite(f[0]) || !std::isfinite(f[1]) || !std::isfinite(f[2]))
        ilike::stop("saem: the mean log density of the particles is not finite near " + e.label + ".");
      conjugate_coefficients(e.family, v, f, a, b);
    }
    arma::colvec fitted = {a, b};
    const arma::colvec s = average(j, fitted);
    double mode = 0.0;
    if (!conjugate_mode(e.family, s[0], s[1], mode))
      ilike::stop("saem: the averaged log density of " + e.label + " has no maximum inside its support (fitted as " +
                 std::string(conjugate_family_name(e.family)) + ", coefficients " + std::to_string(s[0]) +
                 ", " + std::to_string(s[1]) + "); its maximum may be at the boundary.");
    proposed(j) = mode;
  }
  return proposed;
}

// --- (ML1) the score direction -------------------------------------------------

ScoreUpdate::ScoreUpdate(const std::vector<Element> &elements_in, Index* index_in, const Gain &gain_in, bool fisher_in, bool noise_in)
  : HeldParameterUpdate(elements_in, index_in), the_gain(gain_in), fisher(fisher_in), noise(noise_in)
{
}

double ScoreUpdate::gain(size_t k) const
{
  return this->the_gain.at(double(k));
}

arma::rowvec ScoreUpdate::propose(RandomNumberGenerator &rng, Particles &generation, Parameters &schedule_parameters,
                                  const arma::colvec &weights, double gamma)
{
  const size_t n = generation.size();
  const arma::uword d = this->elements.size();
  arma::mat scores, hessian;
  arma::colvec score;
  if (this->subsample == 0)
    this->population_derivatives(generation, schedule_parameters, weights, this->fisher, scores, score, hessian, "pgd");
  else
  {
    // (ML1d) subsample = m: each particle's score from a minibatch of m terms
    // of each likelihood plate (the shared SubsampledGradient, as SGLD's and
    // the optimisers'; priors exact), with its own generator, seeded in the
    // particles' order (so a parallel run gives the same); the Hessian, with
    // precondition = fisher, exact
    if (this->fisher)
      this->population_derivatives(generation, schedule_parameters, weights, true, scores, score, hessian, "pgd", false);
    std::vector<size_t> seeds(n);
    for (size_t i = 0; i < n; ++i)
      seeds[i] = size_t(rng());
    SubsampledGradient minibatch;
    minibatch.subsample = this->subsample;
    arma::uword total = 0;
    std::vector<arma::uword> position = this->element_positions(schedule_parameters, total);
    scores = arma::mat(n, d);
    this->for_particles(n, [&](size_t i)
    {
      Particle &particle = generation[i]->back();
      RandomNumberGenerator local(rng);
      local.seed(seeds[i]);
      arma::colvec stacked(total);
      arma::uword at = 0;
      for (const std::string &v : this->variable_names)
      {
        const arma::colvec g = minibatch.at(local, particle.factor_variables.get(), this->index.get(), v, particle.parameters);
        stacked.subvec(at, at + g.n_elem - 1) = g;
        at = at + g.n_elem;
      }
      for (arma::uword j = 0; j < d; ++j)
        scores(i, j) = stacked(position[j]);
    });
    score = arma::colvec(d, arma::fill::zeros);
    for (size_t i = 0; i < n; ++i)
      for (arma::uword j = 0; j < d; ++j)
        score(j) = score(j) + weights(i)*scores(i, j);
    // (C896) objective = likelihood: theta's prior's gradient left out
    if (this->removed_prior)
    {
      arma::colvec g;
      arma::mat unused;
      this->removed_derivatives(schedule_parameters, position, total, false, g, unused);
      scores.each_row() -= g.t();
      score = score - g;
    }
    if (!score.is_finite())
      ilike::stop("pgd: the particles' minibatch gradient of the log density is not finite.");
  }
  // (ML1b) with a transform, the step is on z = g(theta): the population's
  // mean score and Hessian carried to z by the chain rule, D score and D H D +
  // diag(score d^2x/dz^2) (D = dx/dz), without log|dx/dz|'s terms (the
  // objective has no Jacobian: the images of a zero gradient and Hessian are
  // subtracted, as the optimisers do)
  arma::rowvec z;
  if (this->transform)
  {
    z = this->to_transformed(this->current(schedule_parameters));
    const Parameters at = this->as_parameters_shaped(z, this->transformed_shapes);
    const bool single = (this->variable_names.size() == 1);
    auto shaped = [&](const arma::colvec &v) {
      return single ? arma::mat(arma::reshape(arma::mat(v), this->shapes[0].first, this->shapes[0].second)) : arma::mat(v);
    };
    arma::mat g = shaped(score), zero = shaped(arma::colvec(d, arma::fill::zeros));
    if (!this->transform->gradient_to_transformed(this->stacked_name, at, g) ||
        !this->transform->gradient_to_transformed(this->stacked_name, at, zero))
      ilike::stop("pgd: this transform does not give gradients on its scale (the built-in log, logit, lower, upper, simplex, cov and corr do).");
    score = arma::vectorise(g) - arma::vectorise(zero);
    if (this->fisher)
    {
      arma::mat jacobian_part(d, d, arma::fill::zeros);
      arma::colvec model_score = arma::vectorise(arma::mat(scores.t()*weights));
      if (!this->transform->hessian_to_transformed(this->stacked_name, at, model_score, hessian) ||
          !this->transform->hessian_to_transformed(this->stacked_name, at, arma::colvec(d, arma::fill::zeros), jacobian_part))
        ilike::stop("pgd(…, precondition = fisher) on a transformed scale is available for the transforms log, logit, lower and upper "
                   "(not simplex, cov or corr; use precondition = none there).");
      hessian = hessian - jacobian_part;
    }
  }
  // (C915) with a mirror map: the step on the dual coordinate u = grad h(theta).
  // precondition = none: du = gamma score (the paper's update; for a
  // probability vector, the exponentiated gradient). fisher: du = h''(theta)
  // s, s the Fisher step (restricted, for a probability vector, to the
  // directions keeping its sum: J (J^T Ibar J)^-1 J^T score), so that to
  // first order theta moves by s, the map keeping it inside
  if (!this->mirror.empty())
  {
    const arma::rowvec theta = this->current(schedule_parameters);
    arma::colvec du;
    if (this->fisher)
    {
      const arma::mat J = this->constraint_basis();
      const arma::mat restricted = J.t()*hessian*J;
      double largest = restricted.is_finite() ? arma::abs(restricted).max() : 1.0;
      LocalMetric reduced = LocalMetric::from_hessian(restricted, 1e-8*std::max(largest, 1e-300));
      if (!reduced.valid)
        ilike::stop("pgd(…, precondition = fisher): the particles' mean second derivatives in the parameters are not finite.");
      const arma::colvec s = gamma*(J*reduced.sigma_times(arma::colvec(J.t()*score)));
      du = s % arma::colvec(this->dual_scale(theta).t());
    }
    else
      du = gamma*score;
    const arma::rowvec proposed = this->from_dual(this->to_dual(theta) + du.t());
    if (!proposed.is_finite())
      ilike::stop("pgd(…, mirror = log_barrier): the step leaves the domain of the map (a bound only on one side: the step in u "
                 "passed 0); a smaller rate is needed.");
    return proposed;
  }
  arma::colvec step;
  LocalMetric metric;
  if (this->fisher)
  {
    // M = Ibar^-1, Ibar = -hessian (eigenvalues below 1e-8 times the largest
    // made positive: the curvature's size along each direction)
    double largest = hessian.is_finite() ? arma::abs(hessian).max() : 1.0;
    metric = LocalMetric::from_hessian(hessian, 1e-8*std::max(largest, 1e-300));
    if (!metric.valid)
      ilike::stop("pgd(…, precondition = fisher): the particles' mean second derivatives in the parameters are not finite.");
    step = gamma*metric.sigma_times(score);
  }
  else
    step = gamma*score;
  if (this->noise)
  {
    // (IPLA) sqrt(2 a_k / N) M^(1/2) xi
    // ((C916) one draw per coordinate of the step: on a transformed scale
    // there may be fewer than theta's elements)
    arma::colvec z(step.n_elem);
    for (arma::uword j = 0; j < step.n_elem; ++j)
      z(j) = rnorm(rng);
    double scale = std::sqrt(2.0*gamma/double(n));
    step = step + scale*(this->fisher ? metric.root_times(z) : z);
  }
  if (this->transform)
    return this->from_transformed(z + step.t());
  return this->current(schedule_parameters) + step.t();
}

}
