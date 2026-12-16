#include <cmath>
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
    transform(another.transform ? another.transform->duplicate() : NULL),
    parallel_population(another.parallel_population), threads(another.threads), stacked_name(another.stacked_name), shapes(another.shapes),
    left_out(another.left_out ? another.left_out->duplicate() : NULL), left_out_change(another.left_out_change),
    start_prior(another.start_prior)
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
  arma::rowvec total(this->path_rows[0].n_elem, arma::fill::zeros);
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
  // (the elements are every element of each variable, the variables in
  // order, each column by column: the shapes kept at the start)
  Parameters out;
  arma::uword at = 0;
  for (size_t v = 0; v < this->variable_names.size(); ++v)
  {
    const arma::uword rows = this->shapes[v].first, cols = this->shapes[v].second;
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
  arma::rowvec out(this->elements.size());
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
  return this->as_row(this->transform->inverse_transform(this->as_parameters(z)));
}

arma::rowvec HeldParameterUpdate::point_along(const arma::rowvec &from, const arma::rowvec &to, double t) const
{
  // (ML4) the ratio cap's path: a straight line, on the transformed scale
  // with a transform (so that it stays inside the support)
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
      Rcpp::stop(who + ": a particle has no factors.");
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
  if (!mean_score.is_finite())
    Rcpp::stop(who + ": the particles' gradient of the log density in " + this->elements[0].variable + " is not finite.");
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
  arma::mat A;
  const arma::mat symmetric = 0.5*(this->information_sum + this->information_sum.t());
  arma::colvec eigenvalues = arma::eig_sym(symmetric);
  if (!eigenvalues.is_finite() || (eigenvalues.min() <= 0.0) || !arma::inv_sympd(A, symmetric))
    return;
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
      Rcpp::stop("no starting value for " + name + " (give it in maximise(…, initial_values = list(list(" + name + " = …))).");
    schedule_parameters[name] = *value;
  }
  for (const Element &e : this->elements)
  {
    const arma::mat &value = schedule_parameters[e.variable];
    if ((e.row >= value.n_rows) || (e.column >= value.n_cols))
      Rcpp::stop("the starting value of " + e.variable + " has too few elements for " + e.label + ".");
    this->check_start(e, value(e.row, e.column));
  }
  this->shapes.clear();
  for (const std::string &name : this->variable_names)
    this->shapes.emplace_back(schedule_parameters[name].n_rows, schedule_parameters[name].n_cols);
  if (this->transform)
  {
    const arma::rowvec z = this->to_transformed(this->current(schedule_parameters));
    if (!z.is_finite())
      Rcpp::stop("pgd: the starting values are outside the support the transform maps from (e.g. 0 or below for log).");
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
  if (!this->left_out || arma::all(after == before))
    return;
  std::vector<double> kept(n);
  this->for_particles(n, [&](size_t i)
  {
    kept[i] = generation[i]->back().target_evaluated;
    this->left_out_change(i) = generation[i]->back().evaluate_likelihoods(this->left_out.get());
  });
  this->set_theta(schedule_parameters, before);
  this->for_particles(n, [&](size_t i)
  {
    this->left_out_change(i) = this->left_out_change(i) - generation[i]->back().evaluate_likelihoods(this->left_out.get());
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
  this->averages = arma::mat(2, this->elements.size(), arma::fill::zeros);
}

double SAEMUpdate::gain(size_t k) const
{
  if (k < this->burnin)
    return 1.0;
  return std::pow(double(k - this->burnin) + 1.0, -this->decay);
}

void SAEMUpdate::check_start(const Element &e, double value) const
{
  if ((e.family != ConjugateFamily::normal) && !conjugate_inside(e.family, value))
    Rcpp::stop("saem: the starting value of " + e.label + " is outside its support (a " +
               std::string(conjugate_family_name(e.family)) + " parameter).");
}

arma::rowvec SAEMUpdate::propose(RandomNumberGenerator &rng, Particles &generation, Parameters &schedule_parameters,
                                 const arma::colvec &weights, double gamma)
{
  const size_t n = generation.size();
  arma::rowvec proposed = this->current(schedule_parameters);
  for (size_t j = 0; j < this->elements.size(); ++j)
  {
    const Element &e = this->elements[j];
    arma::mat &x = schedule_parameters[e.variable];
    const double old_value = x(e.row, e.column);
    // the population's mean log joint over the update's factors, at theta_j = v
    auto average_at = [&](double v) {
      x(e.row, e.column) = v;
      std::vector<double> values(n);
      this->for_particles(n, [&](size_t i) { values[i] = generation[i]->back().evaluate_likelihoods(this->index.get()); });
      double total = 0.0;
      for (size_t i = 0; i < n; ++i)
        total = total + weights(i)*values[i];
      x(e.row, e.column) = old_value;
      return total;
    };
    double a = 0.0, b = 0.0;
    if (e.family == ConjugateFamily::normal)
    {
      double A = 0.0, slope = 0.0;
      int fitted = fit_normal_conditional(average_at, old_value, average_at(old_value), A, slope);
      if (fitted != 0)
        Rcpp::stop("saem: the mean log density of the particles is not a concave quadratic in " + e.label +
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
        Rcpp::stop("saem: the mean log density of the particles is not finite near " + e.label + ".");
      conjugate_coefficients(e.family, v, f, a, b);
    }
    // the stochastic-approximation average of the coefficients
    if (this->step == 0)
    {
      this->averages(0, j) = a;
      this->averages(1, j) = b;
    }
    else
    {
      this->averages(0, j) = this->averages(0, j) + gamma*(a - this->averages(0, j));
      this->averages(1, j) = this->averages(1, j) + gamma*(b - this->averages(1, j));
    }
    double mode = 0.0;
    if (!conjugate_mode(e.family, this->averages(0, j), this->averages(1, j), mode))
      Rcpp::stop("saem: the averaged log density of " + e.label + " has no maximum inside its support (fitted as " +
                 std::string(conjugate_family_name(e.family)) + ", coefficients " + std::to_string(this->averages(0, j)) +
                 ", " + std::to_string(this->averages(1, j)) + "); its maximum may be at the boundary.");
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
    if (!score.is_finite())
      Rcpp::stop("pgd: the particles' minibatch gradient of the log density is not finite.");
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
    const Parameters at = this->as_parameters(z);
    const bool single = (this->variable_names.size() == 1);
    auto shaped = [&](const arma::colvec &v) {
      return single ? arma::mat(arma::reshape(arma::mat(v), this->shapes[0].first, this->shapes[0].second)) : arma::mat(v);
    };
    arma::mat g = shaped(score), zero = shaped(arma::colvec(d, arma::fill::zeros));
    if (!this->transform->gradient_to_transformed(this->stacked_name, at, g) ||
        !this->transform->gradient_to_transformed(this->stacked_name, at, zero))
      Rcpp::stop("pgd: this transform does not give gradients on its scale (the built-in log, logit, lower, upper, simplex, cov and corr do).");
    score = arma::vectorise(g) - arma::vectorise(zero);
    if (this->fisher)
    {
      arma::mat jacobian_part(d, d, arma::fill::zeros);
      arma::colvec model_score = arma::vectorise(arma::mat(scores.t()*weights));
      if (!this->transform->hessian_to_transformed(this->stacked_name, at, model_score, hessian) ||
          !this->transform->hessian_to_transformed(this->stacked_name, at, arma::colvec(d, arma::fill::zeros), jacobian_part))
        Rcpp::stop("pgd(…, precondition = fisher) on a transformed scale is available for the transforms log, logit, lower and upper "
                   "(not simplex, cov or corr; use precondition = none there).");
      hessian = hessian - jacobian_part;
    }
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
      Rcpp::stop("pgd(…, precondition = fisher): the particles' mean second derivatives in the parameters are not finite.");
    step = gamma*metric.sigma_times(score);
  }
  else
    step = gamma*score;
  if (this->noise)
  {
    // (IPLA) sqrt(2 a_k / N) M^(1/2) xi
    arma::colvec z(d);
    for (arma::uword j = 0; j < d; ++j)
      z(j) = rnorm(rng);
    double scale = std::sqrt(2.0*gamma/double(n));
    step = step + scale*(this->fisher ? metric.root_times(z) : z);
  }
  if (this->transform)
    return this->from_transformed(z + step.t());
  return this->current(schedule_parameters) + step.t();
}

}
