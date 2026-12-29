#include <mutex>
#include "hooks.h"
#include "density_likelihood_estimator_output.h"
#include "gaussian_density_estimator.h"
#include "density_likelihood_estimator.h"
#include "density_estimator.h"
#include "density_likelihood_estimator_worker.h"
#include "filesystem.h"
#include "independent_proposal_kernel.h"
#include "density_estimator_output.h"
#include "scoring_rule_density_estimator_output.h"
#include "scoring_rule_density_estimator.h"
#include "ilike_hdf5_utils.h"
#include "utils.h"
#include "forecast_simulator.h"
#include <algorithm>
#include <cmath>

namespace ilike
{
DensityLikelihoodEstimatorOutput::DensityLikelihoodEstimatorOutput()
:LikelihoodEstimatorOutput()
{
  this->log_likelihood_smcfixed_part = 0.0;
  this->subsample_log_likelihood_smcfixed_part = 0.0;
  
  this->start_time = std::chrono::high_resolution_clock::now();
}

DensityLikelihoodEstimatorOutput::DensityLikelihoodEstimatorOutput(DensityLikelihoodEstimator* estimator_in,
                                                                   
                                                                   DensityEstimator* density_estimator_in,
                                                                   DensityEstimator* subsample_density_estimator_in,
                                                                   bool store_output_in)
:LikelihoodEstimatorOutput()
{
  this->estimator = estimator_in;
  
  if (density_estimator_in!=NULL)
    this->density_estimator_output.reset(density_estimator_in->initialise());
  else
    this->density_estimator_output.reset();
  
  if (subsample_density_estimator_in!=NULL)
    this->subsample_density_estimator_output.reset(subsample_density_estimator_in->initialise());
  else
    this->subsample_density_estimator_output.reset();
  
  this->log_likelihood_smcfixed_part = 0.0;
  this->subsample_log_likelihood_smcfixed_part = 0.0;
  
  this->start_time = std::chrono::high_resolution_clock::now();
  
  this->store_output = store_output_in;
}

DensityLikelihoodEstimatorOutput::~DensityLikelihoodEstimatorOutput()
{
}

//Copy constructor for the DensityLikelihoodEstimatorOutput class.
DensityLikelihoodEstimatorOutput::DensityLikelihoodEstimatorOutput(const DensityLikelihoodEstimatorOutput &another)
:LikelihoodEstimatorOutput(another)
{
  this->make_copy(another);
}

void DensityLikelihoodEstimatorOutput::operator=(const DensityLikelihoodEstimatorOutput &another)
{
  if(this == &another){ //if a==a
    return;
  }

  LikelihoodEstimatorOutput::operator=(another);
  this->make_copy(another);
}

LikelihoodEstimatorOutput* DensityLikelihoodEstimatorOutput::duplicate() const
{
  return( new DensityLikelihoodEstimatorOutput(*this));
}

void DensityLikelihoodEstimatorOutput::make_copy(const DensityLikelihoodEstimatorOutput &another)
{
  if (another.density_estimator_output!=NULL)
    this->density_estimator_output.reset(another.density_estimator_output->duplicate());
  else
    this->density_estimator_output.reset();
  
  if (another.subsample_density_estimator_output!=NULL)
    this->subsample_density_estimator_output.reset(another.subsample_density_estimator_output->duplicate());
  else
    this->subsample_density_estimator_output.reset();
  
  this->estimator = another.estimator;
  this->log_likelihood_smcfixed_part = another.log_likelihood_smcfixed_part;
  this->subsample_log_likelihood_smcfixed_part = another.subsample_log_likelihood_smcfixed_part;
  this->points = another.points;
  this->stored_simulations = another.stored_simulations; // (GB-16)
  this->stored_noise = another.stored_noise;
  
  this->time = another.time;
  this->start_time = another.start_time;
  
  this->store_output = another.store_output;
  this->block_seeds = another.block_seeds;
  this->refresh_one_block = another.refresh_one_block;
  this->block_pending = another.block_pending;
  this->block_value = another.block_value;
  this->block_sign = another.block_sign;
  if (another.rows_drawn) // (GB4-L)
    this->rows_drawn.reset(new RowsDrawn(*another.rows_drawn));
  else
    this->rows_drawn.reset();
}

void DensityLikelihoodEstimatorOutput::simulate()
{
  if (this->estimator->block_poisson)
    ilike::stop("debias = block_poisson(…): the estimate is made at given parameters.");
  this->begin_draw(this->estimator->get_seed_pointer()); // (C2)
  this->estimator->the_worker->simulate(this);
  this->end_draw(this->estimator->get_seed_pointer());
}

void DensityLikelihoodEstimatorOutput::simulate(const Parameters &conditioned_on_parameters)
{
  // (GB6) a debiased estimate: made at the first evaluation, from fresh seeds
  // (or the current particle's, if carried over after this)
  if (this->estimator->block_poisson)
  {
    this->block_seeds.clear();
    this->refresh_one_block = false;
    this->block_pending = true;
    return;
  }
  this->begin_draw(this->estimator->get_seed_pointer()); // (C2)
  // (generalised-bayes.md GB4-L) a forecast's rows are drawn when they enter:
  // here only those in at this target (all of them when the parameters do
  // not say where in the sequence they are)
  if (this->estimator->draws_rows_when_in() &&
      (conditioned_on_parameters.find_vector(this->estimator->tempering_variable) != NULL))
  {
    ScoringRuleDensityEstimatorOutput* rule = dynamic_cast<ScoringRuleDensityEstimatorOutput*>(this->density_estimator_output.get());
    const ScoringRuleDensityEstimator* estimator = dynamic_cast<const ScoringRuleDensityEstimator*>(this->estimator->density_estimator.get());
    const arma::mat y = estimator->observation_rows(*this->estimator->data);
    this->rows_drawn.reset(new RowsDrawn());
    // (the seed the worker's draw would have used; then the counter moved on
    // by the estimate's simulations, as the worker moves it)
    size_t* counter = this->estimator->get_seed_pointer();
    this->rows_drawn->seed = (counter != NULL) ? uint64_t(*counter) : uint64_t((*this->estimator->rng)());
    if (counter != NULL)
      *counter = *counter + this->estimator->number_of_points;
    this->rows_drawn->drawn.assign(y.n_rows, 0);
    rule->start_rows(this->estimator->number_of_points, y.n_rows*y.n_cols);
    this->set_active_terms(conditioned_on_parameters); // (which draws the rows in)
    this->end_draw(this->estimator->get_seed_pointer());
    return;
  }
  this->rows_drawn.reset();
  this->estimator->the_worker->simulate(this,
                                        conditioned_on_parameters);
  this->end_draw(this->estimator->get_seed_pointer());
}

// (GB4-L) splitmix64's finaliser: a seed for simulation j's forecasts of row t
static uint64_t row_seed(uint64_t seed, uint64_t j, uint64_t t)
{
  uint64_t z = seed + 0x9e3779b97f4a7c15ULL*(1 + j) + 0xbf58476d1ce4e5b9ULL*(1 + t);
  z = (z ^ (z >> 30))*0xbf58476d1ce4e5b9ULL;
  z = (z ^ (z >> 27))*0x94d049bb133111ebULL;
  return z ^ (z >> 31);
}

void DensityLikelihoodEstimatorOutput::draw_rows_in(const Parameters &parameters)
{
  ScoringRuleDensityEstimatorOutput* rule = dynamic_cast<ScoringRuleDensityEstimatorOutput*>(this->density_estimator_output.get());
  const ScoringRuleDensityEstimator* estimator = dynamic_cast<const ScoringRuleDensityEstimator*>(this->estimator->density_estimator.get());
  const ForecastSimulator* forecast = dynamic_cast<const ForecastSimulator*>(this->estimator->proposal.get());
  if ((rule == NULL) || (estimator == NULL) || (forecast == NULL))
    ilike::stop("a forecast drawn when its row enters: the estimator is not a prequential scoring rule.");
  std::vector<char> &drawn = this->rows_drawn->drawn;
  const arma::uword terms = drawn.size();
  const size_t k = (rule->active_terms < 0) ? size_t(terms) : std::min(size_t(rule->active_terms), size_t(terms));
  const double r = (k < terms) ? rule->active_share : 0.0;
  const arma::colvec c = estimator->has_tempering_order() ? estimator->observation_weights(terms, long(k), r) : arma::colvec();
  bool any = false;
  for (arma::uword t = 0; t < terms; ++t)
  {
    const bool in = (c.n_elem > 0) ? (c(t) > 0.0) : ((t < k) || ((t == k) && (r > 0.0)));
    if (!in || drawn[t])
      continue;
    this->draw_row(t, parameters);
    any = true;
  }
  if (any)
    this->keep_drawn_simulations();
}

void DensityLikelihoodEstimatorOutput::draw_row(arma::uword t, const Parameters &parameters)
{
  ScoringRuleDensityEstimatorOutput* rule = dynamic_cast<ScoringRuleDensityEstimatorOutput*>(this->density_estimator_output.get());
  const ForecastSimulator* forecast = dynamic_cast<const ForecastSimulator*>(this->estimator->proposal.get());
  std::vector<char> &drawn = this->rows_drawn->drawn;
  const arma::uword terms = drawn.size();
  const arma::uword m = this->estimator->number_of_points;
  RandomNumberGenerator generator(*this->estimator->rng);
  arma::mat values, row_noise;
  // (generalised-bayes.md RL1) term t's row of the data: from `from` on, or the t-th listed by rows = r
  const std::vector<arma::uword> rows = forecast->rows_forecast();
  if ((t >= rows.size()) || (rows.size() != terms))
    ilike::stop("a forecast drawn when its row enters: the rows scored have changed since the forecasts began.");
  const arma::uword data_row = rows[t];
  for (arma::uword j = 0; j < m; ++j)
  {
    generator.seed(row_seed(this->rows_drawn->seed, j, t));
    arma::rowvec row;
    arma::colvec u;
    forecast->simulate_row(generator, parameters, data_row, row, u);
    if (j == 0)
    {
      values.set_size(m, row.n_elem);
      row_noise.set_size(m, u.n_elem);
    }
    if ((row.n_elem != values.n_cols) || (u.n_elem != row_noise.n_cols))
      ilike::stop("a forecast drawn when its row enters: row " + std::to_string(data_row) +
                 "'s forecasts differ in size between simulations.");
    values.row(j) = row;
    if (u.n_elem > 0)
      row_noise.row(j) = u.t();
  }
  rule->fill_row(t, terms, values, row_noise);
  drawn[t] = 1;
  this->rows_drawn->gradient.clear(); // (GB4-R: the rows in have changed)
}

long DensityLikelihoodEstimatorOutput::whole_rows() const
{
  const ScoringRuleDensityEstimatorOutput* rule = dynamic_cast<const ScoringRuleDensityEstimatorOutput*>(this->density_estimator_output.get());
  const size_t terms = this->prequential_terms();
  if ((rule == NULL) || (terms == 0))
    return -1;
  return long(arma::accu(rule->row_weights(terms) == 1.0));
}

void DensityLikelihoodEstimatorOutput::restore_row_seed(uint64_t seed, const arma::rowvec &stored, const arma::rowvec &stored_gradient,
                                                        const Parameters &parameters, size_t factor)
{
  if (!this->estimator->draws_rows_when_in())
    return;
  ScoringRuleDensityEstimatorOutput* rule = dynamic_cast<ScoringRuleDensityEstimatorOutput*>(this->density_estimator_output.get());
  const ScoringRuleDensityEstimator* estimator = dynamic_cast<const ScoringRuleDensityEstimator*>(this->estimator->density_estimator.get());
  const arma::mat y = estimator->observation_rows(*this->estimator->data);
  this->rows_drawn.reset(new RowsDrawn());
  this->rows_drawn->seed = seed;
  this->rows_drawn->drawn.assign(y.n_rows, 0);
  rule->start_rows(this->estimator->number_of_points, y.n_rows*y.n_cols);
  // (generalised-bayes.md GB4-R) the gradient of the kept rows, variable by
  // variable, where the stored run's moves computed it for the record's state
  // (a discrete variable, or one no gradient move used, has none: missing, it
  // is not kept, and a request for it draws the old rows again)
  if ((stored_gradient.n_elem == this->estimator->gradient_record_size) && (stored_gradient.n_elem > 0))
  {
    arma::uword at = 0;
    for (size_t v = 0; v < this->estimator->gradient_record_variables.size(); ++v)
    {
      const std::string &name = this->estimator->gradient_record_variables[v];
      const arma::mat &value = parameters[name];
      if (value.n_elem != this->estimator->gradient_record_sizes[v])
        ilike::stop("continue_SMC: the stored gradient of " + name + " has " + std::to_string(this->estimator->gradient_record_sizes[v]) +
                   " elements, and the parameter " + std::to_string(value.n_elem) + ".");
      arma::mat part = stored_gradient.subvec(at, at + value.n_elem - 1);
      part.reshape(value.n_rows, value.n_cols);
      if (part.is_finite())
        this->rows_drawn->stored_gradient[name] = part;
      at += value.n_elem;
    }
  }
  // the old rows with a stored term are kept (not drawn); the others (those
  // the stored run's last step took in after its last move, or held in part
  // there) are drawn again from the seed, as they were drawn
  (void)factor;
  for (arma::uword t = 0; (t < stored.n_elem) && (t < y.n_rows); ++t)
  {
    if (std::isfinite(stored(t)))
      this->rows_drawn->drawn[t] = 2;
    else
      this->draw_row(t, parameters);
  }
  this->keep_drawn_simulations();
}

// (C2020) for the estimator's layout values (keep_drawn_simulations)
static std::mutex &layout_mutex()
{
  static std::mutex mutex;
  return mutex;
}

void DensityLikelihoodEstimatorOutput::keep_drawn_simulations()
{
  if (!(this->estimator->store_output || this->estimator->density_estimator->has_generator_jacobian()))
    return;
  const ScoringRuleDensityEstimatorOutput* rule = dynamic_cast<const ScoringRuleDensityEstimatorOutput*>(this->density_estimator_output.get());
  this->stored_simulations = rule->get_simulations();
  this->stored_noise = rule->get_noise();
  // (C2020) outputs reweighted by several threads at once share the
  // estimator: its layout values are written by one thread at a time
  std::lock_guard<std::mutex> lock(layout_mutex());
  if (this->estimator->simulation_variable_sizes.empty())
    this->estimator->simulation_variable_sizes.push_back(this->stored_simulations.n_cols);
  this->estimator->simulation_rows = this->stored_simulations.n_rows;
  this->estimator->simulation_columns = this->stored_simulations.n_cols;
  this->estimator->noise_columns = this->stored_noise.n_cols;
}

void DensityLikelihoodEstimatorOutput::evaluate_smcfixed_part(const Parameters &parameters)
{
  if (this->estimator->block_poisson)
  {
    if (this->block_pending)
    {
      this->block_value = this->estimator->block_poisson_log_estimate(parameters, this->block_seeds, this->refresh_one_block,
                                                                       this->block_sign);
      this->block_pending = false;
    }
    this->log_likelihood_smcfixed_part = this->block_value;
    this->sign = this->block_sign;
    return;
  }
  if (this->estimator->smcfixed_flag)
    this->log_likelihood_smcfixed_part = this->density_estimator_output->evaluate(*this->estimator->data);
}

// (GB4) a scoring rule under data tempering: its active terms (GB11: or
// observations) at the target of these parameters
void DensityLikelihoodEstimatorOutput::set_active_terms(const Parameters &parameters)
{
  if (this->estimator->is_data_tempered())
    if (ScoringRuleDensityEstimatorOutput* rule = dynamic_cast<ScoringRuleDensityEstimatorOutput*>(this->density_estimator_output.get()))
    {
      const ScoringRuleDensityEstimator* estimator =
          dynamic_cast<const ScoringRuleDensityEstimator*>(this->estimator->density_estimator.get());
      long k;
      double r;
      this->estimator->tempering_point(parameters, estimator->number_of_terms(*this->estimator->data), k, r);
      rule->active_terms = k;
      rule->active_share = r;
      // (generalised-bayes.md GB4-L) the rows entering now drawn
      if (this->rows_drawn)
        this->draw_rows_in(parameters);
    }
}

void DensityLikelihoodEstimatorOutput::evaluate_smcadaptive_part_given_smcfixed(const Parameters &parameters)
{
  this->set_active_terms(parameters);
  if (this->estimator->smcfixed_flag)
    this->log_likelihood = this->log_likelihood_smcfixed_part;
  else
    this->log_likelihood = this->density_estimator_output->evaluate(*this->estimator->data);
  
  std::chrono::high_resolution_clock::time_point end_time = std::chrono::high_resolution_clock::now();
  std::chrono::duration<double> elapsed_time = end_time - this->start_time;
  this->time = elapsed_time.count();
  
  if (!store_output)
  {
    this->points = std::vector<Parameters>();
  }
}

void DensityLikelihoodEstimatorOutput::subsample_simulate(const Parameters &conditioned_on_parameters)
{
  this->estimator->the_worker->subsample_simulate(this,
                                                  conditioned_on_parameters);
  this->subsample_density_estimator_output->fit(this->points);
}

void DensityLikelihoodEstimatorOutput::subsample_evaluate_smcfixed_part(const Parameters &parameters)
{
  if (this->estimator->smcfixed_flag)
    this->subsample_log_likelihood_smcfixed_part = this->subsample_density_estimator_output->evaluate(*this->estimator->data);
}

void DensityLikelihoodEstimatorOutput::subsample_evaluate_smcadaptive_part_given_smcfixed(const Parameters &parameters)
{
  if (this->estimator->smcfixed_flag)
    this->subsample_log_likelihood = this->subsample_log_likelihood_smcfixed_part;
  else
    this->subsample_log_likelihood = this->subsample_density_estimator_output->evaluate(*this->estimator->data);
  
  if (!store_output)
  {
    this->points = std::vector<Parameters>();
  }
}

LikelihoodEstimator* DensityLikelihoodEstimatorOutput::get_likelihood_estimator() const
{
  return this->estimator;
}

// (dev/efficiency.md, parallel sbi factors) an output made by a parallel
// group's copy of the factors outlives the copy: it and its density
// estimators' outputs are pointed at the original's (a no-op when they
// point there already)
bool DensityLikelihoodEstimatorOutput::repoint_estimator(LikelihoodEstimator* estimator_in)
{
  DensityLikelihoodEstimator* estimator = dynamic_cast<DensityLikelihoodEstimator*>(estimator_in);
  if (estimator == NULL)
    return false;
  if ((this->density_estimator_output != NULL) &&
      ((estimator->density_estimator == NULL) ||
       !this->density_estimator_output->repoint_estimator(estimator->density_estimator.get())))
    return false;
  if ((this->subsample_density_estimator_output != NULL) &&
      ((estimator->subsample_density_estimator == NULL) ||
       !this->subsample_density_estimator_output->repoint_estimator(estimator->subsample_density_estimator.get())))
    return false;
  this->estimator = estimator;
  return true;
}

arma::mat DensityLikelihoodEstimatorOutput::get_gradient_of_log(const std::string &variable,
                                                                const Parameters &x)
{
  // (GB3) a scoring rule whose simulator is a generator x = h(theta, u): the
  // exact gradient of its estimate, by the chain rule through h (the
  // simulations and their noise are this output's, made at x)
  if (this->estimator->block_poisson)
    ilike::stop("debias = block_poisson(…): gradients of the debiased estimate are not available.");
  this->set_active_terms(x); // (GB11: the gradient of the tempered loss)
  // (generalised-bayes.md GB4-R) a forecast's rows drawn when they enter:
  // rows kept from a stored run contribute the stored gradient (or, without
  // it for this variable, are drawn again from their seed); the gradient of
  // the rows wholly in is kept for the record
  if (this->rows_drawn)
    if (const ScoringRuleDensityEstimatorOutput* rule =
          dynamic_cast<const ScoringRuleDensityEstimatorOutput*>(this->density_estimator_output.get()))
    {
      bool kept = std::find(this->rows_drawn->drawn.begin(), this->rows_drawn->drawn.end(), char(2)) != this->rows_drawn->drawn.end();
      auto stored = this->rows_drawn->stored_gradient.find(variable);
      if (kept && (stored == this->rows_drawn->stored_gradient.end()))
      {
        for (arma::uword t = 0; t < this->rows_drawn->drawn.size(); ++t)
          if (this->rows_drawn->drawn[t] == 2)
            this->draw_row(t, x);
        this->keep_drawn_simulations();
        kept = false;
      }
      arma::mat whole;
      arma::mat gradient = rule->gradient_of_log(variable, x, *this->estimator->data, &whole);
      if (kept)
      {
        gradient += stored->second;
        whole += stored->second;
      }
      this->rows_drawn->gradient[variable] = whole;
      this->rows_drawn->gradient_whole = this->whole_rows();
      return gradient;
    }
  if (const ScoringRuleDensityEstimatorOutput* rule =
        dynamic_cast<const ScoringRuleDensityEstimatorOutput*>(this->density_estimator_output.get()))
    return rule->gradient_of_log(variable, x, *this->estimator->data);
  // (generalised-bayes.md GB-19 S2) a synthetic likelihood through a generator:
  // log N(y; mu, S) with mu and S the simulations' sample mean and covariance
  // (divisor m - 1), so d/d s_j = P r / m + 2/(m - 1) A (s_j - mu), with
  // r = y - mu, P = S^-1, A = (P r r' P - P)/2; then through each
  // simulation's Jacobian (the summaries' and the generator's)
  if (const GaussianDensityEstimator* gaussian = dynamic_cast<const GaussianDensityEstimator*>(this->estimator->density_estimator.get()))
  {
    if (!gaussian->has_generator_jacobian())
      ilike::stop("the gradient of a synthetic likelihood needs its simulator written as a generator with a Jacobian (sbi(sl(…), "
                 "generator = h, noise = …), with h a template or gradient = J(variable, parameters, u)).");
    if (gaussian->get_unbiased())
      ilike::stop("the gradient of the unbiased synthetic likelihood (sl(…, unbiased = TRUE)) is not available.");
    const arma::mat &s = this->stored_simulations;
    const arma::mat &u = this->stored_noise;
    if ((s.n_rows < 2) || (u.n_rows != s.n_rows))
      ilike::stop("the gradient of a synthetic likelihood: the simulations or their noise were not kept.");
    const double m = double(s.n_rows);
    const arma::colvec y = this->estimator->data->get_colvec(gaussian->get_variables());
    const arma::colvec mu = arma::mean(s, 0).t();
    arma::mat covariance = arma::cov(s);
    if (!covariance.is_sympd())
      covariance = covariance + 0.0000000000001*arma::eye(arma::size(covariance)); // (as the estimate does)
    const arma::mat precision = arma::inv_sympd(covariance);
    const arma::colvec a = precision*(y - mu);
    const arma::mat A = 0.5*(a*a.t() - precision);
    const arma::mat &value = x[variable];
    arma::rowvec total(value.n_elem, arma::fill::zeros);
    for (arma::uword j = 0; j < s.n_rows; ++j)
    {
      const arma::colvec v = a/m + (2.0/(m - 1.0))*A*(s.row(j).t() - mu);
      // (GB-21: through the vector-Jacobian product, one reverse sweep, when the generator has one)
      const arma::rowvec part = gaussian->simulation_vjp_at(variable, x, arma::colvec(u.row(j).t()), v.t());
      if (part.n_elem != value.n_elem)
        ilike::stop("the gradient of a synthetic likelihood: a simulation's Jacobian has the wrong size.");
      total += part;
    }
    arma::mat gradient = total;
    gradient.reshape(value.n_rows, value.n_cols);
    return gradient;
  }
  ilike::stop("the gradient of a simulation-based likelihood is available for a scoring rule whose simulator is a "
             "generator (sbi(energy_score(…), generator = cpp::h, noise = cpp::draw_u, …)); for the others, use "
             "gradient = zeroth_order(…) on the move.");
}

arma::mat DensityLikelihoodEstimatorOutput::subsample_get_gradient_of_log(const std::string &variable,
                                                                          const Parameters &x)
{
  // need to use chain rule
  // need differential of llhd wrt parameters (easy) and differential of parameters wrt to theta (not easy)
  ilike::stop("DensityLikelihoodEstimatorOutput::subsample_get_gradient_of_log - not yet implemented.");
}

void DensityLikelihoodEstimatorOutput::fit(const std::vector<Parameters> &points)
{
  if (this->density_estimator_output!=NULL)
    this->density_estimator_output->fit(points);
  // (generalised-bayes.md GB-16) store_output = TRUE: the simulations kept
  // with the estimate (one per row, the variables in order), and a
  // generator's noise, for the final generation's record (continue_SMC)
  // (GB-19 S2) and whenever the estimator has a generator's Jacobian: its gradient reads them
  if ((this->estimator->store_output || this->estimator->density_estimator->has_generator_jacobian()) && !points.empty())
  {
    // (the variables the estimate reads: the data variables or their summaries, not the noise, kept apart)
    const std::vector<std::string> read = this->estimator->density_estimator->get_variables();
    this->stored_simulations = vector_of_parameters_to_mat(read, points);
    if (points[0].find_vector("ilike_noise") != NULL)
      this->stored_noise = vector_of_parameters_to_mat(std::string("ilike_noise"), points);
    else
      this->stored_noise.reset();
    if (this->estimator->simulation_variable_sizes.empty())
      for (const std::string &variable : read)
        this->estimator->simulation_variable_sizes.push_back(points[0][variable].n_elem);
    this->estimator->simulation_rows = this->stored_simulations.n_rows;
    this->estimator->simulation_columns = this->stored_simulations.n_cols;
    this->estimator->noise_columns = this->stored_noise.n_cols;
  }
}

// (generalised-bayes.md GB-16) continue_SMC: the stored run's simulations put
// back as the worker puts its own (a point per simulation, fitted), so that
// the estimate is the stored run's; then its fixed part, as after a simulation
void DensityLikelihoodEstimatorOutput::restore_simulations(const arma::mat &simulations, const arma::mat &noise,
                                                           const std::vector<arma::uword> &stored_sizes,
                                                           const Parameters &parameters)
{
  if (this->estimator->block_poisson)
    ilike::stop("continue_SMC: a debiased simulation-based likelihood (debias = block_poisson(...)) cannot be continued.");
  // (the continuation's outputs drew no simulations: the layout is the stored file's)
  if (this->estimator->simulation_variable_sizes.empty())
    this->estimator->simulation_variable_sizes = stored_sizes;
  const std::vector<arma::uword> &sizes = this->estimator->simulation_variable_sizes;
  arma::uword columns = 0;
  for (arma::uword size : sizes)
    columns += size;
  const std::vector<std::string> read = this->estimator->density_estimator->get_variables();
  if ((sizes.size() != read.size()) || (simulations.n_cols != columns) ||
      ((noise.n_elem > 0) && (noise.n_rows != simulations.n_rows)))
    ilike::stop("continue_SMC: the stored simulations have " + std::to_string(simulations.n_cols) + " numbers each, and the "
               "factor's simulations have " + std::to_string(columns) + ".");
  std::vector<Parameters> points(simulations.n_rows);
  for (arma::uword i = 0; i < simulations.n_rows; ++i)
  {
    arma::uword at = 0;
    for (size_t v = 0; v < sizes.size(); ++v)
    {
      points[i][read[v]] = arma::mat(simulations.row(i).subvec(at, at + sizes[v] - 1).t());
      at += sizes[v];
    }
    if (noise.n_elem > 0)
      points[i]["ilike_noise"] = arma::mat(noise.row(i).t());
  }
  this->fit(points);
  this->evaluate_smcfixed_part(parameters);
}

double DensityLikelihoodEstimatorOutput::restored_value_shift() const
{
  const ScoringRuleDensityEstimator* rule = dynamic_cast<const ScoringRuleDensityEstimator*>(this->estimator->density_estimator.get());
  const ScoringRuleDensityEstimatorOutput* output = dynamic_cast<const ScoringRuleDensityEstimatorOutput*>(this->density_estimator_output.get());
  if ((rule == NULL) || (output == NULL))
    return 0.0;
  const arma::uword n = rule->number_of_terms(*this->estimator->data);
  const arma::uword k = (output->active_terms < 0) ? n : arma::uword(output->active_terms);
  return rule->observation_term_shift(*this->estimator->data, k);
}

double DensityLikelihoodEstimatorOutput::value_at_old_rows(const arma::mat &simulations) const
{
  const ScoringRuleDensityEstimator* rule = dynamic_cast<const ScoringRuleDensityEstimator*>(this->estimator->density_estimator.get());
  if ((rule == NULL) || !rule->has_covariate_rows())
    ilike::stop("continue_SMC: new simulations at the restart are for a scoring rule with covariates.");
  const arma::mat y = rule->observation_rows(*this->estimator->data);
  const arma::uword d = y.n_cols;
  // (GB4-M) a whole data set has the rows before the first scored too
  const arma::uword earlier = arma::uword(rule->get_prequential_from()) - 1;
  if ((d == 0) || (simulations.n_cols % d != 0) || (simulations.n_cols/d <= earlier) || (simulations.n_cols/d - earlier > y.n_rows))
    ilike::stop("continue_SMC: the stored simulations have " + std::to_string(simulations.n_cols) + " elements, not a whole number of "
               "rows of the data, at most its " + std::to_string(y.n_rows + earlier) + ".");
  // (the old rows are the data's first: the continuation appends the new ones)
  const arma::mat old = y.rows(0, simulations.n_cols/d - earlier - 1);
  double total = 0.0;
  for (arma::uword t = 0; t < old.n_rows; ++t)
    total += rule->prequential_term(simulations, old, t);
  return -total;
}

void DensityLikelihoodEstimatorOutput::subsample_fit(const std::vector<Parameters> &points)
{
  if (this->subsample_density_estimator_output!=NULL)
    this->subsample_density_estimator_output->fit(points);
}

void DensityLikelihoodEstimatorOutput::print(std::ostream &os) const
{
  
}

void DensityLikelihoodEstimatorOutput::write_to_file(const std::string &dir_name,
                                                     const std::string &index)
{
  std::vector<double> values(this->compact_size());
  this->compact_values(values.data());
  this->write_compact_values(dir_name, index, values.data());
}

// (RL2) a continuation's particle: its first rows' term losses are the stored
// run's (the rest are computed from its forecasts when they enter); false if
// this is not a prequential rule
bool DensityLikelihoodEstimatorOutput::set_stored_terms(const arma::rowvec &stored)
{
  const ScoringRuleDensityEstimator* rule = dynamic_cast<const ScoringRuleDensityEstimator*>(this->estimator->density_estimator.get());
  ScoringRuleDensityEstimatorOutput* output = dynamic_cast<ScoringRuleDensityEstimatorOutput*>(this->density_estimator_output.get());
  if ((rule == NULL) || (output == NULL) || !rule->is_prequential())
    return false;
  const size_t T = rule->number_of_terms(*this->estimator->data);
  if (stored.n_elem > T)
    ilike::stop("continue_SMC: the stored run has more prequential terms than the data now.");
  arma::colvec terms(T, arma::fill::value(arma::datum::nan));
  for (arma::uword t = 0; t < stored.n_elem; ++t)
    terms(t) = stored(t);
  output->set_term_losses(terms);
  return true;
}

// (RL2) a prequential rule's number of terms (0 for any other estimator),
// whose rated losses follow the points in the compact values, for continue_SMC
size_t DensityLikelihoodEstimatorOutput::prequential_terms() const
{
  const ScoringRuleDensityEstimator* rule = dynamic_cast<const ScoringRuleDensityEstimator*>(this->estimator->density_estimator.get());
  if ((rule == NULL) || !rule->is_prequential())
    return 0;
  return rule->number_of_terms(*this->estimator->data);
}

// the simulations and noise in a compact record (store_output = TRUE; the
// same for every output of an estimator)
static size_t stored_simulation_size(const DensityLikelihoodEstimator* estimator)
{
  if (!estimator->get_store_output())
    return 0;
  return estimator->simulation_rows*(estimator->simulation_columns + estimator->noise_columns);
}

size_t DensityLikelihoodEstimatorOutput::compact_size() const
{
  // log-likelihood, time, (GB-16) with store_output = TRUE the simulations
  // and a generator's noise, and (RL2) a prequential rule's terms
  // (GB4-R) and a forecast's draw seed, as two numbers
  return 2 + stored_simulation_size(this->estimator) + this->prequential_terms() +
         (this->estimator->draws_rows_when_in() ? 2 + this->estimator->gradient_record_size : 0); // (GB4-R: and its gradient)
}

void DensityLikelihoodEstimatorOutput::compact_values(double *values) const
{
  values[0] = this->log_likelihood;
  values[1] = this->time;
  size_t offset = 2;
  // (GB-16) the simulations, one after another, then the noise
  const size_t simulation_size = stored_simulation_size(this->estimator);
  if (simulation_size > 0)
  {
    const size_t rows = this->estimator->simulation_rows;
    const size_t columns = this->estimator->simulation_columns, noise_columns = this->estimator->noise_columns;
    const bool complete = (this->stored_simulations.n_rows == rows) && (this->stored_simulations.n_cols == columns) &&
                          ((noise_columns == 0) || ((this->stored_noise.n_rows == rows) && (this->stored_noise.n_cols == noise_columns)));
    for (size_t i = 0; i < rows; ++i)
      for (size_t k = 0; k < columns; ++k)
        values[offset++] = complete ? this->stored_simulations(i, k) : arma::datum::nan;
    for (size_t i = 0; i < rows; ++i)
      for (size_t k = 0; k < noise_columns; ++k)
        values[offset++] = complete ? this->stored_noise(i, k) : arma::datum::nan;
  }
  // (RL2) a prequential rule's term losses (NaN for those not computed)
  const size_t terms = this->prequential_terms();
  if (terms > 0)
  {
    const ScoringRuleDensityEstimatorOutput* output = dynamic_cast<const ScoringRuleDensityEstimatorOutput*>(this->density_estimator_output.get());
    const arma::colvec empty;
    const arma::colvec &losses = (output != NULL) ? output->get_term_losses() : empty;
    // (GB4-R) with rows drawn as they enter, the terms of the rows wholly in
    // only: a row held in part is drawn again at a continuation
    const arma::colvec in = (this->rows_drawn && (output != NULL)) ? output->row_weights(terms) : arma::colvec();
    for (size_t t = 0; t < terms; ++t)
      values[offset++] = ((losses.n_elem == terms) && ((in.n_elem == 0) || (in(t) == 1.0))) ? losses(t) : arma::datum::nan;
  }
  // (generalised-bayes.md GB4-R) the draw seed of a forecast's rows: its
  // high and low 32 bits (exact as doubles), NaN when this estimate drew all
  // its rows at once
  if (this->estimator->draws_rows_when_in())
  {
    values[offset++] = this->rows_drawn ? double(this->rows_drawn->seed >> 32) : arma::datum::nan;
    values[offset++] = this->rows_drawn ? double(this->rows_drawn->seed & 0xffffffffULL) : arma::datum::nan;
    // (GB4-R) the gradient of the rows wholly in, as the last gradient
    // computed (NaN when none was, or rows have come in wholly since)
    const bool current = this->rows_drawn && (this->rows_drawn->gradient_whole >= 0) &&
                         (this->rows_drawn->gradient_whole == this->whole_rows());
    for (size_t v = 0; v < this->estimator->gradient_record_variables.size(); ++v)
    {
      // (the variable's size from the setup's parameters: the record has a fixed width)
      const size_t size = this->estimator->gradient_record_sizes[v];
      bool have = false;
      std::map<std::string, arma::mat>::const_iterator found;
      if (current)
      {
        found = this->rows_drawn->gradient.find(this->estimator->gradient_record_variables[v]);
        have = (found != this->rows_drawn->gradient.end()) && (found->second.n_elem == size);
      }
      for (size_t e = 0; e < size; ++e)
        values[offset++] = have ? found->second(e) : arma::datum::nan;
    }
  }
}

void DensityLikelihoodEstimatorOutput::write_compact_values(const std::string &dir_name,
                                                           const std::string &index,
                                                           const double *values)
{
  // Buffered: one write per generation in close_ofstreams (this used to
  // extend the HDF5 datasets once per value and once per simulated point).
  if (this->estimator->h5_file_path.empty())
  {
    std::string directory_name = dir_name + "_density";
    if (!directory_exists(directory_name))
      make_directory(directory_name);
    this->estimator->h5_file_path = directory_name + "/output.h5";
  }
  this->estimator->pending_log_likelihoods.push_back(values[0]);
  this->estimator->pending_times.push_back(values[1]);
  size_t n = this->compact_size();
  const size_t terms = this->prequential_terms(); // (RL2: the last values)
  // (GB-16) the simulations and noise: written only for the final generation
  const size_t simulation_size = stored_simulation_size(this->estimator);
  if ((simulation_size > 0) && this->estimator->writing_final_generation)
  {
    const size_t s = this->estimator->simulation_rows*this->estimator->simulation_columns;
    this->estimator->pending_simulations.insert(this->estimator->pending_simulations.end(), values + 2, values + 2 + s);
    this->estimator->pending_noise.insert(this->estimator->pending_noise.end(), values + 2 + s, values + 2 + simulation_size);
  }
  (void)n;
  // (GB4-R: the last values, the seed's two and the gradient's)
  const size_t gradients = this->estimator->draws_rows_when_in() ? this->estimator->gradient_record_size : 0;
  const size_t seeds = this->estimator->draws_rows_when_in() ? 2 : 0;
  if (terms > 0)
  {
    this->estimator->term_columns = terms;
    this->estimator->pending_terms.insert(this->estimator->pending_terms.end(), values + n - gradients - seeds - terms,
                                          values + n - gradients - seeds);
  }
  if (seeds > 0)
    this->estimator->pending_row_seeds.insert(this->estimator->pending_row_seeds.end(), values + n - gradients - 2, values + n - gradients);
  if (gradients > 0)
    this->estimator->pending_row_gradients.insert(this->estimator->pending_row_gradients.end(), values + n - gradients, values + n);
}

void DensityLikelihoodEstimatorOutput::forget_you_were_already_written_to_file()
{
}

void DensityLikelihoodEstimatorOutput::close_ofstreams()
{
  if (!this->estimator->pending_log_likelihoods.empty() &&
      !this->estimator->h5_file_path.empty())
  {
    std::shared_ptr<HighFive::File> file = h5_open_or_create(this->estimator->h5_file_path);
    h5_append_doubles(*file, "log_likelihood", this->estimator->pending_log_likelihoods);
    h5_append_doubles(*file, "time", this->estimator->pending_times);
    // (GB-16) the final generation's simulations: one row per record
    if (!this->estimator->pending_simulations.empty())
    {
      h5_append_rows(*file, "simulations", this->estimator->pending_simulations,
                     this->estimator->simulation_rows*this->estimator->simulation_columns);
      HighFive::Group root = file->getGroup("/");
      h5_set_sizet_attr(root, "simulation_rows", {this->estimator->simulation_rows});
      h5_set_sizet_attr(root, "simulation_variable_sizes",
                        std::vector<size_t>(this->estimator->simulation_variable_sizes.begin(), this->estimator->simulation_variable_sizes.end()));
      if (!this->estimator->pending_noise.empty())
        h5_append_rows(*file, "noise", this->estimator->pending_noise,
                       this->estimator->simulation_rows*this->estimator->noise_columns);
    }
    this->estimator->pending_simulations.clear();
    this->estimator->pending_noise.clear();
    if (!this->estimator->pending_terms.empty())
      h5_append_rows(*file, "term_losses", this->estimator->pending_terms, this->estimator->term_columns);
    this->estimator->pending_terms.clear();
    if (!this->estimator->pending_row_seeds.empty()) // (GB4-R)
      h5_append_rows(*file, "row_seeds", this->estimator->pending_row_seeds, 2);
    this->estimator->pending_row_seeds.clear();
    if (!this->estimator->pending_row_gradients.empty()) // (GB4-R)
      h5_append_rows(*file, "row_gradients", this->estimator->pending_row_gradients, this->estimator->gradient_record_size);
    this->estimator->pending_row_gradients.clear();
    this->estimator->pending_log_likelihoods.clear();
    this->estimator->pending_times.clear();
    this->estimator->pending_points.clear();
  }
  this->estimator->h5_file.reset();
  this->estimator->h5_file_path.clear();
}

// Adaptive summary (dev/plan.md 2.6a): only when smcfixed (the cached value).
int DensityLikelihoodEstimatorOutput::adaptive_summary_size() const
{
  // (GB6: a debiased estimate's sign is not in the summary)
  if (this->estimator->block_poisson)
    return -1;
  return this->estimator->smcfixed_flag ? 1 : -1;
}

void DensityLikelihoodEstimatorOutput::adaptive_summary(double *values) const
{
  values[0] = this->log_likelihood_smcfixed_part;
}

double DensityLikelihoodEstimatorOutput::smcadaptive_from_summary(const double *values,
                                                                  const Parameters &parameters) const
{
  return values[0];
}

bool DensityLikelihoodEstimatorOutput::carries_over() const
{
  return this->estimator->carries_seeds();
}

void DensityLikelihoodEstimatorOutput::carry_over_from(const LikelihoodEstimatorOutput &previous,
                                                       const Parameters &previous_parameters,
                                                       const Parameters &new_parameters,
                                                       const std::vector<std::string>* changed)
{
  if (!this->carries_over())
    return;
  const DensityLikelihoodEstimatorOutput* source = dynamic_cast<const DensityLikelihoodEstimatorOutput*>(&previous);
  if ((source == NULL) || (source->block_seeds.size() != this->estimator->block_poisson_blocks + 1))
    return;
  this->block_seeds = source->block_seeds;
  this->refresh_one_block = true;
  this->block_pending = true;
}

}
