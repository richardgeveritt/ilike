#include "scoring_rule_density_estimator_output.h"
#include "hooks.h"
#include "scoring_rule_density_estimator.h"
#include "utils.h"
#include <algorithm>
#include <cmath>

namespace ilike
{

ScoringRuleDensityEstimatorOutput::ScoringRuleDensityEstimatorOutput()
:DensityEstimatorOutput()
{
  this->estimator = NULL;
}

ScoringRuleDensityEstimatorOutput::ScoringRuleDensityEstimatorOutput(ScoringRuleDensityEstimator* estimator_in)
:DensityEstimatorOutput()
{
  this->estimator = estimator_in;
}

ScoringRuleDensityEstimatorOutput::~ScoringRuleDensityEstimatorOutput()
{
}

ScoringRuleDensityEstimatorOutput::ScoringRuleDensityEstimatorOutput(const ScoringRuleDensityEstimatorOutput &another)
:DensityEstimatorOutput(another)
{
  this->make_copy(another);
}

void ScoringRuleDensityEstimatorOutput::operator=(const ScoringRuleDensityEstimatorOutput &another)
{
  if (this == &another)
    return;
  DensityEstimatorOutput::operator=(another);
  this->make_copy(another);
}

DensityEstimatorOutput* ScoringRuleDensityEstimatorOutput::duplicate() const
{
  return new ScoringRuleDensityEstimatorOutput(*this);
}

void ScoringRuleDensityEstimatorOutput::make_copy(const ScoringRuleDensityEstimatorOutput &another)
{
  this->estimator = another.estimator;
  this->simulations = another.simulations;
  this->weights = another.weights;
  this->noise = another.noise;
  this->active_terms = another.active_terms;
  this->active_share = another.active_share;
  this->term_losses = another.term_losses;
}

void ScoringRuleDensityEstimatorOutput::fit(const std::vector<Parameters> &points,
                                            const arma::colvec &normalised_log_weights)
{
  // (GB2b) weighted simulations (a posterior predictive's, pooled over
  // weighted particles) keep their weights; equal ones are the usual case
  if ((normalised_log_weights.n_elem > 1) &&
      (arma::max(normalised_log_weights) - arma::min(normalised_log_weights) > 1e-10))
  {
    this->weights = arma::exp(normalised_log_weights - arma::max(normalised_log_weights));
    this->weights = this->weights/arma::accu(this->weights);
  }
  else
    this->weights.reset();
  this->n = points.size();
  this->term_losses.reset(); // (GB4) new simulations, new terms
  this->simulations = vector_of_parameters_to_mat(this->estimator->get_variables(), points);
  // (GB3) a generator's simulations carry their noise, kept for the gradient
  if (this->estimator->has_gradient() && !points.empty() && (points[0].find_vector("ilike_noise") != NULL))
    this->noise = vector_of_parameters_to_mat(std::string("ilike_noise"), points);
  else
    this->noise.reset();
}

void ScoringRuleDensityEstimatorOutput::start_rows(arma::uword m, arma::uword columns)
{
  this->weights.reset();
  this->n = m;
  this->term_losses.reset();
  this->simulations = arma::mat(m, columns, arma::fill::value(arma::datum::nan));
  this->noise.reset();
}

void ScoringRuleDensityEstimatorOutput::fill_row(arma::uword t, arma::uword terms, const arma::mat &values, const arma::mat &row_noise)
{
  const arma::uword d = values.n_cols;
  if ((values.n_rows != this->simulations.n_rows) || (terms*d != this->simulations.n_cols))
    ilike::stop("a forecast drawn when its row enters: row " + std::to_string(t + 1) + "'s forecasts have " + std::to_string(d) +
               " element(s) each, and the simulations " + std::to_string(this->simulations.n_cols) + " for " + std::to_string(terms) + " rows.");
  for (arma::uword c = 0; c < d; ++c)
    this->simulations.col(t + c*terms) = values.col(c);
  const arma::uword q = row_noise.n_cols;
  if (q > 0)
  {
    if (this->noise.n_elem == 0)
      this->noise = arma::mat(values.n_rows, terms*q, arma::fill::value(arma::datum::nan));
    if (this->noise.n_cols != terms*q)
      ilike::stop("a forecast written as a generator: row " + std::to_string(t + 1) + "'s noise has " + std::to_string(q) +
                 " numbers, and each row's must have the same number.");
    this->noise.cols(t*q, (t + 1)*q - 1) = row_noise;
  }
  if (t < this->term_losses.n_elem)
    this->term_losses(t) = arma::datum::nan;
}

arma::mat ScoringRuleDensityEstimatorOutput::gradient_of_log(const std::string &variable, const Parameters &parameters,
                                                            const Data &data) const
{
  if (this->weights.n_elem != 0)
    ilike::stop("the gradient of a scoring rule from weighted simulations is not available.");
  // (generalised-bayes.md GB4-L) forecasts drawn when their rows enter, none in yet: no term, no gradient
  if ((this->noise.n_elem == 0) && (this->simulations.n_elem > 0) &&
      std::all_of(this->simulations.begin(), this->simulations.end(), [](double v) { return std::isnan(v); }))
    return arma::zeros(arma::size(parameters[variable]));
  const arma::mat y = this->estimator->observation_rows(data);
  return this->estimator->gradient_of_log(variable, parameters, this->simulations, this->noise, y,
                                          this->tempering_weights(y.n_rows));
}

arma::colvec ScoringRuleDensityEstimatorOutput::row_weights(arma::uword n) const
{
  arma::colvec c = this->tempering_weights(n);
  if (c.n_elem == 0)
  {
    // (a prequential rule without a tempering order: the first k whole, the next at the share)
    c = arma::colvec(n, arma::fill::ones);
    if ((this->active_terms >= 0) && (this->estimator->is_prequential()) && !this->estimator->has_tempering_order())
      for (arma::uword t = 0; t < n; ++t)
        c(t) = (t < arma::uword(this->active_terms)) ? 1.0 : ((t == arma::uword(this->active_terms)) ? this->active_share : 0.0);
  }
  return c;
}

arma::mat ScoringRuleDensityEstimatorOutput::gradient_of_log(const std::string &variable, const Parameters &parameters,
                                                            const Data &data, arma::mat* whole) const
{
  if (this->weights.n_elem != 0)
    ilike::stop("the gradient of a scoring rule from weighted simulations is not available.");
  const arma::mat y = this->estimator->observation_rows(data);
  arma::colvec c = this->row_weights(y.n_rows);
  // (rows whose forecasts are not drawn are left out)
  const arma::uword stride = (y.n_cols > 0) ? this->simulations.n_cols/y.n_cols : 0;
  bool any = false;
  for (arma::uword t = 0; t < c.n_elem; ++t)
  {
    if ((this->simulations.n_rows > 0) && (stride == y.n_rows) && std::isnan(this->simulations(0, t)))
      c(t) = 0.0;
    any = any || (c(t) > 0.0);
  }
  if (!any)
  {
    if (whole != NULL)
      *whole = arma::zeros(arma::size(parameters[variable]));
    return arma::zeros(arma::size(parameters[variable]));
  }
  const arma::colvec c_whole = arma::conv_to<arma::colvec>::from(c == 1.0);
  return this->estimator->gradient_of_log(variable, parameters, this->simulations, this->noise, y, c, whole, c_whole);
}

// (GB11) under data tempering (an active count set), the observation weights;
// otherwise empty (all observations whole)
arma::colvec ScoringRuleDensityEstimatorOutput::tempering_weights(arma::uword n) const
{
  if (this->active_terms < 0)
    return arma::colvec();
  return this->estimator->observation_weights(n, this->active_terms, this->active_share);
}

// (dev/efficiency.md, parallel sbi factors) the simulations, noise and
// cached terms are this output's own; the rule is read from the estimator
bool ScoringRuleDensityEstimatorOutput::repoint_estimator(DensityEstimator* estimator_in)
{
  ScoringRuleDensityEstimator* estimator = dynamic_cast<ScoringRuleDensityEstimator*>(estimator_in);
  if (estimator == NULL)
    return false;
  this->estimator = estimator;
  return true;
}

double ScoringRuleDensityEstimatorOutput::evaluate(const Data &point) const
{
  if (this->estimator->is_prequential())
  {
    if (this->weights.n_elem != 0)
      ilike::stop("a prequential scoring rule from weighted simulations is not available.");
    arma::mat y = this->estimator->observation_rows(point);
    const arma::uword terms = y.n_rows;
    this->estimator->row_stride(this->simulations, y); // (checks the simulation's size)
    const size_t k = (this->active_terms < 0) ? size_t(terms) : std::min(size_t(this->active_terms), size_t(terms));
    const double r = (k < terms) ? this->active_share : 0.0;
    if (this->term_losses.n_elem != terms)
      this->term_losses = arma::colvec(terms, arma::fill::value(arma::datum::nan));
    // (GB-19 S3) rows taken in a random order (covariates): the shares by that order
    const arma::colvec c = this->estimator->has_tempering_order() ? this->estimator->observation_weights(terms, long(k), r)
                                                                  : arma::colvec();
    double total = 0.0;
    for (arma::uword t = 0; t < terms; ++t)
    {
      const double share = (c.n_elem > 0) ? c(t) : ((t < k) ? 1.0 : ((t == k) ? r : 0.0));
      if (share == 0.0)
      {
        if (c.n_elem == 0)
          break;
        continue;
      }
      if (std::isnan(this->term_losses(t)))
        this->term_losses(t) = this->estimator->prequential_term(this->simulations, y, t);
      total += share*this->term_losses(t);
    }
    return -total;
  }
  if (this->weights.n_elem == 0)
  {
    const arma::mat y = this->estimator->observation_rows(point);
    return -this->estimator->rated_loss(this->simulations, y, this->tempering_weights(y.n_rows));
  }
  if (this->active_terms >= 0)
    ilike::stop("data tempering of a scoring rule from weighted simulations is not available.");
  return -this->estimator->get_rate()*this->estimator->loss_of(this->simulations, this->weights,
                                                               this->estimator->observation_rows(point));
}

}
