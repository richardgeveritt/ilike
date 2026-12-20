#include "scoring_rule_density_estimator_output.h"
#include "scoring_rule_density_estimator.h"
#include "utils.h"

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

arma::mat ScoringRuleDensityEstimatorOutput::gradient_of_log(const std::string &variable, const Parameters &parameters,
                                                            const Data &data) const
{
  if (this->weights.n_elem != 0)
    Rcpp::stop("the gradient of a scoring rule from weighted simulations is not available.");
  const arma::mat y = this->estimator->observation_rows(data);
  return this->estimator->gradient_of_log(variable, parameters, this->simulations, this->noise, y,
                                          this->tempering_weights(y.n_rows), &data);
}

// (GB11) under data tempering (an active count set), the observation weights;
// otherwise empty (all observations whole)
arma::colvec ScoringRuleDensityEstimatorOutput::tempering_weights(arma::uword n) const
{
  if (this->active_terms < 0)
    return arma::colvec();
  return this->estimator->observation_weights(n, this->active_terms, this->active_share);
}

double ScoringRuleDensityEstimatorOutput::evaluate(const Data &point) const
{
  if (this->estimator->is_prequential())
  {
    if (this->weights.n_elem != 0)
      Rcpp::stop("a prequential scoring rule from weighted simulations is not available.");
    arma::mat y = this->estimator->observation_rows(point);
    const arma::uword terms = y.n_rows;
    if (this->simulations.n_cols != terms*y.n_cols)
      Rcpp::stop("a scoring rule scored row by row (prequential, or with covariates): each simulation has " +
                 std::to_string(this->simulations.n_cols) + " elements, but the " + std::to_string(terms) +
                 " rows of the data have " + std::to_string(terms*y.n_cols) + ".");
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
    Rcpp::stop("data tempering of a scoring rule from weighted simulations is not available.");
  return -this->estimator->get_rate()*this->estimator->loss_of(this->simulations, this->weights,
                                                               this->estimator->observation_rows(point));
}

}
