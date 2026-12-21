#ifndef SCORINGRULEDENSITYESTIMATOROUTPUT_H
#define SCORINGRULEDENSITYESTIMATOROUTPUT_H

#include <RcppArmadillo.h>
using namespace Rcpp;

#include "density_estimator_output.h"

namespace ilike
{

class ScoringRuleDensityEstimator;

// (GB1) the simulations of one evaluation of a scoring rule (m x d); its
// "log density at the data" is -rate * loss (scoring_rule_density_estimator.h)
class ScoringRuleDensityEstimatorOutput : public DensityEstimatorOutput
{

public:

  ScoringRuleDensityEstimatorOutput();
  ScoringRuleDensityEstimatorOutput(ScoringRuleDensityEstimator* estimator_in);
  virtual ~ScoringRuleDensityEstimatorOutput();

  ScoringRuleDensityEstimatorOutput(const ScoringRuleDensityEstimatorOutput &another);
  void operator=(const ScoringRuleDensityEstimatorOutput &another);
  DensityEstimatorOutput* duplicate() const;

  void fit(const std::vector<Parameters> &points,
           const arma::colvec &normalised_log_weights);
  double evaluate(const Data &point) const;
  bool repoint_estimator(DensityEstimator* estimator_in);
  // (GB3) the gradient of the log of the factor (-rate * loss) with respect to
  // variable, at the parameters the simulations were made at
  arma::mat gradient_of_log(const std::string &variable, const Parameters &parameters, const Data &data) const;
  // (generalised-bayes.md GB4-R) the same, rows whose forecasts are not
  // drawn left out, and the part of the rows wholly in (in whole)
  arma::mat gradient_of_log(const std::string &variable, const Parameters &parameters, const Data &data, arma::mat* whole) const;
  // each row's weight in the target (1 for every row when not tempered)
  arma::colvec row_weights(arma::uword n) const;
  // (generalised-bayes.md GB4-L) a forecast's rows drawn when they enter the
  // sequence: m simulations of `columns` numbers, none drawn (NaN); then term
  // t's m forecasts (m x d) and noise (m x q, or empty) put in, its cached
  // term cleared, the others kept
  void start_rows(arma::uword m, arma::uword columns);
  void fill_row(arma::uword t, arma::uword terms, const arma::mat &values, const arma::mat &row_noise);
  const arma::mat &get_simulations() const { return this->simulations; }
  const arma::mat &get_noise() const { return this->noise; }

protected:

  void make_copy(const ScoringRuleDensityEstimatorOutput &another);

  // not stored here
  ScoringRuleDensityEstimator* estimator;
  // stored here
  arma::mat simulations;
  arma::colvec weights; // (GB2b) empty: equal weights
  arma::mat noise;      // (GB3) each simulation's noise u (a row), when made by a generator
public:
  // (GB4) the active terms of a prequential rule under data tempering: the
  // first k fully, the next with the share r (k = -1: all)
  long active_terms = -1;
  double active_share = 0.0;
  // (GB11) the same for a rule that is not prequential: weights on its observations
  arma::colvec tempering_weights(arma::uword n) const;
protected:
  // (GB4) each term's rated loss, computed once per simulation when first
  // needed (NaN: not yet), so that a target's value is a sum of cached terms
  mutable arma::colvec term_losses;
public:
  // (RL2, continue_SMC) the prequential terms' cached rated losses (NaN: not
  // computed yet), written with the final generation and put back in a
  // continuation, so that the old rows keep the estimates of the stored run
  const arma::colvec &get_term_losses() const { return this->term_losses; }
  void set_term_losses(const arma::colvec &terms) { this->term_losses = terms; }
protected:

};

}

#endif
