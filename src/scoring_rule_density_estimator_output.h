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
  // (GB3) the gradient of the log of the factor (-rate * loss) with respect to
  // variable, at the parameters the simulations were made at
  arma::mat gradient_of_log(const std::string &variable, const Parameters &parameters, const Data &data) const;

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
