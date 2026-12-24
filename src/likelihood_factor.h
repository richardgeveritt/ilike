#ifndef LIKELIHOODFACTOR_H
#define LIKELIHOODFACTOR_H

#include <RcppArmadillo.h>
using namespace Rcpp;

#include "factor.h"
#include "distributions.h"

namespace ilike
{

class LikelihoodFactor : public Factor
{
  
public:
  
  LikelihoodFactor();
  LikelihoodFactor(Data* data_in);
  virtual ~LikelihoodFactor();
  
  LikelihoodFactor(const LikelihoodFactor &another);
  
  void operator=(const LikelihoodFactor &another);
  virtual LikelihoodFactor* likelihood_factor_duplicate() const=0;
  
  double evaluate(const Parameters &input) const;
  virtual double likelihood_evaluate(const Parameters &input) const=0;
  // (dev/plan.md 3.21) the largest log value over the variables that are not
  // in input (e.g. the state of a measurement model), at its data: +inf if
  // not known
  virtual double log_maximum(const Parameters &input) const { return arma::datum::inf; }
  // (CS2) false when evaluating changes state the factor keeps (it cannot be
  // evaluated from several threads at once)
  virtual bool thread_safe() const { return true; }
  // (B2) as LikelihoodEstimator::has_missing and draw_missing
  virtual bool has_missing(const Parameters &parameters) const { return false; }
  virtual double draw_missing(RandomNumberGenerator &rng, Parameters &parameters, bool weighted) const { return 0.0; }
  virtual bool missing_draw_has_density() const { return false; } // (C2900)
  
  arma::mat evaluate_gradient(const std::string &variable,
                              const Parameters &input) const;
  virtual arma::mat likelihood_evaluate_gradient(const std::string &variable,
                                                 const Parameters &input) const=0;
  
  // (C3060) the value, and the gradients in several variables, in one pass;
  // false (nothing changed) if the factor has no such function. value NULL:
  // only the gradients are wanted
  virtual bool evaluate_with_gradients(const std::vector<std::string> &variables, const Parameters &input,
                                       double* value, std::vector<arma::mat> &gradients) const { return false; }
  
  void set_data(Data* data_in);
  
protected:
  
  virtual void specific_set_data()=0;
  
  void make_copy(const LikelihoodFactor &another);
  
  // Not stored here. Stored in "main'.
  Data* data;
  
};
}

#endif
