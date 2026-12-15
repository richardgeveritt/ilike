#ifndef CUSTOMLIKELIHOODFACTOR_H
#define CUSTOMLIKELIHOODFACTOR_H

#include <RcppArmadillo.h>
using namespace Rcpp;

#include <vector>
#include "ilike_header.h"
#include "likelihood_factor.h"

namespace ilike
{

class CustomLikelihoodFactor : public LikelihoodFactor
{
  
public:
  
  CustomLikelihoodFactor();
  CustomLikelihoodFactor(EvaluateLogLikelihoodPtr likelihood_in,
                         Data* data_in);
  CustomLikelihoodFactor(EvaluateLogLikelihoodPtr likelihood_in,
                         EvaluateGradientLogLikelihoodPtr likelihood_gradient_in,
                         Data* data_in);
  
  virtual ~CustomLikelihoodFactor();
  
  CustomLikelihoodFactor(const CustomLikelihoodFactor &another);
  
  void operator=(const CustomLikelihoodFactor &another);
  Factor* duplicate() const;
  LikelihoodFactor* likelihood_factor_duplicate() const;
  
  double likelihood_evaluate(const Parameters &input) const;
  
  void set_maximum(EvaluateLogLikelihoodPtr maximum_in) { this->maximum = maximum_in; }
  double log_maximum(const Parameters &input) const
  {
    // (GB1) a scale other than 1 has no maximum from the user's (refused by
    // the language with a scale; inf, no bound, if it were reached)
    return ((this->maximum != NULL) && (this->scale == 1.0)) ? this->maximum(input, *this->data) : arma::datum::inf;
  }
  // (GB1, dev/algorithms/generalised-bayes.md) the factor's log is scale times
  // the user's function: density(…, rate = w) has scale w (a power of the
  // density), loss(f, rate = w) has scale -w (the factor exp(-w f)); gradients
  // are scaled alike
  void set_scale(double scale_in) { this->scale = scale_in; }
  double get_scale() const { return this->scale; }
  bool gradient_available(const std::string &variable) const { return this->likelihood_gradient != NULL; } // (C375)
  arma::mat likelihood_evaluate_gradient(const std::string &variable,
                                         const Parameters &input) const;
  // (C501) the user's second_gradient
  void set_second_gradient(EvaluateSecondGradientLogLikelihoodPtr second_gradient_in) { this->likelihood_second_gradient = second_gradient_in; }
  void set_directional_second_gradient(bool directional_in) { this->directional_second_gradient = directional_in; }
  bool has_directional_second_gradient() const { return this->directional_second_gradient; }
  void set_third_gradient(bool third_in) { this->third_gradient = third_in; }
  bool has_third_gradient() const { return this->third_gradient; }
  arma::mat evaluate_second_gradient(const std::string &variable1,
                                     const std::string &variable2,
                                     const Parameters &input) const;
  
protected:
  
  void specific_set_data();
  
  void make_copy(const CustomLikelihoodFactor &another);
  
  EvaluateLogLikelihoodPtr likelihood;
  EvaluateGradientLogLikelihoodPtr likelihood_gradient;
  EvaluateSecondGradientLogLikelihoodPtr likelihood_second_gradient = NULL;
  bool directional_second_gradient = false; // (C559)
  bool third_gradient = false; // (I4)
  EvaluateLogLikelihoodPtr maximum = NULL; // (density(…, maximum = cpp::f), dev/plan.md 3.21)
  double scale = 1.0; // (GB1)
  
};
}

#endif
