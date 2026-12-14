#ifndef CUSTOMDISTRIBUTIONFACTOR_H
#define CUSTOMDISTRIBUTIONFACTOR_H

#include <RcppArmadillo.h>
using namespace Rcpp;

#include <vector>
#include "distribution_factor.h"
#include "ilike_header.h"

namespace ilike
{

class CustomDistributionFactor : public DistributionFactor
{
  
public:
  
  CustomDistributionFactor();
  
  CustomDistributionFactor(EvaluateLogDistributionPtr distribution_in);
  
  CustomDistributionFactor(EvaluateLogDistributionPtr distribution_in,
                           EvaluateGradientLogDistributionPtr distribution_gradient_in);
  
  virtual ~CustomDistributionFactor();
  
  CustomDistributionFactor(const CustomDistributionFactor &another);
  
  void operator=(const CustomDistributionFactor &another);
  Factor* duplicate() const;
  DistributionFactor* distribution_factor_duplicate() const;
  
  double distribution_evaluate(const Parameters &input) const;
  
  bool gradient_available(const std::string &variable) const { return this->distribution_gradient != NULL; } // (C375)
  arma::mat distribution_evaluate_gradient(const std::string &variable,
                                           const Parameters &input) const;
  // (C501) the user's second_gradient
  void set_second_gradient(EvaluateSecondGradientLogDistributionPtr second_gradient_in) { this->distribution_second_gradient = second_gradient_in; }
  void set_directional_second_gradient(bool directional_in) { this->directional_second_gradient = directional_in; }
  bool has_directional_second_gradient() const { return this->directional_second_gradient; }
  void set_third_gradient(bool third_in) { this->third_gradient = third_in; }
  bool has_third_gradient() const { return this->third_gradient; }
  arma::mat evaluate_second_gradient(const std::string &variable1,
                                     const std::string &variable2,
                                     const Parameters &input) const;
  
protected:
  
  void make_copy(const CustomDistributionFactor &another);
  
  EvaluateLogDistributionPtr distribution;
  EvaluateGradientLogDistributionPtr distribution_gradient;
  EvaluateSecondGradientLogDistributionPtr distribution_second_gradient = NULL;
  bool directional_second_gradient = false; // (C559)
  bool third_gradient = false; // (I4)
  
};
}

#endif
