#ifndef GRADIENTESTIMATOROUTPUT_H
#define GRADIENTESTIMATOROUTPUT_H

#include <RcppArmadillo.h>
using namespace Rcpp;

#include <string>
#include "particle.h"

namespace ilike
{

class GradientEstimatorOutput
{
  
public:
  
  GradientEstimatorOutput();
  virtual ~GradientEstimatorOutput();
  
  GradientEstimatorOutput(const GradientEstimatorOutput &another);
  
  void operator=(const GradientEstimatorOutput &another);
  virtual GradientEstimatorOutput* duplicate() const=0;
  
  virtual arma::mat get_gradient_of_log(const std::string &variable,
                                        const Index* index,
                                        const Particle &particle)=0;

  virtual arma::mat subsample_get_gradient_of_log(const std::string &variable,
                                                  const Index* index,
                                                  const Particle &particle)=0;

  virtual void simulate_auxiliary_variables()=0;

  // (2026-11-28) forget the gradients found so far: the target has changed
  // (SMC's next distribution), so they are no longer its gradients
  virtual void forget_gradients() {}

protected:
  
  void make_copy(const GradientEstimatorOutput &another);
  
};
}

#endif
