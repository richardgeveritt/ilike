#ifndef DENSITYESTIMATOROUTPUT_H
#define DENSITYESTIMATOROUTPUT_H

#include <RcppArmadillo.h>
using namespace Rcpp;

#include <vector>
#include "parameters.h"

namespace ilike
{

class DensityEstimator;

class DensityEstimatorOutput
{
  
public:
  
  DensityEstimatorOutput();
  virtual ~DensityEstimatorOutput();
  
  DensityEstimatorOutput(const DensityEstimatorOutput &another);
  
  void operator=(const DensityEstimatorOutput &another);
  virtual DensityEstimatorOutput* duplicate() const=0;
  
  virtual void fit(const std::vector<Parameters> &points,
                   const arma::colvec &normalised_log_weights)=0;
  void fit(const std::vector<Parameters> &points);
  
  virtual double evaluate(const Parameters &point) const=0;

  // (dev/efficiency.md, parallel sbi factors) point this output at
  // estimator_in, the same estimator in another copy of the factors (after a
  // parallel group's moves, made with the group's copy). False if this kind
  // of output cannot be repointed.
  virtual bool repoint_estimator(DensityEstimator* estimator_in) { return false; }
  
protected:
  
  size_t n;
  
  void make_copy(const DensityEstimatorOutput &another);
  
};
}

#endif
