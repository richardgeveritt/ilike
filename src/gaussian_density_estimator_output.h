#ifndef GAUSSIANDENSITYESTIMATOROUTPUT_H
#define GAUSSIANDENSITYESTIMATOROUTPUT_H

#include <RcppArmadillo.h>
#include <memory>
using namespace Rcpp;

#include "density_estimator_output.h"

namespace ilike
{

class VectorParameterEstimator;
class MatrixParameterEstimator;
class GaussianDensityEstimator;

class GaussianDensityEstimatorOutput : public DensityEstimatorOutput
{
  
public:
  
  GaussianDensityEstimatorOutput();
  
  GaussianDensityEstimatorOutput(GaussianDensityEstimator* estimator_in);
  
  virtual ~GaussianDensityEstimatorOutput();
  
  GaussianDensityEstimatorOutput(const GaussianDensityEstimatorOutput &another);
  
  void operator=(const GaussianDensityEstimatorOutput &another);
  DensityEstimatorOutput* duplicate() const;
  
  void fit(const std::vector<Parameters> &points,
           const arma::colvec &normalised_log_weights);
  
  double evaluate(const Data &point) const;
  bool repoint_estimator(DensityEstimator* estimator_in);
  
protected:
  
  // not stored heres
  GaussianDensityEstimator* estimator;
  
  // Stored here.
  std::unique_ptr<VectorParameterEstimator> mean_estimator;
  std::unique_ptr<MatrixParameterEstimator> covariance_estimator;
  
  void make_copy(const GaussianDensityEstimatorOutput &another);
  
};
}

#endif
