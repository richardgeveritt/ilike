#ifndef DENSITYLIKELIHOODESTIMATORWORKER_H
#define DENSITYLIKELIHOODESTIMATORWORKER_H

#include <RcppArmadillo.h>
using namespace Rcpp;

#include "distributions.h"
#include "parameters.h"
#include "ilike_header.h"

namespace ilike
{

class DensityLikelihoodEstimator;
class DensityLikelihoodEstimatorOutput;

class DensityLikelihoodEstimatorWorker
{
public:
  
  DensityLikelihoodEstimatorWorker();
  
  DensityLikelihoodEstimatorWorker(DensityLikelihoodEstimator* the_dle_in);
  
  virtual ~DensityLikelihoodEstimatorWorker(void);
  
  DensityLikelihoodEstimatorWorker(const DensityLikelihoodEstimatorWorker &another);
  void operator=(const DensityLikelihoodEstimatorWorker &another);
  virtual DensityLikelihoodEstimatorWorker* duplicate() const=0;
  
  virtual std::vector<Parameters> get_points() const=0;
  size_t get_number_of_points() const;
  RandomNumberGenerator* get_rng();
  // (C2, bug found 2026-11-30) a copied estimator's worker works for the copy
  void set_dle(DensityLikelihoodEstimator* the_dle_in) { this->the_dle = the_dle_in; }
  size_t get_seed() const;
  void set_seed(size_t seed_in);
  
  void simulate(DensityLikelihoodEstimatorOutput* output);
  void simulate(DensityLikelihoodEstimatorOutput* output,
                const Parameters &conditioned_on_parameters);
  
  void subsample_simulate(DensityLikelihoodEstimatorOutput* output);
  void subsample_simulate(DensityLikelihoodEstimatorOutput* output,
                          const Parameters &conditioned_on_parameters);
  
protected:
  
  virtual void specific_simulate(DensityLikelihoodEstimatorOutput* output)=0;
  virtual void specific_simulate(DensityLikelihoodEstimatorOutput* output,
                                 const Parameters &conditioned_on_parameters)=0;
  
  virtual void subsample_specific_simulate(DensityLikelihoodEstimatorOutput* output)=0;
  virtual void subsample_specific_simulate(DensityLikelihoodEstimatorOutput* output,
                                           const Parameters &conditioned_on_parameters)=0;
  
  void make_copy(const DensityLikelihoodEstimatorWorker &another);
  
  DensityLikelihoodEstimator* the_dle; // not stored here
  
};
}

#endif
