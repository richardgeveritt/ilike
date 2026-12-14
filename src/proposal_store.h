#ifndef PROPOSALSTORE_H
#define PROPOSALSTORE_H

#include <RcppArmadillo.h>
#include <memory>
using namespace Rcpp;

#include <vector>

#include "parameters.h"

namespace ilike
{

class GradientEstimatorOutput;

class ProposalStore
{
  
public:
  
  ProposalStore();
  virtual ~ProposalStore();
  
  ProposalStore(const Parameters &transformed_parameters_in);
  
  ProposalStore(GradientEstimatorOutput* gradient_estimator_output_in);
  
  ProposalStore(const Parameters &transformed_parameters_in,
                GradientEstimatorOutput* gradient_estimator_output_in);
  
  ProposalStore(const ProposalStore &another);
  
  void operator=(const ProposalStore &another);

  // Moves take the gradient estimator output (an owned pointer) instead of
  // duplicating it, and leave the source without one.
  ProposalStore(ProposalStore &&another);
  void operator=(ProposalStore &&another);
  
  void set_transformed_parameters(const Parameters &transformed_parameters_in);
  void set_gradient_estimator_output(GradientEstimatorOutput* gradient_estimator_output_in);
  
  GradientEstimatorOutput* get_gradient_estimator_output() const;
  
  const Parameters& get_transformed_parameters() const;
  // (R2a) the version of the transform the point was made with (a subspace's
  // basis changes between SMC steps)
  size_t get_transform_version() const { return this->transform_version; }
  void set_transform_version(size_t version_in) { this->transform_version = version_in; }
  
protected:
  
  Parameters transformed_parameters;
  size_t transform_version = 0;
  
  // stored here
  std::unique_ptr<GradientEstimatorOutput> gradient_estimator_output;
  
  void make_copy(const ProposalStore &another);
  
};
}

#endif
