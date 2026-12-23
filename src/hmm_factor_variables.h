#ifndef HMMFACTORVARIABLES_H
#define HMMFACTORVARIABLES_H

#include <RcppArmadillo.h>
#include <memory>
using namespace Rcpp;

#include <vector>
#include "factor_variables.h"

namespace ilike
{

class HMMFactors;
class Index;
class LikelihoodEstimatorOutput;
class Factors;

class HMMFactorVariables : public FactorVariables
{
  
public:
  
  HMMFactorVariables();
  
  HMMFactorVariables(const HMMFactors* factors_in,
                     std::vector<LikelihoodEstimatorOutput*> likelihood_estimator_outputs_in);

  HMMFactorVariables(const HMMFactors* factors_in,
                     std::vector<LikelihoodEstimatorOutput*> likelihood_estimator_outputs_in,
                     Particle* particle_in);
  
  virtual ~HMMFactorVariables();
  
  HMMFactorVariables(const HMMFactorVariables &another);
  
  void operator=(const HMMFactorVariables &another);
  FactorVariables* duplicate() const;
  FactorVariables* copy_with_new_outputs(const Parameters &new_parameters,
                                         const Index* new_outputs_index) const;
  
  void evaluate_smcfixed_part_of_likelihoods(const Index* index);
  double evaluate_smcadaptive_part_given_smcfixed_likelihoods(const Index* index);
  
  double evaluate_likelihoods(const Index* index) const;
  double get_cached_likelihoods(const Index* index) const;
  double subsample_get_cached_likelihoods(const Index* index) const;
  FactorVariables* subsample_copy_with_new_outputs(const Parameters &new_parameters,
                                                   const Index* new_outputs_index) const;
  std::vector<size_t> find_changed_exact_factors(const Index* new_outputs_index) const;
  
  void subsample_evaluate_smcfixed_part_of_likelihoods(const Index* index);
  double subsample_evaluate_smcadaptive_part_given_smcfixed_likelihoods(const Index* index);
  double subsample_evaluate_likelihoods(const Index* index) const;

  // (C406) the parameters factor i is evaluated at (NULL: no term)
  const Parameters* parameters_for(size_t i, Parameters &scratch) const;
  arma::mat direct_get_gradient_of_log(const Index* index,
                                       const std::string &variable) const;
  
  arma::mat direct_subsample_get_gradient_of_log(const Index* index,
                                                 const std::string &variable) const;
  
  const Factors* get_factors() const;
  // (dev/efficiency.md item 3) to an equal HMMFactors object
  bool repoint_to(const Factors* factors);

  bool recycle_all_outputs(const Factors* factors,
  
                           const Parameters &new_parameters);
  
  void forget_you_were_already_written_to_file();
  
  void write_to_file(const std::string &directory_name,
                     const std::string &index) const;
  
  void close_ofstreams();
  
protected:
  
  // Stored in likelihood_estimator.
  const HMMFactors* hmm_factors;
  
  // The transition density cached by evaluate_smcfixed_part_of_likelihoods.
  // 0 unless set: two constructors left it uninitialised (B27).
  double dynamic_smcfixed_part = 0.0;
  
  void make_copy(const HMMFactorVariables &another);
  
  // stored here
  //LikelihoodEstimatorOutput* initial_prior;
  
  // stored here
  // these are the likelihood terms for each measurement
  // owned (dev/plan.md 3.5, CH3)
public:
  // (FS7) the output of factor i (its second derivatives, for the Hessian of forward(inner))
  LikelihoodEstimatorOutput* get_output(size_t i) const { return this->likelihood_estimator_outputs[i].get(); }
protected:
  std::vector<std::unique_ptr<LikelihoodEstimatorOutput>> likelihood_estimator_outputs;

  
  // stored here
  // data temporarily used in a likelihood estimator
  // set up to be a vector of Data* - to allow one for each llhd_estimator, but not using this funtionality at the moment - will always be one element - the same for all llhd_estimators
  std::vector<Data*> likelihood_estimator_temp_data;
  
};
}

#endif
