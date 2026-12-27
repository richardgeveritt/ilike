#ifndef EXACTLIKELIHOODESTIMATOR_H
#define EXACTLIKELIHOODESTIMATOR_H

#include <RcppArmadillo.h>
using namespace Rcpp;

#include <vector>

#include "likelihood_estimator.h"
#include "likelihood_factor.h"
#include "ilike_header.h"
#include "parameters.h"
#include "ilike_hdf5_utils.h"
#include <memory>

namespace ilike
{

class ExactLikelihoodEstimatorOutput;
class IndependentProposalKernel;
class DistributionFactor;
class LikelihoodFactor;
class ProposalKernel;

class ExactLikelihoodEstimator : public LikelihoodEstimator
{
  
public:
  
  ExactLikelihoodEstimator();
  
  ExactLikelihoodEstimator(RandomNumberGenerator* rng_in,
                           size_t* seed_in,
                           Data* data_in,
                           EvaluateLogLikelihoodPtr llhd_in,
                           bool smcfixed_flag_in);
  
  ExactLikelihoodEstimator(RandomNumberGenerator* rng_in,
                           size_t* seed_in,
                           Data* data_in,
                           EvaluateLogDistributionPtr dist_in,
                           bool smcfixed_flag_in);
  
  ExactLikelihoodEstimator(RandomNumberGenerator* rng_in,
                           size_t* seed_in,
                           Data* data_in,
                           DistributionFactor* dist_in,
                           bool smcfixed_flag_in);
  
  ExactLikelihoodEstimator(RandomNumberGenerator* rng_in,
                           size_t* seed_in,
                           Data* data_in,
                           const std::vector<DistributionFactor*> &numerator_distribution_factors_in,
                           bool smcfixed_flag_in);
  
  ExactLikelihoodEstimator(RandomNumberGenerator* rng_in,
                           size_t* seed_in,
                           Data* data_in,
                           LikelihoodFactor* llhd_in,
                           bool smcfixed_flag_in);
  
  ExactLikelihoodEstimator(RandomNumberGenerator* rng_in,
                           size_t* seed_in,
                           Data* data_in,
                           const std::vector<LikelihoodFactor*> &numerator_likelihood_factors_in,
                           bool smcfixed_flag_in);
  
  ExactLikelihoodEstimator(RandomNumberGenerator* rng_in,
                           size_t* seed_in,
                           Data* data_in,
                           const std::vector<DistributionFactor*> &numerator_distribution_factors_in,
                           const std::vector<LikelihoodFactor*> &numerator_likelihood_factors_in,
                           bool smcfixed_flag_in);
  
  ExactLikelihoodEstimator(RandomNumberGenerator* rng_in,
                           size_t* seed_in,
                           Data* data_in,
                           const std::vector<DistributionFactor*> &numerator_distribution_factors_in,
                           const std::vector<LikelihoodFactor*> &numerator_likelihood_factors_in,
                           const std::vector<ProposalKernel*> &numerator_likelihood_proposals_in,
                           bool smcfixed_flag_in);
  
  ExactLikelihoodEstimator(RandomNumberGenerator* rng_in,
                           size_t* seed_in,
                           Data* data_in,
                           IndependentProposalKernel* dist_in,
                           bool smcfixed_flag_in);
  
  ExactLikelihoodEstimator(RandomNumberGenerator* rng_in,
                           size_t* seed_in,
                           Data* data_in,
                           ProposalKernel* dist_in,
                           bool smcfixed_flag_in);
  
  ExactLikelihoodEstimator(RandomNumberGenerator* rng_in,
                           size_t* seed_in,
                           Data* data_in,
                           EvaluateLogDistributionPtr prior_in,
                           EvaluateLogLikelihoodPtr llhd_in,
                           bool smcfixed_flag_in);

  virtual ~ExactLikelihoodEstimator();
  
  ExactLikelihoodEstimator(const ExactLikelihoodEstimator &another);
  
  void operator=(const ExactLikelihoodEstimator &another);
  LikelihoodEstimator* duplicate() const;

  LikelihoodEstimatorOutput* initialise();

  // the model is evaluated without random numbers; a summary exists when
  // smcfixed (dev/plan.md 2.6a)
  bool supports_flat_generations() const { return this->smcfixed_flag; }
  bool supports_restore_from_summary() const { return this->smcfixed_flag; }
  // (dev/efficiency.md W5, route F) otherwise kept through the points
  bool restores_by_evaluating() const { return !this->smcfixed_flag; }
  // (B2) over its likelihood factors (ssm(…, path = x)'s complete-data factor)
  bool has_missing(const Parameters &parameters) const
  {
    for (const auto &factor : this->numerator_likelihood_factors)
      if (factor->has_missing(parameters))
        return true;
    return false;
  }
  double draw_missing(RandomNumberGenerator &rng, Parameters &parameters, bool weighted)
  {
    double log_density = 0.0;
    for (const auto &factor : this->numerator_likelihood_factors)
      if (factor->has_missing(parameters))
        log_density = log_density + factor->draw_missing(rng, parameters, weighted);
    return log_density;
  }
  bool missing_draw_has_density() const // (C2900)
  {
    for (const auto &factor : this->numerator_likelihood_factors)
      if (factor->missing_draw_has_density())
        return true;
    return false;
  }
  // (C3060) the value and gradients of a single likelihood factor that gives them
  // in one pass; false if it does not, or there are other factors
  bool evaluate_with_gradients(const std::vector<std::string> &variables, const Parameters &parameters,
                               double* value, std::vector<arma::mat> &gradients) const
  {
    return (this->numerator_likelihood_factors.size() == 1) && this->numerator_distribution_factors.empty() && this->numerator_proposals.empty() &&
           this->numerator_likelihood_factors[0]->evaluate_with_gradients(variables, parameters, value, gradients);
  }
  bool supports_reinitialise() const { return true; }
  // (CS2) unless a factor keeps state while evaluating (ssm(…, path = x)'s filter)
  bool supports_parallel_chunks() const
  {
    for (const auto &factor : this->numerator_likelihood_factors)
      if (!factor->thread_safe())
        return false;
    return true;
  }
  LikelihoodEstimatorOutput* initialise(const Parameters &parameters);
  
  void setup();
  void setup(const Parameters &parameters);

  // (dev/plan.md 3.21) the sum of its factors' maxima (+inf unless every
  // part has one)
  double log_maximum(const Parameters &parameters) const;

  // (CS2) its likelihood factors (to find the filter of an ssm(…, path = x) factor)
  size_t number_of_likelihood_factors() const { return this->numerator_likelihood_factors.size(); }
  // (C375) exact if every factor's gradient is and every measurement kernel
  // gives its gradient in the variable (independent proposals as factors: no)
  bool gradient_available(const std::string &variable) const;
  // (a proposal as a factor may have no gradient: the check before the run)
  bool gives_gradient() const;
  const LikelihoodFactor* get_likelihood_factor(size_t i) const { return this->numerator_likelihood_factors[i].get(); }

protected:
  
  void specific_change_data(Data* new_data);
  
  friend ExactLikelihoodEstimatorOutput;
  double evaluate(const Parameters &parameters) const;
  arma::mat evaluate_gradient(const std::string &variable,
                              const Parameters &parameters) const;
  // (C501) the sum of the factors' second derivatives
  arma::mat evaluate_second_gradient(const std::string &variable1,
                                     const std::string &variable2,
                                     const Parameters &parameters) const;
  
  double subsample_evaluate(const Parameters &parameters) const;
  arma::mat subsample_evaluate_gradient(const std::string &variable,
                                        const Parameters &parameters) const;

  // stored here
  // owned (dev/plan.md 3.5, CH3)
  std::vector<std::unique_ptr<DistributionFactor>> numerator_distribution_factors;
  
  // stored here
  // owned (dev/plan.md 3.5, CH3)
  std::vector<std::unique_ptr<LikelihoodFactor>> numerator_likelihood_factors;
  
  // not stored here
  std::vector<IndependentProposalKernel*> numerator_proposals;
  
  // not stored here
  std::vector<ProposalKernel*> numerator_likelihood_proposals;
  
  // Stored here.
  //ExactLikelihoodEstimatorOutput* output;
  
  std::shared_ptr<HighFive::File> h5_file;
  
  std::string h5_file_path;
  
  std::vector<double> pending_log_likelihoods;
  
  void make_copy(const ExactLikelihoodEstimator &another);
  
};
}

#endif
