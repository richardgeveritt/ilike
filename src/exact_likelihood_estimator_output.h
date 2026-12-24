#ifndef ExactLikelihoodEstimatorOutput_H
#define ExactLikelihoodEstimatorOutput_H

#include <RcppArmadillo.h>
using namespace Rcpp;

#include "likelihood_estimator_output.h"
#include "particles.h"

namespace ilike
{

class ExactLikelihoodEstimator;

class ExactLikelihoodEstimatorOutput : public LikelihoodEstimatorOutput
{
  
public:
  
  ExactLikelihoodEstimatorOutput();
  ExactLikelihoodEstimatorOutput(ExactLikelihoodEstimator* estimator_in);
  virtual ~ExactLikelihoodEstimatorOutput();
  
  ExactLikelihoodEstimatorOutput(const ExactLikelihoodEstimatorOutput &another);
  void operator=(const ExactLikelihoodEstimatorOutput &another);
  LikelihoodEstimatorOutput* duplicate() const;
  
  void simulate();
  
  void simulate(const Parameters &parameters);
  
  void evaluate_smcfixed_part(const Parameters &parameters);
  void evaluate_smcadaptive_part_given_smcfixed(const Parameters &parameters);
  
  void subsample_simulate();
  void subsample_simulate(const Parameters &parameters);
  
  void subsample_evaluate_smcfixed_part(const Parameters &parameters);
  void subsample_evaluate_smcadaptive_part_given_smcfixed(const Parameters &parameters);
  
  LikelihoodEstimator* get_likelihood_estimator() const;
  
  // (C501) the sum of its factors' second derivatives
  arma::mat get_second_gradient_of_log(const std::string &variable1,
                                       const std::string &variable2,
                                       const Parameters &x);
  arma::mat get_gradient_of_log(const std::string &variable,
                                const Parameters &x);
  // (C3060) in one pass, where the factor gives them so
  std::vector<arma::mat> get_gradients_of_log(const std::vector<std::string> &variables,
                                              const Parameters &x);
  bool evaluate_with_gradients(const Parameters &parameters,
                               const std::vector<std::string> &variables,
                               double &value,
                               std::vector<arma::mat> &gradients);
  arma::mat subsample_get_gradient_of_log(const std::string &variable,
                                          const Parameters &x);
  
  void forget_you_were_already_written_to_file();
  
  void close_ofstreams();
  
  void print(std::ostream &os) const;
  
protected:
  
  // Stored in ModelAndAlgorithm.
  ExactLikelihoodEstimator* estimator;
  
  double log_likelihood_smcfixed_part;
  double subsample_log_likelihood_smcfixed_part;
  
  void write_to_file(const std::string &directory_name,
                     const std::string &index = "");

  bool reinitialise(const Parameters &parameters);

  bool assign_from(const LikelihoodEstimatorOutput &another);

  size_t compact_size() const;
  int adaptive_summary_size() const;
  void adaptive_summary(double *values) const;
  double smcadaptive_from_summary(const double *values,
                                  const Parameters &parameters) const;
  void restore_from_summary(const double *values,
                            const Parameters &parameters);
  bool repoint_estimator(LikelihoodEstimator* estimator_in);
  
  void compact_values(double *values) const;
  
  void write_compact_values(const std::string &directory_name,
  
                            const std::string &index,
  
                            const double *values);
  
  void make_copy(const ExactLikelihoodEstimatorOutput &another);
  
};
}

#endif
