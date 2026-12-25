#ifndef ELEMENTIMPORTANCEESTIMATOROUTPUT_H
#define ELEMENTIMPORTANCEESTIMATOROUTPUT_H

#include <RcppArmadillo.h>
using namespace Rcpp;

#include <cstdint>
#include <vector>
#include "likelihood_estimator_output.h"

namespace ilike
{

class ElementImportanceEstimator;

// (L10) the estimate of ElementImportanceEstimator: the blocks' seeds (the
// random numbers u of the pseudo-marginal chain) and the value they give
class ElementImportanceEstimatorOutput : public LikelihoodEstimatorOutput
{
public:

  ElementImportanceEstimatorOutput();
  ElementImportanceEstimatorOutput(ElementImportanceEstimator* estimator_in);
  virtual ~ElementImportanceEstimatorOutput();
  ElementImportanceEstimatorOutput(const ElementImportanceEstimatorOutput &another);
  void operator=(const ElementImportanceEstimatorOutput &another);
  LikelihoodEstimatorOutput* duplicate() const;

  void simulate();
  void simulate(const Parameters &parameters);
  void evaluate_smcfixed_part(const Parameters &parameters);
  void evaluate_smcadaptive_part_given_smcfixed(const Parameters &parameters);
  void subsample_simulate(const Parameters &parameters);
  void subsample_evaluate_smcfixed_part(const Parameters &parameters);
  void subsample_evaluate_smcadaptive_part_given_smcfixed(const Parameters &parameters);

  LikelihoodEstimator* get_likelihood_estimator() const;
  arma::mat get_gradient_of_log(const std::string &variable, const Parameters &x);
  arma::mat subsample_get_gradient_of_log(const std::string &variable, const Parameters &x);

  bool simulation_pending() const { return !this->made; }
  void simulate_when_needed(const Parameters &parameters);
  bool carries_over() const;
  bool carries_random_numbers() const { return this->carries_over(); }
  void carry_over_from(const LikelihoodEstimatorOutput &previous, const Parameters &previous_parameters,
                       const Parameters &new_parameters, const std::vector<std::string>* changed = NULL);

  void forget_you_were_already_written_to_file();
  void close_ofstreams();
  void write_to_file(const std::string &directory_name, const std::string &index = "");

protected:

  // the estimate, made once (at the first evaluation) from the seeds: fresh
  // ones, or (correlated) the current point's with one block's replaced
  double current_log_estimate(const Parameters &parameters);
  void make_copy(const ElementImportanceEstimatorOutput &another);

  ElementImportanceEstimator* estimator = NULL;
  std::vector<uint64_t> seeds;
  bool refresh_one_block = false;
  bool made = false;
  double value = 0.0;
  double log_likelihood_smcfixed_part = 0.0;
};

}

#endif
