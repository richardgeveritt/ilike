#ifndef MULTIFIDELITYLIKELIHOODESTIMATOROUTPUT_H
#define MULTIFIDELITYLIKELIHOODESTIMATOROUTPUT_H

#include <RcppArmadillo.h>
using namespace Rcpp;

#include <memory>
#include "likelihood_estimator_output.h"

namespace ilike
{
class MultifidelityLikelihoodEstimator;

// (DA4) the multifidelity estimate (MultifidelityLikelihoodEstimator): the
// low output, the uniform U drawn with it, and the high output when U < eta
// (made at the first evaluation, so a point that does not continue never
// draws it)
class MultifidelityLikelihoodEstimatorOutput : public LikelihoodEstimatorOutput
{
public:
  MultifidelityLikelihoodEstimatorOutput();
  MultifidelityLikelihoodEstimatorOutput(MultifidelityLikelihoodEstimator* estimator_in,
                                         LikelihoodEstimatorOutput* low_output_in);
  virtual ~MultifidelityLikelihoodEstimatorOutput();
  MultifidelityLikelihoodEstimatorOutput(const MultifidelityLikelihoodEstimatorOutput &another);
  void operator=(const MultifidelityLikelihoodEstimatorOutput &another);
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
  void forget_you_were_already_written_to_file();
  void close_ofstreams();
  void print(std::ostream &os) const;

  // the parts of the estimate: the low value w~ (on the high scale), U, eta,
  // whether the high one was drawn, and its value w
  double low_weight = 0.0;
  double uniform = 0.0;
  double eta = 1.0;
  bool continued = false;
  double high_weight = 0.0;

protected:
  void write_to_file(const std::string &directory_name, const std::string &index = "");
  void make_copy(const MultifidelityLikelihoodEstimatorOutput &another);
  void draw_uniform();
  MultifidelityLikelihoodEstimator* estimator = NULL; // (not owned)
  std::unique_ptr<LikelihoodEstimatorOutput> low_output;
  std::unique_ptr<LikelihoodEstimatorOutput> high_output;
  bool evaluated = false;
  double smcfixed_value = 0.0;
};
}

#endif
