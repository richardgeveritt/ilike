#ifndef BRIDGELIKELIHOODESTIMATOROUTPUT_H
#define BRIDGELIKELIHOODESTIMATOROUTPUT_H

#include <RcppArmadillo.h>
using namespace Rcpp;

#include <memory>
#include <string>
#include <vector>
#include "likelihood_estimator_output.h"

namespace ilike
{

class BridgeLikelihoodEstimator;

// (L11) the output of BridgeLikelihoodEstimator: the factor's outputs at the
// path's start (a) and end (b), and (1 - s) a + s b
class BridgeLikelihoodEstimatorOutput : public LikelihoodEstimatorOutput
{
public:

  BridgeLikelihoodEstimatorOutput();
  // start_in, end_in: taken
  BridgeLikelihoodEstimatorOutput(BridgeLikelihoodEstimator* estimator_in, LikelihoodEstimatorOutput* start_in,
                                  LikelihoodEstimatorOutput* end_in);
  virtual ~BridgeLikelihoodEstimatorOutput();
  BridgeLikelihoodEstimatorOutput(const BridgeLikelihoodEstimatorOutput &another);
  void operator=(const BridgeLikelihoodEstimatorOutput &another);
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

  bool change_in_place(const Parameters &parameters, const std::string &variable, size_t row, size_t column);
  void undo_in_place();
  void commit_in_place();
  void prepare_in_place(const Parameters &parameters);

  void forget_you_were_already_written_to_file();
  void close_ofstreams();
  void write_to_file(const std::string &directory_name, const std::string &index = "");

protected:

  void combine(const Parameters &parameters);
  void make_copy(const BridgeLikelihoodEstimatorOutput &another);

  BridgeLikelihoodEstimator* estimator = NULL;
  std::unique_ptr<LikelihoodEstimatorOutput> start;
  std::unique_ptr<LikelihoodEstimatorOutput> end;
  double undo_log_likelihood = 0.0;
  bool end_changed = false;
};

}

#endif
