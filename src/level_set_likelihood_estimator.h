#ifndef LEVELSETLIKELIHOODESTIMATOR_H
#define LEVELSETLIKELIHOODESTIMATOR_H

#include <RcppArmadillo.h>
using namespace Rcpp;

#include <vector>
#include <memory>
#include "likelihood_estimator.h"
#include "likelihood_estimator_output.h"
#include "parameters.h"

namespace ilike
{

class LevelSetLikelihoodEstimatorOutput;

// (X, dev/algorithms/optimisation.md) the level-set factor of the
// cross-entropy method as SMC: it holds the objective's factors (the
// likelihood's, or the posterior's), reads the level gamma from the
// parameters (a sequence variable, as AnnealedLikelihoodEstimator reads its
// power), and its log value is 0 when their sum l is at least gamma and -inf
// otherwise. l is its smcfixed part (evaluated once for a point), the
// indicator its adaptive part (re-read as gamma changes: the pattern of an ABC
// tolerance). No gradient (the indicator has none).
class LevelSetLikelihoodEstimator : public LikelihoodEstimator
{
public:
  LevelSetLikelihoodEstimator();
  // estimators_in: the objective's factors (taken)
  LevelSetLikelihoodEstimator(RandomNumberGenerator* rng_in, size_t* seed_in, Data* data_in,
                              const std::vector<LikelihoodEstimator*> &estimators_in, const std::string &level_variable_in);
  virtual ~LevelSetLikelihoodEstimator();
  LevelSetLikelihoodEstimator(const LevelSetLikelihoodEstimator &another);
  void operator=(const LevelSetLikelihoodEstimator &another);
  LikelihoodEstimator* duplicate() const;

  bool is_estimate() const { return false; }
  bool value_is_estimated() const { return false; }
  bool gradient_available(const std::string &variable) const { return false; }

  LikelihoodEstimatorOutput* initialise();
  LikelihoodEstimatorOutput* initialise(const Parameters &parameters);
  void setup();
  void setup(const Parameters &parameters);

  const std::string& get_level_variable() const { return this->level_variable; }

protected:
  friend LevelSetLikelihoodEstimatorOutput;
  void specific_change_data(Data* new_data);
  void make_copy(const LevelSetLikelihoodEstimator &another);
  std::vector<std::unique_ptr<LikelihoodEstimator>> estimators;
  std::string level_variable;
};

class LevelSetLikelihoodEstimatorOutput : public LikelihoodEstimatorOutput
{
public:
  LevelSetLikelihoodEstimatorOutput();
  LevelSetLikelihoodEstimatorOutput(LevelSetLikelihoodEstimator* estimator_in);
  virtual ~LevelSetLikelihoodEstimatorOutput();
  LevelSetLikelihoodEstimatorOutput(const LevelSetLikelihoodEstimatorOutput &another);
  void operator=(const LevelSetLikelihoodEstimatorOutput &another);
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

  double objective() const { return this->objective_value; } // l, the objective's factors' sum

protected:
  friend LevelSetLikelihoodEstimator;
  void write_to_file(const std::string &directory_name, const std::string &index = "");
  void make_copy(const LevelSetLikelihoodEstimatorOutput &another);
  LevelSetLikelihoodEstimator* estimator = NULL;
  std::vector<std::unique_ptr<LikelihoodEstimatorOutput>> outputs;
  double objective_value = -arma::datum::inf;
};

}

#endif
