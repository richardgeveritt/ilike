#ifndef DCLIKELIHOODESTIMATOR_H
#define DCLIKELIHOODESTIMATOR_H

#include <RcppArmadillo.h>
using namespace Rcpp;

#include <memory>
#include <string>
#include "likelihood_estimator.h"
#include "likelihood_estimator_output.h"
#include "recipe_value.h"

namespace ilike
{

class DCSMC;
class DCLikelihoodEstimatorOutput;

// (dev/algorithms/smc.md DC-d, part 2) divide-and-conquer SMC as a factor's
// estimate: integrate u with smc(…, tree = …). An estimate at the outer
// parameters theta runs the tree over u's elements given theta (DCSMC::
// log_evidence), its random numbers from a run seed taken from the
// estimator's seed counter, so another copy gives it again; unbiased for
// p(y | theta), so pseudo-marginal MCMC on theta is exact. The artificial
// priors are fitted afresh at each theta, to draws of u's prior given theta.
class DCLikelihoodEstimator : public LikelihoodEstimator
{
public:

  DCLikelihoodEstimator();
  DCLikelihoodEstimator(RandomNumberGenerator* rng_in, size_t* seed_in, Data* data_in,
                        const RecipeValue &model_in, const RecipeValue &parameters_in,
                        const Parameters &algorithm_parameters_in, size_t number_of_particles_in,
                        const RecipeValue &mcmc_termination_in, const RecipeValue &mcmc_weights_in,
                        const RecipeValue &smc_sequencer_method_in, const RecipeValue &adaptive_target_in,
                        bool parallel_in, size_t number_of_threads_in, size_t grain_size_in);
  virtual ~DCLikelihoodEstimator();

  DCLikelihoodEstimator(const DCLikelihoodEstimator &another);
  void operator=(const DCLikelihoodEstimator &another);
  LikelihoodEstimator* duplicate() const;

  LikelihoodEstimatorOutput* initialise();
  LikelihoodEstimatorOutput* initialise(const Parameters &parameters);
  void setup();
  void setup(const Parameters &parameters);

  // the tree's log evidence given the parameters, from the next run seed
  double estimate_once(const Parameters &parameters);

protected:

  friend DCLikelihoodEstimatorOutput;
  void specific_change_data(Data* new_data);
  void make_copy(const DCLikelihoodEstimator &another);
  DCSMC* tree();

  RecipeValue model;
  RecipeValue parameters;
  Parameters algorithm_parameters;
  size_t number_of_particles = 1;
  RecipeValue mcmc_termination, mcmc_weights, smc_sequencer_method, adaptive_target;
  bool parallel = false;
  size_t number_of_threads = 0;
  size_t grain_size = 1;
  std::unique_ptr<DCSMC> the_tree; // (made at the first estimate, with this estimator's data)
};

class DCLikelihoodEstimatorOutput : public LikelihoodEstimatorOutput
{
public:

  DCLikelihoodEstimatorOutput();
  DCLikelihoodEstimatorOutput(DCLikelihoodEstimator* estimator_in);
  virtual ~DCLikelihoodEstimatorOutput();
  DCLikelihoodEstimatorOutput(const DCLikelihoodEstimatorOutput &another);
  void operator=(const DCLikelihoodEstimatorOutput &another);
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
  void forget_you_were_already_written_to_file() {}
  void close_ofstreams() {}
  void print(std::ostream &os) const;

protected:

  void write_to_file(const std::string &directory_name, const std::string &index = "") {}
  void make_copy(const DCLikelihoodEstimatorOutput &another);

  DCLikelihoodEstimator* estimator = NULL;
  double estimate = 0.0;
  bool simulated = false;
};

}

#endif
