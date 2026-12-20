#ifndef DensityLikelihoodEstimatorOutput_H
#define DensityLikelihoodEstimatorOutput_H

#include <RcppArmadillo.h>
#include <memory>
using namespace Rcpp;

#include <string>

#include "likelihood_estimator_output.h"
#include "particles.h"

namespace ilike
{

class DensityLikelihoodEstimator;
class DensityEstimator;
class DensityEstimatorOutput;

class DensityLikelihoodEstimatorOutput : public LikelihoodEstimatorOutput
{
  
public:
  
  DensityLikelihoodEstimatorOutput();
  DensityLikelihoodEstimatorOutput(DensityLikelihoodEstimator* estimator_in,
                                   DensityEstimator* density_estimator_in,
                                   DensityEstimator* subsample_density_estimator_in,
                                   bool store_output_in);
  virtual ~DensityLikelihoodEstimatorOutput();
  
  DensityLikelihoodEstimatorOutput(const DensityLikelihoodEstimatorOutput &another);
  void operator=(const DensityLikelihoodEstimatorOutput &another);
  LikelihoodEstimatorOutput* duplicate() const;
  
  void simulate();
  
  void simulate(const Parameters &conditioned_on_parameters);
  void evaluate_smcfixed_part(const Parameters &parameters);
  void set_active_terms(const Parameters &parameters); // (GB4, GB11)
  void evaluate_smcadaptive_part_given_smcfixed(const Parameters &parameters);
  
  void subsample_simulate(const Parameters &conditioned_on_parameters);
  void subsample_evaluate_smcfixed_part(const Parameters &parameters);
  void subsample_evaluate_smcadaptive_part_given_smcfixed(const Parameters &parameters);
  
  LikelihoodEstimator* get_likelihood_estimator() const;
  
  arma::mat get_gradient_of_log(const std::string &variable,
                                const Parameters &x);
  arma::mat subsample_get_gradient_of_log(const std::string &variable,
                                          const Parameters &x);
  
  void fit(const std::vector<Parameters> &points);
  void subsample_fit(const std::vector<Parameters> &points);
  
  // (GB6) debias = block_poisson(…): the blocks' seeds carried to a proposed
  // particle's output (correlated), one block refreshed
  bool carries_over() const;
  void carry_over_from(const LikelihoodEstimatorOutput &previous,
                       const Parameters &previous_parameters,
                       const Parameters &new_parameters,
                       const std::vector<std::string>* changed = NULL);

  void forget_you_were_already_written_to_file();
  
  void close_ofstreams();
  
  void print(std::ostream &os) const;
  
  bool set_stored_terms(const arma::rowvec &stored); // (RL2) continue_SMC: the old rows' prequential terms
  // (generalised-bayes.md GB-16) continue_SMC: the estimate made again from
  // the stored run's simulations (rows: one simulation each; noise: a
  // generator's, or empty), as the worker makes it, at these parameters
  // (sizes: the variables' sizes in a simulation, from the stored file; the
  // output has drawn none, so the estimator may not know them yet)
  void restore_simulations(const arma::mat &simulations, const arma::mat &noise, const std::vector<arma::uword> &sizes,
                           const Parameters &parameters);
  // (GB-16) after the first evaluation: how far its value at the old rows is
  // from the stored run's (an MMD's observation term; 0 otherwise)
  double restored_value_shift() const;
protected:
  
  // Stored in ModelAndAlgorithm.
  DensityLikelihoodEstimator* estimator;
  
  // Stored here.
  std::unique_ptr<DensityEstimatorOutput> density_estimator_output;
  std::unique_ptr<DensityEstimatorOutput> subsample_density_estimator_output;
  // Stored here.
  //DensityEstimator* density_estimator;
  
  std::vector<Parameters> points;
  // (GB-16) with store_output = TRUE: the simulations of this estimate (one
  // per row) and a generator's noise, for the final generation's record
  arma::mat stored_simulations;
  arma::mat stored_noise;
  
  double time;
  
  double log_likelihood_smcfixed_part;
  double subsample_log_likelihood_smcfixed_part;
  
  bool store_output;

  // (GB6) the block-Poisson estimate: made at the first evaluation after a
  // simulation, from the seeds (carried over or drawn then)
  std::vector<uint64_t> block_seeds;
  bool refresh_one_block = false;
  bool block_pending = false;
  double block_value = 0.0, block_sign = 1.0;
  
  void write_to_file(const std::string &directory_name,
                     const std::string &index = "");

  size_t compact_size() const;
  size_t prequential_terms() const; // (RL2)
  int adaptive_summary_size() const;
  void adaptive_summary(double *values) const;
  double smcadaptive_from_summary(const double *values,
                                  const Parameters &parameters) const;
  
  void compact_values(double *values) const;
  
  void write_compact_values(const std::string &directory_name,
  
                            const std::string &index,
  
                            const double *values);

  std::chrono::high_resolution_clock::time_point start_time;
  
  void make_copy(const DensityLikelihoodEstimatorOutput &another);
  
};
}

#endif
