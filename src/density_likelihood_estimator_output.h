#ifndef DensityLikelihoodEstimatorOutput_H
#define DensityLikelihoodEstimatorOutput_H

#include <map>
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
  // (dev/efficiency.md, parallel sbi factors) to the same factor in another
  // copy of the factors, its density estimators included
  bool repoint_estimator(LikelihoodEstimator* estimator_in);
  
  arma::mat get_gradient_of_log(const std::string &variable,
                                const Parameters &x);
  arma::mat subsample_get_gradient_of_log(const std::string &variable,
                                          const Parameters &x);
  
  void fit(const std::vector<Parameters> &points);
  void subsample_fit(const std::vector<Parameters> &points);
  
  // (GB6) debias = block_poisson(…): the blocks' seeds carried to a proposed
  // particle's output (correlated), one block refreshed
  bool carries_over() const;
  bool carries_random_numbers() const { return this->carries_over(); }
  void carry_over_from(const LikelihoodEstimatorOutput &previous,
                       const Parameters &previous_parameters,
                       const Parameters &new_parameters,
                       const std::vector<std::string>* changed = NULL);

  void forget_you_were_already_written_to_file();
  
  void close_ofstreams();
  
  void print(std::ostream &os) const;
  
  bool set_stored_terms(const arma::rowvec &stored); // (RL2) continue_SMC: the old rows' prequential terms
  // (generalised-bayes.md GB4-R) continue_SMC: the old rows' forecasts drawn
  // again from the stored run's draw seed at these parameters, each old row's
  // term checked against the stored one
  void restore_row_seed(uint64_t seed, const arma::rowvec &stored, const arma::rowvec &stored_gradient, const Parameters &parameters,
                        size_t factor);
  // (GB4-R) the number of rows wholly in at the last evaluation
  long whole_rows() const;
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
  // (generalised-bayes.md GB-19 S3b4) a scoring rule with covariates: its
  // value at the stored run's last target (the old rows, all whole) from
  // the stored simulations of the old rows
  double value_at_old_rows(const arma::mat &simulations) const;
protected:
  // (generalised-bayes.md GB4-L) a forecast's rows drawn when they enter
  // the sequence: the particle's draw seed (each row's forecasts come from a
  // seed of their own, mixed from it, the simulation and the row, so a row
  // drawn later gets what it would have got at once) and which rows are drawn.
  // Null for every other estimate.
  struct RowsDrawn
  {
    uint64_t seed = 0;
    // per row: 0 not drawn, 1 drawn, 2 kept from a stored run (its term and
    // its part of the gradient kept; its forecasts not drawn) (GB4-R)
    std::vector<char> drawn;
    // (GB4-R) the gradient of the rows wholly in, by variable, as the last
    // gradient computed (with the number of rows wholly in then), for the
    // record; and a stored run's gradient of the kept rows
    std::map<std::string, arma::mat> gradient;
    long gradient_whole = -1;
    std::map<std::string, arma::mat> stored_gradient;
  };
  std::unique_ptr<RowsDrawn> rows_drawn;
  // the rows in at these parameters' target not yet drawn, drawn
  void draw_rows_in(const Parameters &parameters);
  // row t's m forecasts (and noise), from its seed, put in the simulations
  void draw_row(arma::uword t, const Parameters &parameters);
  // the simulations kept for the record and the gradient, after rows are drawn
  void keep_drawn_simulations();
  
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
