#ifndef DensityLikelihoodEstimator_H
#define DensityLikelihoodEstimator_H

#include <RcppArmadillo.h>
using namespace Rcpp;

#include <vector>
#include <memory>

#include "likelihood_estimator.h"
#include "simulation_jacobian.h"
#include "ilike_header.h"
#include "parameters.h"
#include "ilike_hdf5_utils.h"

namespace ilike
{

class DensityLikelihoodEstimatorOutput;
class DensityEstimator;
class DensityLikelihoodEstimatorWorker;
class SequentialDensityLikelihoodEstimatorWorker;
class IndependentProposalKernel;

class DensityLikelihoodEstimator : public LikelihoodEstimator
{
  
public:
  bool is_estimate() const { return true; } // (dev/plan.md 3.21 (c3))
  // (GB3) a scoring rule made from a generator has the exact gradient of its estimate
  bool gradient_available(const std::string &variable) const;
  // (GB4) a prequential scoring rule under data tempering: the fraction of
  // its terms in the target is the sequence variable's value (annealed: the
  // first k whole, the next in part; else the first ceil(n x) whole); the
  // value is recomputed from the particle's simulations at each target
  void set_data_tempering(const std::string &variable_in, bool anneal_in, bool random_order_in = false, size_t seed_in = 0);
  bool is_data_tempered() const { return !this->tempering_variable.empty(); }
  // (generalised-bayes.md GB4-L) a prequential rule whose forecasts are drawn
  // one row at a time, under SMC over the data: each row's forecasts are
  // drawn when the row first enters the target
  bool draws_rows_when_in() const;
  // (generalised-bayes.md GB-19 S2) for the gradient through the simulations
  void set_simulation_functions(GeneratorJacobianPtr generator_jacobian_in, SummaryJacobianPtr summary_jacobian_in,
                                SimulateModelPtr generator_simulate_in);
  void set_generator_vjp(GeneratorVJPPtr vjp_in); // (GB-21)
  void set_simulation_given_data(std::shared_ptr<const SimulationGivenData> given_in,
                                 SummaryJacobianPtr summary_jacobian_in); // (GB-19 S3)
  void tempering_point(const Parameters &parameters, size_t terms, long &k, double &r) const;
  // (GB6) debias = block_poisson(blocks = L, mean = m, pilots = R,
  // correlated): an unbiased (possibly negative) estimate of exp(-rate *
  // loss), so that signed pseudo-marginal MCMC targets the scoring-rule
  // posterior itself rather than its approximation for this number of
  // simulations. Each Xhat = rate * (the rule's loss from number_of_points
  // fresh simulations). The lower point a = -(mean of R pilot estimates) - m L,
  // from a seed of its own (so independent of the blocks' estimates): each
  // term (-Xhat - a)/(m L) is then near 1, and the estimate's relative
  // variance about exp(Var(Xhat)/(m L) + (pilot error)^2/(m L)) - 1 (the
  // Poisson estimator's variance is exp((c - mL)^2/(mL) + Var/(mL)) - 1 with
  // c = -X - a, least at c = mL; a lower point near -X, c near 1, gives
  // exp(mL) and an estimate far below its mean nearly always)
  void set_block_poisson(size_t blocks_in, double mean_in, size_t pilots_in, bool correlated_in);
  bool may_be_negative() const { return this->block_poisson; }
  bool carries_seeds() const { return this->block_poisson && this->block_poisson_correlated; }
  // log |estimate| at parameters, its sign in sign, from the blocks' seeds
  // (L + 1: the last the pilots'), drawn or refreshed here
  double block_poisson_log_estimate(const Parameters &parameters, std::vector<uint64_t> &seeds, bool &refresh_one,
                                    double &sign) const;

  
  DensityLikelihoodEstimator();
  
  DensityLikelihoodEstimator(RandomNumberGenerator* rng_in,
                             size_t* seed_in,
                             Data* data_in,
                             const Parameters &algorithm_parameters_in,
                             size_t number_of_points_in,
                             bool smcfixed_flag_in,
                             DensityEstimator* density_estimator_in,
                             IndependentProposalKernel* proposal_in,
                             bool make_subsample_version_in,
                             bool store_output_in,
                             bool parallel_in,
                             size_t grain_size_in);
  
  virtual ~DensityLikelihoodEstimator();
  
  DensityLikelihoodEstimator(const DensityLikelihoodEstimator &another);
  
  void operator=(const DensityLikelihoodEstimator &another);
  LikelihoodEstimator* duplicate() const;
  // (dev/efficiency.md, parallel sbi factors) a copy per group of chunks may
  // run in its own thread: the outputs draw only from the estimator's
  // generator and seed counter (redirected in the copy) and the estimator is
  // otherwise read only while they simulate and evaluate (the layout values
  // an output writes are the same in every copy); the outputs are then
  // repointed (DensityLikelihoodEstimatorOutput::repoint_estimator)
  // Only for simulators that keep no state between simulations (a function
  // of the generator, the forecasts, a data set at covariates, and copies of
  // these); not for quasi-random noise (its points are dealt in order) or a
  // simulator that runs a sampler (it draws from the estimator's original
  // generator), whose runs stay sequential.
  bool supports_parallel_copies() const;
  // (C2020) reweighting at a new target draws nothing from the estimator (a
  // forecast's rows entering are drawn from each output's own seeds); not
  // with debias = block_poisson, whose first evaluation draws the blocks' seeds
  bool reweights_in_parallel() const { return !this->block_poisson; }

  LikelihoodEstimatorOutput* initialise();
  LikelihoodEstimatorOutput* initialise(const Parameters &parameters);
  
  void setup();
  void setup(const Parameters &parameters);

  // (GB2b, dev/algorithms/generalised-bayes.md) for a scoring rule: its loss
  // (without the rate) for the posterior predictive sum_k W_k P_{theta_k} at
  // the observations of test, from points_per_particle simulations at each
  // particle, pooled with weights W_k / points_per_particle
  double predictive_loss(const std::vector<Parameters> &particles,
                         const arma::colvec &normalised_log_weights,
                         size_t points_per_particle,
                         RandomNumberGenerator &rng,
                         const Data &test) const;

protected:
  
  void specific_change_data(Data* new_data);
  
  friend DensityLikelihoodEstimatorOutput;
  friend DensityLikelihoodEstimatorWorker;
  friend SequentialDensityLikelihoodEstimatorWorker;
  
  // stored here, to make a deep copy for each Output we make
  // owned (dev/plan.md 3.5, CH3)
  std::unique_ptr<DensityEstimator> density_estimator;
  // owned (dev/plan.md 3.5, CH3)
  std::unique_ptr<DensityEstimator> subsample_density_estimator;
  
  // stored here
  // owned (dev/plan.md 3.5, CH3)
  std::unique_ptr<IndependentProposalKernel> proposal;
  std::string tempering_variable; // (GB4)
  bool tempering_anneal = true;
  bool block_poisson = false; // (GB6)
  size_t block_poisson_blocks = 20, block_poisson_pilots = 1;
  double block_poisson_mean = 1.0;
  bool block_poisson_correlated = true;
  // owned (dev/plan.md 3.5, CH3)
  std::unique_ptr<IndependentProposalKernel> subsample_proposal;

  size_t number_of_points;
  
  bool store_output;

  // Stored here.
  //DensityLikelihoodEstimatorOutput* output;
  
  // Stored here.
  // owned (dev/plan.md 3.5, CH3)
  std::unique_ptr<DensityLikelihoodEstimatorWorker> the_worker;
  
  std::vector<std::string> variables;
  
  void make_copy(const DensityLikelihoodEstimator &another);
  
  std::shared_ptr<HighFive::File> h5_file;
  std::string h5_file_path;

  // values written by DensityLikelihoodEstimatorOutput, flushed per
  // generation: log-likelihoods, times, and the simulated points row by row
  // (point_columns values each)
  std::vector<double> pending_log_likelihoods;
  std::vector<double> pending_times;
  std::vector<double> pending_points;
  size_t point_columns = 0;
  // (RL2) a prequential rule's term losses, one row per particle written
  std::vector<double> pending_terms;
  std::vector<double> pending_row_seeds; // (GB4-R) two per record
  // (GB4-R) the parameters whose gradient a forecast's record keeps (those of
  // the model, for a factor with a gradient), their sizes, and the buffer
  std::vector<std::string> gradient_record_variables;
  std::vector<size_t> gradient_record_sizes;
  size_t gradient_record_size = 0;
  std::vector<double> pending_row_gradients;
  size_t term_columns = 0;
public:
  // (generalised-bayes.md GB-16) store_output = TRUE: each output keeps its
  // simulations (simulation_rows x simulation_columns, the variables' sizes
  // in simulation_variable_sizes) and a generator's noise (noise_columns),
  // in its compact record; they are written, as the datasets "simulations"
  // and "noise" (one row per record), only for the caller's final generation
  void set_writing_final_generation(bool final_in) { this->writing_final_generation = final_in; }
  bool get_store_output() const { return this->store_output; }
  bool writing_final_generation = false;
  size_t simulation_rows = 0;
  size_t simulation_columns = 0;
  size_t noise_columns = 0;
  std::vector<arma::uword> simulation_variable_sizes;
  std::vector<double> pending_simulations;
  std::vector<double> pending_noise;
  
};
}

#endif
