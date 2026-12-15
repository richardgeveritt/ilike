#ifndef DensityLikelihoodEstimator_H
#define DensityLikelihoodEstimator_H

#include <RcppArmadillo.h>
using namespace Rcpp;

#include <vector>
#include <memory>

#include "likelihood_estimator.h"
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
  void set_data_tempering(const std::string &variable_in, bool anneal_in);
  bool is_data_tempered() const { return !this->tempering_variable.empty(); }
  void tempering_point(const Parameters &parameters, size_t terms, long &k, double &r) const;

  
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
  
};
}

#endif
