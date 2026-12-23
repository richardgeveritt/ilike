#ifndef ELEMENTIMPORTANCEESTIMATOR_H
#define ELEMENTIMPORTANCEESTIMATOR_H

#include <RcppArmadillo.h>
using namespace Rcpp;

#include <cstdint>
#include <memory>
#include <string>
#include <vector>
#include "likelihood_estimator.h"
#include "latent_candidates.h"
#include "ilike_header.h"

namespace ilike
{

class Factors;
class ElementImportanceEstimatorOutput;

// (L10, dev/algorithms/unnormalised.md) integrate u with is(points = N,
// by = element [, correlated = blocks(K)]): for u whose elements are
// independent given the other parameters, and data terms that each read at
// most one element, the product over the elements of per-element importance
// sampling estimates,
//   log Lhat = sum_t log (1/N) sum_n p(y_t | u_t^(n)),
// u_t^(n) drawn from u_t's own distribution: unbiased (the elements are
// independent), and much less variable than the joint estimate
// (1/N) sum_n prod_t p(y_t | u_t^(n)) when u has many elements. The N points
// are drawn whole by u's generated simulator; the data terms at each element
// and point come from LatentCandidates::element_changes (plates recompute
// only the terms reading the element), relative to the first point:
//   log Lhat = L(u^(1)) + sum_t [lse_n(Delta_t(u_t^(n))) - log N].
// The elements are split into K contiguous blocks, each drawn from its own
// seed (block k's elements of every point come from block k's generator).
// With correlated = blocks(K), a proposed point keeps the current seeds but
// one block's, chosen uniformly (block pseudo-marginal, Tran, Kohn, Quiroz &
// Villani, arXiv 1603.02485, section 2.2): theta moves jointly with one block
// of the random numbers, and the log-estimates at the current and proposed
// points have correlation about 1 - 1/K.
class ElementImportanceEstimator : public LikelihoodEstimator
{
public:

  ElementImportanceEstimator();
  // inner_factors_in: the inner model's factors (taken); data_factors_in: the
  // factors (0-based) of the data that read u
  ElementImportanceEstimator(RandomNumberGenerator* rng_in, size_t* seed_in, Data* data_in,
                             Factors* inner_factors_in, const std::vector<size_t> &data_factors_in,
                             const std::string &variable_in, size_t points_in, size_t blocks_in, bool correlated_in,
                             SimulateIndependentProposalPtr simulate_in, GetMatrixPtr own_log_in, bool smcfixed_flag_in);
  virtual ~ElementImportanceEstimator();
  ElementImportanceEstimator(const ElementImportanceEstimator &another);
  void operator=(const ElementImportanceEstimator &another);
  LikelihoodEstimator* duplicate() const;

  bool is_estimate() const { return true; }
  bool gives_gradient() const { return false; } // (C2990)
  bool defers_simulation() const { return true; }

  LikelihoodEstimatorOutput* initialise();
  LikelihoodEstimatorOutput* initialise(const Parameters &parameters);
  void setup();
  void setup(const Parameters &parameters);

  // the estimate at these parameters from the blocks' seeds
  double log_estimate(const Parameters &parameters, const std::vector<uint64_t> &seeds) const;
  // (dev/algorithms/abc.md QM-A1) random_numbers = rqmc: u's points from its
  // transform of randomised Sobol' points (scramble as RQMCPoints', 0 for
  // independent draws), keyed by the first block's seed
  void set_random_numbers(int scramble_in, SimulateIndependentProposalPtr transform_in)
  {
    this->random_numbers = scramble_in;
    this->transform = transform_in;
  }

protected:

  friend ElementImportanceEstimatorOutput;
  void specific_change_data(Data* new_data);
  void make_copy(const ElementImportanceEstimator &another);

  std::unique_ptr<Factors> inner_factors;
  LatentCandidates latent;
  std::string variable;
  size_t points = 2;
  size_t blocks = 1;
  bool correlated = false;
  SimulateIndependentProposalPtr simulate = NULL;
  int random_numbers = 0;
  SimulateIndependentProposalPtr transform = NULL;
};

}

#endif
