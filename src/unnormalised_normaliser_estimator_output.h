#ifndef UNNORMALISEDNORMALISERESTIMATOROUTPUT_H
#define UNNORMALISEDNORMALISERESTIMATOROUTPUT_H

#include <RcppArmadillo.h>
#include <memory>
using namespace Rcpp;

#include <vector>
#include "likelihood_estimator_output.h"

namespace ilike
{

class UnnormalisedNormaliserEstimator;

// The output of UnnormalisedNormaliserEstimator: the fields drawn at this
// particle's parameters (its auxiliary variables), and the estimate.
class UnnormalisedNormaliserEstimatorOutput : public LikelihoodEstimatorOutput
{
public:

  UnnormalisedNormaliserEstimatorOutput();
  UnnormalisedNormaliserEstimatorOutput(UnnormalisedNormaliserEstimator* estimator_in);
  virtual ~UnnormalisedNormaliserEstimatorOutput();

  UnnormalisedNormaliserEstimatorOutput(const UnnormalisedNormaliserEstimatorOutput &another);
  void operator=(const UnnormalisedNormaliserEstimatorOutput &another);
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

  // (dev/plan.md 3.21) the draws are made at the first evaluation, so that
  // a Metropolis-Hastings proposal rejected early (e.g. outside the prior's
  // range) never makes them
  bool simulation_pending() const { return this->pending; }
  void simulate_when_needed(const Parameters &parameters);

  // (M3, dev/algorithms/unnormalised.md) sav(…, path = nodes(…, exact =
  // true)) on SMC_marginal's last step: the estimate's tail (the hops after
  // the first) remade with the estimator's fresh draws at the points, the
  // first hop (this particle's own draw) kept
  void redraw_on_final_step(const Parameters &parameters);
  // (M4) the estimate again at this particle's own draw (its statistic kept),
  // under the estimator's new cache, tree and theta_hat
  void refresh_after_smc_adapt(const Parameters &parameters);

  // (dev/plan.md 3.22 U9 R3a) block-Poisson with correlated refresh: a
  // proposed particle's output keeps the current particle's block seeds, and
  // replaces one block's at its first evaluation
  bool carries_over() const;
  bool carries_random_numbers() const { return this->carries_over(); }
  void carry_over_from(const LikelihoodEstimatorOutput &previous,
                       const Parameters &previous_parameters,
                       const Parameters &new_parameters,
                       const std::vector<std::string>* changed = NULL);

  void forget_you_were_already_written_to_file();
  void close_ofstreams();
  void write_to_file(const std::string &directory_name, const std::string &index = "");

protected:

  // Stored in ModelAndAlgorithm.
  UnnormalisedNormaliserEstimator* estimator;

  // one log estimate per replicate (dev/plan.md 3.22 U0, U3b), made from
  // fresh draws when first needed (NaN until then)
  std::vector<double> replicate_log_estimates;
  std::vector<double> replicate_signs;   // (U9 R2: the signs of the replicates' estimates)
  bool pending;
  void draw_if_pending(const Parameters &parameters);
  // the sum of the log estimates of the replicates in the target, drawing
  // those not drawn yet
  double current_log_estimate(const Parameters &parameters);
  double log_likelihood_smcfixed_part;

  // (M3, M4) the path estimate's parts, made only when the estimator uses a
  // path (one pointer otherwise: every sav(…) output carries it, and many are
  // kept): its first point (-1: straight to theta_hat), its first hop's log
  // ratio, and S of this particle's own draw
  struct PathParts
  {
    int node = -1;
    double first = 0.0;
    arma::rowvec statistic;
  };
  std::unique_ptr<PathParts> path;

  // (U9 R3a) block-Poisson: u, the seeds of the blocks' generators (empty:
  // not drawn yet, so drawn afresh at the first evaluation); whether one
  // block's seed is to be replaced then (correlated refresh); and nu, the
  // auxiliary variable, as log nu
  std::vector<uint64_t> block_seeds;
  bool refresh_one_block = false;
  double log_nu = 0.0;
  double block_poisson_log_estimate(const Parameters &parameters, double &sign);

  void make_copy(const UnnormalisedNormaliserEstimatorOutput &another);
};

}

#endif
