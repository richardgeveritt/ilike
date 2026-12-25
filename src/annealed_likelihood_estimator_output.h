#ifndef ANNEALEDLIKELIHOODESTIMATOROUTPUT_H
#define ANNEALEDLIKELIHOODESTIMATOROUTPUT_H

#include <RcppArmadillo.h>
#include <memory>
using namespace Rcpp;

#include "likelihood_estimator_output.h"
#include "particles.h"

namespace ilike
{

class AnnealedLikelihoodEstimator;

class AnnealedLikelihoodEstimatorOutput : public LikelihoodEstimatorOutput
{
  
public:
  // (DA5) the annealed estimate's own output (its unannealed value)
  const LikelihoodEstimatorOutput* get_annealed_output() const { return this->estimator_output.get(); }

  // (U7 item 10) the smcfixed part evaluated now if it was skipped (power 0
  // here): its adaptive summary is then the value at these parameters, as
  // the weights from summaries at a later target with a nonzero power need
  void evaluate_skipped_fixed_part(const Parameters &parameters);
  
  AnnealedLikelihoodEstimatorOutput();
  AnnealedLikelihoodEstimatorOutput(AnnealedLikelihoodEstimator* estimator_in,
                                    LikelihoodEstimatorOutput* estimator_output_in);
  virtual ~AnnealedLikelihoodEstimatorOutput();
  
  AnnealedLikelihoodEstimatorOutput(const AnnealedLikelihoodEstimatorOutput &another);
  void operator=(const AnnealedLikelihoodEstimatorOutput &another);
  LikelihoodEstimatorOutput* duplicate() const;
  
  void simulate();
  void simulate(const Parameters &parameters);
  // (M1, dev/algorithms/unnormalised.md) a proposed particle's inner draws
  // deferred as the inner estimator allows (before, the default drew them at
  // once: SMC_marginal then drew a field's estimate outside the prior's support)
  void simulate_when_needed(const Parameters &parameters);
  // (M3) the inner estimate's
  void redraw_on_final_step(const Parameters &parameters);
  void refresh_after_smc_adapt(const Parameters &parameters) { this->estimator_output->refresh_after_smc_adapt(parameters); }
  void evaluate_smcfixed_part(const Parameters &parameters);
  void evaluate_smcadaptive_part_given_smcfixed(const Parameters &parameters);
  
  void subsample_simulate(const Parameters &parameters);
  void subsample_evaluate_smcfixed_part(const Parameters &parameters);
  void subsample_evaluate_smcadaptive_part_given_smcfixed(const Parameters &parameters);
  
  LikelihoodEstimator* get_likelihood_estimator() const;
  
  arma::mat get_gradient_of_log(const std::string &variable,
                                const Parameters &x);
  bool evaluate_with_gradients(const Parameters &parameters,
                               const std::vector<std::string> &variables,
                               double &value,
                               std::vector<arma::mat> &gradients);
  // (C501) power x the factor's second derivatives (zero at power 0)
  arma::mat get_second_gradient_of_log(const std::string &variable1,
                                       const std::string &variable2,
                                       const Parameters &x);
  std::vector<arma::mat> get_gradients_of_log(const std::vector<std::string> &variables,
                                              const Parameters &x);
  arma::mat subsample_get_gradient_of_log(const std::string &variable,
                                          const Parameters &x);
  // (ML1e) a minibatch estimate (subsample = m): the power times the wrapped
  // factor's own (a likelihood plate's from m of its terms; otherwise exact);
  // zero at power 0, with no draws. Before, the default here gave the exact
  // gradient, so under annealing subsample = m had no effect.
  std::vector<arma::mat> get_subsampled_gradients_of_log(const std::vector<std::string> &variables, const Parameters &x, size_t m,
                                                         RandomNumberGenerator &rng);
  // (C895) control variates: the centre's full gradient is the wrapped
  // factor's, unscaled, and the centred estimate is the power at x times the
  // wrapped factor's centred estimate, unbiased for power(x) x its gradient
  // whatever the power at the centre (zero at power 0, with no draws)
  bool subsamples(size_t m) const { return (this->estimator_output != NULL) && this->estimator_output->subsamples(m); }
  std::vector<arma::mat> get_control_variate_gradients_of_log(const std::vector<std::string> &variables, const Parameters &x, size_t m,
                                                              RandomNumberGenerator &rng, const Parameters &centre,
                                                              const std::vector<const arma::mat*> &full_at_centre);
  arma::mat get_control_variate_centre_gradient(const std::string &variable,
                                                const Parameters &centre);

  void close_ofstreams();

  // passed on to the annealed output (dev/plan.md I4b)
  bool carries_over() const { return (this->estimator_output != NULL) && this->estimator_output->carries_over(); }
  bool carries_random_numbers() const { return (this->estimator_output != NULL) && this->estimator_output->carries_random_numbers(); }
  void carry_over_from(const LikelihoodEstimatorOutput &previous,
                       const Parameters &previous_parameters,
                       const Parameters &new_parameters,
                       const std::vector<std::string>* changed = NULL);
  
  // in-place moves on one element, passed on to the annealed output; the
  // value is the power times its new value (dev/plan.md I4c-2)
  bool change_in_place(const Parameters &parameters, const std::string &variable,
                       size_t row, size_t column);
  void undo_in_place();
  void commit_in_place();
  void prepare_in_place(const Parameters &parameters);

  void forget_you_were_already_written_to_file();
  
  void print(std::ostream &os) const;
  
  // (C2) its value at parameters from the inner estimate as it is (the
  // power there times the inner log estimate; the inner output not evaluated)
  void reweight_from_inner(const Parameters &parameters);
  // (C2) the output raised to the power, and replacing it (owned)
  LikelihoodEstimatorOutput* get_inner_output() const { return this->estimator_output.get(); }
  void set_inner_output(LikelihoodEstimatorOutput* output) { this->estimator_output.reset(output); }

protected:
  
  // Stored in ModelAndAlgorithm.
  AnnealedLikelihoodEstimator* estimator;
  
  // Stored here.
  // owned (dev/plan.md 3.5, CH3)
  std::unique_ptr<LikelihoodEstimatorOutput> estimator_output;
  
  void write_to_file(const std::string &directory_name,
                     const std::string &index = "");

  size_t compact_size() const;
  size_t record_size(const double *values) const;
  int adaptive_summary_size() const;
  void adaptive_summary(double *values) const;
  double smcadaptive_from_summary(const double *values,
                                  const Parameters &parameters) const;
  void restore_from_summary(const double *values,
                            const Parameters &parameters);
  bool repoint_estimator(LikelihoodEstimator* estimator_in);
  
  void compact_values(double *values) const;
  
  void write_compact_values(const std::string &directory_name,
  
                            const std::string &index,
  
                            const double *values);
  
  void make_copy(const AnnealedLikelihoodEstimatorOutput &another);

  // the power at the parameters (as in evaluate_smcadaptive_part_given_smcfixed)
  double power(const Parameters &parameters) const;

  // the value before an in-place change
  double undo_log_likelihood = 0.0;

  // (C465) whether the inner output's smcfixed part was evaluated at the
  // current parameters: a factor that skips where its power is 0 skips it
  // there, and evaluates it when the power becomes nonzero at the same
  // parameters (the SMC's next target, chosen by bisection, changes only the
  // power)
  bool fixed_part_evaluated = false;
  
};
}

#endif
