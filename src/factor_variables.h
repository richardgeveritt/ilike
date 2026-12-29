#ifndef FACTORVARIABLES_H
#define FACTORVARIABLES_H

#include <RcppArmadillo.h>
#include "hooks.h"
#include <map>
using namespace Rcpp;

#include "parameters.h"
#include "distributions.h"

namespace ilike
{

class Particle;
class Index;
class Factors;
class SampleStore;

class FactorVariables
{

public:

  FactorVariables();
  virtual ~FactorVariables();
  
  FactorVariables(Particle* particle_in);

  FactorVariables(const FactorVariables &another);

  void operator=(const FactorVariables &another);
  virtual FactorVariables* duplicate() const=0;

  // Factor variables for a proposed point new_parameters: the factors in
  // new_outputs_index get new outputs (initialised and simulated at
  // new_parameters, not yet evaluated); every other factor's output is a copy
  // of this object's, keeping its cached value (and, for a random factor, its
  // estimate). Used by MCMC moves, whose other factors either cancel in the
  // acceptance ratio or are refreshed after acceptance. The caller owns the
  // result and must call set_particle on it.
  virtual FactorVariables* copy_with_new_outputs(const Parameters &new_parameters,
                                                 const Index* new_outputs_index) const=0;
  // (C2300) the same for a move on subsamples: the new outputs are simulated
  // on the subsample
  virtual FactorVariables* subsample_copy_with_new_outputs(const Parameters &new_parameters,
                                                           const Index* new_outputs_index) const=0;
  
  virtual void evaluate_smcfixed_part_of_likelihoods(const Index* index)=0;
  virtual double evaluate_smcadaptive_part_given_smcfixed_likelihoods(const Index* index)=0;
  // (dev/plan.md 3.21 (c2)) advance the factors' inner states at the
  // caller's move stage (LikelihoodEstimatorOutput::advance_at_caller_target)
  virtual void advance_at_caller_target() {}
  virtual double evaluate_likelihoods(const Index* index) const=0;

  // (dev/plan.md 3.21) whether an output in index has deferred its draws, and
  // the sum over index evaluated with early rejection: the outputs without
  // deferred draws first, then the others while the sum can still reach
  // threshold (below: it cannot; the value is then -inf)
  virtual bool simulation_pending(const Index* index) const { return false; }
  virtual double evaluate_likelihoods_with_threshold(const Index* index, double threshold, bool &below) const
  {
    below = false;
    return this->evaluate_likelihoods(index);
  }

  // Sum of the values most recently computed for the factors in index, read
  // from each factor's cache without evaluating anything. Valid only if those
  // factors were last evaluated at the particle's current parameters.
  virtual double get_cached_likelihoods(const Index* index) const=0;
  // (C2300) the same for the values computed on subsamples
  virtual double subsample_get_cached_likelihoods(const Index* index) const=0;

  // Consistency check for MCMC factor indices: for every factor NOT in
  // new_outputs_index whose output is exact (deterministic), re-evaluate a copy
  // at the particle's current parameters and compare with the cached value.
  // Returns the 0-based numbers of the factors whose value changed. Random
  // factors cannot be checked this way and are skipped.
  virtual std::vector<size_t> find_changed_exact_factors(const Index* new_outputs_index) const=0;
  
  virtual void subsample_evaluate_smcfixed_part_of_likelihoods(const Index* index)=0;
  virtual double subsample_evaluate_smcadaptive_part_given_smcfixed_likelihoods(const Index* index)=0;
  
  virtual double subsample_evaluate_likelihoods(const Index* index) const=0;

  virtual arma::mat direct_get_gradient_of_log(const Index* index,
                                               const std::string &variable) const=0;
  
  virtual arma::mat direct_subsample_get_gradient_of_log(const Index* index,
                                                         const std::string &variable) const=0;
  // (C532, mcmc-kernels.md Q4 T2) the gradient over the index's factors with
  // each likelihood plate's from a minibatch of m terms (exact for the others)
  // (C535) at the point x (a particle's parameters, or a point of a PDMP's path)
  // (C3560) several variables: one minibatch for all of them
  virtual std::vector<arma::mat> direct_get_subsampled_gradients_of_log(const Index* index,
                                                                        const std::vector<std::string> &variables,
                                                                        size_t m,
                                                                        RandomNumberGenerator &rng,
                                                                        const Parameters &x) const
  {
    ilike::stop("Minibatch gradients (subsample = m) are not available for these factors.");
  }
  // (C533, Q4 T3) with control variates: each subsampling factor k's estimate
  // centred at centre, with full[k] its gradient there; and those gradients
  // (full: by variable, then by factor)
  virtual std::vector<arma::mat> direct_get_control_variate_gradients_of_log(const Index* index,
                                                                             const std::vector<std::string> &variables,
                                                                             size_t m,
                                                                             RandomNumberGenerator &rng,
                                                                             const Parameters &x,
                                                                             const Parameters &centre,
                                                                             const std::map<std::string, std::map<size_t, arma::mat>> &full) const
  {
    ilike::stop("Control variates are not available for these factors.");
  }
  virtual std::map<size_t, arma::mat> subsampled_gradients_at(const Index* index,
                                                              const std::string &variable,
                                                              size_t m,
                                                              const Parameters &centre) const
  {
    ilike::stop("Control variates are not available for these factors.");
  }

  // the gradients of several variables at a point other than the particle's
  // (the points of an HMC trajectory, C208): only factors held as a list of
  // outputs (VectorFactorVariables)
  virtual std::vector<arma::mat> direct_get_gradients_of_log_at(const Index* index,
                                                                const std::vector<std::string> &variables,
                                                                const Parameters &at) const
  {
    ilike::stop("Gradients at other points are not available for this model's factors (needed by hmc).");
  }

  // (engine.md 3.10b, C501) the Hessian of the factors in the index at a
  // point, with respect to the variables stacked (each column-major, in order)
  virtual arma::mat direct_get_hessian_of_log_at(const Index* index,
                                                 const std::vector<std::string> &variables,
                                                 const Parameters &at) const
  {
    ilike::stop("Second derivatives are not available for this model's factors (needed by metric = hessian).");
  }

  // the factors in the index evaluated at the particle's parameters (as
  // evaluate_likelihoods) and the gradients of `variables` there, in one pass
  // over each factor's terms where the factor allows it (C222); by default
  // the two separately
  virtual double evaluate_likelihoods_with_gradients(const Index* index,
                                                     const std::vector<std::string> &variables,
                                                     std::vector<arma::mat> &gradients)
  {
    double value = this->evaluate_likelihoods(index);
    gradients = this->direct_get_gradients_of_log(index, variables);
    return value;
  }

  // the gradients of several variables (C204); by default one at a time
  virtual std::vector<arma::mat> direct_get_gradients_of_log(const Index* index,
                                                             const std::vector<std::string> &variables) const
  {
    std::vector<arma::mat> gradients;
    for (const std::string &variable : variables)
      gradients.push_back(this->direct_get_gradient_of_log(index, variable));
    return gradients;
  }

  virtual const Factors* get_factors() const=0;
  
  void set_particle(Particle* particle_in);
  Particle* get_particle();
  
  virtual void forget_you_were_already_written_to_file()=0;
  
  virtual void write_to_file(const std::string &directory_name,
                             const std::string &index) const=0;

  // (dev/algorithms/active-subspaces.md AS6) as write_to_file, for the last
  // stored state of a chain whose current state is that state: factor
  // outputs that follow the caller's annealing with their points kept are
  // taken from the current state, which the caller has since weighted at
  // its next target (the stored copy holds the weights of the target the
  // chain moved under). Default: write_to_file.
  virtual void write_to_file_with_current(const std::string &directory_name,
                                          const std::string &index,
                                          const FactorVariables* current) const
  {
    this->write_to_file(directory_name, index);
  }

  // Compact records of the factor outputs (see LikelihoodEstimatorOutput::
  // has_compact_value): true if every factor output has one; then
  // compact_values gives one number per factor and write_compact_values
  // writes them as write_to_file would have done. The default (false) keeps
  // full copies of stored iterations.
  // Make this object (the factor variables of a scratch particle) what
  // source->copy_with_new_outputs(new_parameters, new_outputs_index) would
  // return, reusing its output objects. Returns false (and may leave the
  // object partly changed: the caller then makes a new one) if that is not
  // possible. Default: not possible.
  // Make this object what factors->simulate_factor_variables(new_parameters)
  // would return (every output new), reusing its output objects. Returns
  // false if not possible (default).
  virtual bool recycle_all_outputs(const Factors* factors,
                                   const Parameters &new_parameters) { return false; }

  virtual bool recycle_with_new_outputs(const FactorVariables* source,
                                        const Parameters &new_parameters,
                                        const Index* new_outputs_index) { return false; }
  // (C2840) LikelihoodEstimatorOutput::give_objects_for_reuse on each output,
  // before this object is destroyed (default: nothing)
  virtual void give_objects_for_reuse() {}

  // (C316) For a particle whose parameters were changed after its outputs
  // were made from source's (a state step of a ratio-estimating move changes
  // the state after the proposal): what the outputs of index carry over from
  // source's (a plate's terms that read no changed element) is found again,
  // against the parameters as they now are. Default: nothing carried.
  virtual void redo_carry_over(const FactorVariables* source,
                               const Parameters &new_parameters,
                               const Index* index) {}

  // Adaptive summaries over the factors of an index (dev/plan.md 2.6a, G2):
  // smcadaptive_from_summary returns exactly what
  // evaluate_smcadaptive_part_given_smcfixed_likelihoods(index) would (the
  // sum over the index of each output's value, in index order). Size -1 (the
  // default): not available.
  virtual int adaptive_summary_size(const Index* index) const { return -1; }
  virtual void adaptive_summary(const Index* index, double* values) const {}
  virtual double smcadaptive_from_summary(const Index* index,
                                          const double* values,
                                          const Parameters &parameters) const
  {
    ilike::stop("FactorVariables::smcadaptive_from_summary: not available.");
  }
  // the same for n points whose summaries are `stride` numbers apart; when
  // summaries_need_points (dev/efficiency.md W5, route F: a factor of index is
  // kept through the points, LikelihoodEstimator::restores_by_evaluating),
  // `points` holds the points' variables, the first of them in row
  // first_point, and such a factor is evaluated at each point's variables
  // with the schedule in parameters
  virtual bool summaries_need_points(const Index* index) const { return false; }
  virtual void smcadaptive_from_summaries(const Index* index,
                                          const double* values,
                                          size_t stride,
                                          size_t n,
                                          const Parameters &parameters,
                                          double* results,
                                          const SampleStore* points = NULL,
                                          size_t first_point = 0) const
  {
    for (size_t i = 0; i < n; ++i)
      results[i] = this->smcadaptive_from_summary(index, values + i*stride, parameters);
  }

  // Put the outputs in the state of a particle whose factors of index were
  // last evaluated with this adaptive summary (restore_from_summary at
  // parameters) and whose factors of other_index are new (reinitialise);
  // false if not possible (dev/plan.md 2.6a, G3). Default: not possible.
  // (W5, route F) a factor kept through the points is evaluated at
  // `variables` (the point's variables with the schedule) when given, else
  // at the particle's variables with the schedule in parameters.
  virtual bool restore_from_summary(const Index* index,
                                    const Index* other_index,
                                    const double* values,
                                    const Parameters &parameters,
                                    const Parameters* variables = NULL) { return false; }

  // Make these factor variables (and their outputs) belong to `factors`, an
  // object equal to their own (G5); false if not possible (the default).
  virtual bool repoint_to(const Factors* factors) { return false; }
  // (M3) the outputs of index remake what their estimators draw afresh on
  // SMC_marginal's last step; by default, nothing
  virtual void redraw_on_final_step(const Index* index) {}
  // (M4) the outputs of index re-evaluated at their own draws after smc_adapt
  virtual void refresh_after_smc_adapt(const Index* index) {}

  virtual bool has_compact_values() const { return false; }
  // (dev/plan.md 3.22 U9 R2) whether a factor's estimate may be negative, and
  // the product of the factors' signs
  virtual bool may_be_negative() const { return false; }
  virtual double sign() const { return 1.0; }
  virtual size_t number_of_compact_values() const { return 0; }
  virtual void compact_values(double *values) const {}
  virtual void write_compact_values(const std::string &directory_name,
                                    const std::string &index,
                                    const double *values) const
  {
    ilike::stop("FactorVariables::write_compact_values: no compact records.");
  }
  // (SMC² memory, 2026-12-16) a chain's last stored state, when it is the
  // current one, called on the current state's factor variables: as
  // write_compact_values, except that the outputs of runs that follow the
  // caller are written from this (the current) state, as
  // write_to_file_with_current does for a stored copy. Default:
  // write_compact_values.
  virtual void write_compact_values_with_current(const std::string &directory_name,
                                                 const std::string &index,
                                                 const double *values) const
  {
    this->write_compact_values(directory_name, index, values);
  }

  virtual void close_ofstreams()=0;

protected:
  
  // not stored here
  Particle* particle;
  
  // not stored here

  void make_copy(const FactorVariables &another);

};
}

#endif
