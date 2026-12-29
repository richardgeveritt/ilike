#ifndef LIKELIHOODESTIMATOROUTPUT_H
#define LIKELIHOODESTIMATOROUTPUT_H

#include <RcppArmadillo.h>
#include "hooks.h"
using namespace Rcpp;

#include <vector>
#include <iostream>
#include "parameters.h"
#include "distributions.h"

namespace ilike
{

class LikelihoodEstimator;
class HMMFactorVariables;
class VectorFactorVariables;
class AnnealedLikelihoodEstimatorOutput;

class LikelihoodEstimatorOutput
{
  
public:
  
  LikelihoodEstimatorOutput();
  
  virtual ~LikelihoodEstimatorOutput();

  LikelihoodEstimatorOutput(const LikelihoodEstimatorOutput &another);
  
  void operator=(const LikelihoodEstimatorOutput &another);
  virtual LikelihoodEstimatorOutput* duplicate() const=0;
  
  // Simulate all auxilliary variables.
  virtual void simulate()=0;
  
  // Simulate all auxilliary variables.
  virtual void simulate(const Parameters &parameters)=0;
  
  // Evaluate likelihood given auxiliary variables.
  double evaluate(const Parameters &parameters);
  
  // Evaluate smcfixed part of likelihood given auxiliary variables.
  virtual void evaluate_smcfixed_part(const Parameters &parameters)=0;
  
  // Evaluate adaptive part of likelihood given auxiliary variables.
  virtual void evaluate_smcadaptive_part_given_smcfixed(const Parameters &parameters)=0;
  
  // Simulate all auxilliary variables.
  virtual void subsample_simulate(const Parameters &parameters)=0;
  
  // Evaluate likelihood given auxiliary variables.
  double subsample_evaluate(const Parameters &parameters);
  
  // Evaluate smcfixed part of likelihood given auxiliary variables.
  virtual void subsample_evaluate_smcfixed_part(const Parameters &parameters)=0;
  
  // Evaluate adaptive part of likelihood given auxiliary variables.
  virtual void subsample_evaluate_smcadaptive_part_given_smcfixed(const Parameters &parameters)=0;
  
  virtual LikelihoodEstimator* get_likelihood_estimator() const=0;
  
  void change_data();
  void change_data(std::shared_ptr<Data> new_data);
  
  // This will end up a little bit more complicated than we have at the moment, since there is an interaction with
  // calling Simulate.
  virtual arma::mat get_gradient_of_log(const std::string &variable,
                                        const Parameters &x)=0;
  virtual arma::mat subsample_get_gradient_of_log(const std::string &variable,
                                                  const Parameters &x)=0;
  // (C532, mcmc-kernels.md Q4 T2) an unbiased estimate of the gradient from a
  // minibatch of m of the factor's terms; the exact gradient unless the factor
  // can subsample (a likelihood plate: PlateLikelihoodEstimatorOutput)
  // (C3560) of several variables, from one minibatch
  virtual std::vector<arma::mat> get_subsampled_gradients_of_log(const std::vector<std::string> &variables,
                                                                 const Parameters &x,
                                                                 size_t m,
                                                                 RandomNumberGenerator &rng) { return this->get_gradients_of_log(variables, x); }
  // (C533, Q4 T3) whether the factor subsamples with minibatches of m terms
  // (a likelihood plate with more than m), and its control-variate estimate:
  // full_at_centre + (n/m) sum over a minibatch of [grad_i(x) - grad_i(centre)]
  // (Baker, Fearnhead, Fox & Nemeth 2019); the exact gradient by default
  virtual bool subsamples(size_t m) const { return false; }
  // (full_at_centre: one for each variable)
  virtual std::vector<arma::mat> get_control_variate_gradients_of_log(const std::vector<std::string> &variables,
                                                                      const Parameters &x,
                                                                      size_t m,
                                                                      RandomNumberGenerator &rng,
                                                                      const Parameters &centre,
                                                                      const std::vector<const arma::mat*> &full_at_centre) { return this->get_gradients_of_log(variables, x); }
  // (C895) the full gradient at the centre that get_control_variate_gradients_of_log
  // takes as full_at_centre, computed once when the centre is set: the
  // factor's own gradient by default. A wrapper that scales its factor
  // (annealing) gives its factor's, unscaled, and scales the whole centred
  // estimate itself, at the power of the point the estimate is for
  virtual arma::mat get_control_variate_centre_gradient(const std::string &variable,
                                                        const Parameters &centre) { return this->get_gradient_of_log(variable, centre); }
  // the gradients of several variables (C204): one call per variable unless
  // the factor can do better (plates of model statements compute them in one
  // pass over their terms)
  // The value (as evaluate) and the gradients (as get_gradients_of_log) in
  // one pass, where the output can (factors written as model statements,
  // C222): sets this output's value at `parameters` as evaluate does, gives it
  // in `value`, and the gradients of `variables` in `gradients`. False (the
  // default; nothing done) if it cannot: the caller then evaluates and asks
  // for the gradients separately.
  virtual bool evaluate_with_gradients(const Parameters &parameters,
                                       const std::vector<std::string> &variables,
                                       double &value,
                                       std::vector<arma::mat> &gradients) { return false; }

  virtual std::vector<arma::mat> get_gradients_of_log(const std::vector<std::string> &variables,
                                                      const Parameters &x)
  {
    std::vector<arma::mat> gradients;
    gradients.reserve(variables.size());
    for (const std::string &variable : variables)
      gradients.push_back(this->get_gradient_of_log(variable, x));
    return gradients;
  }

  // (engine.md 3.10b, C501) d^2 log / d variable1 d variable2 at x: one row
  // per element of variable1, one column per element of variable2 (each in
  // column-major order). Refused unless the factor has second derivatives.
  virtual arma::mat get_second_gradient_of_log(const std::string &variable1,
                                               const std::string &variable2,
                                               const Parameters &x)
  {
    ilike::stop("Second derivatives (a Hessian, needed by metric = hessian) are not available for one of the move's factors.");
  }

  // the Hessian of the variables stacked (each column-major, in the order
  // given), from the blocks; the blocks below the diagonal are the transposes
  // of those above
  arma::mat get_hessian_of_log(const std::vector<std::string> &variables,
                               const Parameters &x)
  {
    std::vector<arma::uword> sizes, offsets;
    arma::uword total = 0;
    for (const std::string &variable : variables)
    {
      offsets.push_back(total);
      sizes.push_back(x[variable].n_elem);
      total = total + x[variable].n_elem;
    }
    arma::mat hessian(total, total, arma::fill::zeros);
    for (size_t k = 0; k < variables.size(); ++k)
      for (size_t l = k; l < variables.size(); ++l)
      {
        arma::mat block = this->get_second_gradient_of_log(variables[k], variables[l], x);
        if ((block.n_rows != sizes[k]) || (block.n_cols != sizes[l]))
          ilike::stop("The second derivatives of a factor with respect to " + variables[k] + " and " + variables[l] +
                     " are a " + std::to_string(block.n_rows) + " x " + std::to_string(block.n_cols) + " matrix; expected " +
                     std::to_string(sizes[k]) + " x " + std::to_string(sizes[l]) + " (one row per element of the first, one column per element of the second).");
        hessian.submat(offsets[k], offsets[l], offsets[k] + sizes[k] - 1, offsets[l] + sizes[l] - 1) = block;
        if (l != k)
          hessian.submat(offsets[l], offsets[k], offsets[l] + sizes[l] - 1, offsets[k] + sizes[k] - 1) = block.t();
      }
    return hessian;
  }
  
  virtual void forget_you_were_already_written_to_file()=0;
  
  void write(const std::string &directory_name);
  
  // A move on one element (dev/plan.md I4c-2): change the output in place for
  // the element's new value, already in parameters, keeping what is needed to
  // undo it. FALSE: it cannot (the caller then makes a new output instead).
  // undo_in_place restores the output; commit_in_place keeps the change.
  // Plates, and the annealing wrapper of a plate, can.
  virtual bool change_in_place(const Parameters &parameters, const std::string &variable,
                               size_t row, size_t column) { return false; }
  virtual void undo_in_place() {}
  virtual void commit_in_place() {}
  // before a scan of in-place moves: make what change_in_place needs valid at
  // the current parameters (a plate's terms, invalid after the output was
  // restored from a summary in SMC); the value is not changed
  virtual void prepare_in_place(const Parameters &parameters) {}

  friend std::ostream& operator<<(std::ostream& os, const LikelihoodEstimatorOutput &p);
  
  virtual void print(std::ostream &os) const;
  
  double log_likelihood;
  // (dev/plan.md 3.22 U9 R2) the sign of the estimate: log_likelihood is the
  // log of its absolute value (signed pseudo-marginal MCMC targets |estimate|)
  double sign = 1.0;
  
  double subsample_log_likelihood;
  // (dev/algorithms/conditional-smc.md C2) where an estimate's random
  // numbers came from: its estimator's seed counter when it drew, and how far
  // the draw advanced it. An estimate is a function of the point and that
  // counter, so another copy of the estimator gives it again (replay_estimate,
  // estimate_replay.h): how conditional_smc(u) carries an estimate between the
  // chain and its sampler. Recorded by the outputs that draw (SMCOutput,
  // DensityLikelihoodEstimatorOutput); unknown for the others.
  size_t drawn_seed = 0;
  size_t drawn_seeds_used = 0;
  bool drawn_seed_known = false;
  // (C368, conditional-smc.md C4 case B) the values of the variables an
  // estimate is redrawn for when they change (VectorFactorVariables'
  // redraw mode: an estimate reading a path's moved variables), as they
  // were when it was last drawn or evaluated
  std::vector<arma::mat> redraw_at;
  bool redraw_at_known = false;

  // (C382, moved here from SMCOutput: shared by every estimate whose run
  // goes on when it is evaluated, a particle filter's, an SMC sampler's, an
  // ensemble Kalman filter's) a finished estimate keeps its value when
  // evaluated again (its run would otherwise go on drawing, or be gone): a
  // new draw (simulate) clears it; and the seed counter when the part of the
  // run made at evaluation started, and the seeds it used
  bool estimate_complete = false;
  size_t drawn_run_seed = 0;
  size_t drawn_run_seeds_used = 0;
  bool drawn_run_seed_known = false;
  void begin_run_draw(const size_t* counter)
  {
    if ((counter != NULL) && !this->drawn_run_seed_known && !this->estimate_complete)
    {
      this->drawn_run_seed = *counter;
      this->drawn_run_seed_known = true;
    }
  }
  void end_run_draw(const size_t* counter)
  {
    if ((counter != NULL) && this->drawn_run_seed_known)
      this->drawn_run_seeds_used = *counter - this->drawn_run_seed;
  }
  // (C382) an estimate that also draws from its generator as a running
  // stream (an ensemble Kalman filter's measurement noise): the generator's
  // state when each part began, so that a replay restores it (xoshiro256+:
  // 32 bytes). Unknown for estimates whose numbers come from the counter alone.
  RandomNumberGenerator drawn_stream;
  bool drawn_stream_known = false;
  RandomNumberGenerator drawn_run_stream;
  bool drawn_run_stream_known = false;
  void begin_stream(const RandomNumberGenerator* g) { if (g != NULL) { this->drawn_stream = *g; this->drawn_stream_known = true; } }
  void begin_run_stream(const RandomNumberGenerator* g)
  {
    if ((g != NULL) && !this->drawn_run_stream_known && !this->estimate_complete)
    {
      this->drawn_run_stream = *g;
      this->drawn_run_stream_known = true;
    }
  }

  void begin_draw(const size_t* counter) { if (counter != NULL) this->drawn_seed = *counter; }
  void end_draw(const size_t* counter)
  {
    if (counter == NULL)
      return;
    this->drawn_seeds_used = *counter - this->drawn_seed;
    this->drawn_seed_known = true;
  }
  
  bool write_to_file_flag;
  
  virtual void close_ofstreams()=0;

protected:
  
  friend HMMFactorVariables;
  friend VectorFactorVariables;
  friend class SeedFromPartner; // (DA3: whether a paired output has made its draws)
  friend AnnealedLikelihoodEstimatorOutput;
  // (C2) draws an estimate again as it was drawn (estimate_replay.h)
  friend LikelihoodEstimatorOutput* replay_estimate(LikelihoodEstimator* estimator, const Parameters &parameters,
                                                    const LikelihoodEstimatorOutput &original, const std::string &who,
                                                    size_t factor, const Parameters* original_parameters);
  friend LikelihoodEstimatorOutput* redraw_estimate(LikelihoodEstimator* estimator, const Parameters &parameters,
                                                    const LikelihoodEstimatorOutput &original, const std::string &who,
                                                    size_t factor);
  
  virtual void write_to_file(const std::string &directory_name,
                             const std::string &index = "")=0;

  // Compact record of what write_to_file writes, for stored MCMC iterations
  // (dev/plan.md 2.5, "Stage 2 - concrete design", item 3): compact_size()
  // numbers that are enough to write later exactly what write_to_file would
  // write now. 0 (the default) means no compact record: stored iterations
  // then keep a full copy, as before.
  // Reuse of an output object for a new proposal (dev/plan.md, Stage 3 (a)):
  // reinitialise puts this output in exactly the state that
  // estimator->initialise(parameters), then simulate(parameters), then
  // write_to_file_flag = false would give a new one; assign_from copies
  // another output of the same kind (as duplicate() would). Both return false
  // if the output does not support this (the default): a new object is then
  // made, as before.
  virtual bool reinitialise(const Parameters &parameters) { return false; }
  // (C2840, AL-1) called on an output about to be destroyed by a move that
  // has dropped its particle (a rejected proposal, or an accepted one's
  // predecessor): an inner algorithm's output may hand its objects to its
  // estimator, for the next run to reuse. Nothing may read the output after.
  virtual void give_objects_for_reuse() {}

  // Called on the new output of a proposed particle, just made for
  // new_parameters, with the current particle's output of the same factor and
  // its parameters: an output may keep what does not change between the two
  // (a plate factor's terms that read no changed element, dev/plan.md I4b).
  // `changed`, when given, lists the variables whose values may differ
  // between the two (the others are the same matrices, C205); NULL: unknown.
  // Default: nothing kept.
  virtual void carry_over_from(const LikelihoodEstimatorOutput &previous,
                               const Parameters &previous_parameters,
                               const Parameters &new_parameters,
                               const std::vector<std::string>* changed = NULL) {}
  // whether carry_over_from keeps anything (plates, and the annealing wrapper
  // of one): the caller finds the changed variables only then (C211: finding
  // them on every move cost the other factors ~25% of an MCMC iteration)
  virtual bool carries_over() const { return false; }
  // (C3600) whether what is carried over is the estimate's random numbers
  // (correlated = …), not work saved for a value that does not depend on it
  // (a plate's terms, a mode to start from)
  virtual bool carries_random_numbers() const { return false; }

  // Early rejection in Metropolis-Hastings (dev/plan.md 3.21): an output
  // whose estimator draws random numbers may defer its draws from simulate()
  // to its first evaluation (simulation_pending() is then true until then),
  // so that a proposal rejected without it never makes them. log_upper_bound
  // is an upper bound on its log value at these parameters (+inf if none is
  // known). evaluate_with_threshold evaluates it, or stops as soon as its log
  // value is known to be below threshold (below is then true and the value
  // is not meaningful); by default it evaluates fully.
  virtual bool simulation_pending() const { return false; }
  // the simulation a move's proposed particle needs: deferred to the first
  // evaluation when the estimator allows it (simulate_when_needed is called
  // only where Metropolis-Hastings builds a proposed particle, so other
  // algorithms draw exactly as before); by default, at once
  virtual void simulate_when_needed(const Parameters &parameters) { this->simulate(parameters); }
  // (M3) on SMC_marginal's last step, remake the part of the estimate its
  // estimator draws afresh there (sav(…, path = nodes(…, exact = true))); by default, nothing
  virtual void redraw_on_final_step(const Parameters &parameters) {}
  // (M4) after the estimator is set from the population (smc_adapt), the
  // estimate again at this output's own draws; by default, nothing
  virtual void refresh_after_smc_adapt(const Parameters &parameters) {}
  virtual double log_upper_bound(const Parameters &parameters) const { return arma::datum::inf; }
  // (dev/plan.md 3.21 (c2)) at the move stage of the caller's SMC step, an
  // estimator that keeps an inner state following the caller's target takes
  // the random part of its own step there (rare-event ABC-SMC^2: reweight to
  // the chosen target, resample, MCMC moves on u); by default, nothing
  virtual void advance_at_caller_target(const Parameters &parameters) {}
  virtual double evaluate_with_threshold(const Parameters &parameters, double threshold, bool &below)
  {
    below = false;
    return this->evaluate(parameters);
  }
  virtual bool assign_from(const LikelihoodEstimatorOutput &another) { return false; }

  virtual size_t compact_size() const { return 0; }
  // (C2340) the length of a record made earlier: compact_size() unless the
  // output's size may have changed since (a filter of SMC^2 with the exchange
  // step), when the record says it
  virtual size_t record_size(const double *values) const { return this->compact_size(); }

  // Adaptive summaries (dev/plan.md 2.6a, G2). Once the smcfixed part has
  // been evaluated, adaptive_summary() gives adaptive_summary_size() numbers
  // from which smcadaptive_from_summary(values, parameters) computes exactly
  // what evaluate_smcadaptive_part_given_smcfixed(parameters) would set
  // log_likelihood to (same expression), reading from parameters only the
  // SMC sequence variables (annealing power, ABC tolerance). This lets an
  // SMC adapt its next target, or reweight, from a block of numbers instead
  // of the rich particles. smcadaptive_from_summary reads only the summary
  // and the (shared, read-only) estimator, never this output's own state.
  // -1 (the default): not available; the rich path is then used.
  virtual int adaptive_summary_size() const { return -1; }
  virtual void adaptive_summary(double *values) const {}
  virtual double smcadaptive_from_summary(const double *values,
                                          const Parameters &parameters) const
  {
    ilike::stop("LikelihoodEstimatorOutput::smcadaptive_from_summary: not available for this output.");
  }

  // smcadaptive_from_summary for n points whose summaries are `stride`
  // numbers apart (results[i] for values + i*stride): the same values, with
  // what does not depend on the point (e.g. the tolerance) looked up once.
  // Default: one call per point.
  virtual void smcadaptive_from_summaries(const double *values,
                                          size_t stride,
                                          size_t n,
                                          const Parameters &parameters,
                                          double *results) const
  {
    for (size_t i = 0; i < n; ++i)
      results[i] = this->smcadaptive_from_summary(values + i*stride, parameters);
  }

  // Put this output in the state its last evaluation left it in (smcfixed
  // part, then the adaptive part at `parameters`), given that evaluation's
  // adaptive summary (dev/plan.md 2.6a, G3). Only for outputs whose
  // estimator supports_restore_from_summary().
  virtual void restore_from_summary(const double *values,
                                    const Parameters &parameters)
  {
    ilike::stop("LikelihoodEstimatorOutput::restore_from_summary: not available for this output.");
  }

  // Make this output belong to `estimator` (an estimator equal to its own,
  // e.g. the original of the copy that made it), and the same for every
  // output inside it (dev/plan.md 2.6b, G5). False if not possible (the
  // default).
  virtual bool repoint_estimator(LikelihoodEstimator* estimator_in) { return false; }
  virtual void compact_values(double *values) const {}
  virtual void write_compact_values(const std::string &directory_name,
                                    const std::string &index,
                                    const double *values)
  {
    ilike::stop("LikelihoodEstimatorOutput::write_compact_values: this output has no compact record.");
  }
  
  void make_copy(const LikelihoodEstimatorOutput &another);
  
};

}

#endif

