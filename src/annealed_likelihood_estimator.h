#ifndef ANNEALEDLIKELIHOODESTIMATOR_H
#define ANNEALEDLIKELIHOODESTIMATOR_H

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

class AnnealedLikelihoodEstimatorOutput;
class IndependentProposalKernel;

class AnnealedLikelihoodEstimator : public LikelihoodEstimator
{
  
public:
  // (DA5) the estimator it anneals
  LikelihoodEstimator* get_annealed_estimator() const { return this->estimator.get(); }

  bool is_estimate() const { return (this->estimator != NULL) && this->estimator->is_estimate(); } // (dev/plan.md 3.21 (c3))
  bool value_is_estimated() const { return (this->estimator != NULL) && this->estimator->value_is_estimated(); } // (C381)
  // (C2) the estimator raised to the power
  LikelihoodEstimator* get_inner_estimator() const { return this->estimator.get(); }
  bool gradient_available(const std::string &variable) const { return (this->estimator != NULL) && this->estimator->gradient_available(variable); } // (C375)

  
  AnnealedLikelihoodEstimator();
  
  AnnealedLikelihoodEstimator(RandomNumberGenerator* rng_in,
                              size_t* seed_in,
                              Data* data_in,
                              LikelihoodEstimator* estimator_in,
                              PowerFunctionPtr function_power_in,
                              const std::string &power_variable_in,
                              bool smcfixed_flag_in);
  
  AnnealedLikelihoodEstimator(RandomNumberGenerator* rng_in,
                              size_t* seed_in,
                              Data* data_in,
                              LikelihoodEstimator* estimator_in,
                              double constant_power_in,
                              bool smcfixed_flag_in);
  
  virtual ~AnnealedLikelihoodEstimator();
  
  AnnealedLikelihoodEstimator(const AnnealedLikelihoodEstimator &another);
  
  void operator=(const AnnealedLikelihoodEstimator &another);
  LikelihoodEstimator* duplicate() const;

  // restorable when the inner estimator is (dev/plan.md 2.6a, G3)
  bool supports_restore_from_summary() const;
  bool supports_flat_generations() const;
  // (U9 R5) the inner estimate's (an annealed factor's sign is the inner estimate's)
  const LikelihoodEstimator* get_estimator() const { return this->estimator.get(); }
  bool gives_gradient() const { return (this->estimator == NULL) || this->estimator->gives_gradient(); } // (C2990)
  bool may_be_negative() const { return (this->estimator != NULL) && this->estimator->may_be_negative(); }
  // (M1) the inner estimator adapted from the generation (sav(at = adaptive))
  void smc_adapt(const Particles &generation) { if (this->estimator != NULL) this->estimator->smc_adapt(generation); }
  bool redraws_on_final_step() const { return (this->estimator != NULL) && this->estimator->redraws_on_final_step(); }
  void set_final_step(bool final_in) { if (this->estimator != NULL) this->estimator->set_final_step(final_in); }
  void set_writing_final_generation(bool final_in) { if (this->estimator != NULL) this->estimator->set_writing_final_generation(final_in); }
  bool adapts_from_population() const { return (this->estimator != NULL) && this->estimator->adapts_from_population(); }
  bool refreshes_after_adapt() const { return (this->estimator != NULL) && this->estimator->refreshes_after_adapt(); }
  int terms_read_one_element(const std::string &variable) const { return (this->estimator != NULL) ? this->estimator->terms_read_one_element(variable) : -1; }
  // (C2900, dev/engine.md CD0) Every other question a factor can be asked
  // (LikelihoodEstimator's virtual functions) is answered here too, so that no
  // "no" is there by omission: tests/testthat/test-factor-questions.R.
  // A latent variable the factor owns. Where the factor's value is the
  // variable's own density (ssm(…, path = x)), a power of it is no density
  // that a filter's draw has a weight for: refused. The others (a filter's or
  // a kept run's variable) are not drawn under a power, as before.
  bool has_missing(const Parameters &parameters) const
  { return (this->estimator != NULL) && this->estimator->missing_draw_has_density() && this->estimator->has_missing(parameters); }
  double draw_missing(RandomNumberGenerator &rng, Parameters &parameters, bool weighted);
  bool missing_draw_has_density() const { return (this->estimator != NULL) && this->estimator->missing_draw_has_density(); }
  // not known under a power: no early stop, no coin (safe: the slower way)
  double log_maximum(const Parameters &parameters) const { return arma::datum::inf; }
  double coin_log_bound(const Parameters &parameters) const { return arma::datum::inf; }
  // a factor that follows the caller's sequence is not under its power
  bool advances_at_caller_target() const { return false; }
  bool is_written_while_following() const { return false; }
  bool has_exchange() const { return false; }
  // the wrapper's output holds its inner output whole: made and evaluated at
  // once, and kept by summaries or as an object (costs speed only)
  bool defers_simulation() const { return false; }
  bool restores_by_evaluating() const { return false; }
  bool supports_reinitialise() const { return false; }
  bool supports_parallel_chunks() const;
  bool supports_parallel_copies() const;
  bool reweights_in_parallel() const { return (this->estimator!=NULL) && this->estimator->reweights_in_parallel(); } // (C2020)
  void redirect_random_numbers(RandomNumberGenerator* rng_in,
                               size_t* seed_in);

  void set_skip_at_zero(bool skip_in) { this->skip_at_zero = skip_in; }
  bool skips_at_zero() const { return this->skip_at_zero; }
  // (U7 item 10) its power reads the particle's own variables (TSMC's
  // transition: ilike_tsmc_from, ilike_tsmc_reversed), not only the SMC's
  // schedule: weights and restores from summaries compute it at each point's
  // variables (only these are taken from the point)
  void set_power_point_variables(const std::vector<std::string> &names_in) { this->power_point_variables = names_in; }
  bool power_reads_points() const { return !this->power_point_variables.empty(); }
  const std::vector<std::string> &get_power_point_variables() const { return this->power_point_variables; }
  bool uses_constant_power() const { return this->use_constant && this->held_powers.empty(); }
  // (C465) TSMC gives the jump's annealed likelihood factors their own power
  PowerFunctionPtr get_power_function() const { return this->use_constant ? NULL : this->function_power; }
  void set_power_function(PowerFunctionPtr function_power_in) { this->function_power = function_power_in; this->use_constant = false; }
  // (path-sampling.md PS-2) held for a whole run at the power its path gives
  // when the path variable is lambda (lambda for a factor annealed in, 1 -
  // lambda for one annealed out with from = [...]): a power posterior,
  // path_sampling(method = "mcmc"). A factor at a constant power keeps it.
  void hold_at(double lambda)
  {
    if (this->use_constant || (this->function_power == NULL))
      return;
    Parameters at;
    at[this->power_variable] = lambda;
    this->constant_power = this->function_power(at, this->power_variable);
    this->use_constant = true;
  }
  // (path-sampling.md PS-12) the power held in each particle (its own value of
  // the power variable, which a move may change: simulated tempering), not
  // set by an SMC sequence: the adaptive summaries, which read the power from
  // the sequence's values, are then not available (the rich path, which
  // reads each particle's own, is used)
  void hold_in_particles() { this->power_in_particles = true; }
  bool power_held_in_particles() const { return this->power_in_particles && !this->uses_constant_power(); }
  // (C452) the power at these parameters (the constant, or the power variable's value)
  double power_at(const Parameters &parameters) const
  {
    double power = this->use_constant ? this->constant_power : this->function_power(parameters, this->power_variable);
    for (const HeldPower &held : this->held_powers)
      power = power*held.function(parameters, held.variable);
    return power*this->power_multiplier;
  }
  // (C3410) its power is also multiplied by the powers of the sequences it is
  // inside (the bridges of a move of an annealing SMC), whose variables every
  // particle holds. As hold_in_particles: no weights from summaries
  void multiply_power(double factor) { this->power_multiplier = this->power_multiplier*factor; }
  void add_held_power(PowerFunctionPtr function, const std::string &variable)
  {
    this->held_powers.push_back(HeldPower{function, variable});
    this->power_in_particles = true;
  }
  LikelihoodEstimatorOutput* initialise();
  LikelihoodEstimatorOutput* initialise(const Parameters &parameters);
  
  void setup();
  void setup(const Parameters &parameters);

protected:
  
  void specific_change_data(Data* new_data);
  
  friend AnnealedLikelihoodEstimatorOutput;
  
  PowerFunctionPtr function_power;
  std::string power_variable;
  double constant_power;
  bool use_constant;
  bool power_in_particles = false; // (PS-12) the power held in each particle
  struct HeldPower { PowerFunctionPtr function; std::string variable; };
  std::vector<HeldPower> held_powers; // (C3410)
  double power_multiplier = 1.0;
  // (stage B) a factor that is evaluated only where its power is not 0 (the
  // bridges' factors of annealed reversible jump, which read variables that
  // exist only on the path): at power 0 its value is 0 without evaluating it
  bool skip_at_zero = false;
  std::vector<std::string> power_point_variables;
  
  // Stored here.
  // owned (dev/plan.md 3.5, CH3)
  std::unique_ptr<LikelihoodEstimator> estimator;
  
  std::shared_ptr<HighFive::File> h5_file;
  std::string h5_file_path;

  // values written by AnnealedLikelihoodEstimatorOutput, flushed per generation
  std::vector<double> pending_log_likelihoods;
  
  // Stored here.
  //AnnealedLikelihoodEstimatorOutput* output;
  
  void make_copy(const AnnealedLikelihoodEstimator &another);
  
};
}

#endif
