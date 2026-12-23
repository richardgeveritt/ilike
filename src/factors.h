#ifndef FACTORS_H
#define FACTORS_H

#include <RcppArmadillo.h>
using namespace Rcpp;

#include "distributions.h"
#include "parameters.h"
#include <vector>

namespace ilike
{

class Index;
class FactorVariables;
class Particles;

class Factors
{
  
public:
  
  Factors();
  virtual ~Factors();
  
  Factors(const Factors &another);
  
  void operator=(const Factors &another);
  virtual Factors* duplicate() const=0;
  
  // (C374) the data at index t of a filter whose indices run to last_index
  void set_data(size_t index, size_t last_index);
  virtual void set_data(const Index* index, size_t last_index)=0;
  
  void change_data(Data* new_data);
  
  virtual Data* get_current_data()=0;
  
  virtual FactorVariables* simulate_factor_variables(const Parameters &simulated_parameters) const=0;

  // True if every estimator of the index supports flat generations
  // (LikelihoodEstimator::supports_flat_generations). Default: false.
  virtual bool supports_flat_generations(const Index* index) const { return false; }
  // (dev/plan.md 3.21) the sum of the log maxima of the factors in index
  // (LikelihoodEstimator::log_maximum), +inf if one is not known
  virtual double log_maximum(const Index* index, const Parameters &parameters) const { return arma::datum::inf; }
  // (dev/plan.md 3.21 (c2)) TRUE if a factor's estimator keeps an inner state
  // that follows the SMC target (LikelihoodEstimator::advances_at_caller_target)
  virtual bool advances_at_caller_target() const { return false; }
  // (dev/plan.md 3.21 (c3)) TRUE if a factor's value is an estimate
  // (LikelihoodEstimator::is_estimate)
  virtual bool any_estimate() const { return false; }
  // (c5) tell the estimators whether their outputs will be written
  virtual void set_outputs_written(bool written) {}
  // (M1, dev/algorithms/unnormalised.md) the factors adapted from an SMC's
  // weighted generation, as the kernels' smc_adapt: sav(at = adaptive)
  virtual void smc_adapt(const Particles &generation) {}
  // (M3) any factor that remakes its estimates on SMC_marginal's last step, and the switch
  virtual bool redraws_on_final_step() const { return false; }
  virtual void set_final_step(bool final_in) {}
  virtual void set_writing_final_generation(bool final_in) {} // (GB-16)
  // (GB-16) a continuation's first generation: these factors' outputs are
  // made without simulating, since their simulations are put back from the
  // stored run (empty: every factor simulates, as usual)
  virtual void set_skipped_simulations(const std::vector<size_t> &factors_in) {}
  // (M4) whether any factor is set from the population, and whether all those can refresh their outputs
  virtual bool adapts_from_population() const { return false; }
  virtual bool refreshes_after_adapt() const { return true; }

  // True if every factor is in index or in other_index (other_index may be
  // NULL), the estimators of index support restore_from_summary and those of
  // other_index support reinitialise (dev/plan.md 2.6a, G3). Default: false.
  virtual bool supports_flat_moves(const Index* index, const Index* other_index) const { return false; }
  // (dev/efficiency.md W2) whether a factor of index is an estimate (its
  // value a random draw: a particle filter, an inner SMC)
  virtual bool has_estimated_factor(const Index* index) const { return false; }
  // (dev/efficiency.md W0) why supports_flat_moves is false, for messages
  virtual std::string flat_move_obstacle(const Index* index, const Index* other_index) const
  {
    return "the factors cannot be kept in a flat generation";
  }

  // True if every estimator supports_parallel_chunks (G4). Default: false.
  virtual bool supports_parallel_chunks() const { return false; }
  // (unbiased MCMC, unbiased-mcmc.md UM-8.4) the generators and seed counters
  // the factors' estimators draw from (distinct), and the number of factors:
  // false if not known (then estimates cannot be given common random numbers)
  virtual bool estimate_sources(std::vector<RandomNumberGenerator*> &generators,
                                std::vector<size_t*> &seeds,
                                size_t &number_of_factors) const { return false; }

  // G5: every estimator supports_parallel_copies; redirect every estimator's
  // random numbers. Defaults: no; nothing.
  virtual bool supports_parallel_copies() const { return false; }
  // (C2020) every estimator reweights_in_parallel. Default: false.
  virtual bool reweights_in_parallel() const { return false; }
  virtual void redirect_random_numbers(RandomNumberGenerator* rng_in,
                                       size_t* seed_in) {}

  virtual FactorVariables* subsample_simulate_factor_variables(const Parameters &simulated_parameters) const=0;

  virtual void setup()=0;
  virtual void setup(const Parameters &conditioned_on_parameters)=0;

  // (B2) a variable some factor owns that has no value in parameters, and its
  // draw (LikelihoodEstimator::has_missing, draw_missing); none by default
  virtual bool has_missing(const Parameters &parameters) const { return false; }
  virtual double draw_missing(RandomNumberGenerator &rng, Parameters &parameters, bool weighted) { return 0.0; } // (C2900: the sum of the factors')
  
protected:
  
  virtual void specific_change_data(Data* new_data)=0;
  
  void make_copy(const Factors &another);
  
};
}

#endif
