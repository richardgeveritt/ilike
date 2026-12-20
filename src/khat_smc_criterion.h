#ifndef KHATSMCCRITERION_H
#define KHATSMCCRITERION_H

#include <RcppArmadillo.h>
using namespace Rcpp;

#include <vector>
#include "smc_criterion.h"

namespace ilike
{

class SMCOutput;
class EnsembleKalmanOutput;

// (dev/algorithms/smc.md P7, stage 2) khat(c): the Pareto k-hat of the
// current weights (pareto_smoothing.h) against the threshold c. The score is
// c - k-hat, so resampling = khat(c) resamples when k-hat exceeds c, and
// target = khat(c) chooses the next target where k-hat is c. The threshold is
// a shape, not a number of particles, so it is not scaled when the number of
// particles changes.
// In the target role (conditional, set by the builtin from its role) it reads
// what the CESS reads: the step's incremental weights, each particle counted
// by its normalised weight before the step (weighted_pareto_k_hat), so the
// schedule does not depend on whether the last step resampled. In the
// resampling role, and for an ensemble (which keeps only its accumulated
// weights), it reads the accumulated weights, as the ESS does.
class KhatSMCCriterion : public SMCCriterion
{
  
public:
  
  KhatSMCCriterion();
  
  KhatSMCCriterion(double desired_criterion_in, bool conditional_in = false);
  
  virtual ~KhatSMCCriterion();
  
  KhatSMCCriterion(const KhatSMCCriterion &another);
  
  void operator=(const KhatSMCCriterion &another);
  SMCCriterion* duplicate() const;
  
  double operator()(const Particles &particles) const;
  double operator()(const Ensemble &particles) const;
  
  void find_desired_criterion(SMCOutput* current_state);
  
  void subsample_find_desired_criterion(SMCOutput* current_state);

  void find_desired_criterion(EnsembleKalmanOutput* current_state);

  bool always_positive() const;

  void scale_desired_criterion(double factor) {}
  
protected:
  
  void make_copy(const KhatSMCCriterion &another);

  // true in the target role: the incremental weights, weighted as the CESS
  bool conditional;
  
};
}

#endif
