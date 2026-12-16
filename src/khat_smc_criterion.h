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
class KhatSMCCriterion : public SMCCriterion
{
  
public:
  
  KhatSMCCriterion();
  
  KhatSMCCriterion(double desired_criterion_in);
  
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
  
};
}

#endif
