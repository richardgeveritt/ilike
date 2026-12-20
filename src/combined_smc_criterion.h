#ifndef COMBINEDSMCCRITERION_H
#define COMBINEDSMCCRITERION_H

#include <RcppArmadillo.h>
using namespace Rcpp;

#include <vector>
#include <memory>
#include "smc_criterion.h"

namespace ilike
{

class SMCOutput;
class EnsembleKalmanOutput;

// (dev/algorithms/smc.md P7) all_of(c1, c2, ...): the smallest of the
// criteria's scores. A target's score must be at least 0, so the next target
// is the furthest that every criterion accepts (e.g. khat with cess: the
// weights' tail and their spread); a resampling score below 0 resamples, so
// the particles are resampled when any criterion asks for it. Each criterion
// keeps its own threshold, scaling and resampling scheme.
class CombinedSMCCriterion : public SMCCriterion
{

public:

  CombinedSMCCriterion();

  // takes ownership of the criteria
  CombinedSMCCriterion(const std::vector<SMCCriterion*> &criteria_in);

  virtual ~CombinedSMCCriterion();

  CombinedSMCCriterion(const CombinedSMCCriterion &another);

  void operator=(const CombinedSMCCriterion &another);
  SMCCriterion* duplicate() const;

  double operator()(const Particles &particles) const;
  double operator()(const Ensemble &particles) const;

  void find_desired_criterion(SMCOutput* current_state);

  void subsample_find_desired_criterion(SMCOutput* current_state);

  void find_desired_criterion(EnsembleKalmanOutput* current_state);

  // positive only if every criterion always is
  bool always_positive() const;

  void scale_desired_criterion(double factor);

  void set_resampling_scheme(ResamplingScheme scheme_in);

protected:

  void make_copy(const CombinedSMCCriterion &another);

  std::vector<std::unique_ptr<SMCCriterion>> criteria;

};
}

#endif
