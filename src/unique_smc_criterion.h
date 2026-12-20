#ifndef UNIQUESMCCRITERION_H
#define UNIQUESMCCRITERION_H

#include <RcppArmadillo.h>
using namespace Rcpp;

#include "smc_criterion.h"
#include "resampling_scheme.h"

namespace ilike
{
class SMCOutput;
class EnsembleKalmanOutput;

// (DA4, dev/algorithms/abc.md; Bernton et al., Everitt & Rowińska) unique(U):
// choose the next target so that U particles are distinct after the step's
// resampling. The resampling's uniforms are drawn when the generation is
// made (Particles::resampling_variables), so the count at a candidate target
// is exactly the one resampling will give if that target is chosen: the
// ancestors from the candidate's weights with those uniforms and the run's
// scheme. The score is (distinct ancestors) - U.
class UniqueSMCCriterion : public SMCCriterion
{
public:
  UniqueSMCCriterion();
  UniqueSMCCriterion(double desired_criterion_in);
  virtual ~UniqueSMCCriterion();
  UniqueSMCCriterion(const UniqueSMCCriterion &another);
  void operator=(const UniqueSMCCriterion &another);
  SMCCriterion* duplicate() const;
  double operator()(const Particles &particles) const;
  double operator()(const Ensemble &particles) const;
  void find_desired_criterion(SMCOutput* current_state) {}
  void subsample_find_desired_criterion(SMCOutput* current_state) {}
  void find_desired_criterion(EnsembleKalmanOutput* current_state) {}
  bool always_positive() const { return false; }
  void set_resampling_scheme(ResamplingScheme scheme_in) { this->scheme = scheme_in; }
  // the number of distinct ancestors resampling gives with these log weights
  static size_t distinct_ancestors(const arma::colvec &log_weights, const arma::colvec &uniforms, ResamplingScheme scheme);
protected:
  void make_copy(const UniqueSMCCriterion &another);
  ResamplingScheme scheme = ResamplingScheme::stratified;
};
}

#endif
