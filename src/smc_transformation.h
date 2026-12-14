#ifndef SMCTRANSFORMATION_H
#define SMCTRANSFORMATION_H

#include <RcppArmadillo.h>
using namespace Rcpp;

namespace ilike
{

class SMCOutput;

// (dev/algorithms/active-subspaces.md AS7, stage 1) The transformation step of
// SMC with transformations (TSMC, Everitt, Culliford, Medina-Aguayo & Wilson,
// arXiv:1612.06468, section 2.3): a map of each particle of the current
// generation between two targets on a space of fixed dimension, with its log
// weight increment. The SMC (SMCMCMCMove) runs its transformations at the
// start of each move stage, after the reweighting and before the moves'
// adaptation, the resampling and the moves; the increments are added to the
// particles' weights and enter the evidence. The first transformation is the
// reprojection of adaptive AS-SMC (reproject(T, s): weight 1); U7's sequence
// of models will use the same interface between model targets.
class SMCTransformation
{
public:

  virtual ~SMCTransformation() {}

  // the particles of current_state's latest generation transformed in place;
  // each particle's log weight increment added to log_weight_increments (one
  // entry per particle, zero on entry). initial: the particles just drawn
  // from the proposal, before the first reweighting (they are at the first
  // target, whatever the sequence variable in their parameters says)
  virtual void transform(SMCOutput* current_state, arma::colvec &log_weight_increments, bool initial)=0;

  // (AS10) true: after the initial particles, run between the choice of the
  // next target and its weights (SMCMCMCMove::transform_before_weighting),
  // not at the start of the move stage
  virtual bool before_weighting() const { return false; }

  // (U7, C461) true: run at the start of each step, before the next target is
  // chosen (SMCMCMCMove::transform_at_schedule_point), not at the start of the
  // move stage; the SMC's current value of its sequence variable is given
  virtual bool at_schedule_point() const { return false; }
  virtual void transform_at(SMCOutput* current_state, double s) {}
  // (C463) and after the weights at the target with value s (weight 1)
  virtual void transform_after_weighting(SMCOutput* current_state, double s) {}

  // (U7 item 10, flat generations) whether the transformation needs every
  // generation kept as whole particles (true: e.g. the reprojection, at every
  // step); false: only where it acts (acts_at, acts_after_weighting), where
  // the SMC makes a flat generation whole first
  virtual bool needs_rich_generations() const { return true; }
  virtual bool acts_at(const SMCOutput* current_state, double s) const { return true; }
  virtual bool acts_after_weighting(const SMCOutput* current_state, double s) const { return true; }
};

}

#endif
