#include "khat_smc_criterion.h"
#include "pareto_smoothing.h"
#include "smc_output.h"
#include "ensemble_kalman_output.h"

namespace ilike
{
KhatSMCCriterion::KhatSMCCriterion()
:SMCCriterion()
{
  this->conditional = false;
}

KhatSMCCriterion::KhatSMCCriterion(double desired_criterion_in, bool conditional_in)
:SMCCriterion(desired_criterion_in)
{
  this->desired_criterion = desired_criterion_in;
  this->conditional = conditional_in;
}

KhatSMCCriterion::~KhatSMCCriterion()
{
}

KhatSMCCriterion::KhatSMCCriterion(const KhatSMCCriterion &another)
:SMCCriterion(another)
{
  this->make_copy(another);
}

void KhatSMCCriterion::operator=(const KhatSMCCriterion &another)
{
  if(this == &another)
    return;
  SMCCriterion::operator=(another);
  this->make_copy(another);
}

SMCCriterion* KhatSMCCriterion::duplicate() const
{
  return( new KhatSMCCriterion(*this));
}

void KhatSMCCriterion::make_copy(const KhatSMCCriterion &another)
{
  this->conditional = another.conditional;
}

// c - k-hat of the weights. Equal weights have no tail (k-hat -inf): a
// positive score. A k-hat that cannot be found (a NaN or +inf weight; or
// fewer than 25 particles, which making the criterion refuses, but SMC^2 may
// shrink a filter) counts as unreliable: a negative score. All weights zero
// (log -inf): negative, as the ESS criterion's 0 - threshold is.
static double khat_score(const arma::colvec &log_weights, double threshold)
{
  const double k = pareto_k_hat(log_weights);
  if (std::isnan(k))
    return -1.0;
  return threshold - k;
}

double KhatSMCCriterion::operator()(const Particles &particles) const
{
  if (this->conditional)
  {
    // the target role, as the CESS: the step's incremental weights, each
    // particle counted by its normalised weight before the step. At a zero
    // increment they are all equal (k-hat -inf, a positive score), whether or
    // not the last step resampled, so the bisection can always move on.
    if (arma::all(particles.incremental_log_weights == -arma::datum::inf))
      return -1.0;
    const double k = weighted_pareto_k_hat(particles.incremental_log_weights,
                                           particles.previous_normalised_log_weights);
    if (std::isnan(k))
      return -1.0;
    return this->desired_criterion - k;
  }
  if (arma::all(particles.unnormalised_log_weights == -arma::datum::inf))
    return -1.0;
  return khat_score(particles.unnormalised_log_weights, this->desired_criterion);
}

double KhatSMCCriterion::operator()(const Ensemble &particles) const
{
  if (arma::all(particles.unnormalised_log_weights == -arma::datum::inf))
    return -1.0;
  return khat_score(particles.unnormalised_log_weights, this->desired_criterion);
}

void KhatSMCCriterion::find_desired_criterion(SMCOutput* current_state)
{
}

void KhatSMCCriterion::subsample_find_desired_criterion(SMCOutput* current_state)
{
}

void KhatSMCCriterion::find_desired_criterion(EnsembleKalmanOutput* current_state)
{
}

bool KhatSMCCriterion::always_positive() const
{
  return false;
}
}
