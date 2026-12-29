#include <set>
#include "hooks.h"
#include "unique_smc_criterion.h"
#include "particles.h"
#include "utils.h"

namespace ilike
{
UniqueSMCCriterion::UniqueSMCCriterion()
:SMCCriterion()
{
}

UniqueSMCCriterion::UniqueSMCCriterion(double desired_criterion_in)
:SMCCriterion(desired_criterion_in)
{
  this->desired_criterion = desired_criterion_in;
}

UniqueSMCCriterion::~UniqueSMCCriterion()
{
}

UniqueSMCCriterion::UniqueSMCCriterion(const UniqueSMCCriterion &another)
:SMCCriterion(another)
{
  this->make_copy(another);
}

void UniqueSMCCriterion::operator=(const UniqueSMCCriterion &another)
{
  if (this == &another)
    return;
  SMCCriterion::operator=(another);
  this->make_copy(another);
}

SMCCriterion* UniqueSMCCriterion::duplicate() const
{
  return new UniqueSMCCriterion(*this);
}

void UniqueSMCCriterion::make_copy(const UniqueSMCCriterion &another)
{
  this->scheme = another.scheme;
}

size_t UniqueSMCCriterion::distinct_ancestors(const arma::colvec &log_weights, const arma::colvec &uniforms, ResamplingScheme scheme)
{
  const size_t N = log_weights.n_elem;
  if ((N == 0) || (uniforms.n_elem < N))
    return 0;
  const double top = log_sum_exp(log_weights);
  if (top == -arma::datum::inf)
    return 0;
  std::vector<size_t> ancestors;
  if (scheme == ResamplingScheme::stratified)
  {
    // (as Particles::resample: the original routine)
    ancestors = stratified_resample(log_weights - top, uniforms);
  }
  else
  {
    arma::colvec W = arma::exp(log_weights - top);
    W = W / arma::accu(W);
    ancestors = resample_ancestors(scheme, W, uniforms, N);
  }
  std::set<size_t> distinct(ancestors.begin(), ancestors.end());
  return distinct.size();
}

double UniqueSMCCriterion::operator()(const Particles &particles) const
{
  return double(distinct_ancestors(particles.unnormalised_log_weights, particles.resampling_variables, this->scheme)) -
    this->desired_criterion;
}

double UniqueSMCCriterion::operator()(const Ensemble &particles) const
{
  ilike::stop("unique(U) chooses the next target from a particle population's resampling, which an ensemble Kalman method does not have.");
  return 0.0;
}
}
