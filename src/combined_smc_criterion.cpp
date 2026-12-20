#include "combined_smc_criterion.h"
#include "smc_output.h"
#include "ensemble_kalman_output.h"

namespace ilike
{
CombinedSMCCriterion::CombinedSMCCriterion()
:SMCCriterion()
{
}

CombinedSMCCriterion::CombinedSMCCriterion(const std::vector<SMCCriterion*> &criteria_in)
:SMCCriterion(0.0)
{
  for (auto c : criteria_in)
    this->criteria.push_back(std::unique_ptr<SMCCriterion>(c));
}

CombinedSMCCriterion::~CombinedSMCCriterion()
{
}

CombinedSMCCriterion::CombinedSMCCriterion(const CombinedSMCCriterion &another)
:SMCCriterion(another)
{
  this->make_copy(another);
}

void CombinedSMCCriterion::operator=(const CombinedSMCCriterion &another)
{
  if(this == &another)
    return;
  SMCCriterion::operator=(another);
  this->make_copy(another);
}

SMCCriterion* CombinedSMCCriterion::duplicate() const
{
  return( new CombinedSMCCriterion(*this));
}

void CombinedSMCCriterion::make_copy(const CombinedSMCCriterion &another)
{
  this->criteria.clear();
  for (const auto &c : another.criteria)
    this->criteria.push_back(std::unique_ptr<SMCCriterion>(c->duplicate()));
}

double CombinedSMCCriterion::operator()(const Particles &particles) const
{
  double smallest = arma::datum::inf;
  for (const auto &c : this->criteria)
  {
    const double score = (*c)(particles);
    if (std::isnan(score))
      return score; // (not an acceptable score, whatever the others)
    if (score < smallest)
      smallest = score;
  }
  return smallest;
}

double CombinedSMCCriterion::operator()(const Ensemble &particles) const
{
  double smallest = arma::datum::inf;
  for (const auto &c : this->criteria)
  {
    const double score = (*c)(particles);
    if (std::isnan(score))
      return score; // (not an acceptable score, whatever the others)
    if (score < smallest)
      smallest = score;
  }
  return smallest;
}

void CombinedSMCCriterion::find_desired_criterion(SMCOutput* current_state)
{
  for (auto &c : this->criteria)
    c->find_desired_criterion(current_state);
}

void CombinedSMCCriterion::subsample_find_desired_criterion(SMCOutput* current_state)
{
  for (auto &c : this->criteria)
    c->subsample_find_desired_criterion(current_state);
}

void CombinedSMCCriterion::find_desired_criterion(EnsembleKalmanOutput* current_state)
{
  for (auto &c : this->criteria)
    c->find_desired_criterion(current_state);
}

bool CombinedSMCCriterion::always_positive() const
{
  for (const auto &c : this->criteria)
    if (!c->always_positive())
      return false;
  return true;
}

void CombinedSMCCriterion::scale_desired_criterion(double factor)
{
  for (auto &c : this->criteria)
    c->scale_desired_criterion(factor);
}

void CombinedSMCCriterion::set_resampling_scheme(ResamplingScheme scheme_in)
{
  for (auto &c : this->criteria)
    c->set_resampling_scheme(scheme_in);
}
}
