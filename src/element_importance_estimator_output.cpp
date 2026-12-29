#include "element_importance_estimator_output.h"
#include "hooks.h"
#include "element_importance_estimator.h"
#include "distributions.h"

namespace ilike
{

ElementImportanceEstimatorOutput::ElementImportanceEstimatorOutput()
  :LikelihoodEstimatorOutput()
{
}

ElementImportanceEstimatorOutput::ElementImportanceEstimatorOutput(ElementImportanceEstimator* estimator_in)
  :LikelihoodEstimatorOutput()
{
  this->estimator = estimator_in;
}

ElementImportanceEstimatorOutput::~ElementImportanceEstimatorOutput()
{
}

ElementImportanceEstimatorOutput::ElementImportanceEstimatorOutput(const ElementImportanceEstimatorOutput &another)
  :LikelihoodEstimatorOutput(another)
{
  this->make_copy(another);
}

void ElementImportanceEstimatorOutput::operator=(const ElementImportanceEstimatorOutput &another)
{
  if (this == &another)
    return;
  LikelihoodEstimatorOutput::operator=(another);
  this->make_copy(another);
}

LikelihoodEstimatorOutput* ElementImportanceEstimatorOutput::duplicate() const
{
  return new ElementImportanceEstimatorOutput(*this);
}

void ElementImportanceEstimatorOutput::make_copy(const ElementImportanceEstimatorOutput &another)
{
  this->estimator = another.estimator;
  this->seeds = another.seeds;
  this->refresh_one_block = another.refresh_one_block;
  this->made = another.made;
  this->value = another.value;
  this->log_likelihood_smcfixed_part = another.log_likelihood_smcfixed_part;
}

void ElementImportanceEstimatorOutput::simulate()
{
  ilike::stop("integrate … with is(…, by = element): the estimate needs the parameters.");
}

// fresh random numbers (made at the first evaluation)
void ElementImportanceEstimatorOutput::simulate(const Parameters &parameters)
{
  this->seeds.clear();
  this->refresh_one_block = false;
  this->made = false;
}

void ElementImportanceEstimatorOutput::simulate_when_needed(const Parameters &parameters)
{
  this->simulate(parameters);
}

bool ElementImportanceEstimatorOutput::carries_over() const
{
  return this->estimator->correlated;
}

// (block pseudo-marginal) a proposed point keeps the current seeds; one
// block's is replaced when the estimate is made
void ElementImportanceEstimatorOutput::carry_over_from(const LikelihoodEstimatorOutput &previous, const Parameters &previous_parameters,
                                                       const Parameters &new_parameters, const std::vector<std::string>* changed)
{
  if (!this->carries_over())
    return;
  const ElementImportanceEstimatorOutput* source = dynamic_cast<const ElementImportanceEstimatorOutput*>(&previous);
  if ((source == NULL) || (source->seeds.size() != this->estimator->blocks))
    return;
  this->seeds = source->seeds;
  this->refresh_one_block = true;
  this->made = false;
}

double ElementImportanceEstimatorOutput::current_log_estimate(const Parameters &parameters)
{
  if (this->made)
    return this->value;
  const size_t K = this->estimator->blocks;
  RandomNumberGenerator &rng = *this->estimator->rng;
  if (this->seeds.size() != K)
  {
    this->seeds.resize(K);
    for (size_t k = 0; k < K; ++k)
      this->seeds[k] = uint64_t(rng());
  }
  else if (this->refresh_one_block)
  {
    size_t k = std::min(size_t(runif(rng) * double(K)), K - 1);
    this->seeds[k] = uint64_t(rng());
  }
  this->refresh_one_block = false;
  this->value = this->estimator->log_estimate(parameters, this->seeds);
  this->made = true;
  return this->value;
}

void ElementImportanceEstimatorOutput::evaluate_smcfixed_part(const Parameters &parameters)
{
  if (this->estimator->smcfixed_flag)
    this->log_likelihood_smcfixed_part = this->current_log_estimate(parameters);
}

void ElementImportanceEstimatorOutput::evaluate_smcadaptive_part_given_smcfixed(const Parameters &parameters)
{
  if (this->estimator->smcfixed_flag)
    this->log_likelihood = this->log_likelihood_smcfixed_part;
  else
    this->log_likelihood = this->current_log_estimate(parameters);
}

void ElementImportanceEstimatorOutput::subsample_simulate(const Parameters &parameters)
{
  ilike::stop("Subsampling is not available for integrate … with is(…, by = element).");
}

void ElementImportanceEstimatorOutput::subsample_evaluate_smcfixed_part(const Parameters &parameters)
{
  ilike::stop("Subsampling is not available for integrate … with is(…, by = element).");
}

void ElementImportanceEstimatorOutput::subsample_evaluate_smcadaptive_part_given_smcfixed(const Parameters &parameters)
{
  ilike::stop("Subsampling is not available for integrate … with is(…, by = element).");
}

LikelihoodEstimator* ElementImportanceEstimatorOutput::get_likelihood_estimator() const
{
  return this->estimator;
}

arma::mat ElementImportanceEstimatorOutput::get_gradient_of_log(const std::string &variable, const Parameters &x)
{
  ilike::stop("Gradients are not available for integrate … with is(…, by = element), so gradient-based proposals cannot be used "
             "for the parameters it depends on.");
}

arma::mat ElementImportanceEstimatorOutput::subsample_get_gradient_of_log(const std::string &variable, const Parameters &x)
{
  return this->get_gradient_of_log(variable, x);
}

void ElementImportanceEstimatorOutput::forget_you_were_already_written_to_file()
{
}

void ElementImportanceEstimatorOutput::close_ofstreams()
{
}

void ElementImportanceEstimatorOutput::write_to_file(const std::string &directory_name, const std::string &index)
{
}

}
