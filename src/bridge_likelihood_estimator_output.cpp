#include "bridge_likelihood_estimator_output.h"
#include "hooks.h"
#include "bridge_likelihood_estimator.h"

namespace ilike
{

BridgeLikelihoodEstimatorOutput::BridgeLikelihoodEstimatorOutput()
  :LikelihoodEstimatorOutput()
{
}

BridgeLikelihoodEstimatorOutput::BridgeLikelihoodEstimatorOutput(BridgeLikelihoodEstimator* estimator_in, LikelihoodEstimatorOutput* start_in,
                                                                 LikelihoodEstimatorOutput* end_in)
  :LikelihoodEstimatorOutput()
{
  this->estimator = estimator_in;
  this->start.reset(start_in);
  this->end.reset(end_in);
}

BridgeLikelihoodEstimatorOutput::~BridgeLikelihoodEstimatorOutput()
{
}

BridgeLikelihoodEstimatorOutput::BridgeLikelihoodEstimatorOutput(const BridgeLikelihoodEstimatorOutput &another)
  :LikelihoodEstimatorOutput(another)
{
  this->make_copy(another);
}

void BridgeLikelihoodEstimatorOutput::operator=(const BridgeLikelihoodEstimatorOutput &another)
{
  if (this == &another)
    return;
  LikelihoodEstimatorOutput::operator=(another);
  this->make_copy(another);
}

LikelihoodEstimatorOutput* BridgeLikelihoodEstimatorOutput::duplicate() const
{
  return new BridgeLikelihoodEstimatorOutput(*this);
}

void BridgeLikelihoodEstimatorOutput::make_copy(const BridgeLikelihoodEstimatorOutput &another)
{
  this->estimator = another.estimator;
  this->start.reset((another.start != NULL) ? another.start->duplicate() : NULL);
  this->end.reset((another.end != NULL) ? another.end->duplicate() : NULL);
  this->undo_log_likelihood = another.undo_log_likelihood;
  this->end_changed = another.end_changed;
}

void BridgeLikelihoodEstimatorOutput::simulate()
{
  this->start->simulate();
  this->end->simulate();
}

void BridgeLikelihoodEstimatorOutput::simulate(const Parameters &parameters)
{
  this->start->simulate(parameters);
  this->end->simulate(BridgeLikelihoodEstimator::at_end(parameters));
}

// (1 - s) a + s b: a zero weight gives zero (a factor of zero density at an
// end it has no weight on does not make the bridge zero)
void BridgeLikelihoodEstimatorOutput::combine(const Parameters &parameters)
{
  const double s = this->estimator->path_value(parameters);
  this->log_likelihood = ((s != 1.0) ? (1.0 - s)*this->start->log_likelihood : 0.0) +
                         ((s != 0.0) ? s*this->end->log_likelihood : 0.0);
  this->sign = 1.0;
}

void BridgeLikelihoodEstimatorOutput::evaluate_smcfixed_part(const Parameters &parameters)
{
  this->start->evaluate_smcfixed_part(parameters);
  this->end->evaluate_smcfixed_part(BridgeLikelihoodEstimator::at_end(parameters));
}

void BridgeLikelihoodEstimatorOutput::evaluate_smcadaptive_part_given_smcfixed(const Parameters &parameters)
{
  this->start->evaluate_smcadaptive_part_given_smcfixed(parameters);
  this->end->evaluate_smcadaptive_part_given_smcfixed(BridgeLikelihoodEstimator::at_end(parameters));
  this->combine(parameters);
}

void BridgeLikelihoodEstimatorOutput::subsample_simulate(const Parameters &parameters)
{
  ilike::stop("annealed(…, bridge = geometric): subsampling is not available on the bridge.");
}

void BridgeLikelihoodEstimatorOutput::subsample_evaluate_smcfixed_part(const Parameters &parameters)
{
  ilike::stop("annealed(…, bridge = geometric): subsampling is not available on the bridge.");
}

void BridgeLikelihoodEstimatorOutput::subsample_evaluate_smcadaptive_part_given_smcfixed(const Parameters &parameters)
{
  ilike::stop("annealed(…, bridge = geometric): subsampling is not available on the bridge.");
}

LikelihoodEstimator* BridgeLikelihoodEstimatorOutput::get_likelihood_estimator() const
{
  return this->estimator;
}

arma::mat BridgeLikelihoodEstimatorOutput::get_gradient_of_log(const std::string &variable, const Parameters &x)
{
  const double s = this->estimator->path_value(x);
  arma::mat gradient;
  if (s != 1.0)
    gradient = (1.0 - s)*this->start->get_gradient_of_log(variable, x);
  if (s != 0.0)
  {
    arma::mat other = s*this->end->get_gradient_of_log(variable, BridgeLikelihoodEstimator::at_end(x));
    gradient = (gradient.n_elem == 0) ? other : arma::mat(gradient + other);
  }
  return gradient;
}

arma::mat BridgeLikelihoodEstimatorOutput::subsample_get_gradient_of_log(const std::string &variable, const Parameters &x)
{
  return this->get_gradient_of_log(variable, x);
}

// in-place element moves: both ends changed (the end's parameters share the
// moved variable's matrix with these, so it sees the same change)
bool BridgeLikelihoodEstimatorOutput::change_in_place(const Parameters &parameters, const std::string &variable, size_t row, size_t column)
{
  if (!this->start->change_in_place(parameters, variable, row, column))
    return false;
  if (!this->end->change_in_place(BridgeLikelihoodEstimator::at_end(parameters), variable, row, column))
  {
    this->start->undo_in_place();
    return false;
  }
  this->undo_log_likelihood = this->log_likelihood;
  this->combine(parameters);
  return true;
}

void BridgeLikelihoodEstimatorOutput::undo_in_place()
{
  this->start->undo_in_place();
  this->end->undo_in_place();
  this->log_likelihood = this->undo_log_likelihood;
}

void BridgeLikelihoodEstimatorOutput::commit_in_place()
{
  this->start->commit_in_place();
  this->end->commit_in_place();
}

void BridgeLikelihoodEstimatorOutput::prepare_in_place(const Parameters &parameters)
{
  this->start->prepare_in_place(parameters);
  this->end->prepare_in_place(BridgeLikelihoodEstimator::at_end(parameters));
}

void BridgeLikelihoodEstimatorOutput::forget_you_were_already_written_to_file()
{
}

void BridgeLikelihoodEstimatorOutput::close_ofstreams()
{
}

void BridgeLikelihoodEstimatorOutput::write_to_file(const std::string &directory_name, const std::string &index)
{
}

}
