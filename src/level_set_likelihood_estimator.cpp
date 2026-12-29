#include "level_set_likelihood_estimator.h"
#include "hooks.h"

namespace ilike
{

LevelSetLikelihoodEstimator::LevelSetLikelihoodEstimator()
:LikelihoodEstimator()
{
}

LevelSetLikelihoodEstimator::LevelSetLikelihoodEstimator(RandomNumberGenerator* rng_in, size_t* seed_in, Data* data_in,
                                                         const std::vector<LikelihoodEstimator*> &estimators_in,
                                                         const std::string &level_variable_in)
:LikelihoodEstimator(rng_in, seed_in, data_in, Parameters(), false), level_variable(level_variable_in)
{
  for (LikelihoodEstimator* e : estimators_in)
    this->estimators.push_back(std::unique_ptr<LikelihoodEstimator>(e));
}

LevelSetLikelihoodEstimator::~LevelSetLikelihoodEstimator()
{
}

LevelSetLikelihoodEstimator::LevelSetLikelihoodEstimator(const LevelSetLikelihoodEstimator &another)
:LikelihoodEstimator(another)
{
  this->make_copy(another);
}

void LevelSetLikelihoodEstimator::operator=(const LevelSetLikelihoodEstimator &another)
{
  if (this == &another)
    return;
  LikelihoodEstimator::operator=(another);
  this->make_copy(another);
}

void LevelSetLikelihoodEstimator::make_copy(const LevelSetLikelihoodEstimator &another)
{
  this->estimators.clear();
  for (const auto &e : another.estimators)
    this->estimators.push_back(std::unique_ptr<LikelihoodEstimator>(e->duplicate()));
  this->level_variable = another.level_variable;
}

LikelihoodEstimator* LevelSetLikelihoodEstimator::duplicate() const
{
  return new LevelSetLikelihoodEstimator(*this);
}

LikelihoodEstimatorOutput* LevelSetLikelihoodEstimator::initialise()
{
  LevelSetLikelihoodEstimatorOutput* output = new LevelSetLikelihoodEstimatorOutput(this);
  for (auto &e : this->estimators)
    output->outputs.push_back(std::unique_ptr<LikelihoodEstimatorOutput>(e->initialise()));
  return output;
}

LikelihoodEstimatorOutput* LevelSetLikelihoodEstimator::initialise(const Parameters &parameters)
{
  LevelSetLikelihoodEstimatorOutput* output = new LevelSetLikelihoodEstimatorOutput(this);
  for (auto &e : this->estimators)
    output->outputs.push_back(std::unique_ptr<LikelihoodEstimatorOutput>(e->initialise(parameters)));
  return output;
}

void LevelSetLikelihoodEstimator::setup()
{
  for (auto &e : this->estimators)
    e->setup();
}

void LevelSetLikelihoodEstimator::setup(const Parameters &parameters)
{
  for (auto &e : this->estimators)
    e->setup(parameters);
}

void LevelSetLikelihoodEstimator::specific_change_data(Data* new_data)
{
  for (auto &e : this->estimators)
    e->change_data_with_raw_pointer(new_data);
}

// --- the output ----------------------------------------------------------------

LevelSetLikelihoodEstimatorOutput::LevelSetLikelihoodEstimatorOutput()
:LikelihoodEstimatorOutput()
{
}

LevelSetLikelihoodEstimatorOutput::LevelSetLikelihoodEstimatorOutput(LevelSetLikelihoodEstimator* estimator_in)
:LikelihoodEstimatorOutput(), estimator(estimator_in)
{
}

LevelSetLikelihoodEstimatorOutput::~LevelSetLikelihoodEstimatorOutput()
{
}

LevelSetLikelihoodEstimatorOutput::LevelSetLikelihoodEstimatorOutput(const LevelSetLikelihoodEstimatorOutput &another)
:LikelihoodEstimatorOutput(another)
{
  this->make_copy(another);
}

void LevelSetLikelihoodEstimatorOutput::operator=(const LevelSetLikelihoodEstimatorOutput &another)
{
  if (this == &another)
    return;
  LikelihoodEstimatorOutput::operator=(another);
  this->make_copy(another);
}

void LevelSetLikelihoodEstimatorOutput::make_copy(const LevelSetLikelihoodEstimatorOutput &another)
{
  this->estimator = another.estimator;
  this->outputs.clear();
  for (const auto &o : another.outputs)
    this->outputs.push_back(std::unique_ptr<LikelihoodEstimatorOutput>(o->duplicate()));
  this->objective_value = another.objective_value;
}

LikelihoodEstimatorOutput* LevelSetLikelihoodEstimatorOutput::duplicate() const
{
  return new LevelSetLikelihoodEstimatorOutput(*this);
}

void LevelSetLikelihoodEstimatorOutput::simulate()
{
  for (auto &o : this->outputs)
    o->simulate();
}

void LevelSetLikelihoodEstimatorOutput::simulate(const Parameters &parameters)
{
  for (auto &o : this->outputs)
    o->simulate(parameters);
}

// l: the objective's factors at the point (once per point)
void LevelSetLikelihoodEstimatorOutput::evaluate_smcfixed_part(const Parameters &parameters)
{
  double total = 0.0;
  for (auto &o : this->outputs)
    total += o->evaluate(parameters);
  this->objective_value = std::isnan(total) ? -arma::datum::inf : total;
}

// the indicator at the current level (gamma = -inf, or absent: 1)
void LevelSetLikelihoodEstimatorOutput::evaluate_smcadaptive_part_given_smcfixed(const Parameters &parameters)
{
  const arma::mat* level = parameters.find_vector(this->estimator->level_variable);
  const double gamma = (level != NULL) ? (*level)(0) : -arma::datum::inf;
  this->log_likelihood = (this->objective_value >= gamma) ? 0.0 : -arma::datum::inf;
}

void LevelSetLikelihoodEstimatorOutput::subsample_simulate(const Parameters &parameters)
{
  ilike::stop("level_set: subsampling is not available.");
}

void LevelSetLikelihoodEstimatorOutput::subsample_evaluate_smcfixed_part(const Parameters &parameters)
{
  ilike::stop("level_set: subsampling is not available.");
}

void LevelSetLikelihoodEstimatorOutput::subsample_evaluate_smcadaptive_part_given_smcfixed(const Parameters &parameters)
{
  ilike::stop("level_set: subsampling is not available.");
}

LikelihoodEstimator* LevelSetLikelihoodEstimatorOutput::get_likelihood_estimator() const
{
  return this->estimator;
}

arma::mat LevelSetLikelihoodEstimatorOutput::get_gradient_of_log(const std::string &variable, const Parameters &x)
{
  ilike::stop("sequence = level_set(…): the level-set target (an indicator) has no gradient; use moves without gradients "
             "(random walks, independence proposals) in a level-set SMC.");
}

arma::mat LevelSetLikelihoodEstimatorOutput::subsample_get_gradient_of_log(const std::string &variable, const Parameters &x)
{
  return this->get_gradient_of_log(variable, x);
}

void LevelSetLikelihoodEstimatorOutput::forget_you_were_already_written_to_file()
{
  for (auto &o : this->outputs)
    o->forget_you_were_already_written_to_file();
}

void LevelSetLikelihoodEstimatorOutput::close_ofstreams()
{
  for (auto &o : this->outputs)
    o->close_ofstreams();
}

void LevelSetLikelihoodEstimatorOutput::write_to_file(const std::string &directory_name, const std::string &index)
{
}

}
