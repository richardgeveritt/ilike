#include "bridge_likelihood_estimator.h"
#include "hooks.h"
#include "bridge_likelihood_estimator_output.h"

namespace ilike
{

BridgeLikelihoodEstimator::BridgeLikelihoodEstimator()
  :LikelihoodEstimator()
{
}

BridgeLikelihoodEstimator::BridgeLikelihoodEstimator(RandomNumberGenerator* rng_in, size_t* seed_in, Data* data_in,
                                                     LikelihoodEstimator* estimator_in, const std::string &path_variable_in)
  :LikelihoodEstimator(rng_in, seed_in, data_in, Parameters(), false)
{
  if ((estimator_in != NULL) && estimator_in->is_estimate())
    ilike::stop("annealed(…, bridge = geometric): a factor reading the moved parameters is an estimate, which the geometric bridge "
               "would evaluate at two parameter values with different random numbers; use bridge = parameter.");
  this->estimator.reset(estimator_in);
  this->path_variable = path_variable_in;
}

BridgeLikelihoodEstimator::~BridgeLikelihoodEstimator()
{
}

BridgeLikelihoodEstimator::BridgeLikelihoodEstimator(const BridgeLikelihoodEstimator &another)
  :LikelihoodEstimator(another)
{
  this->make_copy(another);
}

void BridgeLikelihoodEstimator::operator=(const BridgeLikelihoodEstimator &another)
{
  if (this == &another)
    return;
  LikelihoodEstimator::operator=(another);
  this->make_copy(another);
}

LikelihoodEstimator* BridgeLikelihoodEstimator::duplicate() const
{
  return new BridgeLikelihoodEstimator(*this);
}

void BridgeLikelihoodEstimator::make_copy(const BridgeLikelihoodEstimator &another)
{
  this->estimator.reset((another.estimator != NULL) ? another.estimator->duplicate() : NULL);
  this->path_variable = another.path_variable;
}

LikelihoodEstimatorOutput* BridgeLikelihoodEstimator::initialise()
{
  return new BridgeLikelihoodEstimatorOutput(this, this->estimator->initialise(), this->estimator->initialise());
}

LikelihoodEstimatorOutput* BridgeLikelihoodEstimator::initialise(const Parameters &parameters)
{
  return new BridgeLikelihoodEstimatorOutput(this, this->estimator->initialise(parameters),
                                             this->estimator->initialise(BridgeLikelihoodEstimator::at_end(parameters)));
}

void BridgeLikelihoodEstimator::setup()
{
  this->estimator->setup();
}

void BridgeLikelihoodEstimator::setup(const Parameters &parameters)
{
  this->estimator->setup(parameters);
}

void BridgeLikelihoodEstimator::redirect_random_numbers(RandomNumberGenerator* rng_in, size_t* seed_in)
{
  LikelihoodEstimator::redirect_random_numbers(rng_in, seed_in);
  if (this->estimator != NULL)
    this->estimator->redirect_random_numbers(rng_in, seed_in);
}

void BridgeLikelihoodEstimator::specific_change_data(Data* new_data)
{
  this->estimator->change_data_with_raw_pointer(new_data);
}

const std::string& BridgeLikelihoodEstimator::end_suffix()
{
  static const std::string suffix = "_ilike_bridge_end";
  return suffix;
}

double BridgeLikelihoodEstimator::path_value(const Parameters &parameters) const
{
  const arma::mat* s = parameters.find_vector(this->path_variable);
  if ((s == NULL) || (s->n_elem == 0))
    return 0.0; // (outside a path run: the factor itself)
  return (*s)(0);
}

Parameters BridgeLikelihoodEstimator::at_end(const Parameters &parameters)
{
  // every value shared, not copied (fixed here: the factors only read them),
  // so that an in-place change of an element is seen at both ends; then
  // each moved parameter's end value in its place
  const std::string &suffix = end_suffix();
  Parameters ends;
  for (auto v = parameters.vector_begin(); v != parameters.vector_end(); ++v)
  {
    const std::string &name = v->first;
    if ((name.size() > suffix.size()) && (name.compare(name.size() - suffix.size(), suffix.size(), suffix) == 0))
      ends[name.substr(0, name.size() - suffix.size())] = *v->second.first;
  }
  Parameters end;
  end.merge_with_fixed(parameters, ends);
  return end;
}

}
