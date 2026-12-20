#include "likelihood_estimator.h"
#include "likelihood_estimator_output.h"
#include "smc_worker.h"
#include "factors.h"

namespace ilike
{
LikelihoodEstimator::LikelihoodEstimator()
{
  this->factors.reset();
}

LikelihoodEstimator::LikelihoodEstimator(RandomNumberGenerator* rng_in,
                                         size_t* seed_in,
                                         Data* data_in,
                                         const Parameters &algorithm_parameters_in,
                                         bool smcfixed_flag_in)
{
  this->data = data_in;
  this->current_data = this->data;
  this->rng = rng_in;
  this->seed = seed_in;
  this->smcfixed_flag = smcfixed_flag_in;
  this->subsampler = NULL;
  this->factors.reset();
  this->algorithm_parameters = algorithm_parameters_in;
}

LikelihoodEstimator::~LikelihoodEstimator()
{
  this->factors.reset();
}

LikelihoodEstimator::LikelihoodEstimator(const LikelihoodEstimator &another)
{
  this->make_copy(another);
}

void LikelihoodEstimator::operator=(const LikelihoodEstimator &another)
{
  if(this == &another)
    return;
  
  this->factors.reset();
  
  this->make_copy(another);
}

void LikelihoodEstimator::make_copy(const LikelihoodEstimator &another)
{
  this->data = another.data;
  this->current_data = another.current_data;
  this->rng = another.rng;
  this->seed = another.seed;
  this->subsampler = another.subsampler;
  this->smcfixed_flag = another.smcfixed_flag;
  this->not_written = another.not_written;
  this->seed_partner = another.seed_partner;
  if (another.factors!=NULL)
    this->factors.reset(another.factors->duplicate());
  else
    this->factors.reset();
  this->algorithm_parameters = another.algorithm_parameters;
}

double LikelihoodEstimator::estimate(const Parameters &parameters)
{
  LikelihoodEstimatorOutput* output = this->initialise(parameters);
  output->simulate(parameters);
  output->evaluate(parameters);
  double log_llhd = output->log_likelihood;
  delete output;
  return log_llhd;
}

void LikelihoodEstimator::change_data()
{
  this->current_data = this->data;
}

void LikelihoodEstimator::change_data(std::shared_ptr<Data> new_data)
{
  this->change_data_with_raw_pointer(new_data.get());
}

void LikelihoodEstimator::change_data_with_raw_pointer(Data* new_data)
{
  this->current_data = new_data;
  this->specific_change_data(new_data);
  if (this->factors!=NULL)
    this->factors->change_data(new_data);
}

Data* LikelihoodEstimator::get_data() const
{
  return this->data;
}

Data* LikelihoodEstimator::get_current_data() const
{
  return this->current_data;
}

bool LikelihoodEstimator::get_smcfixed_flag() const
{
  return this->smcfixed_flag;
}

void LikelihoodEstimator::redirect_random_numbers(RandomNumberGenerator* rng_in,
                                                  size_t* seed_in)
{
  this->rng = rng_in;
  this->seed = seed_in;
  if (this->factors!=NULL)
    this->factors->redirect_random_numbers(rng_in, seed_in);
}

}
