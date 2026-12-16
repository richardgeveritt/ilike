#include "index.h"
#include "hmm_factors.h"
#include "series_data.h"
#include "proposal_kernel.h"
#include "hmm_factor_variables.h"
#include "likelihood_estimator.h"
#include "likelihood_estimator_output.h"

namespace ilike
{
HMMFactors::HMMFactors()
:Factors()
{
  this->likelihood_estimators.resize(0);
  this->likelihood_estimator_temp_data.resize(0);
}

HMMFactors::HMMFactors(ProposalKernel* transition_kernel_in,
                       const std::vector<LikelihoodEstimator*> &likelihood_estimators_in)
:Factors()
{
  this->transition_kernel.reset(transition_kernel_in);
  // takes ownership of the estimators
  this->likelihood_estimators.reserve(likelihood_estimators_in.size());
  for (auto i=likelihood_estimators_in.begin(); i!=likelihood_estimators_in.end(); ++i)
    this->likelihood_estimators.emplace_back(*i);
  this->likelihood_estimator_temp_data.resize(0);
}

HMMFactors::~HMMFactors()
{
  this->transition_kernel.reset();
  
}

//Copy constructor for the HMMFactors class.
HMMFactors::HMMFactors(const HMMFactors &another)
:Factors(another)
{
  this->make_copy(another);
}

void HMMFactors::operator=(const HMMFactors &another)
{
  if(this == &another){ //if a==a
    return;
  }
  
  this->transition_kernel.reset();
  this->likelihood_estimators.clear();

  Factors::operator=(another);
  this->make_copy(another);
}

Factors* HMMFactors::duplicate() const
{
  return( new HMMFactors(*this));
}

void HMMFactors::make_copy(const HMMFactors &another)
{
  if (another.transition_kernel!=NULL)
    this->transition_kernel.reset(another.transition_kernel->proposal_kernel_duplicate());
  else
    this->transition_kernel.reset();
  
  this->smcfixed_flag = another.smcfixed_flag;
  this->series = another.series;
  this->series_given = another.series_given;
  this->whole = another.whole;
  this->transforms.clear();
  for (const auto &t : another.transforms)
    this->transforms.emplace_back(t->duplicate());
  this->lagged_factors = another.lagged_factors;
  this->lagged_states = another.lagged_states;
  this->lagged_prefix = another.lagged_prefix;

  this->likelihood_estimators.resize(0);
  this->likelihood_estimators.reserve(another.likelihood_estimators.size());
  for (auto i=another.likelihood_estimators.begin();
       i!=another.likelihood_estimators.end();
       ++i)
  {
    if (*i!=NULL)
      this->likelihood_estimators.emplace_back((*i)->duplicate());
    else
      this->likelihood_estimators.emplace_back(nullptr);
  }
  
  this->likelihood_estimator_temp_data = another.likelihood_estimator_temp_data;
}

void HMMFactors::set_data(const Index* index, size_t last_index)
{
  if (this->likelihood_estimators.size()==0)
    return;
  
  arma::uvec indices = index->get_uvec();
  
  // assumption that all llhd_estimators point to the same data
  Data* all_data = this->likelihood_estimators[0]->get_data();
  
  if (this->likelihood_estimator_temp_data.size()==0)
  {
    this->likelihood_estimator_temp_data.push_back(std::make_shared<Data>(this->rows_at(*all_data, indices, last_index)));
  }
  else
  {
    this->likelihood_estimator_temp_data[0] = std::make_shared<Data>(this->rows_at(*all_data, indices, last_index));
  }
  // (WH6) the transforms advanced to this time
  if (!this->transforms.empty() && (indices.n_elem > 0))
    for (auto &t : this->transforms)
      (*this->likelihood_estimator_temp_data[0])[t->get_name()] = t->at(indices(indices.n_elem - 1), *all_data);
  
  for (auto i=this->likelihood_estimators.begin();
       i!=this->likelihood_estimators.end();
       ++i)
  {
    (*i)->change_data(this->likelihood_estimator_temp_data[0]);
  }
}

Data HMMFactors::data_at(size_t index, size_t last_index) const
{
  if (this->likelihood_estimators.size()==0)
    return Data();
  arma::uvec indices(1);
  indices(0) = index;
  const Data &all_data = *this->likelihood_estimators[0]->get_data();
  Data output = this->rows_at(all_data, indices, last_index);
  // (WH6) a look-ahead advances copies of the transforms, leaving the
  // filter's own at the current time
  for (const auto &t : this->transforms)
  {
    std::unique_ptr<DataTransform> copy(t->duplicate());
    output[t->get_name()] = copy->at(index, all_data);
  }
  return output;
}

// the data a measurement sees at these times: the rows of the series, and
// the data named whole (WH stage 2) as they are
Data HMMFactors::rows_at(const Data &all_data, const arma::uvec &indices, size_t last_index) const
{
  Data output = rows_of_series(all_data, indices, last_index, this->series_given ? &this->series : NULL);
  if (!this->whole.empty())
    for (auto i = all_data.vector_begin(); i != all_data.vector_end(); ++i)
      if (this->whole.count(i->first))
        output[i->first] = *i->second.first;
  return output;
}

FactorVariables* HMMFactors::simulate_factor_variables(const Parameters &simulated_parameters) const
{
  std::vector<LikelihoodEstimatorOutput*> outputs;
  outputs.reserve(this->likelihood_estimators.size());
  
  for (auto i = this->likelihood_estimators.begin();
       i != this->likelihood_estimators.end();
       ++i)
  {
    outputs.push_back((*i)->initialise(simulated_parameters));
    outputs.back()->simulate(simulated_parameters);
    outputs.back()->write_to_file_flag = false;
  }

  return new HMMFactorVariables(this,
                                std::move(outputs));
}

FactorVariables* HMMFactors::subsample_simulate_factor_variables(const Parameters &simulated_parameters) const
{
  std::vector<LikelihoodEstimatorOutput*> outputs;
  outputs.reserve(this->likelihood_estimators.size());
  
  for (auto i = this->likelihood_estimators.begin();
       i != this->likelihood_estimators.end();
       ++i)
  {
    outputs.push_back((*i)->initialise(simulated_parameters));
    outputs.back()->subsample_simulate(simulated_parameters);
    outputs.back()->write_to_file_flag = false;
  }

  return new HMMFactorVariables(this,
                                std::move(outputs));
}

void HMMFactors::setup()
{
  for (auto i=this->likelihood_estimators.begin();
       i!=this->likelihood_estimators.end();
       ++i)
  {
    (*i)->setup();
  }
}

void HMMFactors::setup(const Parameters &conditioned_on_parameters)
{
  for (auto i=this->likelihood_estimators.begin();
       i!=this->likelihood_estimators.end();
       ++i)
  {
    (*i)->setup(conditioned_on_parameters);
  }
}

void HMMFactors::specific_change_data(Data* new_data)
{
  for (auto i=this->likelihood_estimators.begin();
       i!=this->likelihood_estimators.end();
       ++i)
  {
    (*i)->change_data_with_raw_pointer(new_data);
  }
}

Data* HMMFactors::get_current_data()
{
  for (auto i=this->likelihood_estimators.begin();
       i!=this->likelihood_estimators.end();
       ++i)
  {
    return (*i)->get_current_data();
  }
  
  return NULL;
}

bool HMMFactors::supports_parallel_chunks() const
{
  for (auto i=this->likelihood_estimators.begin(); i!=this->likelihood_estimators.end(); ++i)
  {
    if ((*i==NULL) || !(*i)->supports_parallel_chunks())
      return false;
  }
  return true;
}

bool HMMFactors::supports_parallel_copies() const
{
  for (auto i=this->likelihood_estimators.begin(); i!=this->likelihood_estimators.end(); ++i)
  {
    if ((*i==NULL) || !(*i)->supports_parallel_copies())
      return false;
  }
  return true;
}

void HMMFactors::redirect_random_numbers(RandomNumberGenerator* rng_in,
                                         size_t* seed_in)
{
  for (auto i=this->likelihood_estimators.begin(); i!=this->likelihood_estimators.end(); ++i)
  {
    if (*i!=NULL)
      (*i)->redirect_random_numbers(rng_in, seed_in);
  }
}


double HMMFactors::log_maximum(const Index* index, const Parameters &parameters) const
{
  double output = 0.0;
  for (auto i = index->begin(); i != index->end(); ++i)
  {
    if ((*i >= this->likelihood_estimators.size()) || (this->likelihood_estimators[*i] == NULL))
      return arma::datum::inf;
    output = output + this->likelihood_estimators[*i]->log_maximum(parameters);
  }
  return output;
}

// (dev/plan.md 3.21 (c5))
void HMMFactors::set_outputs_written(bool written)
{
  for (auto &estimator : this->likelihood_estimators)
    if (estimator != NULL)
      estimator->set_outputs_written(written);
}

// (C406) the parameters a measurement reading the previous state is
// evaluated at: the particle's, with the previous state's variables as
// ilike_previous_<v>
Parameters HMMFactors::with_previous(const Parameters &current, const Parameters &previous) const
{
  Parameters at = current;
  for (const std::string &v : this->lagged_states)
    at.overwrite_variable(this->lagged_prefix + v, previous[v]);
  return at;
}

}
