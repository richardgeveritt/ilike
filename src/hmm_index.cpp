#include <iterator>
#include "hmm_index.h"

namespace ilike
{
HMMIndex::HMMIndex()
:Index()
{
}

HMMIndex::HMMIndex(const std::vector<size_t> &likelihood_indices_time_zero_in,
                   //bool evaluate_prior_in,
                   const std::vector<size_t> &likelihood_indices_time_not_zero_in,
                   bool evaluate_transition_model_in,
                   size_t first_time_index_in)
:Index()
{
  this->likelihood_indices_time_zero = likelihood_indices_time_zero_in;
  this->likelihood_indices_time_not_zero = likelihood_indices_time_not_zero_in;
  
  this->evaluate_transition_model = evaluate_transition_model_in;
  this->first_time_index = first_time_index_in;
}

HMMIndex::~HMMIndex()
{
}

HMMIndex::HMMIndex(const HMMIndex &another)
:Index(another)
{
  this->make_copy(another);
}

void HMMIndex::operator=(const HMMIndex &another)
{
  if(this == &another)
    return;
  
  Index::operator=(another);
  this->make_copy(another);
}

Index* HMMIndex::duplicate() const
{
  return( new HMMIndex(*this));
}

HMMIndex* HMMIndex::hmm_index_duplicate() const
{
  return( new HMMIndex(*this));
}

void HMMIndex::make_copy(const HMMIndex &another)
{
  this->time_index = another.time_index;
  this->first_time_index = another.first_time_index;
  this->likelihood_indices_time_zero = another.likelihood_indices_time_zero;
  this->likelihood_indices_time_not_zero = another.likelihood_indices_time_not_zero;
  this->evaluate_transition_model = another.evaluate_transition_model;
  this->observed = another.observed;
}

void HMMIndex::set_time_index(size_t time_index_in)
{
  this->time_index = time_index_in;
  this->observed = true;
}

const std::vector<size_t> &HMMIndex::current() const
{
  // (a bridge step first: those after the first time keep its index)
  static const std::vector<size_t> none;
  if (!this->observed)
    return none;
  if (this->time_index==this->first_time_index)
    return this->likelihood_indices_time_zero;
  return this->likelihood_indices_time_not_zero;
}

std::vector<size_t>::const_iterator HMMIndex::begin() const
{
  return this->current().begin();
}

std::vector<size_t>::const_iterator HMMIndex::end() const
{
  return this->current().end();
}

size_t HMMIndex::size() const
{
  return this->current().size();
}

arma::uvec HMMIndex::get_uvec() const
{
  const std::vector<size_t> &indices = this->current();
  arma::uvec result(indices.size());
  for (size_t i = 0; i < indices.size(); ++i)
    result[i] = indices[i];
  return result;
}

bool HMMIndex::get_transition_model() const
{
  if (!this->observed) // (SD2) a bridge step: a move, so the transition counts
    return this->evaluate_transition_model;
  if (this->time_index==this->first_time_index)
    return false;
  else
    return this->evaluate_transition_model;
}

}
