//
//  packing_instructions.cpp
//  ilike_cpp
//
//  Created by Richard Everitt on 21/02/2023.
//
#include "packing_instructions.h"

namespace ilike
{
PackingInstructions::PackingInstructions()
{
  
}

PackingInstructions::~PackingInstructions()
{
  
}

PackingInstructions::PackingInstructions(const PackingInstructions &another)
{
  this->make_copy(another);
}

PackingInstructions& PackingInstructions::operator=(const PackingInstructions &another)
{
  if(this == &another)
    return *this;
  
  this->make_copy(another);
  return *this;
}

void PackingInstructions::make_copy(const PackingInstructions &another)
{
  this->states_names = another.states_names;
  this->states_start_and_end = another.states_start_and_end;
  this->states_shapes = another.states_shapes;
}

arma::mat PackingInstructions::state(size_t j, const arma::colvec &packed) const
{
  arma::mat value = packed.subvec(this->states_start_and_end[j].first, this->states_start_and_end[j].second);
  if (this->states_shapes[j].second != 1)
    value.reshape(this->states_shapes[j].first, this->states_shapes[j].second);
  return value;
}

void PackingInstructions::set_info(const Parameters &parameters,
                                   const std::vector<std::string> &variables)
{
  this->states_names = variables;
  this->states_start_and_end.clear();
  this->states_start_and_end.reserve(variables.size());
  this->states_shapes.clear();
  this->states_shapes.reserve(variables.size());
  size_t counter = 0;
  for (size_t i=0; i<variables.size(); ++i)
  {
    const arma::mat &value = parameters[variables[i]];
    arma::colvec current = arma::vectorise(value);
    this->states_shapes.push_back(std::make_pair(size_t(value.n_rows), size_t(value.n_cols)));
    this->states_start_and_end.push_back(std::make_pair(counter, counter+current.n_elem-1));
    counter = counter + current.n_elem;
  }
}

}
