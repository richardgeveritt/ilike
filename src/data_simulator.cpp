#include "data_simulator.h"

namespace ilike
{

DataSimulator::DataSimulator(SimulateModelGivenDataPtr simulate_in, Data* data_in, const std::vector<std::string> &covariates_in)
:CustomIndependentProposalKernel(SimulateIndependentProposalPtr(NULL))
{
  this->simulate_given_data = simulate_in;
  this->simulator_data = data_in;
  this->covariates = covariates_in;
}

DataSimulator::~DataSimulator()
{
}

DataSimulator::DataSimulator(const DataSimulator &another)
:CustomIndependentProposalKernel(another)
{
  this->make_copy(another);
}

void DataSimulator::operator=(const DataSimulator &another)
{
  if (this == &another)
    return;
  CustomIndependentProposalKernel::operator=(another);
  this->make_copy(another);
}

Kernel* DataSimulator::duplicate() const
{
  return new DataSimulator(*this);
}

ProposalKernel* DataSimulator::proposal_kernel_duplicate() const
{
  return new DataSimulator(*this);
}

IndependentProposalKernel* DataSimulator::independent_proposal_kernel_duplicate() const
{
  return new DataSimulator(*this);
}

void DataSimulator::make_copy(const DataSimulator &another)
{
  this->simulate_given_data = another.simulate_given_data;
  this->simulator_data = another.simulator_data;
  this->covariates = another.covariates;
}

Parameters DataSimulator::independent_simulate(RandomNumberGenerator &rng,
                                               const Parameters &conditioned_on_parameters) const
{
  const Data &data = *this->simulator_data;
  Data simulation = this->simulate_given_data(rng, conditioned_on_parameters, data);
  for (const std::string &covariate : this->covariates)
    simulation[covariate] = data[covariate];
  return simulation;
}

void DataSimulator::independent_simulate_many(RandomNumberGenerator &rng,
                                              const Parameters &conditioned_on_parameters,
                                              size_t number_of_points,
                                              std::vector<Parameters> &output) const
{
  for (size_t i = 0; i < number_of_points; ++i)
    output.push_back(this->independent_simulate(rng, conditioned_on_parameters));
}

Parameters DataSimulator::subsample_independent_simulate(RandomNumberGenerator &rng,
                                                         const Parameters &conditioned_on_parameters) const
{
  return this->independent_simulate(rng, conditioned_on_parameters);
}

}
