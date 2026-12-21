#include "density_estimator.h"

namespace ilike
{
DensityEstimator::DensityEstimator()
{
}

DensityEstimator::DensityEstimator(const std::vector<std::string> &variables_in)
{
  this->variables = variables_in;
}

DensityEstimator::~DensityEstimator()
{
  
}

DensityEstimator::DensityEstimator(const DensityEstimator &another)
{
  this->make_copy(another);
}

void DensityEstimator::operator=(const DensityEstimator &another)
{
  if(this == &another)
    return;
  
  this->make_copy(another);
}

void DensityEstimator::make_copy(const DensityEstimator &another)
{
  this->variables = another.variables;
  this->generator_jacobian = another.generator_jacobian; // (GB3, GB-19 S2)
  this->summary_jacobian = another.summary_jacobian;
  this->generator_simulate = another.generator_simulate;
  this->given_data = another.given_data; // (GB-19 S3)
  this->generator_vjp = another.generator_vjp; // (GB-21)
}

std::vector<std::string> DensityEstimator::get_variables() const
{
  return this->variables;
}

}
