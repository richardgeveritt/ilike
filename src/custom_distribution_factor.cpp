#include <iterator>
#include "hooks.h"
#include "custom_distribution_factor.h"

namespace ilike
{
CustomDistributionFactor::CustomDistributionFactor()
:DistributionFactor()
{
  this->distribution = NULL;
  this->distribution_gradient = NULL;
}

CustomDistributionFactor::CustomDistributionFactor(EvaluateLogDistributionPtr distribution_in)
:DistributionFactor()
{
  this->distribution = distribution_in;
  this->distribution_gradient = NULL;
}

CustomDistributionFactor::CustomDistributionFactor(EvaluateLogDistributionPtr distribution_in,
                                                   EvaluateGradientLogDistributionPtr distribution_gradient_in)
:DistributionFactor()
{
  this->distribution = distribution_in;
  this->distribution_gradient = distribution_gradient_in;
}

CustomDistributionFactor::~CustomDistributionFactor()
{
}

CustomDistributionFactor::CustomDistributionFactor(const CustomDistributionFactor &another)
:DistributionFactor(another)
{
  this->make_copy(another);
}

void CustomDistributionFactor::operator=(const CustomDistributionFactor &another)
{
  if(this == &another)
    return;
  
  DistributionFactor::operator=(another);
  this->make_copy(another);
}

Factor* CustomDistributionFactor::duplicate() const
{
  return( new CustomDistributionFactor(*this));
}

DistributionFactor* CustomDistributionFactor::distribution_factor_duplicate() const
{
  return( new CustomDistributionFactor(*this));
}

void CustomDistributionFactor::make_copy(const CustomDistributionFactor &another)
{
  this->distribution = another.distribution;
  this->distribution_gradient = another.distribution_gradient;
  this->distribution_second_gradient = another.distribution_second_gradient;
  this->directional_second_gradient = another.directional_second_gradient;
  this->third_gradient = another.third_gradient;
}

arma::mat CustomDistributionFactor::evaluate_second_gradient(const std::string &variable1,
                                                             const std::string &variable2,
                                                             const Parameters &input) const
{
  if (this->distribution_second_gradient == NULL)
    return Factor::evaluate_second_gradient(variable1, variable2, input);
  return this->distribution_second_gradient(variable1, variable2, input);
}

double CustomDistributionFactor::distribution_evaluate(const Parameters &input) const
{
  return this->distribution(input);
}

arma::mat CustomDistributionFactor::distribution_evaluate_gradient(const std::string &variable,
                                                                   const Parameters &input) const
{
  if (this->distribution_gradient!=NULL)
  {
    return this->distribution_gradient(variable,input);
  }
  else
  {
    ilike::stop("CustomDistributionFactor::distribution_evaluate_gradient - gradient not set.");
  }
}
}
