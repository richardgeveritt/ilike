#include <iterator>
#include "hooks.h"
#include "custom_likelihood_factor.h"

namespace ilike
{
CustomLikelihoodFactor::CustomLikelihoodFactor()
  :LikelihoodFactor()
{
  this->likelihood = NULL;
  this->likelihood_gradient = NULL;
}

CustomLikelihoodFactor::CustomLikelihoodFactor(EvaluateLogLikelihoodPtr likelihood_in,
                                               Data* data_in)
:LikelihoodFactor(data_in)
{
  this->likelihood = likelihood_in;
  this->likelihood_gradient = NULL;
}

CustomLikelihoodFactor::CustomLikelihoodFactor(EvaluateLogLikelihoodPtr likelihood_in,
                                               EvaluateGradientLogLikelihoodPtr likelihood_gradient_in,
                                               Data* data_in)
:LikelihoodFactor(data_in)
{
  this->likelihood = likelihood_in;
  this->likelihood_gradient = likelihood_gradient_in;
}

CustomLikelihoodFactor::~CustomLikelihoodFactor()
{
}

CustomLikelihoodFactor::CustomLikelihoodFactor(const CustomLikelihoodFactor &another)
  :LikelihoodFactor(another)
{
  this->make_copy(another);
}

void CustomLikelihoodFactor::operator=(const CustomLikelihoodFactor &another)
{
  if(this == &another)
    return;

  LikelihoodFactor::operator=(another);
  this->make_copy(another);
}

Factor* CustomLikelihoodFactor::duplicate() const
{
  return( new CustomLikelihoodFactor(*this));
}

LikelihoodFactor* CustomLikelihoodFactor::likelihood_factor_duplicate() const
{
  return( new CustomLikelihoodFactor(*this));
}

void CustomLikelihoodFactor::make_copy(const CustomLikelihoodFactor &another)
{
  this->likelihood = another.likelihood;
  this->likelihood_gradient = another.likelihood_gradient;
  this->maximum = another.maximum;
  this->likelihood_second_gradient = another.likelihood_second_gradient;
  this->directional_second_gradient = another.directional_second_gradient;
  this->third_gradient = another.third_gradient;
  this->scale = another.scale;
}

arma::mat CustomLikelihoodFactor::evaluate_second_gradient(const std::string &variable1,
                                                           const std::string &variable2,
                                                           const Parameters &input) const
{
  if (this->likelihood_second_gradient == NULL)
    return Factor::evaluate_second_gradient(variable1, variable2, input);
  if (this->scale == 1.0)
    return this->likelihood_second_gradient(variable1, variable2, input, *this->data);
  return this->scale*this->likelihood_second_gradient(variable1, variable2, input, *this->data);
}

double CustomLikelihoodFactor::likelihood_evaluate(const Parameters &input) const
{
  if (this->scale == 1.0)
    return this->likelihood(input,*this->data);
  return this->scale*this->likelihood(input,*this->data);
}

arma::mat CustomLikelihoodFactor::likelihood_evaluate_gradient(const std::string &variable,
                                                               const Parameters &input) const
{
  if (this->likelihood_gradient!=NULL)
  {
    if (this->scale == 1.0)
      return this->likelihood_gradient(variable,input,*this->data);
    return this->scale*this->likelihood_gradient(variable,input,*this->data);
  }
  else
  {
    ilike::stop("CustomLikelihoodFactor::likelihood_evaluate_gradient - gradient not set.");
  }
}

void CustomLikelihoodFactor::specific_set_data()
{
  
}
}
