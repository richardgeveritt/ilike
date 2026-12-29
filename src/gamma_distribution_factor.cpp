#include <iterator>
#include "hooks.h"
#include "gamma_distribution_factor.h"
#include "distributions.h"

namespace ilike
{
GammaDistributionFactor::GammaDistributionFactor()
  :DistributionFactor()
{
}

GammaDistributionFactor::GammaDistributionFactor(const std::string &variable_in,
                                                 double shape_in,
                                                 double rate_in)
:DistributionFactor()
{
  this->variable = variable_in;
  this->shape = shape_in;
  this->rate = rate_in;
}

GammaDistributionFactor::~GammaDistributionFactor()
{
}

GammaDistributionFactor::GammaDistributionFactor(const GammaDistributionFactor &another)
  :DistributionFactor(another)
{
  this->make_copy(another);
}

void GammaDistributionFactor::operator=(const GammaDistributionFactor &another)
{
  if(this == &another)
    return;

  DistributionFactor::operator=(another);
  this->make_copy(another);
}

Factor* GammaDistributionFactor::duplicate() const
{
  return( new GammaDistributionFactor(*this));
}

DistributionFactor* GammaDistributionFactor::distribution_factor_duplicate() const
{
  return( new GammaDistributionFactor(*this));
}

void GammaDistributionFactor::make_copy(const GammaDistributionFactor &another)
{
  this->variable = another.variable;
  this->shape = another.shape;
  this->rate = another.rate;
}

// (a distribution of one number: a vector would have a prior on its first
// element only)
static double gamma_value(const arma::mat &x, const std::string &variable)
{
  if (x.n_elem != 1)
    ilike::stop("The prior " + variable + " ~ gamma(...) is of one number, but " + variable + " has " + std::to_string(x.n_elem) +
               " elements: write for (i in 1:" + std::to_string(x.n_elem) + ") " + variable + "[i] ~ gamma(...).");
  return x(0);
}

double GammaDistributionFactor::distribution_evaluate(const Parameters &input) const
{
  return dgamma(gamma_value(input[this->variable], this->variable),
                this->shape,
                this->rate);
}

// log f = (shape - 1) log x - rate x + constant, for x > 0 (the density is 0 below)
arma::mat GammaDistributionFactor::distribution_evaluate_gradient(const std::string &variable_in,
                                                                  const Parameters &input) const
{
  const arma::mat &value = input[variable_in];
  if (variable_in != this->variable)
    return arma::mat(value.n_rows, value.n_cols, arma::fill::zeros);
  const double x = gamma_value(value, this->variable);
  return arma::mat(1, 1, arma::fill::value((x > 0.0) ? (this->shape - 1.0)/x - this->rate : arma::datum::nan));
}

arma::mat GammaDistributionFactor::evaluate_second_gradient(const std::string &variable1,
                                                            const std::string &variable2,
                                                            const Parameters &input) const
{
  if ((variable1 != this->variable) || (variable2 != this->variable))
    return arma::mat(input[variable1].n_elem, input[variable2].n_elem, arma::fill::zeros);
  const double x = gamma_value(input[this->variable], this->variable);
  return arma::mat(1, 1, arma::fill::value((x > 0.0) ? -(this->shape - 1.0)/(x*x) : arma::datum::nan));
}
}
