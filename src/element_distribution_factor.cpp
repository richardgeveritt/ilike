#include <cmath>
#include "hooks.h"
#include "element_distribution_factor.h"
#include "distributions.h"

namespace ilike
{

ElementDistributionFactor::ElementDistributionFactor()
  :DistributionFactor()
{
}

ElementDistributionFactor::ElementDistributionFactor(const std::vector<Element> &elements_in)
  :DistributionFactor()
{
  this->elements = elements_in;
}

ElementDistributionFactor::~ElementDistributionFactor()
{
}

ElementDistributionFactor::ElementDistributionFactor(const ElementDistributionFactor &another)
  :DistributionFactor(another)
{
  this->make_copy(another);
}

void ElementDistributionFactor::operator=(const ElementDistributionFactor &another)
{
  if (this == &another)
    return;
  DistributionFactor::operator=(another);
  this->make_copy(another);
}

Factor* ElementDistributionFactor::duplicate() const
{
  return new ElementDistributionFactor(*this);
}

DistributionFactor* ElementDistributionFactor::distribution_factor_duplicate() const
{
  return new ElementDistributionFactor(*this);
}

void ElementDistributionFactor::make_copy(const ElementDistributionFactor &another)
{
  this->elements = another.elements;
}

double ElementDistributionFactor::distribution_evaluate(const Parameters &input) const
{
  double output = 0.0;
  for (const Element &e : this->elements)
  {
    const double x = input[e.variable](e.row, e.column);
    switch (e.family)
    {
      case Family::normal:
        output += dnorm(x, e.a, e.b);
        break;
      case Family::lognormal:
        if (!(x > 0.0))
          return -arma::datum::inf;
        output += dnorm(std::log(x), e.a, e.b) - std::log(x);
        break;
      case Family::gamma:
        if (!(x > 0.0))
          return -arma::datum::inf;
        output += dgamma(x, e.a, e.b);
        break;
      case Family::uniform:
        if (!((x >= e.a) && (x <= e.b)))
          return -arma::datum::inf;
        output += -std::log(e.b - e.a);
        break;
    }
  }
  return output;
}

arma::mat ElementDistributionFactor::distribution_evaluate_gradient(const std::string &variable,
                                                                    const Parameters &input) const
{
  const arma::mat &value = input[variable];
  arma::mat gradient(value.n_rows, value.n_cols, arma::fill::zeros);
  for (const Element &e : this->elements)
  {
    if (e.variable != variable)
      continue;
    const double x = value(e.row, e.column);
    switch (e.family)
    {
      case Family::normal:
        gradient(e.row, e.column) += -(x - e.a)/(e.b*e.b);
        break;
      case Family::lognormal:
        gradient(e.row, e.column) += -(std::log(x) - e.a)/(e.b*e.b*x) - 1.0/x;
        break;
      case Family::gamma:
        gradient(e.row, e.column) += (e.a - 1.0)/x - e.b;
        break;
      case Family::uniform:
        break;
    }
  }
  return gradient;
}

void ElementDistributionFactor::simulate_into(RandomNumberGenerator &rng, Parameters &point) const
{
  for (const Element &e : this->elements)
  {
    double x = 0.0;
    switch (e.family)
    {
      case Family::normal:
        x = rnorm(rng, e.a, e.b);
        break;
      case Family::lognormal:
        x = std::exp(rnorm(rng, e.a, e.b));
        break;
      case Family::gamma:
        x = rgamma(rng, e.a, e.b);
        break;
      case Family::uniform:
        x = runif(rng, e.a, e.b);
        break;
    }
    point[e.variable](e.row, e.column) = x;
  }
}

ElementDistributionFactor::Family ElementDistributionFactor::family_of(const std::string &name, const std::string &who)
{
  if (name == "norm")
    return Family::normal;
  if (name == "lnorm")
    return Family::lognormal;
  if (name == "gamma")
    return Family::gamma;
  if (name == "unif")
    return Family::uniform;
  ilike::stop(who + ": " + name + " is not a family it takes (norm, lnorm, gamma, unif).");
}

ElementDistributionFactor::Element ElementDistributionFactor::fit(const std::string &variable, size_t row, size_t column,
                                                                  const std::vector<double> &draws, const std::string &who)
{
  std::string name = variable;
  if ((row > 0) || (column > 0))
    name += "[" + std::to_string(row + 1) + (column > 0 ? ", " + std::to_string(column + 1) : std::string()) + "]";
  if (draws.size() < 2)
    ilike::stop(who + ": too few draws of the prior to fit a distribution to " + name + ".");
  bool positive = true, integers = true;
  for (double x : draws)
  {
    if (!std::isfinite(x))
      ilike::stop(who + ": a draw of the prior of " + name + " is not finite, so no distribution can be fitted to it; give one.");
    if (!(x > 0.0))
      positive = false;
    if (x != std::floor(x))
      integers = false;
  }
  if (integers)
    ilike::stop(who + ": " + name + " takes whole-number values in draws of the prior (a discrete variable); "
               "divide-and-conquer SMC fits normal or lognormal distributions only, to continuous variables.");
  Element e;
  e.variable = variable;
  e.row = row;
  e.column = column;
  e.family = positive ? Family::lognormal : Family::normal;
  double sum = 0.0, sum2 = 0.0;
  for (double x : draws)
  {
    const double y = positive ? std::log(x) : x;
    sum += y;
    sum2 += y*y;
  }
  const double n = double(draws.size());
  e.a = sum/n;
  const double variance = (sum2 - n*e.a*e.a)/(n - 1.0);
  if (!(variance > 0.0))
    ilike::stop(who + ": " + name + " takes one value in every draw of the prior, so no distribution can be fitted to it.");
  e.b = std::sqrt(variance);
  return e;
}

}
