#ifndef ELEMENTDISTRIBUTIONFACTOR_H
#define ELEMENTDISTRIBUTIONFACTOR_H

#include <RcppArmadillo.h>
using namespace Rcpp;

#include <string>
#include <vector>
#include "distribution_factor.h"
#include "ilike_header.h"

namespace ilike
{

// (dev/algorithms/smc.md DC-a) independent one-dimensional distributions on
// chosen elements of the parameters: a normal, or a lognormal for an element
// that is positive. Divide-and-conquer SMC's artificial priors and the
// distributions a node draws its new elements from, fitted to draws of the
// model's prior when the user gives none.
class ElementDistributionFactor : public DistributionFactor
{
public:

  // (1b) the families a node's prior or proposal may name, with two numbers
  // each: normal (mean, sd), lognormal (meanlog, sdlog), gamma (shape, rate),
  // uniform (lower, upper)
  enum class Family { normal, lognormal, gamma, uniform };
  struct Element
  {
    std::string variable;
    size_t row = 0;
    size_t column = 0;
    Family family = Family::normal;
    double a = 0.0;
    double b = 1.0;
  };
  // the family of a name (norm, lnorm, gamma, unif); who names the caller
  static Family family_of(const std::string &name, const std::string &who);

  ElementDistributionFactor();
  ElementDistributionFactor(const std::vector<Element> &elements_in);
  virtual ~ElementDistributionFactor();

  ElementDistributionFactor(const ElementDistributionFactor &another);
  void operator=(const ElementDistributionFactor &another);
  Factor* duplicate() const;
  DistributionFactor* distribution_factor_duplicate() const;

  double distribution_evaluate(const Parameters &input) const;
  arma::mat distribution_evaluate_gradient(const std::string &variable,
                                           const Parameters &input) const;

  // the elements drawn into the point (whose variables already have their
  // full shapes)
  void simulate_into(RandomNumberGenerator &rng, Parameters &point) const;

  const std::vector<Element> &get_elements() const { return this->elements; }

  // an element fitted to its values in draws of the prior: a lognormal when
  // every draw is positive, otherwise a normal (who names the caller in the
  // errors)
  static Element fit(const std::string &variable, size_t row, size_t column,
                     const std::vector<double> &draws, const std::string &who);

protected:

  void make_copy(const ElementDistributionFactor &another);

  std::vector<Element> elements;
};

}

#endif
