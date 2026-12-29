#ifndef FACTOR_H
#define FACTOR_H

#include <RcppArmadillo.h>
#include "hooks.h"
using namespace Rcpp;

#include "parameters.h"

namespace ilike
{

class Factor
{
  
public:
  
  Factor();
  virtual ~Factor();
  
  Factor(const Factor &another);
  
  void operator=(const Factor &another);
  virtual Factor* duplicate() const=0;
  
  virtual double evaluate(const Parameters &input) const=0;
  virtual arma::mat evaluate_gradient(const std::string &variable,
                                      const Parameters &input) const=0;
  // (C375, dev/algorithms/conditional-smc.md E (b)) whether evaluate_gradient
  // gives the exact gradient in this variable (false where it is missing,
  // not written, or approximate)
  virtual bool gradient_available(const std::string &variable) const { return false; }
  // (engine.md 3.10b, C501) d^2 log f / d variable1 d variable2, a block with
  // one row per element of variable1 and one column per element of
  // variable2; refused unless the factor has second derivatives
  // (C559) whether evaluate_second_gradient understands variable2 =
  // "ilike_direction:x" (one column, the block times the direction held in
  // the parameters under that name): the generated second derivatives do
  virtual bool has_directional_second_gradient() const { return false; }
  // (I4) whether its second derivatives also give third derivatives on request
  // (variable2 "ilike_third:z": generated for factors an integrated Laplace reads)
  virtual bool has_third_gradient() const { return false; }
  virtual arma::mat evaluate_second_gradient(const std::string &variable1,
                                             const std::string &variable2,
                                             const Parameters &input) const
  {
    ilike::stop("Second derivatives (a Hessian, needed by metric = hessian) are not available for one of the move's factors: "
               "give its density a second_gradient (density(log = …, gradient = …, second_gradient = …)).");
  }
  
protected:
  
  void make_copy(const Factor &another);
  
};
}

#endif
