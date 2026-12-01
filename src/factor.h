#ifndef FACTOR_H
#define FACTOR_H

#include <RcppArmadillo.h>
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
  
protected:
  
  void make_copy(const Factor &another);
  
};
}

#endif
