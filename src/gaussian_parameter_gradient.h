#ifndef GAUSSIANPARAMETERGRADIENT_H
#define GAUSSIANPARAMETERGRADIENT_H

#include <RcppArmadillo.h>
using namespace Rcpp;

#include <algorithm>
#include <string>
#include <vector>
#include "parameters.h"

namespace ilike
{

// (C375, dev/algorithms/conditional-smc.md E (b)) The derivatives of a
// Gaussian log density log N(x; m, s Sigma) (as dmvnorm_scaled_precomp
// computes it, s the kernel's scale) in its mean and covariance, with
// r = x - m:
//   d/dm     = Sigma^{-1} r / s,
//   d/dSigma = (Sigma^{-1} r r' Sigma^{-1} / s - Sigma^{-1}) / 2.
// The gradient in a variable v that m and Sigma read is then
// <d/dm, dm/dv> + <d/dSigma, dSigma/dv>: a vector-Jacobian product of the
// functions giving m and Sigma.
inline void gaussian_log_density_adjoints(const arma::colvec &x, const arma::colvec &m, const arma::mat &inv,
                                          double s, arma::colvec &adjoint_mean, arma::mat &adjoint_covariance)
{
  const arma::colvec w = inv*(x - m);
  adjoint_mean = w/s;
  adjoint_covariance = 0.5*(w*w.t()/s - inv);
}

// (C375) out += the part of a gradient in the stacked vector of `names`
// (as Parameters::get_colvec(names) stacks them) that belongs to `variable`,
// shaped as the variable is in `parameters`; nothing if it is not among them
inline void add_stacked_part(arma::mat &out, const arma::colvec &stacked, const std::vector<std::string> &names,
                             const std::string &variable, const Parameters &parameters)
{
  arma::uword start = 0;
  for (const std::string &name : names)
  {
    const arma::mat &value = parameters[name];
    if (name == variable)
    {
      out = out + arma::reshape(stacked.subvec(start, start + value.n_elem - 1), value.n_rows, value.n_cols);
      return;
    }
    start = start + value.n_elem;
  }
}

// (C375) the vector-Jacobian product of a function returning named values
// (a nonlinear Gaussian kernel's mean): the gradient of
// sum_v <adjoints[v], f(parameters)[v]> in `variable`
typedef arma::mat (*FunctionVJPPtr)(const std::string &variable, const Parameters &adjoints, const Parameters &parameters);

inline bool among(const std::vector<std::string> &names, const std::string &name)
{
  return std::find(names.begin(), names.end(), name) != names.end();
}

}

#endif
