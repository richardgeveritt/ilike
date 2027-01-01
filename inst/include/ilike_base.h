#ifndef ILIKE_BASE_H
#define ILIKE_BASE_H

#include <string>

// The one place that decides whether ilike's C++ is compiled for R. In R (the
// package, and every model compiled from R) Armadillo comes from RcppArmadillo,
// which must be included in place of <armadillo>. Compiled with
// ILIKE_WITHOUT_R defined, it is Armadillo itself, and nothing of R is used.
#ifdef ILIKE_WITHOUT_R
// (Armadillo's whole numbers are of 32 bits, as RcppArmadillo has them: the same in
// ilike and in every model, or their matrices would not have the same shape)
#ifndef ARMA_32BIT_WORD
#define ARMA_32BIT_WORD
#endif
#include <armadillo>
#include "ilike_error.h"
#else
#include <RcppArmadillo.h>
#endif

namespace ilike
{

// An error raised by the headers of this folder. A model is compiled apart from
// the package and not linked to it, so these headers cannot call the engine's
// own ilike::stop() (src/hooks.h). The text is given as it is: a % in it means
// nothing.
[[noreturn]] inline void stop_in_header(const std::string &message)
{
#ifdef ILIKE_WITHOUT_R
  throw Error(message);
#else
  Rcpp::stop(message);
#endif
}

}

#endif
