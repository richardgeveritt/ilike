#ifndef ILIKE_H
#define ILIKE_H

// What the C++ of a model includes. In R, its author may name R's types without
// Rcpp::. Only here: the engine includes the other headers, and must name nothing
// of R by accident.

#include "parameters.h"
#include "distributions.h"
#include "ilike_cpp_distributions.h"
#include "utils.h"
#include "ilike_spectral.h"
#include "ilike_model_interface.h"
#include <iostream>
#include <map>
#include <set>

#ifndef ILIKE_WITHOUT_R
using namespace Rcpp;
#endif

namespace ilike
{

// For the C++ of a model, in every language: an error, which ends the run with this
// text, and a note for the user. (Templates, so that a plain stop("...") in a model
// that also uses Rcpp's goes on meaning Rcpp's.)
template <int = 0>
[[noreturn]] inline void stop(const std::string &text)
{
  stop_in_header(text);
}

template <int = 0>
inline void message(const std::string &text)
{
  if (model_host().message != NULL)
    model_host().message(text);
  else
    std::clog << text << std::endl;
}

}

#endif
