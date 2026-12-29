#include "parameters.h"
#include "distributions.h"
#include "utils.h"
#include "ilike_spectral.h"

// for the C++ of a model, which may name R's types without Rcpp::. Only here: the
// engine includes the other headers, and must name nothing of R by accident.
using namespace Rcpp;
