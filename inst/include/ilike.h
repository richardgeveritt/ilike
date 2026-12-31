#include "parameters.h"
#include "distributions.h"
#include "utils.h"
#include "ilike_spectral.h"

// ilike itself no longer uses dqrng, but the C++ of a model may name it without
// including it. Windows.h defines IN and OUT as empty macros, which corrupts the
// template parameters of that name in dqrng's convert_seed.h.
#ifdef IN
#undef IN
#endif
#ifdef OUT
#undef OUT
#endif
#include <dqrng_generator.h>

// for the C++ of a model, which may name R's types without Rcpp::. Only here: the
// engine includes the other headers, and must name nothing of R by accident.
using namespace Rcpp;
