#ifndef RUN_PREPARATION_H
#define RUN_PREPARATION_H

#include <cstddef>

// What is settled before a run starts.

namespace ilike
{

// The seed of a run that is given none: another at each call, below 2^53, so
// that a language whose numbers are doubles holds it, and seed + 1, exactly.
size_t default_seed();

}

#endif
