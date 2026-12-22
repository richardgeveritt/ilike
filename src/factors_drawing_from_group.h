#ifndef FACTORSDRAWINGFROMGROUP_H
#define FACTORSDRAWINGFROMGROUP_H

#include "factors.h"
#include "distributions.h"

namespace ilike
{

// (dev/efficiency.md item 3) the copies mode run sequentially: rather than a
// copy of the factors per group (whose outputs, and the particles moved from,
// would have to be copied and repointed), the SMC's own factors draw from the
// group's generator and seed counter, which give the draws a copy would make
// (each particle's are seeded from its own stream, and the results do not
// depend on how the chunks are grouped); the factors' own generator and seed
// counter, those of the SMC (an estimator and its factors draw from the
// same), are put back afterwards, also if the moves stop with an error
struct FactorsDrawingFromGroup
{
  Factors* factors;
  RandomNumberGenerator* own_rng;
  size_t* own_seed;
  FactorsDrawingFromGroup(Factors* factors_in, RandomNumberGenerator* group_rng, size_t* group_seed,
                          RandomNumberGenerator* own_rng_in, size_t* own_seed_in)
  : factors(factors_in), own_rng(own_rng_in), own_seed(own_seed_in)
  {
    if (this->factors != NULL)
      this->factors->redirect_random_numbers(group_rng, group_seed);
  }
  ~FactorsDrawingFromGroup()
  {
    if (this->factors != NULL)
      this->factors->redirect_random_numbers(this->own_rng, this->own_seed);
  }
};

}

#endif
