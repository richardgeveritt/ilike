#ifndef SEEDPARTNER_H
#define SEEDPARTNER_H

#include <cstddef>
#include <memory>
#include "likelihood_estimator.h"
#include "likelihood_estimator_output.h"

namespace ilike
{
// (DA3, dev/algorithms/mcmc-kernels.md DA-3a) common random numbers between
// two factors of a particle (sbi(…, seeds = s)): while this guard lives, the
// seed counter is the paired output's recorded first seed, if that output has
// made its draws, so that this output's run (if it makes one now) uses the
// same seeds; the counter is put back afterwards. Whichever of the two runs
// first draws from the counter as usual. Nothing for unpaired factors (one
// test of the estimator's seed_partner).
class SeedFromPartner
{
public:
  SeedFromPartner(const LikelihoodEstimatorOutput* own, const LikelihoodEstimatorOutput* partner)
  {
    if ((own == NULL) || (partner == NULL) || !partner->drawn_seed_known || partner->simulation_pending())
      return;
    this->counter = own->get_likelihood_estimator()->get_seed_pointer();
    if (this->counter == NULL)
      return;
    this->saved = *this->counter;
    *this->counter = partner->drawn_seed;
  }
  ~SeedFromPartner()
  {
    if (this->counter != NULL)
      *this->counter = this->saved;
  }
  SeedFromPartner(const SeedFromPartner&) = delete;
  SeedFromPartner& operator=(const SeedFromPartner&) = delete;
private:
  size_t* counter = NULL;
  size_t saved = 0;
};

// the paired output of factor i among outputs (NULL: unpaired); called only
// when the factors have pairs (VectorFactors::has_seed_partners)
inline const LikelihoodEstimatorOutput* output_pointer(const std::unique_ptr<LikelihoodEstimatorOutput> &o) { return o.get(); }
inline const LikelihoodEstimatorOutput* output_pointer(const LikelihoodEstimatorOutput* o) { return o; }
template <class Outputs>
inline const LikelihoodEstimatorOutput* seed_partner_of(const Outputs &outputs, size_t i)
{
  const LikelihoodEstimatorOutput* own = output_pointer(outputs[i]);
  if (own == NULL)
    return NULL;
  const int p = own->get_likelihood_estimator()->seed_partner;
  if ((p < 0) || (size_t(p) >= outputs.size()))
    return NULL;
  return output_pointer(outputs[p]);
}
}

#endif
