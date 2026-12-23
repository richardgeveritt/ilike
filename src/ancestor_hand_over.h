#ifndef ANCESTORHANDOVER_H
#define ANCESTORHANDOVER_H

#include <atomic>
#include <vector>

#include "move_output.h"
#include "particle.h"
#include "particles.h"

namespace ilike
{

// (C2230, SMC² memory) where the chains of an SMC step start from. Each new
// particle's chain starts from a copy of its ancestor, and with an inner
// algorithm in the factors (SMC²'s particle filter) that copy is a whole
// filter, so the ancestors' and the new particles' filters, 2N, were alive
// together. With hand_over, the last chain to start from an ancestor takes
// its factor variables instead of copying them, and an ancestor from which no
// chain starts gives its up at once: about N are then alive. The chain starts
// from the same values either way.
//
// Only when nothing reads the ancestors' factor variables after the moves:
// they are left without any. Their parameters, weights and targets stay.
//
// Chains may start on several threads. uses[a] is the number of chains still
// to finish copying ancestor a, lowered only after a copy is made: a chain
// that finds 1 is therefore the only one left, and may take. (Chains that
// copy at the same time all copy; the last of them then frees what is left.)
class AncestorHandOver
{
public:

  // ancestors[i]: the ancestor that chain i starts from
  AncestorHandOver(Particles &generation_in,
                   const std::vector<size_t> &ancestors,
                   bool hand_over_in)
  : generation(generation_in), hand_over(hand_over_in), uses(hand_over_in ? generation_in.size() : 0)
  {
    if (!this->hand_over)
      return;
    this->generation.factors_handed_over = true; // (C2250) never to be written after this
    for (auto &u : this->uses)
      u.store(0, std::memory_order_relaxed);
    for (size_t a : ancestors)
      this->uses[a].fetch_add(1, std::memory_order_relaxed);
    for (size_t a = 0; a < this->uses.size(); ++a)
      if (this->uses[a].load(std::memory_order_relaxed) == 0)
        this->generation[a]->back().factor_variables.reset();
  }

  Particle start_from(size_t a)
  {
    Particle &ancestor = this->generation[a]->back();
    if (!this->hand_over)
      return Particle(ancestor);
    if (this->uses[a].load(std::memory_order_acquire) == 1)
      return ancestor.copy_taking_factor_variables();
    Particle start(ancestor);
    if (this->uses[a].fetch_sub(1, std::memory_order_acq_rel) == 1)
      ancestor.factor_variables.reset();
    return start;
  }

private:

  Particles &generation;
  const bool hand_over;
  std::vector<std::atomic<size_t>> uses;
};

}

#endif
