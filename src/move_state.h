#ifndef MOVESTATE_H
#define MOVESTATE_H

#include "linear_algebra.h"
#include <atomic>
#include <memory>
#include <string>
#include <algorithm>
#include "particle.h"

namespace ilike
{

// (C520, C521; dev/algorithms/pdmp.md W1-2) helpers for the state a move
// keeps with a particle between iterations (Particle::move_state).

// a name of the move's own, made once per move (its copies share it)
inline std::string new_move_state_key(const std::string &prefix)
{
  static std::atomic<unsigned long> counter(0);
  return "ilike_" + prefix + "_" + std::to_string(counter++);
}

// the vector kept under key, if there is one of n elements
inline bool find_move_state(const Particle &particle, const std::string &key, arma::uword n, arma::colvec &out)
{
  if (particle.move_state == NULL)
    return false;
  std::vector<std::string> names = particle.move_state->get_vector_variables();
  if (std::find(names.begin(), names.end(), key) == names.end())
    return false;
  out = arma::vectorise((*particle.move_state)[key]);
  return out.n_elem == n;
}

// (C528) the prefix of a skeleton's rows in the move state: the name after
// it is the variable's (pdmp.md "Skeleton output")
inline const std::string &skeleton_state_prefix()
{
  static const std::string prefix = "ilike_skeleton:";
  return prefix;
}

// (C534) the prefix of a move's recorded gradients (zero_variance = true): the
// name after it is the variable's; the value is (count, point, gradient)
inline const std::string &gradient_state_prefix()
{
  static const std::string prefix = "ilike_gradient:";
  return prefix;
}

// (C597) on a transformed scale: the value is (count, d_x, x, z, g), x the
// model-scale point (d_x values), z the point on the move's scale and g the
// gradient used there (of log pi(x(z)) + log|dx/dz|); written as the record
// tgradient_<variable>, so that the outputs without a transform are unchanged
inline const std::string &transformed_gradient_state_prefix()
{
  static const std::string prefix = "ilike_tgradient:";
  return prefix;
}

// keep value under key (a new state object: the old one may be shared by
// copies of the particle)
inline void keep_move_state(Particle &particle, const std::string &key, const arma::mat &value)
{
  std::shared_ptr<Parameters> state = (particle.move_state != NULL) ? std::make_shared<Parameters>(*particle.move_state)
                                                                     : std::make_shared<Parameters>();
  // (C1970) a new matrix, not a write through the old one: the copied state
  // shares its matrices with the old state (Parameters copies are shallow),
  // which the particle's copies keep. Writing through it gave a resampled
  // particle's siblings the first one's momentum (and raced when they moved
  // in parallel threads).
  state->overwrite_variable(key, value);
  particle.move_state = state;
}

}

#endif
