#ifndef COMPLETEDATASSMFACTOR_H
#define COMPLETEDATASSMFACTOR_H

#include <RcppArmadillo.h>
using namespace Rcpp;

#include <memory>
#include <string>
#include <vector>
#include <map>
#include "likelihood_factor.h"
#include "finite_state_recursions.h"

namespace ilike
{

class ParticleFilter;
class Particle;
class SMCOutput;

// factor latent = ssm(inner, path = x) (dev/algorithms/conditional-smc.md
// CS2): the complete-data log density log p(x, y | theta) of a state-space
// model whose latent path x is a variable of the outer model (a matrix, one
// row per time, one column per element of the state), from the blocks of
// the inner file that a particle filter on it runs on
// (ParticleFilter::complete_data_log_density). The filter it holds is also
// what conditional_smc(x, …) runs conditionally on the path. (B3) With
// several state variables, ssm(inner, path = [x, v]): one outer variable per
// state variable, each named as it and each a matrix with one row per time.
class CompleteDataSSMFactor : public LikelihoodFactor
{
public:

  CompleteDataSSMFactor();
  // filter_in: owned; path_variables_in: the outer variables, named as the
  // inner file's state variables
  CompleteDataSSMFactor(ParticleFilter* filter_in, const std::vector<std::string> &path_variables_in);
  virtual ~CompleteDataSSMFactor();
  CompleteDataSSMFactor(const CompleteDataSSMFactor &another);
  void operator=(const CompleteDataSSMFactor &another);
  Factor* duplicate() const;
  LikelihoodFactor* likelihood_factor_duplicate() const;

  double likelihood_evaluate(const Parameters &input) const;
  arma::mat likelihood_evaluate_gradient(const std::string &variable, const Parameters &input) const;
  bool thread_safe() const { return false; }

  const std::vector<std::string>& get_path_variables() const { return this->path_variables; }
  // the one path variable (for MHAAR's averaged step, which takes one)
  const std::string& get_path_variable() const;
  const std::string& get_state_variable() const { return this->get_path_variable(); }
  // x, or [x, v], for messages
  std::string label() const;
  const ParticleFilter* get_filter() const { return this->filter.get(); }

  // (dev/algorithms/conditional-smc.md B2) a chain started without the path:
  // a path drawn from an unconditional run of the filter with start_particles
  // particles (ssm(…, particles = N), or the inner file's filter's) at the
  // chain's parameters, by the final weights and the ancestors
  void set_start_particles(size_t particles_in) { this->start_particles = particles_in; }
  // (C401, C402) a block with no exact gradient is never differenced by
  // default (the owner, 2026-12-03: no finite differences as an automatic
  // default); its gradient is refused. true only when the user chooses
  // differences explicitly (the option's syntax is not decided yet)
  void set_block_differences(bool allowed) { this->block_differences = allowed; }
  // (FS5) K, the number of values of a finite state whose transition is not
  // categorical(matrix = P) (a path written as model statements); 0: from P
  void set_finite_states(size_t states_in) { this->finite_states = states_in; }
  bool has_missing(const Parameters &parameters) const;
  double draw_missing(RandomNumberGenerator &rng, Parameters &parameters, bool weighted) const;
  bool missing_draw_has_density() const { return true; } // (C2900)

  // the path as one Parameters per time (each state variable, a column; from
  // the path variables in input, or from one path matrix when there is one
  // state variable), the outer parameters without the path (what the filter
  // is conditioned on), and the chosen particles' path written into target
  std::vector<Parameters> states_of(const Parameters &input) const;
  std::vector<Parameters> states_of(const arma::mat &path) const;
  Parameters conditioned_on(const Parameters &input) const;
  void write_path(const SMCOutput &run, const std::vector<size_t> &chosen, Parameters &target, const std::string &who) const;
  // (FS2) ffbs(x): when the state takes the values 1..K (transition
  // categorical(matrix = P)), a path drawn exactly from p(x | y, theta) at
  // input's parameters by forward filtering, backward sampling
  std::map<std::string, arma::mat> draw_finite_state_path(RandomNumberGenerator &rng, const Parameters &input) const;
  // (FS3) forward_backward() at input's parameters (the path itself is not read)
  void smooth_finite_state(const Parameters &input, bool pairwise, FiniteStateSmoothing &out) const;

protected:

  void specific_set_data();
  void make_copy(const CompleteDataSSMFactor &another);

  // (evaluating sets the filter's data and schedule: not part of the factor's value)
  mutable std::unique_ptr<ParticleFilter> filter;
  std::vector<std::string> path_variables;
  mutable bool state_checked = false; // (the inner states are called as the path variables: checked at the first evaluation)
  size_t start_particles = 0; // (B2: 0 when no number is known)
  bool block_differences = false; // (C402: only when chosen explicitly)
  size_t finite_states = 0;       // (FS5)
  void check_state(const Parameters &conditioned) const;
public:
  void check_state_once(const Parameters &conditioned) const { if (!this->state_checked) this->check_state(conditioned); }
};

}

#endif
