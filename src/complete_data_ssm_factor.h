#ifndef COMPLETEDATASSMFACTOR_H
#define COMPLETEDATASSMFACTOR_H

#include <RcppArmadillo.h>
using namespace Rcpp;

#include <memory>
#include <string>
#include <vector>
#include "likelihood_factor.h"

namespace ilike
{

class ParticleFilter;
class Particle;

// factor latent = ssm(inner, path = x) (dev/algorithms/conditional-smc.md
// CS2): the complete-data log density log p(x, y | theta) of a state-space
// model whose latent path x is a variable of the outer model (a matrix, one
// row per time, one column per element of the state), from the blocks of
// the inner file that a particle filter on it runs on
// (ParticleFilter::complete_data_log_density). The filter it holds is also
// what conditional_smc(x, …) runs conditionally on the path.
class CompleteDataSSMFactor : public LikelihoodFactor
{
public:

  CompleteDataSSMFactor();
  // filter_in: owned; path_variable_in: the outer variable; state_variable_in:
  // the inner file's state variable
  CompleteDataSSMFactor(ParticleFilter* filter_in, const std::string &path_variable_in,
                        const std::string &state_variable_in);
  virtual ~CompleteDataSSMFactor();
  CompleteDataSSMFactor(const CompleteDataSSMFactor &another);
  void operator=(const CompleteDataSSMFactor &another);
  Factor* duplicate() const;
  LikelihoodFactor* likelihood_factor_duplicate() const;

  double likelihood_evaluate(const Parameters &input) const;
  arma::mat likelihood_evaluate_gradient(const std::string &variable, const Parameters &input) const;
  bool thread_safe() const { return false; }

  const std::string& get_path_variable() const { return this->path_variable; }
  const std::string& get_state_variable() const { return this->state_variable; }
  const ParticleFilter* get_filter() const { return this->filter.get(); }

  // (dev/algorithms/conditional-smc.md B2) a chain started without the path:
  // a path drawn from an unconditional run of the filter with start_particles
  // particles (ssm(…, particles = N), or the inner file's filter's) at the
  // chain's parameters, by the final weights and the ancestors
  void set_start_particles(size_t particles_in) { this->start_particles = particles_in; }
  bool has_missing(const Parameters &parameters) const { return parameters.find_vector(this->path_variable) == NULL; }
  void draw_missing(RandomNumberGenerator &rng, Parameters &parameters) const;

  // the path as one Parameters per time (the state variable, a column), and
  // the outer parameters without the path (what the filter is conditioned on)
  std::vector<Parameters> states_of(const arma::mat &path) const;
  Parameters conditioned_on(const Parameters &input) const;

protected:

  void specific_set_data();
  void make_copy(const CompleteDataSSMFactor &another);

  // (evaluating sets the filter's data and schedule: not part of the factor's value)
  mutable std::unique_ptr<ParticleFilter> filter;
  std::string path_variable;
  std::string state_variable;
  mutable bool state_checked = false; // (the inner state is called path_variable: checked at the first evaluation)
  size_t start_particles = 0; // (B2: 0 when no number is known)
  void check_state(const Parameters &conditioned) const;
public:
  void check_state_once(const Parameters &conditioned) const { if (!this->state_checked) this->check_state(conditioned); }
};

}

#endif
