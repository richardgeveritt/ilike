#ifndef LATENTCANDIDATES_H
#define LATENTCANDIDATES_H

#include <RcppArmadillo.h>
using namespace Rcpp;

#include <memory>
#include <string>
#include <vector>
#include "ilike_header.h"

namespace ilike
{

class Index;
class Particle;

// Candidates for a latent variable z, drawn from z's own statements (its
// distribution given the other parameters, phi(z | theta)), and their log
// weights under the particle's own factors. Shared by MHAAR-RB's state step
// (AveragedLatentStep, dev/plan.md 3.22 U5b), by conditional importance
// sampling (ConditionalImportanceMCMC, dev/algorithms/conditional-smc.md
// CS1) and by conditional SMC on z in the model (CS2b-4: draws only).
//
// With L the sum of the factors reading z (latent_factors) and phi given
// element by element by own_log (a matrix of z's size, entry t the terms of
// z's statements targeting element t), the weight of a candidate v is
// pi(theta, v) / phi(v | theta), whose log is, up to a constant,
// [L(v) - L(z)] - [log phi(v) - log phi(z)]. (B4a: phi from z's statements
// alone. Before, it was the change in the prior factor, which also holds the
// statements of other variables reading z: C324 refused those models.)
class LatentCandidates
{
public:

  LatentCandidates();
  // who: the move as the messages name it (e.g. "averaged(…, latent = z)")
  LatentCandidates(const std::string &variable_in, const std::string &who_in, size_t points_in,
                   SimulateIndependentProposalPtr simulate_in,
                   const std::vector<size_t> &latent_factors_in, GetMatrixPtr own_log_in);

  // candidates[0] = z; candidates[1..points-1] drawn from z's statements
  // given the parameters `at` (whose own value of z is not used)
  std::vector<arma::mat> draw(RandomNumberGenerator &rng, const Parameters &at, const arma::mat &z) const;

  // the changes, at each element t and candidate i, of the factors reading z
  // (full) and of z's own log density (own), at the particle's parameters,
  // z_t alone set to candidate i (column 0: zero). Needs every term reading z
  // to read at most one element. A candidate whose own density is not finite
  // gets own = +inf (weight zero).
  void element_changes(Particle &particle, const std::vector<arma::mat> &candidates, arma::mat &full, arma::mat &own) const;
  // z set elementwise to the chosen candidates, the factors reading it evaluated
  void install(Particle &particle, const std::vector<arma::mat> &candidates, const std::vector<size_t> &chosen) const;

  // the log weights of the whole candidates (entry 0, the current z: zero),
  // each candidate's factors evaluated in a copy of the particle
  arma::rowvec block_log_weights(const Particle &particle, const std::vector<arma::mat> &candidates) const;
  // z set to one whole candidate, the factors reading it evaluated
  void install_whole(Particle &particle, const arma::mat &value) const;
  // (dev/algorithms/conditional-smc.md C4) as block_log_weights, when
  // factors reading z are estimates: each candidate (entry 0 the current z,
  // with the particle's own estimates) gets new estimates of its own (fresh
  // random numbers v_i ~ q at its value), kept in trials[i] (the particle
  // with z set to candidate i), so that the chosen candidate keeps its own
  // estimates: conditional importance sampling on (z, v)
  arma::rowvec block_log_weights_with_estimates(const Particle &particle, const std::vector<arma::mat> &candidates,
                                                const std::vector<size_t> &estimated, std::vector<Particle> &trials) const;

  // (dev/algorithms/conditional-smc.md C2) the factors reading z that are
  // estimates (0-based), for conditional_smc(z), which carries each point's
  // estimate with it; stops for the kinds it does not take yet (estimates
  // that may be negative, correlated estimates, and kinds whose random
  // numbers are not known to come from their seed counter alone)
  std::vector<size_t> estimated_factors(const Particle &particle) const;
  // z set to value with the estimated factors' outputs given by those of
  // `source` (a particle of another copy of the factors: each estimate drawn
  // again from its seed, the same random numbers), the other factors reading
  // z evaluated
  void install_whole_with_estimates(Particle &particle, const arma::mat &value, const Particle &source,
                                    const std::vector<size_t> &estimated) const;

  const std::string& get_variable() const { return this->variable; }
  const std::vector<size_t>& get_latent_factors() const { return this->latent_factors; }
  size_t get_points() const { return this->points; }
  const Index* get_latent_index() const { return this->latent_index.get(); }

  // a draw from the probabilities proportional to exp(log_weights) (one uniform)
  static size_t draw_from(RandomNumberGenerator &rng, const arma::rowvec &log_weights);
  static double log_sum_exp(const arma::rowvec &values);
  // the particle's proposal stores belong to its old values: made again, as a new particle's are
  static void remake_stores(Particle &particle);
  // (C3760) new estimates, with random numbers of their own, for the factors
  // of index that are estimates, at the particle's parameters: for a particle
  // copied from the current one and given other parameters (the copy has the
  // current one's estimates, which evaluate_likelihoods does not make again)
  static void make_new_estimates(Particle &particle, const Index* index, const std::string &who);
  // (dev/algorithms/conditional-smc.md B3) a move's variable may be a path of
  // several state variables, its names joined by commas ("x,v"): the names,
  // and x or [x, v] for messages
  static std::vector<std::string> split_names(const std::string &joined);
  static std::string listed(const std::string &joined);

protected:

  std::string variable;
  std::string who;
  size_t points = 2;
  SimulateIndependentProposalPtr simulate = NULL;
  std::vector<size_t> latent_factors;
  std::shared_ptr<Index> latent_index;
  GetMatrixPtr own_log = NULL; // (NULL for conditional SMC, which only draws)
  // z's own log density, element by element, at the parameters with z set to value
  arma::mat own_at(const Parameters &parameters, const arma::mat &value) const;
};

}

#endif
