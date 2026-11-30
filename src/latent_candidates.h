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
// (AveragedLatentStep, dev/plan.md 3.22 U5b) and by conditional importance
// sampling (ConditionalImportanceMCMC, dev/algorithms/conditional-smc.md CS1).
//
// With L the sum of the factors reading z (latent_factors) and D the factor
// holding z's statement (own_factors), the weight of a candidate v is
// pi(theta, v) / phi(v | theta), whose log is, up to a constant,
// [L(v) - L(z)] - [D(v) - D(z)]. D's change is phi's change only when no
// other statement of the prior factor reads z: the lowering refuses models
// where one does (bugs: B-U5b, found 2026-11-28).
class LatentCandidates
{
public:

  LatentCandidates();
  // who: the move as the messages name it (e.g. "averaged(…, latent = z)")
  LatentCandidates(const std::string &variable_in, const std::string &who_in, size_t points_in,
                   SimulateIndependentProposalPtr simulate_in,
                   const std::vector<size_t> &latent_factors_in, const std::vector<size_t> &own_factors_in);

  // candidates[0] = z; candidates[1..points-1] drawn from z's statements
  // given the parameters `at` (whose own value of z is not used)
  std::vector<arma::mat> draw(RandomNumberGenerator &rng, const Parameters &at, const arma::mat &z) const;

  // the changes, at each element t and candidate i, of the factors reading z
  // (full) and of the factor holding its statement (own), at the particle's
  // parameters, z_t alone set to candidate i (column 0: zero). Needs every
  // term reading z to read at most one element.
  void element_changes(Particle &particle, const std::vector<arma::mat> &candidates, arma::mat &full, arma::mat &own) const;
  // z set elementwise to the chosen candidates, the factors reading it evaluated
  void install(Particle &particle, const std::vector<arma::mat> &candidates, const std::vector<size_t> &chosen) const;

  // the log weights of the whole candidates (entry 0, the current z: zero),
  // each candidate's factors evaluated in a copy of the particle
  arma::rowvec block_log_weights(const Particle &particle, const std::vector<arma::mat> &candidates) const;
  // z set to one whole candidate, the factors reading it evaluated
  void install_whole(Particle &particle, const arma::mat &value) const;

  // stops when a factor reading z is an estimate (its value at a candidate
  // would be a new draw, not a function of the candidate)
  void refuse_estimates(const Particle &particle) const;

  const std::string& get_variable() const { return this->variable; }
  size_t get_points() const { return this->points; }
  const Index* get_latent_index() const { return this->latent_index.get(); }
  const Index* get_own_index() const { return this->own_index.get(); }

  // a draw from the probabilities proportional to exp(log_weights) (one uniform)
  static size_t draw_from(RandomNumberGenerator &rng, const arma::rowvec &log_weights);
  static double log_sum_exp(const arma::rowvec &values);
  // the particle's proposal stores belong to its old values: made again, as a new particle's are
  static void remake_stores(Particle &particle);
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
  std::vector<size_t> own_factors;
  std::shared_ptr<Index> latent_index;
  std::shared_ptr<Index> own_index;
};

}

#endif
