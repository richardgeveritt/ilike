#include <typeinfo>
#include "conditional_importance_mcmc.h"
#include "particle.h"
#include "index.h"

namespace ilike
{

ConditionalImportanceMCMC::ConditionalImportanceMCMC()
:MetropolisHastingsMCMC()
{
}

ConditionalImportanceMCMC::ConditionalImportanceMCMC(size_t number_of_iterations_in, ProposalKernel* proposal_in,
                                                     const LatentCandidates &candidates_in, bool by_element_in)
:MetropolisHastingsMCMC(number_of_iterations_in, proposal_in), candidates(candidates_in), by_element(by_element_in)
{
}

ConditionalImportanceMCMC::ConditionalImportanceMCMC(MCMCTermination* termination_in, ProposalKernel* proposal_in,
                                                     const LatentCandidates &candidates_in, bool by_element_in)
:MetropolisHastingsMCMC(termination_in, proposal_in), candidates(candidates_in), by_element(by_element_in)
{
}

ConditionalImportanceMCMC::~ConditionalImportanceMCMC()
{
}

ConditionalImportanceMCMC::ConditionalImportanceMCMC(const ConditionalImportanceMCMC &another)
:MetropolisHastingsMCMC(another), candidates(another.candidates), by_element(another.by_element)
{
}

void ConditionalImportanceMCMC::operator=(const ConditionalImportanceMCMC &another)
{
  if (this == &another)
    return;
  MetropolisHastingsMCMC::operator=(another);
  this->candidates = another.candidates;
  this->by_element = another.by_element;
}

Kernel* ConditionalImportanceMCMC::duplicate() const
{
  return new ConditionalImportanceMCMC(*this);
}

MCMC* ConditionalImportanceMCMC::mcmc_duplicate() const
{
  return new ConditionalImportanceMCMC(*this);
}

MetropolisHastingsMCMC* ConditionalImportanceMCMC::metropolis_hastings_mcmc_duplicate() const
{
  return new ConditionalImportanceMCMC(*this);
}

Particle ConditionalImportanceMCMC::move(RandomNumberGenerator &rng,
                                         const Particle &particle) const
{
  return this->move_coupled(rng, particle, NULL);
}

Particle ConditionalImportanceMCMC::move_coupled(RandomNumberGenerator &rng,
                                                 const Particle &particle,
                                                 CoupledCategoricalDraws* coupled) const
{
  // (dev/algorithms/conditional-smc.md C4) factors reading u that are
  // estimates: each candidate carries its own (by = block)
  const std::vector<size_t> estimated = this->candidates.estimated_factors(particle);
  if (!estimated.empty() && this->by_element)
    Rcpp::stop("conditional_is(" + this->candidates.get_variable() + ", …, by = element): factor " + std::to_string(estimated[0] + 1) +
               ", which reads " + this->candidates.get_variable() + ", is an estimate, which reads all of " + this->candidates.get_variable() +
               " (not one element at a time); use by = block.");
  const std::string &u = this->candidates.get_variable();
  const arma::mat &current = static_cast<const Parameters&>(particle.parameters)[u];
  // point 1 the current u; points 2..N from u's statements given theta
  std::vector<arma::mat> points = this->candidates.draw(rng, particle.parameters, current);
  bool changed = false;
  Particle moved;
  if (this->by_element)
  {
    moved = particle;
    arma::mat full, own;
    this->candidates.element_changes(moved, points, full, own);
    const arma::mat log_weights = full - own;
    std::vector<size_t> chosen(log_weights.n_rows);
    for (size_t t = 0; t < log_weights.n_rows; ++t)
    {
      chosen[t] = LatentCandidates::draw_from(rng, log_weights.row(t));
      if (coupled != NULL)
        chosen[t] = coupled->couple_one("element " + std::to_string(t), probabilities_of_log_weights(log_weights.row(t).t()), chosen[t]);
      changed = changed || (chosen[t] != 0);
    }
    if (changed)
      this->candidates.install(moved, points, chosen);
  }
  else if (!estimated.empty())
  {
    std::vector<Particle> trials;
    const arma::rowvec log_weights = this->candidates.block_log_weights_with_estimates(particle, points, estimated, trials);
    size_t k = LatentCandidates::draw_from(rng, log_weights);
    if (coupled != NULL)
      k = coupled->couple_one("block", probabilities_of_log_weights(log_weights.t()), k);
    if (k != 0)
    {
      changed = true;
      moved = std::move(trials[k]);
    }
  }
  else
  {
    const arma::rowvec log_weights = this->candidates.block_log_weights(particle, points);
    size_t k = LatentCandidates::draw_from(rng, log_weights);
    if (coupled != NULL)
      k = coupled->couple_one("block", probabilities_of_log_weights(log_weights.t()), k);
    if (k != 0)
    {
      changed = true;
      moved = particle;
      this->candidates.install_whole(moved, points[k]);
    }
  }
  if (!changed)
  {
    Particle same = particle;
    same.set_acceptance(this->proposal.get(), false);
    return same;
  }
  moved.set_acceptance(this->proposal.get(), true);
  this->refresh_cut_factors(moved);
  return moved;
}

void ConditionalImportanceMCMC::move_in_place(RandomNumberGenerator &rng,
                                              Particle &particle) const
{
  particle = this->move(rng, particle);
}

void ConditionalImportanceMCMC::move_in_place(RandomNumberGenerator &rng,
                                              Particle &particle,
                                              Particle &scratch) const
{
  particle = this->move(rng, particle);
}

void ConditionalImportanceMCMC::adaptive_move_in_place(RandomNumberGenerator &rng,
                                                       Particle &particle,
                                                       Particle &scratch)
{
  particle = this->move(rng, particle);
}

Particle ConditionalImportanceMCMC::subsample_move(RandomNumberGenerator &rng,
                                                   const Particle &particle) const
{
  Rcpp::stop("conditional_is with subsampling is not available.");
}

// (unbiased MCMC, unbiased-mcmc.md UM-15)

bool ConditionalImportanceMCMC::can_couple(std::string &why) const
{
  // by exact class, as the other moves
  if (typeid(*this) != typeid(ConditionalImportanceMCMC))
    return MCMC::can_couple(why);
  if (this->adapts())
  {
    why = "the move adapts as the chain runs; the kernel of a coupled pair must stay the same";
    return false;
  }
  return true;
}

void ConditionalImportanceMCMC::check_coupled_start(const Particle &x) const
{
  // (UM-16) factors reading u that are estimates: each candidate draws its
  // own, from the factors' sources, which the coupled step gives both chains
  // in common; the kinds conditional_is does not take are refused here, at
  // the start of the pair, not in its first step
  const std::vector<size_t> estimated = this->candidates.estimated_factors(x);
  if (!estimated.empty() && this->by_element)
    Rcpp::stop("conditional_is(" + this->candidates.get_variable() + ", …, by = element): factor " + std::to_string(estimated[0] + 1) +
               ", which reads " + this->candidates.get_variable() + ", is an estimate, which reads all of " + this->candidates.get_variable() +
               " (not one element at a time); use by = block.");
}

void ConditionalImportanceMCMC::coupled_move_in_place(RandomNumberGenerator &rng,
                                                      Particle &x,
                                                      Particle &y,
                                                      Particle &scratch_x,
                                                      Particle &scratch_y) const
{
  // one stream for both chains' candidates and draws (common random numbers);
  // Y's coupled indices from a stream of their own; (UM-16) the estimates of
  // factors reading u, made for each candidate, from the same sources in both
  // chains (as the Metropolis-Hastings coupled step's), and from new ones after
  const size_t seed = size_t(rng());
  CoupledCategoricalDraws coupled;
  coupled.generator.seed(size_t(rng()));
  EstimateStreams estimates(x);
  estimates.fresh(rng);
  RandomNumberGenerator stream_x;
  stream_x.seed(seed);
  x = this->move_coupled(stream_x, x, &coupled);
  coupled.following = true;
  estimates.repeat();
  RandomNumberGenerator stream_y;
  stream_y.seed(seed);
  y = this->move_coupled(stream_y, y, &coupled);
  estimates.fresh(rng);
}

}
