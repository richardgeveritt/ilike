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
      changed = changed || (chosen[t] != 0);
    }
    if (changed)
      this->candidates.install(moved, points, chosen);
  }
  else if (!estimated.empty())
  {
    std::vector<Particle> trials;
    const arma::rowvec log_weights = this->candidates.block_log_weights_with_estimates(particle, points, estimated, trials);
    const size_t k = LatentCandidates::draw_from(rng, log_weights);
    if (k != 0)
    {
      changed = true;
      moved = std::move(trials[k]);
    }
  }
  else
  {
    const arma::rowvec log_weights = this->candidates.block_log_weights(particle, points);
    const size_t k = LatentCandidates::draw_from(rng, log_weights);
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

}
