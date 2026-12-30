#include <algorithm>
#include "hooks.h"
#include "split_merge_mcmc.h"
#include "smc_generic.h"
#include "particle.h"
#include "index.h"
#include "latent_candidates.h"
#include "distributions.h"

namespace ilike
{

SplitMergeMCMC::SplitMergeMCMC()
:MetropolisHastingsMCMC()
{
}

SplitMergeMCMC::SplitMergeMCMC(size_t number_of_iterations_in, ProposalKernel* proposal_in, const std::string &variable_in,
                               size_t labels_in, size_t anchors_in, bool anneal_in, SMCGeneric* sampler_in)
:MetropolisHastingsMCMC(number_of_iterations_in, proposal_in), variable(variable_in), labels(labels_in),
 anchors(anchors_in), anneal(anneal_in), sampler(sampler_in)
{
}

SplitMergeMCMC::SplitMergeMCMC(MCMCTermination* termination_in, ProposalKernel* proposal_in, const std::string &variable_in,
                               size_t labels_in, size_t anchors_in, bool anneal_in, SMCGeneric* sampler_in)
:MetropolisHastingsMCMC(termination_in, proposal_in), variable(variable_in), labels(labels_in),
 anchors(anchors_in), anneal(anneal_in), sampler(sampler_in)
{
}

SplitMergeMCMC::~SplitMergeMCMC()
{
}

SplitMergeMCMC::SplitMergeMCMC(const SplitMergeMCMC &another)
:MetropolisHastingsMCMC(another)
{
  this->make_copy(another);
}

void SplitMergeMCMC::operator=(const SplitMergeMCMC &another)
{
  if (this == &another)
    return;
  MetropolisHastingsMCMC::operator=(another);
  this->make_copy(another);
}

void SplitMergeMCMC::make_copy(const SplitMergeMCMC &another)
{
  this->variable = another.variable;
  this->labels = another.labels;
  this->anchors = another.anchors;
  this->anneal = another.anneal;
  this->sampler = another.sampler;
}

Kernel* SplitMergeMCMC::duplicate() const
{
  return new SplitMergeMCMC(*this);
}

MCMC* SplitMergeMCMC::mcmc_duplicate() const
{
  return new SplitMergeMCMC(*this);
}

MetropolisHastingsMCMC* SplitMergeMCMC::metropolis_hastings_mcmc_duplicate() const
{
  return new SplitMergeMCMC(*this);
}

void SplitMergeMCMC::set_resampling_scheme(ResamplingScheme scheme_in)
{
  this->sampler.for_each([&](SMCGeneric &one) { one.set_resampling_scheme(scheme_in, true); });
}

Particle SplitMergeMCMC::move(RandomNumberGenerator &rng,
                              const Particle &particle) const
{
  const std::string who = "conditional_smc(" + this->variable + ", …, sequence = split_merge())";
  if (!this->sampler)
    ilike::stop(who + ": the move's sampler was not built.");
  const arma::mat* found = static_cast<const Parameters&>(particle.parameters).find_vector(this->variable);
  if (found == NULL)
    ilike::stop(who + ": " + this->variable + " has no value (initial_values).");
  const arma::mat z = *found;
  const size_t n = z.n_elem;
  if (n < 2)
    ilike::stop(who + ": " + this->variable + " has fewer than two points.");
  const double K = double(this->labels);
  for (size_t i = 0; i < n; ++i)
    if ((z(i) < 1.0) || (z(i) > K) || (z(i) != std::floor(z(i))))
      ilike::stop(who + ": " + this->variable + "[" + std::to_string(i + 1) + "] = " + std::to_string(z(i)) +
                 " is not one of the labels 1, …, " + std::to_string(this->labels) + ".");

  if (this->anchors > n)
    ilike::stop(who + ": " + std::to_string(this->anchors) + " anchors, but " + this->variable + " has " + std::to_string(n) + " points.");
  auto uniform_index = [&rng](size_t m) {
    size_t k = size_t(std::floor(runif(rng)*double(m)));
    return std::min(k, m - 1);
  };
  // the anchors: an ordered tuple of A distinct points, uniformly (each the
  // k-th of the points not yet chosen, in increasing order)
  std::vector<size_t> anchor(this->anchors);
  {
    std::vector<size_t> remaining(n);
    for (size_t i = 0; i < n; ++i)
      remaining[i] = i;
    for (size_t k = 0; k < this->anchors; ++k)
    {
      const size_t at = uniform_index(n - k);
      anchor[k] = remaining[at];
      remaining.erase(remaining.begin() + at);
    }
  }
  // the anchors' distinct labels, in the order of the anchors; s̄ the points
  // holding one of them
  std::vector<double> held;
  for (size_t a : anchor)
    if (std::find(held.begin(), held.end(), z(a)) == held.end())
      held.push_back(z(a));
  std::vector<char> in_s(n, 0);
  for (size_t i = 0; i < n; ++i)
    in_s[i] = (std::find(held.begin(), held.end(), z(i)) != held.end());
  // the labels no point outside s̄ uses
  std::vector<char> used(this->labels + 1, 0);
  for (size_t i = 0; i < n; ++i)
    if (!in_s[i])
      used[size_t(z(i))] = 1;
  std::vector<double> free_labels;
  for (size_t k = 1; k <= this->labels; ++k)
    if (!used[k])
      free_labels.push_back(double(k));
  // the labels of the blocks in the order they form: the anchors' own, then
  // the smallest free labels, up to A (fewer when too few are free: the
  // restricted set then lacks the partitions needing more; the labels are
  // drawn again after the run)
  std::vector<double> block_labels = held;
  for (double k : free_labels)
  {
    if (block_labels.size() >= this->anchors)
      break;
    if (std::find(block_labels.begin(), block_labels.end(), k) == block_labels.end())
      block_labels.push_back(k);
  }
  // all the anchors in one block and no label free: the restricted set is
  // that state alone
  if (block_labels.size() == 1)
  {
    Particle same = particle;
    same.set_acceptance(this->proposal.get(), false);
    return same;
  }
  // s̄ in its order: the anchors, then the others in a uniformly random order
  std::vector<size_t> others;
  for (size_t i = 0; i < n; ++i)
    if (in_s[i] && (std::find(anchor.begin(), anchor.end(), i) == anchor.end()))
      others.push_back(i);
  for (size_t k = others.size(); k > 1; --k)
    std::swap(others[k - 1], others[uniform_index(k)]);
  const size_t A = this->anchors;
  const size_t m = others.size() + A;
  arma::rowvec order(m);
  for (size_t k = 0; k < A; ++k)
    order(k) = double(anchor[k] + 1);
  for (size_t k = 0; k < others.size(); ++k)
    order(k + A) = double(others[k] + 1);

  // the run's points: the chain's variables, the order and the labels
  Parameters point;
  for (auto v = particle.parameters.vector_begin(); v != particle.parameters.vector_end(); ++v)
    point[v->first] = *v->second.first;
  point[SplitMergeMCMC::order_variable(this->variable)] = arma::mat(order);
  point[SplitMergeMCMC::labels_variable(this->variable)] = arma::mat(arma::rowvec(block_labels));
  std::vector<Parameters> points;
  for (size_t i = 0; i < this->sampler.get()->get_number_of_particles(); ++i)
    points.push_back(point.deep_copy());
  std::vector<Parameters> reference(m, point);
  // the schedule: the step t = 1, …, m; annealed (the paper's §3.4), also
  // the anchors' step min(t, A) and the power ζ_t − 1 of the anchors' copy of
  // the closed forms, ζ_t = (t − A)/(m − A) after the anchors and 0 before,
  // so the targets are 1 up to the anchors and the model's at t = m; with
  // s̄ the anchors alone (m = A) no annealing (power 0)
  std::vector<Parameters> schedule(m);
  for (size_t k = 0; k < m; ++k)
  {
    const size_t t = k + 1;
    schedule[k][SplitMergeMCMC::count_variable(this->variable)] = double(t);
    if (this->anneal)
    {
      schedule[k][SplitMergeMCMC::anchor_count_variable(this->variable)] = double(std::min(t, A));
      const double zeta = (m == A) ? 1.0 : ((t <= A) ? 0.0 : double(t - A)/double(m - A));
      schedule[k][SplitMergeMCMC::power_variable(this->variable)] = zeta - 1.0;
    }
  }
  // (the run's random numbers: a stream of its own, as conditional_smc's)
  RandomNumberGenerator local_rng(rng);
  size_t local_seed = size_t(rng());
  local_rng.seed(local_seed);
  arma::mat drawn;
  {
    // (the chosen particle points at the leased sampler's factors: dropped
    // before another thread may have the sampler)
    SamplerPool<SMCGeneric>::Lease lease(this->sampler);
    lease->redirect_random_numbers(&local_rng, &local_seed);
    const Particle chosen = lease->run_given(local_rng, points, schedule, reference);
    drawn = chosen.parameters[this->variable];
  }

  // (T1b-Q4) the blocks' labels drawn uniformly among the free ones,
  // distinct: the blocks in the order of the anchors, each label the k-th of
  // those not yet given, in increasing order
  {
    std::vector<double> old_labels, new_labels;
    std::vector<double> remaining = free_labels;
    for (size_t a : anchor)
      if (std::find(old_labels.begin(), old_labels.end(), drawn(a)) == old_labels.end())
      {
        old_labels.push_back(drawn(a));
        const size_t at = uniform_index(remaining.size());
        new_labels.push_back(remaining[at]);
        remaining.erase(remaining.begin() + at);
      }
    for (size_t k = 0; k < m; ++k)
    {
      const size_t i = size_t(order(k)) - 1;
      const size_t b = std::find(old_labels.begin(), old_labels.end(), drawn(i)) - old_labels.begin();
      if (b == old_labels.size())
        ilike::stop(who + ": point " + std::to_string(i + 1) + " ended in a block holding no anchor.");
      drawn(i) = new_labels[b];
    }
  }
  if (arma::approx_equal(drawn, z, "absdiff", 0.0))
  {
    Particle same = particle;
    same.set_acceptance(this->proposal.get(), false);
    return same;
  }
  Particle moved = particle;
  moved.parameters.overwrite_variable(this->variable, drawn);
  moved.evaluate_likelihoods(this->index.get());
  LatentCandidates::remake_stores(moved);
  moved.set_acceptance(this->proposal.get(), true);
  return moved;
}

void SplitMergeMCMC::move_in_place(RandomNumberGenerator &rng,
                                   Particle &particle) const
{
  particle = this->move(rng, particle);
}

void SplitMergeMCMC::move_in_place(RandomNumberGenerator &rng,
                                   Particle &particle,
                                   Particle &scratch) const
{
  particle = this->move(rng, particle);
}

void SplitMergeMCMC::adaptive_move_in_place(RandomNumberGenerator &rng,
                                            Particle &particle,
                                            Particle &scratch)
{
  particle = this->move(rng, particle);
}

Particle SplitMergeMCMC::subsample_move(RandomNumberGenerator &rng,
                                        const Particle &particle) const
{
  ilike::stop("conditional_smc(…, sequence = split_merge()) with subsampling is not available.");
}

}
