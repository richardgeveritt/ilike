#include "delayed_rejection_mcmc.h"
#include "hooks.h"
#include "vector_factor_variables.h"
#include "likelihood_estimator_output.h"
#include "proposal_kernel.h"
#include "distributions.h"
#include "zero_target.h"
#include "mcmc_adaptor.h"
#include "gaussian_proposal_info.h"
#include <map>
#include <tuple>
#include <functional>

namespace ilike
{

DelayedRejectionMCMC::DelayedRejectionMCMC()
:MetropolisHastingsMCMC()
{
}

DelayedRejectionMCMC::DelayedRejectionMCMC(size_t number_of_iterations_in, ProposalKernel* first_in, const std::vector<ProposalKernel*> &later_in)
:MetropolisHastingsMCMC(number_of_iterations_in, first_in)
{
  for (ProposalKernel* q : later_in)
    this->later.push_back(std::unique_ptr<ProposalKernel>(q));
}

DelayedRejectionMCMC::DelayedRejectionMCMC(MCMCTermination* termination_in, ProposalKernel* first_in, const std::vector<ProposalKernel*> &later_in)
:MetropolisHastingsMCMC(termination_in, first_in)
{
  for (ProposalKernel* q : later_in)
    this->later.push_back(std::unique_ptr<ProposalKernel>(q));
}

DelayedRejectionMCMC::~DelayedRejectionMCMC()
{
}

DelayedRejectionMCMC::DelayedRejectionMCMC(const DelayedRejectionMCMC &another)
:MetropolisHastingsMCMC(another)
{
  this->make_copy(another);
}

void DelayedRejectionMCMC::operator=(const DelayedRejectionMCMC &another)
{
  if (this == &another)
    return;
  MetropolisHastingsMCMC::operator=(another);
  this->make_copy(another);
}

Kernel* DelayedRejectionMCMC::duplicate() const
{
  return new DelayedRejectionMCMC(*this);
}

MCMC* DelayedRejectionMCMC::mcmc_duplicate() const
{
  return new DelayedRejectionMCMC(*this);
}

MetropolisHastingsMCMC* DelayedRejectionMCMC::metropolis_hastings_mcmc_duplicate() const
{
  return new DelayedRejectionMCMC(*this);
}

void DelayedRejectionMCMC::make_copy(const DelayedRejectionMCMC &another)
{
  this->later.clear();
  for (const auto &q : another.later)
    this->later.push_back(std::unique_ptr<ProposalKernel>(q->proposal_kernel_duplicate()));
}

// log(1 - exp(l)), l <= 0
static double log1m_exp(double l)
{
  if (l == -arma::datum::inf)
    return 0.0;
  if (l > -0.693147)
    return std::log(-std::expm1(l));
  return std::log1p(-std::exp(l));
}

// (C542, mcmc-kernels.md L3) k stages (Tierney & Mira 1999; Green & Mira
// 2001), each q_j depending only on its start. For a path z_0, …, z_j of the
// points visited (z_0 the start), the stage-j acceptance is
//   alpha_j(z_0, …, z_j) = min{1, pi(z_j) prod_{i=1}^{j} q_i(z_j, z_{j-i}) prod_{i<j} [1 - alpha_i(z_j, …, z_{j-i})]
//                              / (pi(z_0) prod_{i=1}^{j} q_i(z_0, z_i) prod_{i<j} [1 - alpha_i(z_0, …, z_i)])},
// the reverse path proposing the same points in reverse order. The recursion
// needs only pi at the points visited and the proposals' densities among
// them (no new target evaluations), over the contiguous paths both ways:
// memoised. With two stages it is C517's formula, with the same random numbers.
Particle DelayedRejectionMCMC::move(RandomNumberGenerator &rng,
                                    const Particle &particle) const
{
  return this->run_stages(rng, particle, NULL, NULL);
}

// the stages; first_acceptance and first_proposed (if not NULL) receive the
// first stage's acceptance probability and point, for DRAM's adaptation
Particle DelayedRejectionMCMC::run_stages(RandomNumberGenerator &rng, const Particle &particle,
                                          double* first_acceptance, Particle* first_proposed) const
{
  const Index* index = this->index.get();
  const Index* new_outputs = this->get_new_outputs_index(index);
  std::vector<const ProposalKernel*> q(1, this->proposal.get());
  for (const auto &later : this->later)
    q.push_back(later.get());
  // the points visited (0: x) and their log targets
  std::vector<Particle> points(1, particle);
  std::vector<double> log_pi(1, nan_as_zero_target(particle.get_cached_likelihoods(index))); // (C572)
  // log q_i(a -> b), memoised
  std::map<std::tuple<size_t, size_t, size_t>, double> log_q_memo;
  auto log_q = [&](size_t i, size_t a, size_t b) -> double {
    const auto key = std::make_tuple(i, a, b);
    auto found = log_q_memo.find(key);
    if (found != log_q_memo.end())
      return found->second;
    double l = q[i - 1]->evaluate_kernel(points[b], points[a]);
    if (std::isnan(l))
      l = -arma::datum::inf;
    log_q_memo[key] = l;
    return l;
  };
  std::map<std::vector<size_t>, double> alpha_memo;
  std::function<double(const std::vector<size_t>&)> log_alpha = [&](const std::vector<size_t> &path) -> double {
    auto found = alpha_memo.find(path);
    if (found != alpha_memo.end())
      return found->second;
    const size_t j = path.size() - 1;
    const size_t z0 = path.front(), zj = path.back();
    double value;
    if (log_pi[zj] == -arma::datum::inf)
      value = -arma::datum::inf;
    else if (log_pi[z0] == -arma::datum::inf)
      value = 0.0; // (leaving a point of zero target)
    else
    {
      double r = log_pi[zj] - log_pi[z0];
      for (size_t i = 1; i <= j; ++i)
        r += log_q(i, zj, path[j - i]) - log_q(i, z0, path[i]);
      for (size_t i = 1; (i < j) && std::isfinite(r); ++i)
      {
        std::vector<size_t> forward(path.begin(), path.begin() + i + 1);
        std::vector<size_t> reverse;
        for (size_t m = 0; m <= i; ++m)
          reverse.push_back(path[j - m]);
        const double reverse_rejected = log1m_exp(log_alpha(reverse));
        if (reverse_rejected == -arma::datum::inf)
        {
          r = -arma::datum::inf; // (the reverse path would have stopped earlier: alpha_j = 0)
          break;
        }
        r += reverse_rejected - log1m_exp(log_alpha(forward));
      }
      value = std::isnan(r) ? -arma::datum::inf : std::min(0.0, r);
    }
    alpha_memo[path] = value;
    return value;
  };

  std::vector<size_t> path(1, 0);
  for (size_t stage = 1; stage <= q.size(); ++stage)
  {
    points.push_back(q[stage - 1]->move(rng, particle, new_outputs));
    // (C3600) correlated estimates: with numbers made from the current
    // point's, u_i ~ K(. | u), the ratio of stage 2 would need
    // K(u_1 | u_2)/K(u_1 | u), which is not 1 and can be 0. So every stage's
    // estimate has fresh numbers, whose density cancels
    VectorFactorVariables* outputs = dynamic_cast<VectorFactorVariables*>(points.back().factor_variables.get());
    if (outputs != NULL)
      outputs->renew_random_numbers(new_outputs, points.back().parameters);
    log_pi.push_back(nan_as_zero_target(points.back().evaluate_likelihoods(index))); // (C572)
    path.push_back(stage);
    double l;
    double log_u;
    if (stage == 1)
    {
      l = log_alpha(path);
      log_u = std::log(runif(rng));
      if (first_acceptance != NULL)
        *first_acceptance = std::exp(l);
      if (first_proposed != NULL)
        *first_proposed = points.back();
    }
    else
    {
      log_u = std::log(runif(rng));
      l = log_alpha(path);
    }
    if (log_u < l)
    {
      Particle accepted = points.back();
      accepted.set_acceptance(q[0], true);
      this->refresh_cut_factors(accepted);
      this->check_carried_over_factors(accepted, index);
      return accepted;
    }
  }
  return particle;
}

void DelayedRejectionMCMC::move_in_place(RandomNumberGenerator &rng, Particle &particle) const
{
  particle = this->move(rng, particle);
}

void DelayedRejectionMCMC::move_in_place(RandomNumberGenerator &rng, Particle &particle, Particle &scratch) const
{
  particle = this->move(rng, particle);
}

// (C545, mcmc-kernels.md F3) DRAM: q1's adaptor from the first stage (its
// point and acceptance probability), then each later stage's covariance
// gamma_j times q1's, gamma_j = (s_j tr C_j) / (s_1 tr C_1) at the first adaptation
void DelayedRejectionMCMC::adaptive_move_in_place(RandomNumberGenerator &rng, Particle &particle, Particle &scratch)
{
  this->proposal->prepare_mcmc_adaptation();
  const Particle before = particle;
  Particle first;
  double first_acceptance = 0.0;
  particle = this->run_stages(rng, particle, &first_acceptance, &first);
  AdaptationStep step;
  step.previous = &before;
  step.proposed = &first;
  step.current = &particle;
  step.acceptance_probability = first_acceptance;
  step.rng = &rng;
  this->proposal->mcmc_adapt(step);
  if (this->adapted_variable.empty())
    return;
  GaussianProposalInfo* info1 = this->proposal->get_gaussian_proposal_info(this->adapted_variable);
  if (info1 == NULL)
    return;
  auto size_of = [](GaussianProposalInfo* info) { return info->get_double_scale()*arma::trace(info->get_covariance())/double(info->get_covariance().n_rows); };
  if (this->gammas.empty())
    for (const auto &q : this->later)
    {
      GaussianProposalInfo* info = q->get_gaussian_proposal_info(this->adapted_variable);
      this->gammas.push_back((info == NULL) ? -1.0 : size_of(info)/size_of(info1));
    }
  for (size_t j = 0; j < this->later.size(); ++j)
  {
    GaussianProposalInfo* info = this->later[j]->get_gaussian_proposal_info(this->adapted_variable);
    if ((info == NULL) || !(this->gammas[j] > 0.0))
      continue;
    // q_j's scale kept: its covariance gamma_j s_1 C_1 / s_j
    info->set_covariance((this->gammas[j]*info1->get_double_scale()/info->get_double_scale())*info1->get_covariance());
  }
}

Particle DelayedRejectionMCMC::subsample_move(RandomNumberGenerator &rng, const Particle &particle) const
{
  ilike::stop("delayed_rejection with subsampling is not available.");
}

void DelayedRejectionMCMC::set_index(Index* index_in)
{
  MetropolisHastingsMCMC::set_index(index_in);
  for (const auto &q : this->later)
    q->set_index(index_in);
}

void DelayedRejectionMCMC::set_index_if_null(Index* index_in)
{
  MetropolisHastingsMCMC::set_index_if_null(index_in);
  for (const auto &q : this->later)
    q->set_index_if_null(index_in);
}

void DelayedRejectionMCMC::set_proposal_parameters(Parameters* proposal_parameters_in)
{
  MetropolisHastingsMCMC::set_proposal_parameters(proposal_parameters_in);
  for (const auto &q : this->later)
    q->set_proposal_parameters(proposal_parameters_in);
}

std::vector<const ProposalKernel*> DelayedRejectionMCMC::get_proposals() const
{
  std::vector<const ProposalKernel*> proposals = MetropolisHastingsMCMC::get_proposals();
  for (const auto &q : this->later)
  {
    std::vector<const ProposalKernel*> more = q->get_proposals();
    proposals.insert(proposals.end(), more.begin(), more.end());
  }
  return proposals;
}

}
