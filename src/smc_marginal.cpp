#include <numeric>
#include "hooks.h"
#include "smc_marginal.h"
#include "smc_mcmc_move.h"
#include "smc_output.h"
#include "smc_criterion.h"
#include "smc_termination.h"
#include "utils.h"
#include "parameter_particle_simulator.h"
#include "sequential_smc_worker.h"
#include "move_output.h"
#include "single_point_move_output.h"
#include "vector_factors.h"
#include "factor_variables.h"
#include "independent_proposal_kernel.h"
#include "chunk_parallel.h"
#include "gaussian_random_walk_proposal_kernel.h"
#include "langevin_proposal_kernel.h"

namespace ilike
{
SMCMarginal::SMCMarginal()
:SMCGeneric()
{
}

SMCMarginal::SMCMarginal(RandomNumberGenerator* rng_in,
                         size_t* seed_in,
                         Data* data_in,
                         const Parameters &algorithm_parameters,
                         size_t number_of_particles_in,
                         size_t lag_in,
                         ProposalKernel* kernel_in,
                         SMCCriterion* adaptive_resampling_in,
                         SMCCriterion* adaptive_target_in,
                         size_t number_of_bisections_in,
                         SMCTermination* termination_in,
                         const std::vector<std::string> &sequence_variables_in,
                         const std::vector<std::vector<double>> &schedules_in,
                         const std::vector<LikelihoodEstimator*> &likelihood_estimators_in,
                         IndependentProposalKernel* proposal_in,
                         Index* without_cancelled_index,
                         const Index* full_index,
                         bool proposal_is_evaluated_in,
                         const std::string &results_name_in)
:SMCGeneric(rng_in, seed_in, data_in, algorithm_parameters, number_of_particles_in, lag_in, kernel_in, NULL,
            adaptive_resampling_in, adaptive_target_in, number_of_bisections_in, termination_in,
            sequence_variables_in, schedules_in, likelihood_estimators_in, proposal_in,
            without_cancelled_index, full_index, proposal_is_evaluated_in, results_name_in)
{
}

SMCMarginal::SMCMarginal(const SMCMarginal &another)
:SMCGeneric(another), moved_variables(another.moved_variables), check_moved(another.check_moved)
{
}

SMCMarginal::~SMCMarginal(void)
{
}

void SMCMarginal::operator=(const SMCMarginal &another)
{
  if(this == &another)
    return;
  SMCGeneric::operator=(another);
  this->moved_variables = another.moved_variables;
  this->check_moved = another.check_moved;
}

SMC* SMCMarginal::smc_duplicate() const
{
  return( new SMCMarginal(*this));
}

LikelihoodEstimator* SMCMarginal::duplicate() const
{
  return( new SMCMarginal(*this));
}

std::string SMCMarginal::unmoved_message(const std::string &who, const std::string &left)
{
  return who + ": the kernel must move every variable of the model, since the weights are over the mixture of the kernel from every "
         "particle; it does not move " + left + ". Use one kernel on all of them, kernel = mvnorm_rw([a, b], ...), or weighting = "
         "backward or SMC with MCMC moves, which take a kernel or moves on some of them.";
}

double SMCMarginal::correct_to_previous_target(SMCOutput* current_state)
{
  Particles &current = current_state->back();
  Particles &previous = *(current_state->end()-2);
  const size_t n = current.size();
  const size_t m = previous.size();
  if (this->check_moved && (m > 1))
  {
    this->check_moved = false;
    const Parameters &first = previous[0]->back().parameters, &second = previous[1]->back().parameters;
    std::string left;
    for (auto i = first.vector_begin(); i != first.vector_end(); ++i)
    {
      // (not the outer parameters or the schedule's variables, which are fixed)
      if (i->second.second || this->moved_variables.count(i->first))
        continue;
      const arma::mat* other = second.find_vector(i->first);
      if ((other != NULL) && (arma::size(*other) == arma::size(*i->second.first)) && arma::any(arma::vectorise(*other != *i->second.first)))
        left += (left.empty() ? "" : ", ") + i->first;
    }
    if (!left.empty())
      ilike::stop(unmoved_message(this->who(), left));
  }
  // the mixture's weights: the previous generation's own normalised weights,
  // before its resampling (which only chose the ancestors)
  const arma::colvec &w = previous.normalised_log_weights;
  arma::colvec c(n);
  // 1. each particle's value at the previous target (O(P) evaluations,
  // sequential: the factors may not support several threads)
  std::vector<size_t> rows; // the particles whose mixture density is needed
  rows.reserve(n);
  for (size_t i = 0; i < n; ++i)
  {
    Particle &particle = current[i]->back();
    // the factors that cancel in the sequence's weights (the prior): here
    // the particles come from the mixture, not the prior, so they are part
    // of π_{t−1}. Evaluated first, in evaluate_new_generation: outside the
    // prior's support the weight is 0 and nothing else is evaluated
    double cancelled = this->cancelled_values[i];
    if (cancelled == -arma::datum::inf)
    {
      particle.previous_target_evaluated = -arma::datum::inf;
      c[i] = -arma::datum::inf;
      continue;
    }
    // the others at the current (previous) target: the schedule holds ν_{t−1}
    double sequence_part = particle.evaluate_smcadaptive_part_given_smcfixed_likelihoods(this->index.get());
    particle.previous_target_evaluated = sequence_part;
    c[i] = current.previous_normalised_log_weights[i] + cancelled + sequence_part;
    rows.push_back(i);
  }
  // 2. the mixture, log q(θ′_i) = log Σ_j w_j K(θ′_i | θ_j), the O(P²) part.
  // Each row depends only on θ′_i and the previous generation, and the kernel
  // is only read, so rows are computed in chunks, in parallel threads when
  // parallel = TRUE; every row is the same sum in the same order, so the
  // results do not depend on the threads or the chunks. The first row is
  // computed before the threads start: a kernel with a transform keeps each
  // point's transformed parameters in the point, and this fills them in for
  // every point of the previous generation, which the threads then only read
  // (each thread writes only to its own rows' points).
  arma::colvec log_mixture(n);
  auto mixture_rows = [&](size_t first, size_t last)
  {
    arma::colvec terms(m);
    for (size_t r = first; r < last; ++r)
    {
      const size_t i = rows[r];
      const Particle &particle = current[i]->back();
      for (size_t j = 0; j < m; ++j)
        terms[j] = w[j] + this->proposal_kernel->evaluate_kernel(particle, previous[j]->back());
      log_mixture[i] = log_sum_exp(terms);
    }
  };
  const size_t number_of_rows = rows.size();
  // (C2120) a Gaussian random walk (mvnorm_rw, norm_rw): log K(θ′ | θ) =
  // a − ||W(θ′ − θ)||²/2, W the whitening of the kernel's covariance. Every
  // point is whitened once (O(P d²)), and each pair is then a plain sum of
  // d squared differences in flat arrays: no Particle, no lookups or
  // allocations per pair. The values differ from the per-pair evaluation
  // (which computes (θ′ − θ)ᵀ Σ⁻¹ (θ′ − θ)) in the last bits only. The
  // differences are taken directly (not ||a||² + ||b||² − 2a·b, which would
  // lose precision far from the origin), and without BLAS, so each value is
  // the same whatever the chunks or threads.
  // (C2130) the same for a Langevin kernel, N(θ′; c(θ), t(θ)² s C), c the
  // drift (computed once per point of the previous generation, sequentially:
  // it reads the gradient there) and t the point's own multiplier of the step
  // (1 without): the centres are whitened in place of the points, and the
  // squared distance divided by t_j². (For a random walk the factor is
  // exactly 1 and the constant the same for every j: the values of C2120.)
  const GaussianRandomWalkProposalKernel* random_walk = dynamic_cast<const GaussianRandomWalkProposalKernel*>(this->proposal_kernel.get());
  const LangevinProposalKernel* langevin = dynamic_cast<const LangevinProposalKernel*>(this->proposal_kernel.get());
  std::vector<std::string> variables;
  std::vector<arma::mat> whitening;
  double log_constant = 0.0;
  bool whitened = (number_of_rows > 0) && (m > 0) &&
    (((random_walk != NULL) && random_walk->gaussian_whitening(previous[0]->back().parameters, variables, whitening, log_constant)) ||
     ((langevin != NULL) && langevin->gaussian_whitening(previous[0]->back().parameters, variables, whitening, log_constant)));
  arma::mat Z, U; // the whitened points (the previous generation's: their centres), one column each
  arma::colvec constants, inverse_tunings; // each j's log normalising constant and 1/t_j²
  if (whitened)
  {
    arma::uword D = 0;
    for (const arma::mat &W : whitening)
      D = D + W.n_rows;
    Z.set_size(D, number_of_rows);
    U.set_size(D, m);
    constants.set_size(m);
    constants.fill(log_constant);
    inverse_tunings.ones(m);
    auto store = [&](size_t v, const arma::colvec &x, double* out, arma::uword &k) -> bool
    {
      if (x.n_elem != whitening[v].n_cols)
        return false;
      arma::colvec z = whitening[v]*x;
      std::copy(z.begin(), z.end(), out + k);
      k = k + z.n_elem;
      return true;
    };
    auto whiten = [&](const Parameters &parameters, double* out) -> bool
    {
      arma::uword k = 0;
      for (size_t v = 0; v < variables.size(); ++v)
        if (!store(v, parameters.get_colvec(variables[v]), out, k))
          return false;
      return true;
    };
    for (size_t j = 0; (j < m) && whitened; ++j)
    {
      if (langevin == NULL)
      {
        whitened = whiten(previous[j]->back().parameters, U.colptr(j));
        continue;
      }
      arma::uword k = 0;
      double tuning_squared = 1.0;
      for (size_t v = 0; (v < variables.size()) && whitened; ++v)
        whitened = store(v, langevin->step_centre(previous[j]->back(), variables[v], tuning_squared), U.colptr(j), k);
      if (tuning_squared != 1.0)
      {
        inverse_tunings[j] = 1.0/tuning_squared;
        constants[j] = log_constant - 0.5*double(D)*std::log(tuning_squared);
      }
    }
    for (size_t r = 0; (r < number_of_rows) && whitened; ++r)
      whitened = whiten(current[rows[r]]->back().parameters, Z.colptr(r));
  }
  auto whitened_rows = [&](size_t first, size_t last)
  {
    arma::colvec terms(m);
    const arma::uword D = Z.n_rows;
    for (size_t r = first; r < last; ++r)
    {
      const double* z = Z.colptr(r);
      for (size_t j = 0; j < m; ++j)
      {
        const double* u = U.colptr(j);
        double q = 0.0;
        for (arma::uword k = 0; k < D; ++k)
        {
          const double difference = z[k] - u[k];
          q = q + difference*difference;
        }
        terms[j] = w[j] + (constants[j] - 0.5*(q*inverse_tunings[j]));
      }
      log_mixture[rows[r]] = log_sum_exp(terms);
    }
  };
  if (whitened)
  {
    const size_t B = std::max<size_t>(1, size_t(65536)/m);
    const size_t K = (number_of_rows + B - 1)/B;
    run_chunk_groups(0, K, this->parallel, this->number_of_threads,
                     [&](size_t group, size_t first_chunk, size_t end_chunk)
                     {
                       whitened_rows(first_chunk*B, std::min(number_of_rows, end_chunk*B));
                     });
  }
  else if (number_of_rows > 0)
  {
    mixture_rows(0, 1);
    // rows per chunk: about 2^16 kernel evaluations a chunk (any choice gives
    // the same results)
    const size_t B = std::max<size_t>(1, size_t(65536)/std::max<size_t>(m, 1));
    const size_t K = (number_of_rows - 1 + B - 1)/B;
    run_chunk_groups(0, K, this->parallel, this->number_of_threads,
                     [&](size_t group, size_t first_chunk, size_t end_chunk)
                     {
                       mixture_rows(1 + first_chunk*B, std::min(number_of_rows, 1 + end_chunk*B));
                     });
  }
  for (size_t r = 0; r < number_of_rows; ++r)
    c[rows[r]] = c[rows[r]] - log_mixture[rows[r]];
  double log_estimate = log_sum_exp(c);
  if (log_estimate == -arma::datum::inf)
  {
    current.previous_normalised_log_weights = c;
    return log_estimate; // (all zero: see SMCGeneric::run_steps)
  }
  current.previous_normalised_log_weights = c - log_estimate;
  return log_estimate;
}

}
