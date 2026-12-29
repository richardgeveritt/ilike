#include "smc_estimator_record.h"
#include "hooks.h"
#include "move_output.h"
#include "vector_factor_variables.h"
#include "level_set_likelihood_estimator.h"
#include "utils.h"
#include "annealed_likelihood_estimator.h"
#include "annealed_likelihood_estimator_output.h"

namespace ilike
{

double level_set_objective_of(const Particle &particle)
{
  const VectorFactorVariables* factors = dynamic_cast<const VectorFactorVariables*>(particle.factor_variables.get());
  if (factors == NULL)
    return arma::datum::nan;
  for (size_t i = 0; i < factors->number_of_outputs(); ++i)
  {
    const LevelSetLikelihoodEstimatorOutput* output = dynamic_cast<const LevelSetLikelihoodEstimatorOutput*>(factors->get_output(i));
    if (output != NULL)
      return output->objective();
  }
  return arma::datum::nan;
}

void NestedSamplingRecord::reset()
{
  this->points.clear();
  this->log_weights.clear();
  this->log_likelihoods.clear();
  this->steps.clear();
  this->levels.clear();
  this->log_prior_masses.clear();
  this->log_z = -arma::datum::inf;
  this->remaining_share = arma::datum::nan;
  this->step = 0;
}

void NestedSamplingRecord::keep(const Parameters &parameters, double log_weight, double log_likelihood)
{
  for (auto i = parameters.vector_begin(); i != parameters.vector_end(); ++i)
    this->points[i->first].push_back(arma::vectorise(*i->second.first).t());
  this->log_weights.push_back(log_weight);
  this->log_likelihoods.push_back(log_likelihood);
  this->steps.push_back(this->step);
}

static double log_add(double a, double b)
{
  if (a == -arma::datum::inf)
    return b;
  if (b == -arma::datum::inf)
    return a;
  const double m = std::max(a, b);
  return m + std::log(std::exp(a - m) + std::exp(b - m));
}

void NestedSamplingRecord::after_weighting(const Particles &generation, double previous_log_normalising_constant,
                                           const Parameters &previous_schedule, const Parameters &schedule)
{
  if (generation.is_flat())
    ilike::stop("nested_sampling: a flat generation (please report this).");
  this->step = this->step + 1;
  const arma::mat* level = schedule.find_vector(this->level_variable);
  this->levels.push_back((level != NULL) ? (*level)(0) : arma::datum::nan);
  this->log_prior_masses.push_back(previous_log_normalising_constant);
  const size_t N = generation.size();
  double remaining = -arma::datum::inf;
  for (size_t i = 0; i < N; ++i)
  {
    const Particle &particle = generation[i]->back();
    const double l = level_set_objective_of(particle);
    const double log_w = generation.previous_normalised_log_weights(i);
    if (!std::isfinite(l) || (log_w == -arma::datum::inf))
      continue;
    const double term = previous_log_normalising_constant + log_w + l;
    if (generation.incremental_log_weights(i) == -arma::datum::inf)
    {
      // below the new level: its shell's posterior weight
      this->keep(particle.parameters, term, l);
      this->log_z = log_add(this->log_z, term);
    }
    else
      remaining = log_add(remaining, term);
  }
  // the paper's R_t/(R_t + Z so far)
  const double total = log_add(remaining, this->log_z);
  this->remaining_share = (total == -arma::datum::inf) ? 0.0 : std::exp(remaining - total);
}

void NestedSamplingRecord::at_end(const Particles &generation, bool moved, double log_normalising_constant)
{
  if (generation.is_flat())
    ilike::stop("nested_sampling: a flat generation (please report this).");
  this->step = this->step + 1;
  const size_t N = generation.size();
  // the final generation's normalised weights
  arma::colvec log_w = generation.previous_normalised_log_weights;
  if (!moved && (generation.incremental_log_weights.n_elem == N))
  {
    log_w = log_w + generation.incremental_log_weights;
    log_w = log_w - log_sum_exp(log_w);
  }
  for (size_t i = 0; i < N; ++i)
  {
    const Particle &particle = generation[i]->back();
    const double l = level_set_objective_of(particle);
    if (!std::isfinite(l) || !(log_w(i) > -arma::datum::inf))
      continue;
    const double term = log_normalising_constant + log_w(i) + l;
    this->keep(particle.parameters, term, l);
    this->log_z = log_add(this->log_z, term);
  }
  this->log_prior_masses.push_back(log_normalising_constant);
}

void PathSamplingRecord::after_weighting(const Particles &generation, double previous_log_normalising_constant,
                                         const Parameters &previous_schedule, const Parameters &schedule)
{
  if (generation.is_flat())
    ilike::stop("estimator = path: a flat generation (please report this).");
  const size_t N = generation.size();
  if (N == 0)
    return;
  const bool at_start = this->first_step;
  this->first_step = false;
  // the weights before and after the reweighting
  arma::colvec log_old = generation.previous_normalised_log_weights - log_sum_exp(generation.previous_normalised_log_weights);
  arma::colvec log_new = generation.previous_normalised_log_weights + generation.incremental_log_weights;
  log_new = log_new - log_sum_exp(log_new);
  // the annealed factors: their positions and powers (read at the first
  // particle's parameters with the targets' schedules)
  const Particle &first = generation[0]->back();
  const VectorFactorVariables* first_factors = dynamic_cast<const VectorFactorVariables*>(first.factor_variables.get());
  if (first_factors == NULL)
    ilike::stop("estimator = path: the particles have no factors.");
  std::vector<size_t> positions;
  std::vector<double> dp, p_old;
  // (merge keeps its own values first: the schedules' must win)
  const Parameters at_old = previous_schedule.merge(first.parameters), at_new = schedule.merge(first.parameters);
  for (size_t f = 0; f < first_factors->number_of_outputs(); ++f)
  {
    const AnnealedLikelihoodEstimatorOutput* output = dynamic_cast<const AnnealedLikelihoodEstimatorOutput*>(first_factors->get_output(f));
    if (output == NULL)
      continue;
    const AnnealedLikelihoodEstimator* estimator = dynamic_cast<const AnnealedLikelihoodEstimator*>(output->get_likelihood_estimator());
    const double change = estimator->power_at(at_new) - estimator->power_at(at_old);
    if (change != 0.0)
    {
      positions.push_back(f);
      dp.push_back(change);
      p_old.push_back(estimator->power_at(at_old));
    }
  }
  if (positions.empty())
    return;
  if (this->corrected)
    for (double d : dp)
      if (std::abs(d - dp[0]) > 1e-12*std::max(1.0, std::abs(dp[0])))
        ilike::stop("estimator = corrected_path: the annealed factors' powers change by different amounts; use estimator = path.");
  // each factor's l at each particle
  arma::mat l(N, positions.size());
  for (size_t i = 0; i < N; ++i)
  {
    const VectorFactorVariables* factors = dynamic_cast<const VectorFactorVariables*>(generation[i]->back().factor_variables.get());
    for (size_t k = 0; k < positions.size(); ++k)
    {
      const AnnealedLikelihoodEstimatorOutput* output = dynamic_cast<const AnnealedLikelihoodEstimatorOutput*>(factors->get_output(positions[k]));
      l(i, k) = output->get_inner_output()->log_likelihood;
    }
  }
  if (at_start)
  {
    // the log weight of gamma_0 (the target at the schedule's first value)
    // over the proposal: the first incremental weight, gamma_1/q, without
    // the change of the powers. A factor at log value -inf counts by its
    // power at the start only (0 if it has none there).
    arma::colvec log_start(N, arma::fill::zeros);
    double largest = 0.0;
    for (size_t i = 0; i < N; ++i)
    {
      double value = generation.incremental_log_weights(i);
      bool finite = true;
      for (size_t k = 0; k < positions.size(); ++k)
      {
        if (std::isfinite(l(i, k)))
          value -= dp[k]*l(i, k);
        else
        {
          finite = false;
          if (p_old[k] > 0.0)
            log_start(i) = -arma::datum::inf;
        }
      }
      if (finite)
        log_start(i) = value;
      if (std::isfinite(log_start(i)))
        largest = std::max(largest, std::abs(log_start(i)));
      else
        largest = arma::datum::inf;
    }
    // (0 up to rounding when the draws are from gamma_0 itself, normalised:
    // from the prior, or from a proposal whose own power falls from 1)
    if (largest > 1e-9)
    {
      log_old = log_old + log_start;
      const double log_z0 = log_sum_exp(log_old);
      if (std::isfinite(log_z0))
      {
        this->log_z += log_z0;
        this->log_z_start = log_z0;
        log_old = log_old - log_z0;
      }
      else
        ilike::stop("estimator = path: every first particle has density zero under the target at the first value of the schedule.");
    }
  }
  const arma::colvec w_old = arma::exp(log_old), w_new = arma::exp(log_new);
  // expectations over the particles with positive weight
  auto expectation = [&](const arma::colvec &w, const arma::colvec &values) {
    double total = 0.0;
    for (size_t i = 0; i < N; ++i)
      if (w(i) > 0.0)
        total += w(i)*values(i);
    return total;
  };
  double increment = 0.0;
  for (size_t k = 0; k < positions.size(); ++k)
    increment += dp[k]*0.5*(expectation(w_old, l.col(k)) + expectation(w_new, l.col(k)));
  if (this->corrected)
  {
    const arma::colvec total = arma::sum(l, 1);
    const double m_old = expectation(w_old, total), m_new = expectation(w_new, total);
    const double v_old = expectation(w_old, arma::square(total - m_old)), v_new = expectation(w_new, arma::square(total - m_new));
    increment -= dp[0]*dp[0]/12.0*(v_new - v_old);
  }
  this->log_z += increment;
}

}
