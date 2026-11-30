#include <cmath>
#include "latent_candidates.h"
#include "particle.h"
#include "vector_index.h"
#include "vector_factors.h"
#include "vector_factor_variables.h"
#include "likelihood_estimator_output.h"
#include "likelihood_estimator.h"
#include "utils.h"

namespace ilike
{

LatentCandidates::LatentCandidates()
{
}

LatentCandidates::LatentCandidates(const std::string &variable_in, const std::string &who_in, size_t points_in,
                                   SimulateIndependentProposalPtr simulate_in,
                                   const std::vector<size_t> &latent_factors_in, const std::vector<size_t> &own_factors_in)
{
  this->variable = variable_in;
  this->who = who_in;
  this->points = points_in;
  this->simulate = simulate_in;
  this->latent_factors = latent_factors_in;
  this->own_factors = own_factors_in;
  this->latent_index = std::make_shared<VectorIndex>(latent_factors_in);
  this->own_index = std::make_shared<VectorIndex>(own_factors_in);
}

std::vector<std::string> LatentCandidates::split_names(const std::string &joined)
{
  std::vector<std::string> names;
  std::string current;
  for (char ch : joined + ",")
  {
    if (ch == ',')
    {
      if (!current.empty())
        names.push_back(current);
      current.clear();
    }
    else
      current += ch;
  }
  return names;
}

std::string LatentCandidates::listed(const std::string &joined)
{
  std::vector<std::string> names = split_names(joined);
  if (names.size() == 1)
    return names[0];
  std::string out;
  for (const std::string &n : names)
    out += (out.empty() ? "" : ", ") + n;
  return "[" + out + "]";
}

void LatentCandidates::remake_stores(Particle &particle)
{
  particle.current_proposal_store.clear();
  particle.simulate_proposal_variables(particle.proposals_to_transform_for_pointer, particle.proposals_to_find_gradient_for_pointer);
}

std::vector<arma::mat> LatentCandidates::draw(RandomNumberGenerator &rng, const Parameters &at, const arma::mat &z) const
{
  std::vector<arma::mat> candidates(this->points);
  candidates[0] = z;
  // the values the draw reads, none of them fixed: the generated simulator
  // reads them through the writable operator[], which refuses a fixed value,
  // and (A2) inside an annealed move's bridge the path holds its parameters
  // fixed; z left out (the draw writes z: not the particle's)
  Parameters given;
  for (auto v = at.vector_begin(); v != at.vector_end(); ++v)
    if (v->first != this->variable)
      given.overwrite_variable(v->first, *v->second.first);
  for (auto v = at.any_begin(); v != at.any_end(); ++v)
    if (v->first != this->variable)
      given(v->first) = *v->second.first;
  for (size_t i = 1; i < this->points; ++i)
  {
    Parameters drawn = this->simulate(rng, given);
    const arma::mat* value = static_cast<const Parameters&>(drawn).find_vector(this->variable);
    if ((value == NULL) || (value->n_rows != z.n_rows) || (value->n_cols != z.n_cols))
      Rcpp::stop(this->who + ": a draw of " + this->variable + " from its distribution does not have its size.");
    candidates[i] = *value;
  }
  return candidates;
}

void LatentCandidates::element_changes(Particle &particle, const std::vector<arma::mat> &candidates, arma::mat &full, arma::mat &own) const
{
  VectorFactorVariables* factor_variables = dynamic_cast<VectorFactorVariables*>(particle.factor_variables.get());
  if (factor_variables == NULL)
    Rcpp::stop(this->who + ": the model's factors are needed as a list of outputs.");
  // every factor reading z made of terms that each read at most one element
  for (size_t f : this->latent_factors)
  {
    LikelihoodEstimatorOutput* output = factor_variables->get_output(f);
    if (output == NULL)
      continue;
    int separate = (output->get_likelihood_estimator() != NULL) ? output->get_likelihood_estimator()->terms_read_one_element(this->variable) : -1;
    if (separate == 0)
      Rcpp::stop(this->who + ": factor " + std::to_string(f + 1) + " has a term reading more than one element of " +
                 this->variable + " (or all of it); the move needs the elements of " + this->variable + " independent given the other variables.");
    if (separate < 0)
      Rcpp::stop(this->who + ": factor " + std::to_string(f + 1) + " reads " + this->variable +
                 " but is not written as model statements, so its terms reading each element are not known.");
  }
  // the latent's matrix owned by this particle alone, so that it can be changed in place
  {
    Parameters mine;
    mine[this->variable] = static_cast<const Parameters&>(particle.parameters)[this->variable];
    particle.parameters.deep_overwrite_with_variables_in_argument(mine);
  }
  arma::mat &x = particle.parameters[this->variable];
  const double base_full = particle.get_cached_likelihoods(this->latent_index.get());
  const double base_own = particle.get_cached_likelihoods(this->own_index.get());
  for (size_t f : this->latent_factors)
  {
    LikelihoodEstimatorOutput* output = factor_variables->get_output(f);
    if (output != NULL)
      output->prepare_in_place(particle.parameters);
  }
  const size_t T = x.n_elem, M = candidates.size();
  full.zeros(T, M);
  own.zeros(T, M);
  std::vector<LikelihoodEstimatorOutput*> changed;
  for (size_t t = 0; t < T; ++t)
  {
    const size_t row = t % x.n_rows, column = t / x.n_rows;
    const double old_value = x(row, column);
    for (size_t i = 1; i < M; ++i)
    {
      x(row, column) = candidates[i](row, column);
      changed.clear();
      for (size_t f : this->latent_factors)
      {
        LikelihoodEstimatorOutput* output = factor_variables->get_output(f);
        if (output == NULL)
          continue;
        if (!output->change_in_place(particle.parameters, this->variable, row, column))
          Rcpp::stop(this->who + ": factor " + std::to_string(f + 1) + " cannot be changed one element at a time.");
        changed.push_back(output);
      }
      full(t, i) = particle.get_cached_likelihoods(this->latent_index.get()) - base_full;
      own(t, i) = particle.get_cached_likelihoods(this->own_index.get()) - base_own;
      for (auto c = changed.rbegin(); c != changed.rend(); ++c)
        (*c)->undo_in_place();
    }
    x(row, column) = old_value;
  }
}

void LatentCandidates::install(Particle &particle, const std::vector<arma::mat> &candidates, const std::vector<size_t> &chosen) const
{
  arma::mat z = candidates[0];
  for (size_t t = 0; t < z.n_elem; ++t)
    z(t) = candidates[chosen[t]](t);
  particle.parameters.overwrite_variable(this->variable, z);
  particle.evaluate_likelihoods(this->latent_index.get());
  remake_stores(particle);
}

arma::rowvec LatentCandidates::block_log_weights(const Particle &particle, const std::vector<arma::mat> &candidates) const
{
  const size_t M = candidates.size();
  arma::rowvec log_weights(M, arma::fill::zeros);
  if (M < 2)
    return log_weights;
  const double base_full = particle.get_cached_likelihoods(this->latent_index.get());
  const double base_own = particle.get_cached_likelihoods(this->own_index.get());
  Particle trial = particle;
  for (size_t i = 1; i < M; ++i)
  {
    trial.parameters.overwrite_variable(this->variable, candidates[i]);
    const double full = trial.evaluate_likelihoods(this->latent_index.get());
    const double own = trial.get_cached_likelihoods(this->own_index.get());
    const double w = (full - base_full) - (own - base_own);
    log_weights(i) = std::isnan(w) ? -arma::datum::inf : w;
  }
  return log_weights;
}

void LatentCandidates::install_whole(Particle &particle, const arma::mat &value) const
{
  particle.parameters.overwrite_variable(this->variable, value);
  particle.evaluate_likelihoods(this->latent_index.get());
  remake_stores(particle);
}

void LatentCandidates::refuse_estimates(const Particle &particle) const
{
  if (particle.factor_variables == NULL)
    return;
  const VectorFactors* factors = dynamic_cast<const VectorFactors*>(particle.factor_variables->get_factors());
  if (factors == NULL)
    return;
  for (size_t f : this->latent_factors)
  {
    const LikelihoodEstimator* estimator = factors->get_likelihood_estimator(f);
    if ((estimator != NULL) && estimator->is_estimate())
      Rcpp::stop(this->who + ": factor " + std::to_string(f + 1) + ", which reads " + this->variable +
                 ", is an estimate (e.g. a particle filter or a synthetic likelihood); the candidates' weights need its exact value.");
  }
}

size_t LatentCandidates::draw_from(RandomNumberGenerator &rng, const arma::rowvec &log_weights)
{
  const double largest = log_weights.max();
  double u = runif(rng);
  if (!std::isfinite(largest))
    return 0;
  arma::rowvec w = arma::exp(log_weights - largest);
  w = w / arma::accu(w);
  double cumulative = 0.0;
  for (size_t i = 0; i < w.n_elem; ++i)
  {
    cumulative += w(i);
    if (u < cumulative)
      return i;
  }
  return w.n_elem - 1;
}

double LatentCandidates::log_sum_exp(const arma::rowvec &values)
{
  const double largest = values.max();
  if (!std::isfinite(largest))
    return largest;
  return largest + std::log(arma::accu(arma::exp(values - largest)));
}

}
