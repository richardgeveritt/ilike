#include <cmath>
#include "hooks.h"
#include "latent_candidates.h"
#include "particle.h"
#include "vector_index.h"
#include "vector_factors.h"
#include "vector_factor_variables.h"
#include "likelihood_estimator_output.h"
#include "likelihood_estimator.h"
#include "utils.h"
#include "estimate_replay.h"

namespace ilike
{

LatentCandidates::LatentCandidates()
{
}

LatentCandidates::LatentCandidates(const std::string &variable_in, const std::string &who_in, size_t points_in,
                                   SimulateIndependentProposalPtr simulate_in,
                                   const std::vector<size_t> &latent_factors_in, GetMatrixPtr own_log_in)
{
  this->variable = variable_in;
  this->who = who_in;
  this->points = points_in;
  this->simulate = simulate_in;
  this->latent_factors = latent_factors_in;
  this->own_log = own_log_in;
  this->latent_index = std::make_shared<VectorIndex>(latent_factors_in);
}

arma::mat LatentCandidates::own_at(const Parameters &parameters, const arma::mat &value) const
{
  if (this->own_log == NULL)
    ilike::stop(this->who + ": the own density of " + this->variable + " is not available.");
  Parameters at = parameters;
  at.overwrite_variable(this->variable, value);
  arma::mat out = this->own_log(at);
  if ((out.n_rows != value.n_rows) || (out.n_cols != value.n_cols))
    ilike::stop(this->who + ": the own density of " + this->variable + " does not have its size.");
  return out;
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

void LatentCandidates::make_new_estimates(Particle &particle, const Index* index, const std::string &who)
{
  if (particle.factor_variables == NULL)
    return;
  const VectorFactors* factors = dynamic_cast<const VectorFactors*>(particle.factor_variables->get_factors());
  VectorFactorVariables* outputs = dynamic_cast<VectorFactorVariables*>(particle.factor_variables.get());
  if ((factors == NULL) || (outputs == NULL))
    return;
  for (auto i = index->begin(); i != index->end(); ++i)
  {
    LikelihoodEstimator* estimator = factors->get_likelihood_estimator(*i);
    if ((estimator == NULL) || !estimator->value_is_estimated())
      continue;
    check_estimate_kind(estimator, who + ": factor " + std::to_string(*i + 1) + ", which the move changes a parameter of, ");
    outputs->replace_with_new_output(*i, particle.parameters);
  }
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
      ilike::stop(this->who + ": a draw of " + this->variable + " from its distribution does not have its size.");
    candidates[i] = *value;
  }
  return candidates;
}

void LatentCandidates::element_changes(Particle &particle, const std::vector<arma::mat> &candidates, arma::mat &full, arma::mat &own) const
{
  VectorFactorVariables* factor_variables = dynamic_cast<VectorFactorVariables*>(particle.factor_variables.get());
  if (factor_variables == NULL)
    ilike::stop(this->who + ": the model's factors are needed as a list of outputs.");
  // every factor reading z made of terms that each read at most one element
  for (size_t f : this->latent_factors)
  {
    LikelihoodEstimatorOutput* output = factor_variables->get_output(f);
    if (output == NULL)
      continue;
    int separate = (output->get_likelihood_estimator() != NULL) ? output->get_likelihood_estimator()->terms_read_one_element(this->variable) : -1;
    if (separate == 0)
      ilike::stop(this->who + ": factor " + std::to_string(f + 1) + " has a term reading more than one element of " +
                 this->variable + " (or all of it); the move needs the elements of " + this->variable + " independent given the other variables.");
    if (separate < 0)
      ilike::stop(this->who + ": factor " + std::to_string(f + 1) + " reads " + this->variable +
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
  // z's own density at z and at each candidate, element by element (its
  // elements are independent given the rest: element t's term reads only z_t)
  const arma::mat own_base = this->own_at(particle.parameters, x);
  std::vector<arma::mat> own_candidates(candidates.size());
  for (size_t i = 1; i < candidates.size(); ++i)
    own_candidates[i] = this->own_at(particle.parameters, candidates[i]);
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
          ilike::stop(this->who + ": factor " + std::to_string(f + 1) + " cannot be changed one element at a time.");
        changed.push_back(output);
      }
      full(t, i) = particle.get_cached_likelihoods(this->latent_index.get()) - base_full;
      const double change = own_candidates[i](row, column) - own_base(row, column);
      own(t, i) = std::isfinite(change) ? change : arma::datum::inf;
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
  const double base_own = arma::accu(this->own_at(particle.parameters, candidates[0]));
  if (!std::isfinite(base_full - base_own))
    log_weights(0) = -arma::datum::inf;
  Particle trial = particle;
  for (size_t i = 1; i < M; ++i)
  {
    trial.parameters.overwrite_variable(this->variable, candidates[i]);
    const double full = trial.evaluate_likelihoods(this->latent_index.get());
    const double own = arma::accu(this->own_at(particle.parameters, candidates[i]));
    // ((C4) a current point of zero target, e.g. an estimate of zero: its
    // weight is zero and the candidates are weighted by their own values)
    const double w = std::isfinite(base_full - base_own) ? (full - base_full) - (own - base_own) : full - own;
    log_weights(i) = (std::isnan(w) || !std::isfinite(own - base_own)) ? -arma::datum::inf : w;
  }
  return log_weights;
}

arma::rowvec LatentCandidates::block_log_weights_with_estimates(const Particle &particle, const std::vector<arma::mat> &candidates,
                                                                const std::vector<size_t> &estimated, std::vector<Particle> &trials) const
{
  const size_t M = candidates.size();
  arma::rowvec log_weights(M, arma::fill::zeros);
  trials.assign(M, Particle());
  if (M < 2)
    return log_weights;
  const double base_full = particle.get_cached_likelihoods(this->latent_index.get());
  const double base_own = arma::accu(this->own_at(particle.parameters, candidates[0]));
  if (!std::isfinite(base_full - base_own))
    log_weights(0) = -arma::datum::inf;
  for (size_t i = 1; i < M; ++i)
  {
    Particle trial = particle;
    trial.parameters.overwrite_variable(this->variable, candidates[i]);
    VectorFactorVariables* factor_variables = dynamic_cast<VectorFactorVariables*>(trial.factor_variables.get());
    if (factor_variables == NULL)
      ilike::stop(this->who + ": the model's factors are needed as a list of outputs.");
    // (the candidate's own estimates: new outputs at its value, drawing)
    for (size_t f : estimated)
      factor_variables->replace_with_new_output(f, trial.parameters);
    const double full = trial.evaluate_likelihoods(this->latent_index.get());
    const double own = arma::accu(this->own_at(particle.parameters, candidates[i]));
    // ((C4) a current point of zero target, e.g. an estimate of zero: its
    // weight is zero and the candidates are weighted by their own values)
    const double w = std::isfinite(base_full - base_own) ? (full - base_full) - (own - base_own) : full - own;
    log_weights(i) = (std::isnan(w) || !std::isfinite(own - base_own)) ? -arma::datum::inf : w;
    remake_stores(trial);
    trials[i] = std::move(trial);
  }
  return log_weights;
}

void LatentCandidates::install_whole(Particle &particle, const arma::mat &value) const
{
  particle.parameters.overwrite_variable(this->variable, value);
  particle.evaluate_likelihoods(this->latent_index.get());
  remake_stores(particle);
}

std::vector<size_t> LatentCandidates::estimated_factors(const Particle &particle) const
{
  std::vector<size_t> estimated;
  if (particle.factor_variables == NULL)
    return estimated;
  const VectorFactors* factors = dynamic_cast<const VectorFactors*>(particle.factor_variables->get_factors());
  if (factors == NULL)
    return estimated;
  for (size_t f : this->latent_factors)
  {
    LikelihoodEstimator* outer = factors->get_likelihood_estimator(f);
    if ((outer == NULL) || !outer->value_is_estimated())
      continue;
    check_estimate_kind(outer, this->who + ": factor " + std::to_string(f + 1) + ", which reads " + this->variable + ", ");
    estimated.push_back(f);
  }
  return estimated;
}

void LatentCandidates::install_whole_with_estimates(Particle &particle, const arma::mat &value, const Particle &source,
                                                    const std::vector<size_t> &estimated) const
{
  particle.parameters.overwrite_variable(this->variable, value);
  for (size_t f : estimated)
    replay_factor(particle, source, f, this->who);
  particle.evaluate_likelihoods(this->latent_index.get());
  remake_stores(particle);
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
