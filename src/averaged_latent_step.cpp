#include <cmath>
#include "hooks.h"
#include "zero_target.h"
#include "averaged_latent_step.h"
#include "particle.h"
#include "vector_index.h"
#include "vector_factor_variables.h"
#include "likelihood_estimator_output.h"
#include "likelihood_estimator.h"
#include "utils.h"

namespace ilike
{

AveragedLatentStep::AveragedLatentStep(const std::string &variable_in, size_t points_in, bool refresh_in,
                                       SimulateIndependentProposalPtr simulate_in,
                                       const std::vector<size_t> &latent_factors_in, GetMatrixPtr own_log_in,
                                       bool midpoint_in)
  : latent(variable_in, "averaged(…, latent = " + variable_in + ")", std::max(points_in, size_t(2)), simulate_in,
               latent_factors_in, own_log_in)
{
  this->refresh = refresh_in;
  this->midpoint = midpoint_in;
  if (this->midpoint && this->refresh)
    ilike::stop("averaged(…, latent = " + variable_in + ", at = midpoint): refresh needs the intermediate at the current "
               "parameters (at = current); give refresh = false.");
}

AveragedLatentStep::AveragedLatentStep(const AveragedLatentStep &another)
  : latent(another.latent)
{
  this->refresh = another.refresh;
  this->midpoint = another.midpoint;
}

AveragedLatentStep::~AveragedLatentStep()
{
}

RatioStep* AveragedLatentStep::duplicate() const
{
  return new AveragedLatentStep(*this);
}

double AveragedLatentStep::draw(RandomNumberGenerator &rng, const Parameters &from, const Parameters &to) const
{
  ilike::stop("AveragedLatentStep::draw: an averaged move's step changes the state (draw_state).");
}

double AveragedLatentStep::draw_state(RandomNumberGenerator &rng, const Index* index, const Particle &current, Particle &proposed) const
{
  return this->draw_state(rng, index, current, proposed, 1, NULL, NULL);
}

double AveragedLatentStep::draw_state(RandomNumberGenerator &rng, const Index* index, const Particle &current, Particle &proposed,
                                      int direction, Particle* refreshed, bool* refreshed_made) const
{
  if (refreshed_made != NULL)
    *refreshed_made = false;
  // the variables the proposal changed (theta), and their proposed values
  std::vector<std::string> names;
  std::vector<arma::mat> end;
  {
    const Parameters &before = current.parameters;
    const Parameters &after = proposed.parameters;
    for (auto a = after.vector_begin(); a != after.vector_end(); ++a)
    {
      const arma::mat* b = before.find_vector(a->first);
      if ((b == NULL) || (b->n_elem != a->second.first->n_elem))
        continue;
      if ((b == a->second.first.get()) || arma::approx_equal(*b, *a->second.first, "absdiff", 0.0))
        continue;
      if (a->first == this->latent.get_variable())
        ilike::stop("averaged(…, latent = " + this->latent.get_variable() + "): the proposal changes " + this->latent.get_variable() + ", which the move takes along itself; propose the other parameters.");
      names.push_back(a->first);
      end.push_back(*a->second.first);
    }
  }
  // the current state at theta and at vartheta
  Particle at_theta = current;
  Particle at_vartheta = current;
  for (size_t j = 0; j < names.size(); ++j)
    at_vartheta.parameters.overwrite_variable(names[j], end[j]);
  if (!names.empty())
    LatentCandidates::make_new_estimates(at_vartheta, index, "averaged(…, latent = " + this->latent.get_variable() + ")"); // (C3760)
  LatentCandidates::remake_stores(at_vartheta);
  const double L_theta = current.get_cached_likelihoods(index);
  const double L_vartheta = at_vartheta.evaluate_likelihoods(index);
  // (from a current point of zero target, any rule for the next state leaves
  // the target invariant, which puts no mass there: the new state is
  // (vartheta, the current latent), accepted if its target is positive)
  if (leaves_zero_target(L_vartheta, L_theta))
  {
    proposed = std::move(at_vartheta);
    return arma::datum::inf;
  }
  if ((L_theta == -arma::datum::inf) || (L_vartheta == -arma::datum::inf) || std::isnan(L_vartheta))
    return -arma::datum::inf;
  // the candidates: z, and M - 1 draws from z's own distribution at q's parameters
  const Parameters &q_at = (direction == 1) ? at_vartheta.parameters : current.parameters;
  const arma::mat &z = static_cast<const Parameters&>(current.parameters)[this->latent.get_variable()];
  std::vector<arma::mat> candidates = this->latent.draw(rng, q_at, z);
  // the changes at each element and candidate, at theta and at vartheta
  arma::mat full_theta, own_theta, full_vartheta, own_vartheta;
  this->latent.element_changes(at_theta, candidates, full_theta, own_theta);
  this->latent.element_changes(at_vartheta, candidates, full_vartheta, own_vartheta);
  const arma::mat &D = (direction == 1) ? own_vartheta : own_theta;
  const arma::mat a = full_vartheta - D, b = full_theta - D;
  double log_ratio = L_vartheta - L_theta;
  std::vector<size_t> chosen(a.n_rows), refreshed_choice(b.n_rows);
  if (this->midpoint)
  {
    // (C379) the changes at the midpoint (a rule symmetric in theta and
    // vartheta: rejecting when the target is zero there keeps the balance)
    Particle at_middle = current;
    for (size_t j = 0; j < names.size(); ++j)
    {
      const arma::mat &from = static_cast<const Parameters&>(current.parameters)[names[j]];
      at_middle.parameters.overwrite_variable(names[j], 0.5*(from + end[j]));
    }
    LatentCandidates::remake_stores(at_middle);
    const double L_middle = at_middle.evaluate_likelihoods(index);
    if ((L_middle == -arma::datum::inf) || std::isnan(L_middle))
      return -arma::datum::inf;
    arma::mat full_middle, own_middle;
    this->latent.element_changes(at_middle, candidates, full_middle, own_middle);
    const arma::mat m = full_middle - D;
    for (size_t t = 0; t < a.n_rows; ++t)
    {
      if (direction == 1)
      {
        log_ratio += LatentCandidates::log_sum_exp(a.row(t)) - LatentCandidates::log_sum_exp(m.row(t));
        chosen[t] = LatentCandidates::draw_from(rng, a.row(t));
      }
      else
      {
        chosen[t] = LatentCandidates::draw_from(rng, m.row(t));
        log_ratio += LatentCandidates::log_sum_exp(m.row(t)) - LatentCandidates::log_sum_exp(b.row(t)) +
                     full_vartheta(t, chosen[t]) - full_middle(t, chosen[t]);
      }
    }
  }
  else
  {
    for (size_t t = 0; t < a.n_rows; ++t)
      log_ratio += LatentCandidates::log_sum_exp(a.row(t)) - LatentCandidates::log_sum_exp(b.row(t));
    // the new latent, and the refreshed current one
    for (size_t t = 0; t < a.n_rows; ++t)
      chosen[t] = LatentCandidates::draw_from(rng, a.row(t));
  }
  if (refreshed != NULL)
    for (size_t t = 0; t < b.n_rows; ++t)
      refreshed_choice[t] = LatentCandidates::draw_from(rng, b.row(t));
  this->latent.install(at_vartheta, candidates, chosen);
  proposed = std::move(at_vartheta);
  if (refreshed != NULL)
  {
    this->latent.install(at_theta, candidates, refreshed_choice);
    *refreshed = std::move(at_theta);
    if (refreshed_made != NULL)
      *refreshed_made = true;
  }
  if (std::isnan(log_ratio))
    return -arma::datum::inf;
  return log_ratio;
}

}
