#include "averaged_path_step.h"
#include "hooks.h"
#include "zero_target.h"
#include "complete_data_ssm_factor.h"
#include "particle_filter.h"
#include "smc_output.h"
#include "particle.h"
#include "index.h"
#include "vector_factor_variables.h"
#include "likelihood_estimator_output.h"
#include "exact_likelihood_estimator.h"
#include "latent_candidates.h"
#include "path_averaging.h"

namespace ilike
{

AveragedPathStep::AveragedPathStep(const std::string &variable_in, size_t factor_in, size_t points_in, bool refresh_in, size_t paths_in,
                                   bool midpoint_in)
: variable(variable_in), factor(factor_in), points(std::max(points_in, size_t(1))), refresh(refresh_in), paths(paths_in),
  midpoint(midpoint_in)
{
  if (this->midpoint && this->refresh)
    ilike::stop("averaged(…, latent = " + this->variable + ", at = midpoint): refresh needs the conditional run at the current "
               "parameters (at = current); give refresh = false.");
}

AveragedPathStep::AveragedPathStep(const AveragedPathStep &another)
: variable(another.variable), factor(another.factor), points(another.points), refresh(another.refresh), paths(another.paths),
  midpoint(another.midpoint)
{
  if (another.filter != NULL)
    this->filter.reset(static_cast<ParticleFilter*>(another.filter->smc_duplicate()));
}

AveragedPathStep::~AveragedPathStep()
{
}

RatioStep* AveragedPathStep::duplicate() const
{
  return new AveragedPathStep(*this);
}

double AveragedPathStep::draw(RandomNumberGenerator &rng, const Parameters &from, const Parameters &to) const
{
  ilike::stop("AveragedPathStep::draw: an averaged move's step changes the state (draw_state).");
}

double AveragedPathStep::draw_state(RandomNumberGenerator &rng, const Index* index, const Particle &current, Particle &proposed) const
{
  return this->draw_state(rng, index, current, proposed, 1, NULL, NULL);
}

const CompleteDataSSMFactor* AveragedPathStep::find_factor(const Particle &particle) const
{
  const VectorFactorVariables* factor_variables = dynamic_cast<const VectorFactorVariables*>(particle.factor_variables.get());
  const LikelihoodEstimatorOutput* output = (factor_variables != NULL) ? factor_variables->get_output(this->factor) : NULL;
  const ExactLikelihoodEstimator* exact = (output != NULL) ? dynamic_cast<const ExactLikelihoodEstimator*>(output->get_likelihood_estimator()) : NULL;
  const CompleteDataSSMFactor* found = NULL;
  if (exact != NULL)
    for (size_t i = 0; (i < exact->number_of_likelihood_factors()) && (found == NULL); ++i)
      found = dynamic_cast<const CompleteDataSSMFactor*>(exact->get_likelihood_factor(i));
  if (found == NULL)
    ilike::stop("averaged(…, latent = " + this->variable + "): factor " + std::to_string(this->factor + 1) + " is not ssm(inner, path = " +
               this->variable + ").");
  return found;
}

namespace
{
struct PathReferenceGuard
{
  ParticleFilter* filter;
  ~PathReferenceGuard() { filter->clear_reference(); }
};
}

double AveragedPathStep::draw_state(RandomNumberGenerator &rng, const Index* index, const Particle &current, Particle &proposed,
                                    int direction, Particle* refreshed, bool* refreshed_made) const
{
  const std::string who = "averaged(…, latent = " + this->variable + ")";
  if (refreshed_made != NULL)
    *refreshed_made = false;
  const CompleteDataSSMFactor* ssm = this->find_factor(current);
  if (this->filter == NULL)
  {
    this->filter.reset(static_cast<ParticleFilter*>(ssm->get_filter()->smc_duplicate()));
    this->filter->check_conditional_run(who);
    if (!this->filter->has_backward_density())
      ilike::stop(who + ": averaging over the paths needs the density of the transition model (evaluate_log_transition_model, or a built-in transition).");
    this->filter->set_number_of_particles(this->points);
    this->filter->set_compact_stored_output(false);
    this->filter->set_lag(this->filter->number_of_times() + 1);
  }
  // the variables the proposal changed (theta), and their proposed values
  // ((C378) and their midpoints)
  Particle at_vartheta = current;
  Parameters middle;
  if (this->midpoint)
    middle = current.parameters;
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
      if (a->first == this->variable)
        ilike::stop(who + ": the proposal changes " + this->variable + ", which the move takes along itself; propose the other parameters.");
      at_vartheta.parameters.overwrite_variable(a->first, *a->second.first);
      if (this->midpoint)
        middle.overwrite_variable(a->first, 0.5*(*b + *a->second.first));
    }
  }
  LatentCandidates::make_new_estimates(at_vartheta, index, who); // (C3760)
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
  const arma::mat &z = static_cast<const Parameters&>(current.parameters)[this->variable];
  const std::vector<Parameters> reference = ssm->states_of(z);
  const Parameters theta = ssm->conditioned_on(current.parameters);
  const Parameters vartheta = ssm->conditioned_on(at_vartheta.parameters);
  const double s_theta = this->filter->complete_data_log_density(theta, reference);
  const double s_vartheta = this->filter->complete_data_log_density(vartheta, reference);
  // the conditional run at zeta_c, conditionally on z ((C378) the midpoint
  // in both directions, with the brackets of the general ratio)
  Parameters zeta_storage;
  if (this->midpoint)
    zeta_storage = ssm->conditioned_on(middle);
  const Parameters &zeta = this->midpoint ? zeta_storage : ((direction == 1) ? theta : vartheta);
  const double s_zeta = this->midpoint ? this->filter->complete_data_log_density(zeta, reference)
                                       : ((direction == 1) ? s_theta : s_vartheta);
  // c = 1: s_zeta(z) - s_theta(z); c = 2: s_vartheta(z') - s_zeta(z'), z' the new path
  auto new_path_bracket = [&](const arma::mat &path) {
    if (!this->midpoint)
      return 0.0;
    const std::vector<Parameters> states = ssm->states_of(path);
    return this->filter->complete_data_log_density(vartheta, states) - this->filter->complete_data_log_density(zeta, states);
  };
  const double zeta_bracket = (direction == 1) ? (s_zeta - s_theta) : 0.0;
  this->filter->set_reference(reference);
  std::unique_ptr<SMCOutput> run;
  {
    PathReferenceGuard guard{this->filter.get()};
    run.reset(this->filter->run(zeta));
  }
  const size_t T = run->number_of_stored_generations();
  if (T != this->filter->number_of_times())
    ilike::stop(who + ": the conditional run kept " + std::to_string(T) + " generations, not " + std::to_string(this->filter->number_of_times()) + ".");
  // (MHAAR-S) N backward-sampled paths of the run
  if (this->paths > 0)
  {
    const size_t N = this->paths;
    std::vector<arma::mat> u(N);
    for (size_t i = 0; i < N; ++i)
      u[i] = run->path_matrix(run->select_path(rng, true, zeta), ssm->get_state_variable(), who);
    arma::mat current_path = z;
    // c = 1 with refresh: z swapped with a uniformly chosen path, before the decision
    bool swapped = false;
    if ((direction == 1) && (refreshed != NULL))
    {
      const size_t j = std::min(size_t(runif(rng)*double(N)), N - 1);
      std::swap(current_path, u[j]);
      swapped = true;
    }
    arma::colvec log_terms(N);
    size_t k = 0;
    if (direction == 1)
    {
      for (size_t i = 0; i < N; ++i)
      {
        const std::vector<Parameters> states = ssm->states_of(u[i]);
        log_terms(i) = this->filter->complete_data_log_density(vartheta, states) - this->filter->complete_data_log_density(zeta, states);
      }
      k = LatentCandidates::draw_from(rng, arma::rowvec(log_terms.t()));
    }
    else
    {
      k = std::min(size_t(runif(rng)*double(N)), N - 1);
      arma::mat chosen_path = u[k];
      u[k] = z;
      for (size_t i = 0; i < N; ++i)
      {
        const std::vector<Parameters> states = ssm->states_of(u[i]);
        log_terms(i) = this->filter->complete_data_log_density(theta, states) - this->filter->complete_data_log_density(zeta, states);
      }
      u[k] = chosen_path;
    }
    const double log_mean = LatentCandidates::log_sum_exp(arma::rowvec(log_terms.t())) - std::log(double(N));
    double log_ratio_s = (L_vartheta - L_theta) - (s_vartheta - s_theta) + ((direction == 1) ? log_mean : -log_mean) +
                         zeta_bracket + ((direction == 2) ? new_path_bracket(u[k]) : 0.0);
    at_vartheta.parameters.overwrite_variable(this->variable, u[k]);
    at_vartheta.evaluate_likelihoods(index);
    LatentCandidates::remake_stores(at_vartheta);
    proposed = std::move(at_vartheta);
    if (swapped)
    {
      Particle refreshed_particle = current;
      refreshed_particle.parameters.overwrite_variable(this->variable, current_path);
      refreshed_particle.evaluate_likelihoods(index);
      LatentCandidates::remake_stores(refreshed_particle);
      *refreshed = std::move(refreshed_particle);
      if (refreshed_made != NULL)
        *refreshed_made = true;
    }
    if (std::isnan(log_ratio_s))
      return -arma::datum::inf;
    return log_ratio_s;
  }
  // the complete-data terms on the run's points at theta and at vartheta
  // ((C378) and at the midpoint, at which the run was made)
  std::vector<arma::colvec> state_theta, state_vartheta, state_middle, log_w(T);
  std::vector<arma::mat> f_theta, f_vartheta, f_middle;
  this->filter->stored_run_terms(theta, *run, state_theta, f_theta);
  this->filter->stored_run_terms(vartheta, *run, state_vartheta, f_vartheta);
  if (this->midpoint)
    this->filter->stored_run_terms(zeta, *run, state_middle, f_middle);
  const std::vector<arma::colvec> &state_zeta = this->midpoint ? state_middle : ((direction == 1) ? state_theta : state_vartheta);
  const std::vector<arma::mat> &f_zeta = this->midpoint ? f_middle : ((direction == 1) ? f_theta : f_vartheta);
  for (size_t t = 0; t < T; ++t)
    log_w[t] = run->stored_log_weights(t);
  std::vector<size_t> chosen;
  double log_ratio = (L_vartheta - L_theta) - (s_vartheta - s_theta) + zeta_bracket;
  if (direction == 1)
    log_ratio += averaged_path_log_sum(log_w, f_zeta, state_zeta, state_vartheta, f_vartheta, &rng, &chosen);
  else
  {
    log_ratio -= averaged_path_log_sum(log_w, f_zeta, state_zeta, state_theta, f_theta, NULL, NULL);
    chosen = run->select_path(rng, true, zeta);
  }
  const arma::mat new_path = run->path_matrix(chosen, ssm->get_state_variable(), who);
  if (direction == 2)
    log_ratio += new_path_bracket(new_path);
  // the new state (vartheta, v^k), and the refreshed current one (c = 1)
  at_vartheta.parameters.overwrite_variable(this->variable, new_path);
  at_vartheta.evaluate_likelihoods(index);
  LatentCandidates::remake_stores(at_vartheta);
  proposed = std::move(at_vartheta);
  if ((refreshed != NULL) && (direction == 1))
  {
    std::vector<size_t> again = run->select_path(rng, true, theta);
    Particle refreshed_particle = current;
    refreshed_particle.parameters.overwrite_variable(this->variable, run->path_matrix(again, ssm->get_state_variable(), who));
    refreshed_particle.evaluate_likelihoods(index);
    LatentCandidates::remake_stores(refreshed_particle);
    *refreshed = std::move(refreshed_particle);
    if (refreshed_made != NULL)
      *refreshed_made = true;
  }
  if (std::isnan(log_ratio))
    return -arma::datum::inf;
  return log_ratio;
}

}
