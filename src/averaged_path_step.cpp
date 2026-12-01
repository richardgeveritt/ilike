#include "averaged_path_step.h"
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

AveragedPathStep::AveragedPathStep(const std::string &variable_in, size_t factor_in, size_t points_in, bool refresh_in, size_t paths_in)
: variable(variable_in), factor(factor_in), points(std::max(points_in, size_t(1))), refresh(refresh_in), paths(paths_in)
{
}

AveragedPathStep::AveragedPathStep(const AveragedPathStep &another)
: variable(another.variable), factor(another.factor), points(another.points), refresh(another.refresh), paths(another.paths)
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
  Rcpp::stop("AveragedPathStep::draw: an averaged move's step changes the state (draw_state).");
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
    Rcpp::stop("averaged(…, latent = " + this->variable + "): factor " + std::to_string(this->factor + 1) + " is not ssm(inner, path = " +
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
      Rcpp::stop(who + ": averaging over the paths needs the density of the transition model (evaluate_log_transition_model, or a built-in transition).");
    this->filter->set_number_of_particles(this->points);
    this->filter->set_compact_stored_output(false);
    this->filter->set_lag(this->filter->number_of_times() + 1);
  }
  // the variables the proposal changed (theta), and their proposed values
  Particle at_vartheta = current;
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
        Rcpp::stop(who + ": the proposal changes " + this->variable + ", which the move takes along itself; propose the other parameters.");
      at_vartheta.parameters.overwrite_variable(a->first, *a->second.first);
    }
  }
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
  // the conditional run at zeta_c, conditionally on z
  const Parameters &zeta = (direction == 1) ? theta : vartheta;
  this->filter->set_reference(reference);
  std::unique_ptr<SMCOutput> run;
  {
    PathReferenceGuard guard{this->filter.get()};
    run.reset(this->filter->run(zeta));
  }
  const size_t T = run->number_of_stored_generations();
  if (T != this->filter->number_of_times())
    Rcpp::stop(who + ": the conditional run kept " + std::to_string(T) + " generations, not " + std::to_string(this->filter->number_of_times()) + ".");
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
        log_terms(i) = this->filter->complete_data_log_density(vartheta, states) - this->filter->complete_data_log_density(theta, states);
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
        log_terms(i) = this->filter->complete_data_log_density(theta, states) - this->filter->complete_data_log_density(vartheta, states);
      }
      u[k] = chosen_path;
    }
    const double log_mean = LatentCandidates::log_sum_exp(arma::rowvec(log_terms.t())) - std::log(double(N));
    double log_ratio_s = (L_vartheta - L_theta) - (s_vartheta - s_theta) + ((direction == 1) ? log_mean : -log_mean);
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
  std::vector<arma::colvec> state_theta, state_vartheta, log_w(T);
  std::vector<arma::mat> f_theta, f_vartheta;
  this->filter->stored_run_terms(theta, *run, state_theta, f_theta);
  this->filter->stored_run_terms(vartheta, *run, state_vartheta, f_vartheta);
  for (size_t t = 0; t < T; ++t)
    log_w[t] = run->stored_log_weights(t);
  std::vector<size_t> chosen;
  double log_ratio = (L_vartheta - L_theta) - (s_vartheta - s_theta);
  if (direction == 1)
    log_ratio += averaged_path_log_sum(log_w, f_theta, state_theta, state_vartheta, f_vartheta, &rng, &chosen);
  else
  {
    log_ratio -= averaged_path_log_sum(log_w, f_vartheta, state_vartheta, state_theta, f_theta, NULL, NULL);
    chosen = run->select_path(rng, true, zeta);
  }
  // the new state (vartheta, v^k), and the refreshed current one (c = 1)
  at_vartheta.parameters.overwrite_variable(this->variable, run->path_matrix(chosen, ssm->get_state_variable(), who));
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
