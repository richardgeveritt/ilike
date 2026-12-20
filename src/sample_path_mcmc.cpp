#include "laplace_likelihood_estimator.h"
#include "sample_path_mcmc.h"
#include "ensemble_kalman_filter.h"
#include "ensemble_kalman_output.h"
#include "particle.h"
#include "index.h"
#include "smc.h"
#include "smc_output.h"
#include "particle_filter.h"
#include "vector_factor_variables.h"
#include "likelihood_estimator_output.h"
#include "latent_candidates.h"
#include "exact_likelihood_estimator.h"
#include "finite_state_filter_factor.h"
#include "complete_data_ssm_factor.h"

namespace ilike
{

SamplePathMCMC::SamplePathMCMC()
:MetropolisHastingsMCMC()
{
}

SamplePathMCMC::SamplePathMCMC(size_t number_of_iterations_in, ProposalKernel* proposal_in,
                               const std::string &variable_in, size_t factor_in, bool backward_in)
:MetropolisHastingsMCMC(number_of_iterations_in, proposal_in), variable(variable_in), factor(factor_in), backward(backward_in)
{
}

SamplePathMCMC::SamplePathMCMC(MCMCTermination* termination_in, ProposalKernel* proposal_in,
                               const std::string &variable_in, size_t factor_in, bool backward_in)
:MetropolisHastingsMCMC(termination_in, proposal_in), variable(variable_in), factor(factor_in), backward(backward_in)
{
}

SamplePathMCMC::~SamplePathMCMC()
{
}

SamplePathMCMC::SamplePathMCMC(const SamplePathMCMC &another)
:MetropolisHastingsMCMC(another), variable(another.variable), factor(another.factor), backward(another.backward)
{
}

void SamplePathMCMC::operator=(const SamplePathMCMC &another)
{
  if (this == &another)
    return;
  MetropolisHastingsMCMC::operator=(another);
  this->variable = another.variable;
  this->factor = another.factor;
  this->backward = another.backward;
}

Kernel* SamplePathMCMC::duplicate() const
{
  return new SamplePathMCMC(*this);
}

MCMC* SamplePathMCMC::mcmc_duplicate() const
{
  return new SamplePathMCMC(*this);
}

MetropolisHastingsMCMC* SamplePathMCMC::metropolis_hastings_mcmc_duplicate() const
{
  return new SamplePathMCMC(*this);
}

Particle SamplePathMCMC::move(RandomNumberGenerator &rng,
                              const Particle &particle) const
{
  const std::string who = "sample_path(" + LatentCandidates::listed(this->variable) + ", …)";
  // ((B3) a path of several state variables: each drawn from the same particles)
  const std::vector<std::string> names = LatentCandidates::split_names(this->variable);
  const VectorFactorVariables* factor_variables = dynamic_cast<const VectorFactorVariables*>(particle.factor_variables.get());
  const LikelihoodEstimatorOutput* output = (factor_variables != NULL) ? factor_variables->get_output(this->factor) : NULL;
  // (I1, C553) integrate x with laplace(…): x drawn from the Gaussian of the
  // factor's Laplace approximation at the current parameters, N(xhat, H^-1)
  if (const LaplaceLikelihoodEstimatorOutput* laplace = dynamic_cast<const LaplaceLikelihoodEstimatorOutput*>(output))
  {
    // (C561) dense, or above 3000 elements from the sparse factor
    arma::mat value = laplace->draw(rng);
    // (B2) integrate [x, u] with laplace(…): the draw of z written into every variable
    const LaplaceLikelihoodEstimator* joint_estimator = dynamic_cast<const LaplaceLikelihoodEstimator*>(laplace->get_likelihood_estimator());
    if ((joint_estimator != NULL) && joint_estimator->joint())
    {
      Particle moved = particle;
      joint_estimator->write_latent(moved.parameters, value);
      if ((this->index != NULL) && (this->index->begin() != this->index->end()))
        moved.evaluate_likelihoods(this->index.get());
      LatentCandidates::remake_stores(moved);
      moved.set_acceptance(this->proposal.get(), true);
      this->refresh_cut_factors(moved);
      return moved;
    }
    const arma::mat* current = static_cast<const Parameters&>(particle.parameters).find_vector(names[0]);
    if ((current == NULL) || (current->n_rows != value.n_rows) || (current->n_cols != value.n_cols))
      Rcpp::stop(who + ": " + names[0] + " needs an initial value of " + std::to_string(value.n_rows) + " x " +
                 std::to_string(value.n_cols) + " (initial_values).");
    Particle moved = particle;
    moved.parameters.overwrite_variable(names[0], value);
    if ((this->index != NULL) && (this->index->begin() != this->index->end()))
      moved.evaluate_likelihoods(this->index.get());
    LatentCandidates::remake_stores(moved);
    moved.set_acceptance(this->proposal.get(), true);
    this->refresh_cut_factors(moved);
    return moved;
  }
  // (FS2, dev/algorithms/state-space.md FS) a state with the values 1..K: the
  // path drawn exactly from p(x | y, theta) by forward filtering, backward
  // sampling, at the current parameters. From forward(inner, path = x)
  // (sample_path(x): the factor does not read x, so the chain's likelihood is
  // untouched) or from ssm(inner, path = x) (ffbs(x): the Gibbs step for x;
  // the complete-data factor, which reads x, is in the move's index)
  if (const ExactLikelihoodEstimator* exact = (output != NULL) ? dynamic_cast<const ExactLikelihoodEstimator*>(output->get_likelihood_estimator()) : NULL)
  {
    bool found = false;
    std::map<std::string, arma::mat> paths;
    std::string source;
    for (size_t i = 0; (i < exact->number_of_likelihood_factors()) && !found; ++i)
    {
      if (const FiniteStateFilterFactor* forward = dynamic_cast<const FiniteStateFilterFactor*>(exact->get_likelihood_factor(i)))
      {
        paths = forward->draw_path(rng, static_cast<const Parameters&>(particle.parameters));
        source = "forward(inner, path = " + LatentCandidates::listed(this->variable) + ")";
        found = true;
      }
      else if (const CompleteDataSSMFactor* ssm = dynamic_cast<const CompleteDataSSMFactor*>(exact->get_likelihood_factor(i)))
      {
        paths = ssm->draw_finite_state_path(rng, static_cast<const Parameters&>(particle.parameters));
        source = "ssm(inner, path = " + LatentCandidates::listed(this->variable) + ")";
        found = true;
      }
    }
    if (found)
    {
      // (FS11) each of the path's variables (one, or several in step)
      bool same = true;
      for (const std::string &v : names)
      {
        if (!paths.count(v))
          Rcpp::stop("the path of " + source + " has no variable " + v + ".");
        const arma::mat* current = static_cast<const Parameters&>(particle.parameters).find_vector(v);
        if ((current == NULL) || (current->n_elem != paths.at(v).n_elem))
          Rcpp::stop("the path " + v + " of " + source + " needs an initial value with one row per time (" +
                     std::to_string(paths.at(v).n_rows) + " rows, " + std::to_string(paths.at(v).n_cols) + " columns) (initial_values).");
        same = same && arma::approx_equal(arma::vectorise(*current), arma::vectorise(paths.at(v)), "absdiff", 0.0);
      }
      if (same)
      {
        Particle unchanged = particle;
        unchanged.set_acceptance(this->proposal.get(), false);
        return unchanged;
      }
      Particle moved = particle;
      for (const std::string &v : names)
        moved.parameters.overwrite_variable(v, arma::mat(paths.at(v)));
      if ((this->index != NULL) && (this->index->begin() != this->index->end()))
        moved.evaluate_likelihoods(this->index.get());
      LatentCandidates::remake_stores(moved);
      moved.set_acceptance(this->proposal.get(), true);
      this->refresh_cut_factors(moved);
      return moved;
    }
  }
  // (dev/algorithms/kalman.md QM-13) enkf(inner, …, path = x): one member's
  // path from the ensemble Kalman smoother of the current run, chosen
  // uniformly (an approximate draw from p(x | y, theta), as the filter is
  // approximate)
  if (const EnsembleKalmanOutput* ensemble_run = dynamic_cast<const EnsembleKalmanOutput*>(output))
  {
    const EnsembleKalmanFilter* enkf = dynamic_cast<const EnsembleKalmanFilter*>(ensemble_run->get_likelihood_estimator());
    if ((enkf == NULL) || ensemble_run->smoothed.empty())
      Rcpp::stop(who + ": factor " + std::to_string(this->factor + 1) + " keeps no smoothed path (enkf(inner, …, path = " +
                 LatentCandidates::listed(this->variable) + ")).");
    const size_t k = std::min(size_t(runif(rng) * double(ensemble_run->smoothed.size())), ensemble_run->smoothed.size() - 1);
    Particle moved = particle;
    for (const std::string &v : names)
    {
      arma::mat value = enkf->smoothed_path(*ensemble_run, k, v);
      const arma::mat* current = static_cast<const Parameters&>(particle.parameters).find_vector(v);
      if ((current == NULL) || (current->n_rows != value.n_rows) || (current->n_cols != value.n_cols))
        Rcpp::stop(who + ": " + v + " needs an initial value of " + std::to_string(value.n_rows) + " x " +
                   std::to_string(value.n_cols) + " (initial_values), one row per time.");
      moved.parameters.overwrite_variable(v, value);
    }
    if ((this->index != NULL) && (this->index->begin() != this->index->end()))
      moved.evaluate_likelihoods(this->index.get());
    LatentCandidates::remake_stores(moved);
    moved.set_acceptance(this->proposal.get(), true);
    this->refresh_cut_factors(moved);
    return moved;
  }
  const SMCOutput* run = dynamic_cast<const SMCOutput*>(output);
  if (run == NULL)
    Rcpp::stop(who + ": factor " + std::to_string(this->factor + 1) + " has no run of an inner algorithm to draw from "
               "(an annealed or tempered factor is not available).");
  const SMC* algorithm = dynamic_cast<const SMC*>(run->get_likelihood_estimator());
  // (dev/algorithms/active-subspaces.md AS6) a run that follows the outer
  // annealing (integrate … with is | smc(…, anneal = inside)): its kept points
  // are written for the estimate from every inner point, not drawn from
  if ((algorithm != NULL) && algorithm->follows_caller())
    Rcpp::stop(who + ": factor " + std::to_string(this->factor + 1) + " follows the outer annealing (anneal = inside), and drawing "
               "from its run is not available; its points (keep = true) are written to the output, with their weights at each target.");
  if (this->backward && ((algorithm == NULL) || !algorithm->has_backward_density()))
    Rcpp::stop(who + ": path = backward needs the density of the transition model (evaluate_log_transition_model, or a "
               "built-in transition); path = ancestral does not.");
  const ParticleFilter* filter = dynamic_cast<const ParticleFilter*>(algorithm);
  // (a filter keeps every time; IS its one generation; CS2b-1/2: an SMC
  // sampler keeps every generation, of which the last holds u's values)
  const size_t G = run->number_of_stored_generations();
  if ((G == 0) || ((filter != NULL) && (G != filter->number_of_times())))
    Rcpp::stop(who + ": the factor's run kept " + std::to_string(G) + " generations, not " +
               std::to_string((filter != NULL) ? filter->number_of_times() : 1) + ".");
  Parameters visible_storage;
  const Parameters &conditioned = algorithm->visible(particle.parameters, visible_storage);
  std::vector<size_t> chosen = run->select_path(rng, this->backward, conditioned);
  // the values: a filter's path (one row per time), or one point's x
  std::vector<arma::mat> values;
  Parameters point;
  if (filter == NULL)
    point = run->stored_point(G - 1, chosen[G - 1]);
  bool same = true;
  for (const std::string &v : names)
  {
    arma::mat value;
    if (filter != NULL)
      value = run->path_matrix(chosen, v, who);
    else
    {
      const arma::mat* found = static_cast<const Parameters&>(point).find_vector(v);
      if (found == NULL)
        Rcpp::stop(who + ": the inner algorithm's points have no variable " + v + ".");
      value = *found;
    }
    const arma::mat* current = static_cast<const Parameters&>(particle.parameters).find_vector(v);
    if ((current == NULL) || (current->n_rows != value.n_rows) || (current->n_cols != value.n_cols))
      Rcpp::stop(who + ": " + v + " needs an initial value of " + std::to_string(value.n_rows) + " x " +
                 std::to_string(value.n_cols) + " (initial_values)" + (filter != NULL ? ", one row per time" : "") + ".");
    same = same && arma::approx_equal(value, *current, "absdiff", 0.0);
    values.push_back(value);
  }
  if (same)
  {
    Particle unchanged = particle;
    unchanged.set_acceptance(this->proposal.get(), false);
    return unchanged;
  }
  Particle moved = particle;
  for (size_t j = 0; j < names.size(); ++j)
    moved.parameters.overwrite_variable(names[j], values[j]);
  if ((this->index != NULL) && (this->index->begin() != this->index->end()))
    moved.evaluate_likelihoods(this->index.get());
  LatentCandidates::remake_stores(moved);
  moved.set_acceptance(this->proposal.get(), true);
  this->refresh_cut_factors(moved);
  return moved;
}

void SamplePathMCMC::move_in_place(RandomNumberGenerator &rng,
                                   Particle &particle) const
{
  particle = this->move(rng, particle);
}

void SamplePathMCMC::move_in_place(RandomNumberGenerator &rng,
                                   Particle &particle,
                                   Particle &scratch) const
{
  particle = this->move(rng, particle);
}

void SamplePathMCMC::adaptive_move_in_place(RandomNumberGenerator &rng,
                                            Particle &particle,
                                            Particle &scratch)
{
  particle = this->move(rng, particle);
}

Particle SamplePathMCMC::subsample_move(RandomNumberGenerator &rng,
                                        const Particle &particle) const
{
  Rcpp::stop("sample_path with subsampling is not available.");
}

}
