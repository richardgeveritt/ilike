#include "reproject_transformation.h"
#include "hooks.h"
#include "importance_sampler.h"
#include "smc_output.h"
#include "particles.h"
#include "particle.h"
#include "move_output.h"
#include "covariance_tools.h"
#include "factors.h"
#include "index.h"
#include "utils.h"

namespace ilike
{

ReprojectTransformation::ReprojectTransformation(std::shared_ptr<SubspaceBasis> basis_in,
                                                 ImportanceSampler* sampler_in,
                                                 Factors* factors_in,
                                                 const Index* index_in,
                                                 const std::vector<const ProposalKernel*>* proposals_to_transform_for_in,
                                                 const std::vector<const ProposalKernel*>* proposals_to_find_gradient_for_in,
                                                 RandomNumberGenerator* rng_in,
                                                 size_t* seed_in,
                                                 const std::string &annealing_variable_in,
                                                 bool before_weighting_in)
  : basis(basis_in), sampler(sampler_in), factors(factors_in), index(index_in),
    proposals_to_transform_for(proposals_to_transform_for_in), proposals_to_find_gradient_for(proposals_to_find_gradient_for_in),
    rng(rng_in), seed(seed_in), annealing_variable(annealing_variable_in), before(before_weighting_in)
{
}

void ReprojectTransformation::transform_before_weighting(SMCOutput* current_state, const Parameters &chosen_schedule)
{
  double next_power = 1.0;
  if (!this->annealing_variable.empty())
    if (const arma::mat* p = chosen_schedule.find_vector(this->annealing_variable))
      next_power = (*p)[0];
  this->previous_weights = true;
  this->ess_power = next_power;
  arma::colvec unused;
  try
  {
    this->transform(current_state, unused, false);
  }
  catch (...)
  {
    this->previous_weights = false;
    this->ess_power = arma::datum::nan;
    throw;
  }
  this->previous_weights = false;
  this->ess_power = arma::datum::nan;
}

// parameters with the annealing variable set to a value (a new entry: it may
// be fixed in the particles)
static Parameters at_power(const Parameters &parameters, const std::string &annealing_variable, double power)
{
  Parameters at = parameters.deep_copy();
  if (!annealing_variable.empty() && (at.find_vector(annealing_variable) != NULL))
  {
    at.erase_variable(annealing_variable);
    at.overwrite_variable(annealing_variable, arma::mat(1, 1, arma::fill::value(power)));
  }
  return at;
}

void ReprojectTransformation::transform(SMCOutput* current_state, arma::colvec &log_weight_increments, bool initial)
{
  const std::string who = "transformation = reproject(" + this->basis->get_variable() + ", " + this->basis->get_name() + ")";
  Particles &generation = current_state->back();
  if (generation.is_flat())
    ilike::stop(who + ": the particles are not kept whole (an SMC with transformations keeps rich generations).");
  const size_t M = generation.particles.size();
  if (M == 0)
    return;
  const std::string &T_name = this->basis->get_variable();
  // the particles' weights for the current target
  std::vector<std::string> names{T_name};
  std::vector<size_t> offsets;
  arma::mat points = population_points(generation, names, offsets, NULL);
  arma::colvec omega;
  if (this->previous_weights && (generation.previous_normalised_log_weights.n_elem == M))
  {
    // (AS10) the previous target's weights: this step's increment is not yet
    // part of them
    omega = arma::exp(generation.previous_normalised_log_weights - generation.previous_normalised_log_weights.max());
    if (!omega.is_finite() || (arma::accu(omega) <= 0.0))
      omega = arma::colvec(M, arma::fill::value(1.0/double(M)));
    omega = omega/arma::accu(omega);
  }
  else if (initial || !population_weights(generation, points.n_rows, omega))
    omega = arma::colvec(M, arma::fill::value(1.0/double(M)));

  // each particle's points: log l and its gradient (power 1), and their
  // weights at the current power
  std::vector<arma::colvec> log_l(M);
  std::vector<arma::colvec> weights(M);
  // (AS8) the rows sqrt(omega_m w_n) g', and C = G'G in one product
  std::vector<arma::rowvec> rows;
  for (size_t m = 0; m < M; ++m)
  {
    const Parameters &parameters = generation.particles[m]->back().parameters;
    // (the initial particles: the first target, power 0: equal weights)
    double power = initial ? 0.0 : 1.0;
    if (!initial && !this->annealing_variable.empty())
      if (const arma::mat* p = parameters.find_vector(this->annealing_variable))
        power = (*p)[0];
    std::vector<arma::mat> gradients;
    // (C447) gradients alone, with the points' log l from the values cached
    // in the particle; at power 0 the weights are equal and no values are
    // needed (the particles just drawn have none cached yet); else, if the
    // cache is not available, both evaluated
    const Parameters at_one = at_power(parameters, this->annealing_variable, 1.0);
    if (power == 0.0)
    {
      this->sampler->point_gradients(at_one, gradients);
      log_l[m] = arma::colvec(gradients.size(), arma::fill::zeros);
    }
    else if (this->sampler->cached_point_values(generation.particles[m]->back(), log_l[m]))
      this->sampler->point_gradients(at_one, gradients);
    else
      this->sampler->point_values_and_gradients(at_one, log_l[m], gradients);
    arma::colvec lw = power*log_l[m];
    weights[m] = arma::exp(lw - log_sum_exp(lw));
    for (size_t n = 0; n < gradients.size(); ++n)
      if ((omega[m]*weights[m][n]) > 0.0)
      {
        arma::rowvec g = arma::vectorise(gradients[n]).t();
        if (g.is_finite())
          rows.push_back(std::sqrt(omega[m]*weights[m][n])*g);
      }
  }
  if (rows.empty())
    ilike::stop(who + ": no point has a finite gradient with a positive weight.");
  arma::mat G(rows.size(), rows[0].n_elem);
  for (size_t r = 0; r < rows.size(); ++r)
    G.row(r) = rows[r];

  // u by the points' weights at the current power (it does not depend on
  // the new basis; drawn first, so that the ESS rule for k reads the kept
  // points)
  RandomNumberGenerator &rng = *this->rng;
  std::vector<size_t> kept_index(M);
  for (size_t m = 0; m < M; ++m)
  {
    const size_t N = weights[m].n_elem;
    double v = runif(rng), running = 0.0;
    size_t u = N - 1;
    for (size_t n = 0; n < N; ++n)
    {
      running += weights[m][n];
      if (v < running)
      {
        u = n;
        break;
      }
    }
    kept_index[m] = u;
  }
  // (AS9) for k = ess(…): the kept points, the particles' weights, and log l
  // of points at the current target (power 1 times the particle's power, as
  // the inner weights above)
  SubspacePopulation population;
  if (this->basis->uses_ess_rule())
  {
    population.points.set_size(M, generation.particles[0]->back().parameters[T_name].n_cols);
    std::vector<double> powers(M, initial ? 0.0 : 1.0);
    for (size_t m = 0; m < M; ++m)
    {
      const Parameters &parameters = generation.particles[m]->back().parameters;
      population.points.row(m) = parameters[T_name].row(kept_index[m]);
      if (!std::isnan(this->ess_power))
        powers[m] = this->ess_power;   // (AS10: the target just chosen)
      else if (!initial && !this->annealing_variable.empty())
        if (const arma::mat* p = parameters.find_vector(this->annealing_variable))
          powers[m] = (*p)[0];
    }
    population.weights = omega;
    population.rng = this->rng;
    population.log_likelihood = [this, &generation, &T_name, powers](size_t m, const arma::mat &X) {
      Parameters at = at_power(generation.particles[m]->back().parameters, this->annealing_variable, 1.0);
      at.erase_variable(T_name);
      at.overwrite_variable(T_name, X);
      arma::colvec values;
      this->sampler->point_values(at, values);
      return arma::colvec(powers[m]*values);
    };
  }
  // (the initial reprojection does not use up the first entry of a schedule
  // of k: target t uses k_t)
  this->basis->estimate_from(arma::mat(G.t()*G), this->basis->uses_ess_rule() ? &population : NULL, initial);

  for (size_t m = 0; m < M; ++m)
    redraw_from_kept_point(*generation.particles[m], kept_index[m], *this->basis, rng, this->factors, this->index,
                           this->proposals_to_transform_for, this->proposals_to_find_gradient_for);
  (void)log_weight_increments; // (weight 1: the conditional IS step)
}

void redraw_from_kept_point(MoveOutput &state, size_t u, const SubspaceBasis &basis, RandomNumberGenerator &rng,
                            Factors* factors, const Index* index,
                            const std::vector<const ProposalKernel*>* proposals_to_transform_for,
                            const std::vector<const ProposalKernel*>* proposals_to_find_gradient_for)
{
  const Particle &particle = state.back();
  const std::string &T_name = basis.get_variable();
  const arma::mat &T = particle.parameters[T_name];
  const size_t N = T.n_rows;
  // the others from the prior given the kept point's active part in the
  // basis (AS8: Matheron's rule, without B)
  arma::colvec kept = T.row(u).t();
  arma::mat new_T(arma::size(T));
  for (size_t n = 0; n < N; ++n)
    new_T.row(n) = (n == u) ? kept.t() : basis.conditional_draw(rng, kept, 0.0).t();
  // (a copy that shares the fixed entries, the sequence's variables among
  // them, as every particle does: a deep copy would freeze the annealing
  // power, and the later targets would not reach the particle)
  Parameters new_parameters = particle.parameters;
  new_parameters.erase_variable(T_name);
  new_parameters.overwrite_variable(T_name, new_T);
  Particle remade(new_parameters, factors, proposals_to_transform_for, proposals_to_find_gradient_for);
  remade.evaluate_likelihoods(index);
  // (and the stored record of the state: the output is written from it)
  state.replace_current(std::move(remade));
}

}
