#include "reproject_transformation.h"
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
                                                 const std::string &annealing_variable_in)
  : basis(basis_in), sampler(sampler_in), factors(factors_in), index(index_in),
    proposals_to_transform_for(proposals_to_transform_for_in), proposals_to_find_gradient_for(proposals_to_find_gradient_for_in),
    rng(rng_in), seed(seed_in), annealing_variable(annealing_variable_in)
{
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
    Rcpp::stop(who + ": the particles are not kept whole (an SMC with transformations keeps rich generations).");
  const size_t M = generation.particles.size();
  if (M == 0)
    return;
  const std::string &T_name = this->basis->get_variable();
  // the particles' weights for the current target
  std::vector<std::string> names{T_name};
  std::vector<size_t> offsets;
  arma::mat points = population_points(generation, names, offsets, NULL);
  arma::colvec omega;
  if (initial || !population_weights(generation, points.n_rows, omega))
    omega = arma::colvec(M, arma::fill::value(1.0/double(M)));

  // each particle's points: log l and its gradient (power 1), and their
  // weights at the current power
  std::vector<arma::colvec> log_l(M);
  std::vector<arma::colvec> weights(M);
  arma::mat C;
  for (size_t m = 0; m < M; ++m)
  {
    const Parameters &parameters = generation.particles[m]->back().parameters;
    // (the initial particles: the first target, power 0: equal weights)
    double power = initial ? 0.0 : 1.0;
    if (!initial && !this->annealing_variable.empty())
      if (const arma::mat* p = parameters.find_vector(this->annealing_variable))
        power = (*p)[0];
    std::vector<arma::mat> gradients;
    this->sampler->point_values_and_gradients(at_power(parameters, this->annealing_variable, 1.0), log_l[m], gradients);
    arma::colvec lw = power*log_l[m];
    weights[m] = arma::exp(lw - log_sum_exp(lw));
    if (C.n_elem == 0)
      C.zeros(gradients[0].n_elem, gradients[0].n_elem);
    for (size_t n = 0; n < gradients.size(); ++n)
      if (weights[m][n] > 0.0)
      {
        arma::colvec g = arma::vectorise(gradients[n]);
        if (g.is_finite())
          C += (omega[m]*weights[m][n])*(g*g.t());
      }
  }
  this->basis->estimate_from(C);

  // the prior of the inactive coordinates given a, in the new basis
  arma::mat gain, covariance;
  this->basis->block_prior("inactive", gain, covariance);
  arma::mat root = arma::chol(arma::symmatu(covariance), "lower");
  const arma::mat &A = this->basis->block_matrix("active");
  const arma::mat &B = this->basis->block_matrix("inactive");
  const arma::colvec &c = this->basis->get_centre();
  RandomNumberGenerator &rng = *this->rng;
  for (size_t m = 0; m < M; ++m)
  {
    Particle &particle = generation.particles[m]->back();
    const arma::mat &T = particle.parameters[T_name];
    const size_t N = T.n_rows;
    // u by the points' weights at the current power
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
    arma::colvec kept = T.row(u).t();
    arma::colvec a = A.t()*(kept - c);
    arma::mat new_T(arma::size(T));
    for (size_t n = 0; n < N; ++n)
    {
      if (n == u)
      {
        new_T.row(n) = kept.t();
        continue;
      }
      arma::colvec z(B.n_cols);
      for (arma::uword j = 0; j < z.n_elem; ++j)
        z[j] = rnorm(rng, 0.0, 1.0);
      arma::colvec i = gain*a + root*z;
      new_T.row(n) = (c + A*a + B*i).t();
    }
    // (a copy that shares the fixed entries, the sequence's variables among
    // them, as every particle does: a deep copy would freeze the annealing
    // power, and the later targets would not reach the particle)
    Parameters new_parameters = particle.parameters;
    new_parameters.erase_variable(T_name);
    new_parameters.overwrite_variable(T_name, new_T);
    Particle remade(new_parameters, this->factors, this->proposals_to_transform_for, this->proposals_to_find_gradient_for);
    remade.evaluate_likelihoods(this->index);
    particle = std::move(remade);
  }
  (void)log_weight_increments; // (weight 1: the conditional IS step)
}

}
