#include "rqmc_transform.h"
#include "hooks.h"
#include "rqmc_points.h"

namespace ilike
{

std::vector<arma::mat> rqmc_transformed_points(SimulateIndependentProposalPtr transform, RandomNumberGenerator &rng,
                                               const Parameters &given_in, const std::string &variable, size_t N,
                                               uint64_t key, int scramble, const std::string &who)
{
  Parameters given = given_in;
  given.overwrite_variable("ilike_standard_normals", arma::mat(0, 1));
  Parameters trial = transform(rng, given);
  const arma::mat* used = static_cast<const Parameters&>(trial).find_vector("ilike_standard_normals_used");
  if ((used == NULL) || (used->n_elem != 1))
    ilike::stop(who + ": the draw of " + variable + " did not say how many standard normals it takes.");
  const size_t D = size_t((*used)(0));
  if (D > RQMCPoints::maximum_coordinates())
    ilike::stop(who + ": a draw of " + variable + " takes " + std::to_string(D) + " standard normals, more than the " +
               std::to_string(RQMCPoints::maximum_coordinates()) + " coordinates of the quasi-random points.");
  RQMCPoints points;
  points.key = key;
  points.scramble = scramble;
  std::vector<arma::mat> out(N);
  arma::mat z(D, 1);
  for (size_t n = 0; n < N; ++n)
  {
    for (size_t d = 0; d < D; ++d)
      z(d) = points.normal(0, uint32_t(d), uint32_t(n));
    given.overwrite_variable("ilike_standard_normals", z);
    Parameters drawn = transform(rng, given);
    const arma::mat* value = static_cast<const Parameters&>(drawn).find_vector(variable);
    if (value == NULL)
      ilike::stop(who + ": a draw of " + variable + " from its distribution has no value.");
    out[n] = *value;
  }
  return out;
}

void RQMCNoiseSimulator::independent_simulate_many(RandomNumberGenerator &rng,
                                                   const Parameters &conditioned_on_parameters,
                                                   size_t number_of_points,
                                                   std::vector<Parameters> &output) const
{
  if (this->dimension > RQMCPoints::maximum_coordinates())
    ilike::stop("sbi(…, noise = normal(d), random_numbers = rqmc): a simulation takes " + std::to_string(this->dimension) +
               " standard normals (d, times the rows of the covariates when there are covariates), and at most " +
               std::to_string(RQMCPoints::maximum_coordinates()) + " can be quasi-random.");
  RQMCPoints points;
  points.key = rng();
  points.scramble = this->scramble;
  Parameters given = conditioned_on_parameters;
  arma::mat z(this->dimension, 1);
  for (size_t m = 0; m < number_of_points; ++m)
  {
    for (size_t r = 0; r < this->dimension; ++r)
      z(r) = points.normal(0, uint32_t(r), uint32_t(m));
    given.overwrite_variable("ilike_standard_normals", z);
    output.push_back(this->independent_simulate(rng, given));
  }
}

}
