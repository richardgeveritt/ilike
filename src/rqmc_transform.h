#ifndef RQMCTRANSFORM_H
#define RQMCTRANSFORM_H

#include "linear_algebra.h"
#include <cstdint>
#include <string>
#include <vector>
#include <memory>
#include "ilike_header.h"
#include "custom_independent_proposal_kernel.h"

namespace ilike
{

// (dev/algorithms/abc.md QM-A1) integrate u with is(…, random_numbers =
// rqmc): N draws of u from its distribution given the outer parameters, point
// n from u's transform (ilike_latent_transform_u, made by the lowering) of
// the standard normals of point n of a randomised Sobol' point set (key and
// scramble as RQMCPoints'; coordinate k the k-th normal the draw takes). The
// transform is first called with no normals, to learn how many a draw takes.
// Shared by the whole importance sampler and the element-by-element one.
std::vector<arma::mat> rqmc_transformed_points(SimulateIndependentProposalPtr transform, RandomNumberGenerator &rng,
                                               const Parameters &given, const std::string &variable, size_t N,
                                               uint64_t key, int scramble, const std::string &who);

// (dev/algorithms/abc.md QM-A recommendation 2) sbi(…, generator = cpp::h,
// noise = normal(d), random_numbers = rqmc): a simulation-based likelihood's
// simulator whose M simulations of one estimate take their standard normals
// from the points of a scrambled Sobol' point set (point m for simulation m,
// coordinates 0..d-1), a new randomisation for each estimate (its key drawn
// from the generator); the generated simulator reads them as the given
// parameters' ilike_standard_normals. Only the estimate's batch of
// simulations (independent_simulate_many) takes the points; a single draw
// takes independent normals.
// (generalised-bayes.md GB-19 S3b2) or around another simulator, the factor's
// DataSimulator with covariates, whose simulation of a whole data set takes
// d standard normals per row: the dimension is then d times the rows.
class RQMCNoiseSimulator : public CustomIndependentProposalKernel
{
public:
  RQMCNoiseSimulator(SimulateIndependentProposalPtr simulate_in, size_t dimension_in, int scramble_in)
    : CustomIndependentProposalKernel(simulate_in), dimension(dimension_in), scramble(scramble_in) {}
  RQMCNoiseSimulator(IndependentProposalKernel* inner_in, size_t dimension_in, int scramble_in)
    : CustomIndependentProposalKernel(SimulateIndependentProposalPtr(NULL)), dimension(dimension_in), scramble(scramble_in),
      inner(inner_in) {}
  // (its own inner simulator, so that setting its data reaches no other copy)
  RQMCNoiseSimulator(const RQMCNoiseSimulator &another)
    : CustomIndependentProposalKernel(another), dimension(another.dimension), scramble(another.scramble),
      inner(another.inner ? another.inner->independent_proposal_kernel_duplicate() : NULL) {}
  void set_data(Data* data_in)
  {
    if (this->inner)
      this->inner->set_data(data_in);
  }
  void set_proposal_parameters(Parameters* proposal_parameters_in)
  {
    CustomIndependentProposalKernel::set_proposal_parameters(proposal_parameters_in);
    if (this->inner)
      this->inner->set_proposal_parameters(proposal_parameters_in);
  }
  Parameters independent_simulate(RandomNumberGenerator &rng, const Parameters &conditioned_on_parameters) const
  {
    return this->inner ? this->inner->independent_simulate(rng, conditioned_on_parameters)
                       : CustomIndependentProposalKernel::independent_simulate(rng, conditioned_on_parameters);
  }
  Parameters subsample_independent_simulate(RandomNumberGenerator &rng, const Parameters &conditioned_on_parameters) const
  {
    return this->independent_simulate(rng, conditioned_on_parameters);
  }
  Kernel* duplicate() const { return new RQMCNoiseSimulator(*this); }
  ProposalKernel* proposal_kernel_duplicate() const { return new RQMCNoiseSimulator(*this); }
  IndependentProposalKernel* independent_proposal_kernel_duplicate() const { return new RQMCNoiseSimulator(*this); }
  void independent_simulate_many(RandomNumberGenerator &rng,
                                 const Parameters &conditioned_on_parameters,
                                 size_t number_of_points,
                                 std::vector<Parameters> &output) const;
protected:
  size_t dimension = 1;
  int scramble = 1;
  std::shared_ptr<IndependentProposalKernel> inner; // (S3b2; null for a simulator function)
};

}

#endif
