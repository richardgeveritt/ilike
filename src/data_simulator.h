#ifndef DATASIMULATOR_H
#define DATASIMULATOR_H

#include <RcppArmadillo.h>
using namespace Rcpp;

#include "custom_independent_proposal_kernel.h"
#include "simulation_jacobian.h"

namespace ilike
{

// (generalised-bayes.md GB-19 S3) the simulator of an sbi factor with
// covariates (sbi(…, covariates = x)): the user's
//   Data f(RandomNumberGenerator &rng, const Parameters &parameters, const Data &data)
// draws a whole data set at the observed covariates. The simulation also
// carries the covariates, copied from the data, so that summaries of it and
// the discrepancies comparing (covariate, response) rows can read them. Holds
// the data as ForecastSimulator does (not stored here).
class DataSimulator : public CustomIndependentProposalKernel
{

public:

  DataSimulator(SimulateModelGivenDataPtr simulate_in, Data* data_in, const std::vector<std::string> &covariates_in);
  virtual ~DataSimulator();

  DataSimulator(const DataSimulator &another);
  void operator=(const DataSimulator &another);
  Kernel* duplicate() const;
  ProposalKernel* proposal_kernel_duplicate() const;
  IndependentProposalKernel* independent_proposal_kernel_duplicate() const;

  Parameters independent_simulate(RandomNumberGenerator &rng,
                                  const Parameters &conditioned_on_parameters) const;
  void independent_simulate_many(RandomNumberGenerator &rng,
                                 const Parameters &conditioned_on_parameters,
                                 size_t number_of_points,
                                 std::vector<Parameters> &output) const;
  Parameters subsample_independent_simulate(RandomNumberGenerator &rng,
                                            const Parameters &conditioned_on_parameters) const;

protected:

  void make_copy(const DataSimulator &another);

  SimulateModelGivenDataPtr simulate_given_data;
  Data* simulator_data; // not stored here
  std::vector<std::string> covariates;

};

}

#endif
