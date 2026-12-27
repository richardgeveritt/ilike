#ifndef GRIDKERNELS_H
#define GRIDKERNELS_H

#include <RcppArmadillo.h>
using namespace Rcpp;

#include "gamma_distribution_factor.h"
#include "gamma_independent_proposal_kernel.h"
#include "uniform_random_walk_proposal_kernel.h"

namespace ilike
{

// (path-sampling.md PS-12) a variable that takes one of the values of a grid:
// its prior with log weights (divided by the sum of the weights; the
// pseudo-prior of simulated tempering, -c_k at value k), a draw from it, and a random walk to a
// neighbouring value. The value is matched to the grid to a relative 1e-10.

// the position of x in the grid, or -1
long grid_position(const arma::colvec &values, double x);

class GridDistributionFactor : public GammaDistributionFactor
{
public:
  GridDistributionFactor(const std::string &variable_in, const arma::colvec &values_in, const arma::colvec &log_weights_in);
  GridDistributionFactor(const GridDistributionFactor &another);
  Factor* duplicate() const { return new GridDistributionFactor(*this); }
  DistributionFactor* distribution_factor_duplicate() const { return new GridDistributionFactor(*this); }
  double distribution_evaluate(const Parameters &input) const;
  arma::mat distribution_evaluate_gradient(const std::string &variable, const Parameters &input) const;
protected:
  arma::colvec values;
  arma::colvec log_weights;
};

class GridIndependentProposalKernel : public GammaIndependentProposalKernel
{
public:
  GridIndependentProposalKernel(const std::string &variable_in, const arma::colvec &values_in, const arma::colvec &log_weights_in);
  GridIndependentProposalKernel(const GridIndependentProposalKernel &another);
  Kernel* duplicate() const { return new GridIndependentProposalKernel(*this); }
  ProposalKernel* proposal_kernel_duplicate() const { return new GridIndependentProposalKernel(*this); }
  IndependentProposalKernel* independent_proposal_kernel_duplicate() const { return new GridIndependentProposalKernel(*this); }
  double evaluate_independent_kernel(const Parameters &proposed_particle) const;
  double subsample_evaluate_independent_kernel(const Parameters &proposed_particle) const
  { return this->evaluate_independent_kernel(proposed_particle); }
  Parameters independent_simulate(RandomNumberGenerator &rng) const;
  Parameters independent_simulate_like(RandomNumberGenerator &rng, const Parameters &shapes) const
  { return this->independent_simulate(rng); }
  Parameters independent_simulate(RandomNumberGenerator &rng, const Parameters &conditioned_on_parameters) const
  { return this->independent_simulate(rng); }
  Parameters subsample_independent_simulate(RandomNumberGenerator &rng) const { return this->independent_simulate(rng); }
  Parameters subsample_independent_simulate(RandomNumberGenerator &rng, const Parameters &conditioned_on_parameters) const
  { return this->independent_simulate(rng); }
  Parameters subsample_independent_simulate(RandomNumberGenerator &rng, const std::string &variable_in) const;
  Parameters subsample_independent_simulate(RandomNumberGenerator &rng, const std::string &variable_in,
                                            const Parameters &conditioned_on_parameters) const
  { return this->subsample_independent_simulate(rng, variable_in); }
protected:
  std::string grid_variable;
  arma::colvec values;
  arma::colvec probabilities; // (normalised)
};

class GridRandomWalkProposalKernel : public UniformRandomWalkProposalKernel
{
public:
  GridRandomWalkProposalKernel(const std::string &variable_in, const arma::colvec &values_in);
  GridRandomWalkProposalKernel(const GridRandomWalkProposalKernel &another);
  Kernel* duplicate() const { return new GridRandomWalkProposalKernel(*this); }
  ProposalKernel* proposal_kernel_duplicate() const { return new GridRandomWalkProposalKernel(*this); }
  SymmetricProposalKernel* symmetric_proposal_kernel_duplicate() const { return new GridRandomWalkProposalKernel(*this); }
  CouplingKind natural_coupling() const { return CouplingKind::none; }
protected:
  double specific_evaluate_kernel(const Particle &proposed_particle, const Particle &old_particle) const;
  Parameters simulate(RandomNumberGenerator &rng, const Particle &particle) const;
  void simulate_into(RandomNumberGenerator &rng, const Particle &particle, ProposalTarget &target) const;
  // the neighbouring value: one step down or up with probability 1/2 each,
  // staying where a step would leave the grid (so the walk is symmetric)
  double step(RandomNumberGenerator &rng, double x) const;
  std::string grid_variable;
  arma::colvec values; // (sorted)
};

}

#endif
