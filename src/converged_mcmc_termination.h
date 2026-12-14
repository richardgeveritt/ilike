#ifndef CONVERGEDMCMCTERMINATION_H
#define CONVERGEDMCMCTERMINATION_H

#include <RcppArmadillo.h>
using namespace Rcpp;

#include "mcmc_termination.h"

namespace ilike
{

// (O4, C551, dev/algorithms/optimisation.md) termination = converged(gradient
// = tol, max_iterations = n): for chains of optimiser moves (sgd, adam,
// newton), stop when the norm of the gradient each optimiser used at its last
// step is below tol (read from the optimisers' states in the chain's current
// particle: the move state kept under "ilike_optimiser_…", element 2), or at
// n iterations. A chain with no optimiser's state runs to n. (E) An exact
// optimiser whose line search found no step that raises the objective
// (element 3 = 2) counts as converged.
class ConvergedMCMCTermination : public MCMCTermination
{
public:
  ConvergedMCMCTermination();
  ConvergedMCMCTermination(double tolerance_in, size_t max_number_of_iterations_in);
  virtual ~ConvergedMCMCTermination();
  ConvergedMCMCTermination(const ConvergedMCMCTermination &another);
  void operator=(const ConvergedMCMCTermination &another);
  MCMCTermination* duplicate() const;

  bool terminate();
  bool terminate(const Particle &current);
  void set_parameters(StandardMCMCOutput* mcmc_output);

protected:
  void make_copy(const ConvergedMCMCTermination &another);
  double tolerance = 1e-8;
  size_t max_number_of_iterations = 10000;
  // not owned
  size_t* counter = NULL;
  StandardMCMCOutput* output = NULL;
};

}

#endif
