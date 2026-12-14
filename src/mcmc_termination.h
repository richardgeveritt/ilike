#ifndef MCMCTERMINATION_H
#define MCMCTERMINATION_H

#include <RcppArmadillo.h>
using namespace Rcpp;

#include <vector>
#include "particles.h"
#include "standard_mcmc_output.h"

namespace ilike
{

class MCMC;

class MCMCTermination
{
  
public:
  
  MCMCTermination();
  virtual ~MCMCTermination();
  
  MCMCTermination(const MCMCTermination &another);
  
  void operator=(const MCMCTermination &another);
  virtual MCMCTermination* duplicate() const=0;
  
  virtual bool terminate()=0;
  // (C551) the same with the chain's current state, which the run loop moves
  // in place (the output's back() is the state only at the end): by default
  // terminate(); converged() reads the optimisers' states from it
  virtual bool terminate(const Particle &current) { return this->terminate(); }
  
  virtual void set_parameters(StandardMCMCOutput* mcmc_output)=0;

  // The number of iterations a run will make, if known in advance (0 if
  // not): used to reserve the storage for the chain.
  virtual size_t get_known_number_of_iterations() const { return 0; }
  
protected:
  
  void make_copy(const MCMCTermination &another);
  
};
}

#endif
