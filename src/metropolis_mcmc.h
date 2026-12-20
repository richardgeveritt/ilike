#ifndef METROPOLISMCMC_H
#define METROPOLISMCMC_H

#include <RcppArmadillo.h>
#include <typeinfo>
#include <memory>
using namespace Rcpp;

#include <vector>
#include "mcmc.h"

namespace ilike
{

class SymmetricProposalKernel;
class EnsembleKalmanOutput;
class StandardMCMCOutput;

class MetropolisMCMC : public MCMC
{
  
public:
  
  MetropolisMCMC();
  
  // Gaussian random walk.
  MetropolisMCMC(size_t number_of_iterations_in,
                 const std::vector<Parameters> &initial_points_in,
                 const Parameters &proposal_variances);
  
  MetropolisMCMC(size_t number_of_iterations_in,
                 SymmetricProposalKernel* proposal_in);
  
  MetropolisMCMC(MCMCTermination* termination_in,
                 SymmetricProposalKernel* proposal_in);
  
  virtual ~MetropolisMCMC();
  
  MetropolisMCMC(const MetropolisMCMC &another);
  
  void operator=(const MetropolisMCMC &another);
  Kernel* duplicate() const;
  MCMC* mcmc_duplicate() const;
  // (virtual, C284: a chain output copying an exchange move must copy an exchange move)
  virtual MetropolisMCMC* metropolis_mcmc_duplicate() const;
  
  Particle move(RandomNumberGenerator &rng,
                const Particle &particle) const;

  void move_in_place(RandomNumberGenerator &rng,
  
                     Particle &particle) const;

  void move_in_place(RandomNumberGenerator &rng,

                     Particle &particle,

                     Particle &scratch) const;

  void adaptive_move_in_place(RandomNumberGenerator &rng,
                              Particle &particle,
                              Particle &scratch);

  void append_adaptation_state(std::vector<std::string> *names,
                               std::vector<double> *values,
                               bool final,
                               const std::string &prefix) const;

  bool adapts() const;
  // (U5a) a Metropolis move is reversible
  bool reversible_parts(std::string &why) const { return true; }
  // (dev/engine.md SS) one step of this class itself is a reversible kernel;
  // derived moves (PDMP, lifted, exchange, conditional SMC, ...) are not
  // claimed to be, so the test is on the exact class
  bool reversible_as_a_whole() const { return typeid(*this) == typeid(MetropolisMCMC); }
  // (unbiased MCMC, unbiased-mcmc.md UM-2) the coupled step: coupled proposals,
  // then each chain decides with the shared accept step and common uniforms
  bool can_couple(std::string &why) const;
  bool can_meet() const;
  void coupled_move_in_place(RandomNumberGenerator &rng,
                             Particle &x,
                             Particle &y,
                             Particle &scratch_x,
                             Particle &scratch_y) const;
  // (BA-1) its accept steps use the move's rule; (BA-2) portkey and coins
  // only in a Metropolis move itself (not the ratio-estimating moves built on it)
  bool takes_acceptance_rule(const AcceptanceTest &test, std::string &why) const;
  // (DA1) stages of delayed acceptance: in a Metropolis move itself (not the
  // ratio-estimating moves built on it, whose step's term is not a factor)
  bool takes_acceptance_stages(std::string &why) const;

  // (BA-2) with bernoulli_factory factors or portkey: factory_loops, the
  // loops of the Bernoulli factory in each decision; none otherwise
  void diagnostic_names(std::vector<std::string> &names) const;
  void diagnostic_move_in_place(RandomNumberGenerator &rng,
                                Particle &particle,
                                Particle &scratch,
                                bool adapting,
                                double* row);

  Particle subsample_move(RandomNumberGenerator &rng,
                          const Particle &particle) const;

  void smc_adapt(SMCOutput* current_state);
  void ensemble_adapt(EnsembleKalmanOutput* current_state);
  
  void set_index(Index* index_in);
  void set_index_if_null(Index* index_in);
  void set_cut_index(const Index* cut_index_in);
  
  void set_proposal_parameters(Parameters* proposal_parameters_in);
  
  std::vector<const ProposalKernel*> get_proposals() const;
  // the kernel, for a scan of moves on elements that reads and adapts its step
  SymmetricProposalKernel* get_symmetric_proposal() const { return this->proposal.get(); }
  
protected:

  // (DA1) the move's own index is the last stage
  const Index* index_for_stages() const { return this->index.get(); }
  void apply_gradient_index();
public:
  // (DA4) the pilot's trial proposal (MCMC::screen_trial)
  bool screen_trial(RandomNumberGenerator &rng, const Particle &current, Particle &trial,
                    double &log_proposal_terms) const;
  bool move_from_trial(RandomNumberGenerator &rng, Particle &particle, Particle &trial) const;
protected:


  double log_ratio(double numerator,
                   double denominator,
                   const Particle &old_particle,
                   const Particle &proposed_particle) const;

  
  void specific_mcmc_adapt(const Particle &current_particle,
                           size_t iteration_counter);
  
  StandardMCMCOutput* initialise_mcmc_output() const;
  
  // stored here
  // owned (dev/plan.md 3.5, CH3)
  std::unique_ptr<SymmetricProposalKernel> proposal;
  
  void make_copy(const MetropolisMCMC &another);
  
  // stored here (change to shared pointer so that memory is not duplicated)
  // owned (dev/plan.md 3.5, CH3)
  std::unique_ptr<Index> index;
  
};
}

#endif
