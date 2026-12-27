#ifndef METROPOLISHASTINGSMCMC_H
#define METROPOLISHASTINGSMCMC_H

#include <RcppArmadillo.h>
#include <typeinfo>
#include <memory>
using namespace Rcpp;

#include <vector>
#include "mcmc.h"
#include "proposal_kernel.h"

namespace ilike
{

class StandardMCMCOutput;

class MetropolisHastingsMCMC : public MCMC
{
  
public:
  
  MetropolisHastingsMCMC();
  
  // Gaussian random walk.
  MetropolisHastingsMCMC(size_t number_of_iterations_in,
                         const std::string &variable_name_in,
                         const arma::mat &proposal_covariance_in);
  MetropolisHastingsMCMC(size_t number_of_iterations_in,
                         const std::vector<std::string> &variable_names_in,
                         const std::vector<arma::mat> &proposal_covariances_in);
  
  MetropolisHastingsMCMC(size_t number_of_iterations_in,
                         ProposalKernel* proposal_in);
  
  MetropolisHastingsMCMC(MCMCTermination* termination_in,
                         ProposalKernel* proposal_in);
  
  virtual ~MetropolisHastingsMCMC();
  
  MetropolisHastingsMCMC(const MetropolisHastingsMCMC &another);
  
  void operator=(const MetropolisHastingsMCMC &another);
  Kernel* duplicate() const;
  MCMC* mcmc_duplicate() const;
  // (virtual: an adapting move is copied for each chain through it, and a
  // NoUTurnMCMC must stay one, C210)
  virtual MetropolisHastingsMCMC* metropolis_hastings_mcmc_duplicate() const;

  // the proposal's, and for a trajectory those of its accept step
  void factor_needs(std::vector<FactorNeed> &needs) const;
  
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
  // (U5a) a Metropolis-Hastings move is reversible
  bool reversible_parts(std::string &why) const { return true; }
  // (dev/engine.md SS) one step of this class itself is a reversible kernel;
  // derived moves (PDMP, lifted, exchange, conditional SMC, ...) are not
  // claimed to be, so the test is on the exact class
  bool reversible_as_a_whole() const { return typeid(*this) == typeid(MetropolisHastingsMCMC); }
  // (unbiased MCMC, unbiased-mcmc.md UM-2) the coupled step: coupled proposals,
  // then each chain decides with the shared accept step and common uniforms
  bool can_couple(std::string &why) const;
  bool can_meet() const;
  // (UM-38) tau = 1 possible, for an independent proposal
  bool tau_one_starts(RandomNumberGenerator &rng, Particle &x, Particle &y, Particle &scratch_x, Particle &scratch_y,
                      Parameters &drawn_y) const;
  void tau_one_first_step(RandomNumberGenerator &rng, Particle &x, const Particle &y, const Parameters &drawn_y,
                          Particle &scratch_x) const;
  void coupled_move_in_place(RandomNumberGenerator &rng,
                             Particle &x,
                             Particle &y,
                             Particle &scratch_x,
                             Particle &scratch_y) const;
  // (BA-1) its accept steps use the move's rule; not with an hmc or hug
  // proposal with extra chances, whose kernel decides by the Metropolis rule
  // (BA-2) portkey and coins only in a Metropolis-Hastings move itself
  bool takes_acceptance_rule(const AcceptanceTest &test, std::string &why) const;
  // (DA1) stages of delayed acceptance: in a Metropolis-Hastings move itself
  // (not the moves built on it), and not with hmc's extra chances
  bool takes_acceptance_stages(std::string &why) const;

  // diagnostics of an hmc proposal (C226): leapfrog_steps, accept_stat,
  // energy_error (H* - H, minus the log acceptance ratio) and divergent
  // (energy error above 1000, or not finite); none for other proposals
  void diagnostic_names(std::vector<std::string> &names) const;
  void diagnostic_move_in_place(RandomNumberGenerator &rng,
                                Particle &particle,
                                Particle &scratch,
                                bool adapting,
                                double* row);
  bool warming_up() const;

  Particle subsample_move(RandomNumberGenerator &rng,
                          const Particle &particle) const;

  void smc_adapt(SMCOutput* current_state);
  void ensemble_adapt(EnsembleKalmanOutput* current_state);
  
  void set_index(Index* index_in);
  void set_index_if_null(Index* index_in);
  void set_cut_index(const Index* cut_index_in);
  
  void set_proposal_parameters(Parameters* proposal_parameters_in);
  
  std::vector<const ProposalKernel*> get_proposals() const;
  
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

  
  void specific_mcmc_adapt(const Particle &current_particle,
                           size_t iteration_counter);
  
  StandardMCMCOutput* initialise_mcmc_output() const;
  
  // stored here
  // owned (dev/plan.md 3.5, CH3)
  std::unique_ptr<ProposalKernel> proposal;
  
  void make_copy(const MetropolisHastingsMCMC &another);
  
  // stored here
  // owned (dev/plan.md 3.5, CH3)
  std::unique_ptr<Index> index;
  
};
}

#endif
