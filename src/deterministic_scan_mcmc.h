#ifndef DETERMINISTICSCANMCMC_H
#define DETERMINISTICSCANMCMC_H

#include <RcppArmadillo.h>
#include <memory>
using namespace Rcpp;

#include <vector>
#include "mcmc.h"

namespace ilike
{

class DeterministicScanMCMC : public MCMC
{
  
public:
  
  DeterministicScanMCMC();
  
  DeterministicScanMCMC(const std::vector<MCMC*> &moves_in);
  
  DeterministicScanMCMC(MCMCTermination* termination_in,
                        const std::vector<MCMC*> &moves_in);
  
  virtual ~DeterministicScanMCMC();
  
  DeterministicScanMCMC(const DeterministicScanMCMC &another);
  
  void operator=(const DeterministicScanMCMC &another);
  Kernel* duplicate() const;
  MCMC* mcmc_duplicate() const;
  // (virtual: a scan of moves on elements is copied as itself for each chain)
  virtual DeterministicScanMCMC* deterministic_scan_mcmc_duplicate() const;
  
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
  // (dev/algorithms/active-subspaces.md, kernel-only moves) the moves the scan
  // runs, by position; the others stay in the list for the paths that use
  // them as kernels (link_cycle) and run only there
  void set_order(const std::vector<size_t> &order_in);
  // (U5a) the moves in reverse order, each reversed; reversible parts when every move's are
  void move_in_place_reversed(RandomNumberGenerator &rng, Particle &particle) const;
  bool reversible_parts(std::string &why) const;

  // (unbiased MCMC, unbiased-mcmc.md UM-2) coupled steps of the parts
  bool can_couple(std::string &why) const;
  bool can_meet() const;
  // (UM-27.6) every part's kept state equal
  bool kept_states_equal(const Particle &x, const Particle &y) const
  {
    for (const auto &move : this->moves)
      if (!move->kept_states_equal(x, y))
        return false;
    return true;
  }
  void check_coupled_start(const Particle &x) const;
  void coupled_move_in_place(RandomNumberGenerator &rng,
                             Particle &x,
                             Particle &y,
                             Particle &scratch_x,
                             Particle &scratch_y) const;

  // the moves' diagnostics (C226), each move's columns prefixed moveK.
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
  bool reads_cached_factors() const;
  bool evaluate_unadjusted_factors(Particle &particle) const; // (C538)
  
  void set_proposal_parameters(Parameters* proposal_parameters_in);
  
  std::vector<const ProposalKernel*> get_proposals() const;
  
protected:
  
  void specific_mcmc_adapt(const Particle &current_particle,
                           size_t iteration_counter);
  
  StandardMCMCOutput* initialise_mcmc_output() const;
  
  std::vector<MCMC*> get_duplicate_moves() const;
  
  // Stored here.
  // owned (dev/plan.md 3.5, CH3)
  std::vector<std::unique_ptr<MCMC>> moves;
  
  std::vector<size_t> order;
  
  void make_copy(const DeterministicScanMCMC &another);
  
};
}

#endif
