#ifndef MCMC_H
#define MCMC_H

#include "factor_needs.h"
#include "hooks.h"
#include <RcppArmadillo.h>
#include <memory>
using namespace Rcpp;

#include "kernel.h"
#include "particle.h"
#include "distributions.h"
#include "coupling.h"
#include <functional>
#include "acceptance_test.h"

namespace ilike
{

class SMCOutput;
class MCMCTermination;
class MoveOutput;
class MCMCAdaptor;
class StochasticScanMCMC;
class DeterministicScanMCMC;
class Index;
class StandardMCMCOutput;
class AcceptUniforms;
class ProposalKernel;
class BernoulliFactory;
class AcceptanceStages;

// (unbiased MCMC, unbiased-mcmc.md UM-8.4) the generators and seed counters
// of a particle's factors, when one is an estimate: set to two fresh seeds
// before X's step (fresh), to the same again before Y's (repeat), and to new
// fresh seeds after, so that the two chains' estimates draw the same random
// numbers and no chain reuses numbers it used before. The generator objects
// are set (not redirected), so an output that keeps a pointer to one keeps a
// valid one.
struct EstimateStreams
{
  std::vector<RandomNumberGenerator*> generators;
  std::vector<size_t*> seeds;
  size_t generator_seed = 0;
  size_t counter = 0;
  size_t number_of_factors = 0;
  explicit EstimateStreams(const Particle &particle);
  bool empty() const { return this->generators.empty() && this->seeds.empty(); }
  void fresh(RandomNumberGenerator &rng);
  void repeat();
};

class MCMC : public Kernel
{
  
public:
  
  MCMC();
  MCMC(size_t number_of_iterations_in);
  MCMC(MCMCTermination* termination_in);
  virtual ~MCMC();
  
  MCMC(const MCMC &another);
  
  void operator=(const MCMC &another);
  virtual MCMC* mcmc_duplicate() const=0;
  
  MoveOutput* run(RandomNumberGenerator &rng,
                  const Particle &particle) const;
  // (dev/plan.md 3.21 (c6), step 2) as run, in a finished chain's output
  // (spare), whose objects the chain reuses; the same random numbers and
  // result as run. spare is used or deleted.
  MoveOutput* run_reusing(RandomNumberGenerator &rng,
                          const Particle &particle,
                          MoveOutput* spare) const;
  // (dev/plan.md 3.21 (c6)) the same, the chain starting from start itself
  // (moved in, not copied: a caller that made its own copy hands it over)
  MoveOutput* run(RandomNumberGenerator &rng,
                  Particle &&start) const;
  MoveOutput* run_reusing(RandomNumberGenerator &rng,
                          Particle &&start,
                          MoveOutput* spare) const;

  MoveOutput* subsample_run(RandomNumberGenerator &rng,
                            const Particle &particle) const;
protected:
  // the chain itself, in mcmc_output, building proposals in scratch
  MoveOutput* run_chain(RandomNumberGenerator &rng,
                        Particle &&current_particle,
                        StandardMCMCOutput* mcmc_output,
                        Particle &scratch) const;
public:

  // One application of the kernel to particle, updating it in place. The
  // result is the same as particle = move(rng, particle), but a rejected
  // proposal leaves particle untouched instead of returning a copy of it
  // (a full copy of the parameters and of every factor output). The default
  // does exactly the assignment; Metropolis, Metropolis-Hastings and the
  // sweeps override it. Used by run().
  virtual void move_in_place(RandomNumberGenerator &rng,
                             Particle &particle) const;

  // As move_in_place(rng, particle), with a scratch particle owned by the
  // caller (one per chain) in which proposals are built and which is
  // swapped with particle on acceptance (dev/plan.md, Stage 3 (a)). Same
  // random numbers and results. Default: ignores scratch.
  virtual void move_in_place(RandomNumberGenerator &rng,
                             Particle &particle,
                             Particle &scratch) const;

  // As move_in_place(rng, particle, scratch), then one step of adaptation of
  // this chain's own copy of the move (dev/plan.md 3.2): used by run() only
  // when the move adapts. Metropolis and Metropolis-Hastings moves give the
  // adaptor the previous, proposed and current states and the acceptance
  // probability; the default refuses (MCMCAdaptor::mcmc_adapt).
  virtual void adaptive_move_in_place(RandomNumberGenerator &rng,
                                      Particle &particle,
                                      Particle &scratch);

  // The adaptation state of this move's kernels (MCMCAdaptor::append_state);
  // nothing for moves that do not adapt.
  virtual void append_adaptation_state(std::vector<std::string> *names,
                                       std::vector<double> *values,
                                       bool final,
                                       const std::string &prefix) const;

  // Per-iteration diagnostics (3.18 item 9, C212): the names of the columns
  // (none by default; nuts: tree_depth, leapfrog_steps, divergent,
  // accept_stat). When there are some, run() moves with
  // diagnostic_move_in_place, which is move_in_place (or, if adapting,
  // adaptive_move_in_place) also filling one row; the row goes to the chain's
  // output, not to the move, which several chains may share.
  virtual void diagnostic_names(std::vector<std::string> &names) const {}
  virtual void diagnostic_move_in_place(RandomNumberGenerator &rng,
                                        Particle &particle,
                                        Particle &scratch,
                                        bool adapting,
                                        double* row);
  // Whether the move is in a warm-up: adapting with `until`, not yet stopped
  // (diagnostics after it count towards the divergence warning).
  virtual bool warming_up() const { return false; }

  // Store every thin-th iteration of a run (MCMC(..., thin); default 1).
  void set_thin(size_t thin_in);
  size_t get_thin() const { return this->thin; }
  // (IF3, C420) iterations 1..burn_in of a run are not stored (MCMC(..., burn_in); default 0)
  void set_burn_in(size_t burn_in_in) { this->burn_in = burn_in_in; }
  // (DA5b, mcmc-kernels.md DA-5a) MCMC(): surrogates fitted(lik, variables)
  // refit along each chain from its states, at iterations 2^k (during
  // burn-in only, when there is one)
  void set_fit_along_chain(bool fit) { this->fit_along_chain = fit; }
  // (DA6, mcmc-kernels.md Q-DA6) refresh = TRUE with screens: before each
  // proposal, the current point's surrogates drawn again (an exact Gibbs
  // step on their random numbers, independent of everything else given the
  // parameters), so a lucky surrogate value cannot hold the chain
  // (Q-DA6, owner 2026-12-19: "Default refresh to true for every estimated
  // surrogate") refresh given (on or off), and MCMC()'s default when it is
  // not: the estimated surrogates refreshed (an estimate that can be 0 makes
  // the chain biased otherwise, mcmc-kernels.md DA-6a)
  void set_refresh_screens(bool refresh) { this->refresh_mode = refresh ? 1 : 2; }
  void set_refresh_estimated_by_default(bool by_default) { this->refresh_estimated_by_default = by_default; }
  bool refreshes_screens() const { return (this->refresh_mode == 1) || ((this->refresh_mode == 0) && this->refresh_estimated_by_default); }
  size_t get_burn_in() const { return this->burn_in; }
  // (dev/plan.md 3.21 (c5)) whether a run stores its iterations: an SMC's
  // moves need only each chain's final state (kept apart), so the SMC turns
  // this off (not for MCMC runs, whose chains are their output, nor for
  // waste-free SMC, which uses every state; a chain that adapts or records
  // diagnostics still records)
  void set_store_iterations(bool store_iterations_in) { this->store_iterations = store_iterations_in; }
  // (WP, dev/algorithms/smc.md) an SMC whose output is each particle's final
  // state: a run stores only its final state (a chain that adapts or records
  // diagnostics still records every state; the SMC's writer keeps the last)
  void set_store_final_only(bool store_final_only_in) { this->store_final_only = store_final_only_in; }

  // The number of iterations a run makes, when the termination fixes it in
  // advance (iterations(n)); 0 otherwise.
  size_t known_number_of_iterations() const;

  // Whether the move adapts its kernel as it runs (a proposal with an MCMC
  // adaptor). If not, the particles' outputs share one kernel.
  virtual bool adapts() const { return false; }

  // (dev/plan.md 3.22 U5a, C310) the kernel of an annealed (AIS MCMC) move:
  // move_in_place_reversed makes the move with its parts in reverse order
  // (the move itself for a single move; a scan's moves, or elements,
  // reversed), so that a move followed by its reverse is reversible when
  // each part is (the symmetric scan); reversible_parts says whether each
  // part is a reversible kernel for the target (why not, in why, if not)
  virtual void move_in_place_reversed(RandomNumberGenerator &rng, Particle &particle) const { this->move_in_place(rng, particle); }
  virtual bool reversible_parts(std::string &why) const
  {
    why = "this kind of move is not known to be reversible";
    return false;
  }
  // (dev/engine.md SS) whether one application of the move is by itself a
  // reversible kernel for its target (one Metropolis or Metropolis-Hastings
  // step), so that a symmetric scan of this move alone need not run it again
  // in reverse; false for a scan of parts (moves or elements), whose single
  // application is reversible only as a palindrome, and by default
  virtual bool reversible_as_a_whole() const { return false; }

  // (A2) a move whose step runs other moves of its cycle (an annealed move's
  // kernel) points at them: called by the cycle when it is built and after
  // each copy, with the cycle's moves in order
  virtual void link_kernel(const std::vector<const MCMC*> &cycle) {}
  
  // could change to also have MoveOutput*
  // change when needed
  // EnsembleMember and particle should merge
  
  // Mh has its own parameters.
  // Stochastic has some weights.
  // MH has sim prop and eval prop, take in params. Use current value in acceptance, Set current value if accepted.
  // Proposal needs to call simulate in all llhdoutputs
  
  virtual void set_index(Index* index_in)=0;
  virtual void set_index_if_null(Index* index_in)=0;

  // Cut factors: they depend on what this move changes, but are deliberately
  // left out of its acceptance ratio (as in a "cut" model). They are
  // re-evaluated at the new point when a proposal is accepted, so the
  // per-factor cache stays valid for later moves. Copies cut_index_in (the
  // caller keeps ownership). Must be called after the move's own index is set.
  // Only Metropolis, Metropolis-Hastings and unadjusted moves support cuts.
  virtual void set_cut_index(const Index* cut_index_in);

  // Turn on the optional consistency check of the factor indices (see
  // check_carried_over_factors). label names the move in error messages.
  void set_check_factor_index(bool check, const std::string &label);

  // Whether this move reads cached factor values (for an acceptance-ratio
  // denominator). True for Metropolis and Metropolis-Hastings moves; false
  // for unadjusted moves; a sweep reads them if any of its moves does.
  virtual bool reads_cached_factors() const;

  // (C538, smc.md UA-SMC) evaluates, on a particle this move has run on, the
  // factors its unadjusted moves left unevaluated (their own and cut factors,
  // which got fresh outputs); true if there were any. SMC calls it after the
  // move's chain: its weights need the particle's target, which unadjusted
  // moves do not evaluate. Nothing for other moves.
  virtual bool evaluate_unadjusted_factors(Particle &particle) const { return false; }

  // (C5200, dev/engine.md PE-Q2) What every loop over a chain's steps does
  // after step number `step` (from 1) and before it stores the state. The
  // loops are run_chain, run_coupled_pair, SMC's flat moves and its waste-free
  // chains; a rule that each must follow goes here, once (C1763 was one of
  // them missed in one loop). kept: the state will be stored, or read by
  // something other than the next move, so its factors must be evaluated
  void end_step(Particle &particle, size_t step, bool kept) const;
  
  virtual void set_proposal_parameters(Parameters* proposal_parameters_in)=0;
  
  virtual std::vector<const ProposalKernel*> get_proposals() const=0;

  // (C2990) what the move needs of its factors (factor_needs.h): its
  // proposals' needs, and a move's own added by its class. Asked once, when
  // the moves are built
  virtual void factor_needs(std::vector<FactorNeed> &needs) const;

  // whether everything the moves learn from a population of particles can be
  // forgotten before another run (SMCAdaptor::starts_afresh), and doing so
  virtual bool starts_afresh() const;
  void start_run();
  
  void mcmc_adapt(const Particle &current_particle,
                  size_t iteration_counter);
  
  MCMCTermination* get_duplicated_termination() const;
  MCMCTermination* get_termination() const { return this->termination.get(); }

  // (mcmc-kernels.md BA-1) the move's acceptance rule (default Metropolis).
  // Setting another rule stops, with the reason, for a move that does not
  // take one (takes_acceptance_rule).
  void set_acceptance(const AcceptanceTest &test);
  const AcceptanceTest& get_acceptance() const { return this->acceptance; }
  // whether the move's accept step can use the rule test (other than
  // Metropolis; why not, in why, if not): moves whose accept steps go
  // through the shared test say yes to Barker's rule; portkey, whose
  // decision is the Bernoulli factory's, only Metropolis and
  // Metropolis-Hastings moves themselves
  virtual bool takes_acceptance_rule(const AcceptanceTest &test, std::string &why) const
  {
    why = "this move has no accept step whose rule can be changed";
    return false;
  }
  // (BA-2) the coins of the move's bernoulli_factory factors (shared between
  // copies: it is not changed after it is set). Needs Barker's rule or
  // portkey on the move, and a Metropolis or Metropolis-Hastings move (the
  // same test as portkey's).
  void set_bernoulli_factory(const std::shared_ptr<const BernoulliFactory> &factory_in);

  // (DA1, mcmc-kernels.md DA) stages of delayed acceptance before the move's
  // own factors: the screens F_1, ..., F_{K-1} (0-based factor positions);
  // the last stage is the move's index, whenever it is set. Stops, with the
  // reason, for a move whose accept step cannot take them
  // (takes_acceptance_stages). The screens' factors outside the move's index
  // get new outputs in a proposed particle, as cut factors do.
  void set_acceptance_screens(const std::vector<std::vector<size_t>> &screens_in);
  bool has_acceptance_stages() const { return this->screens != NULL; }
  virtual bool takes_acceptance_stages(std::string &why) const
  {
    why = "this move's accept step has no stages";
    return false;
  }
  // (DA1, DA2) the surrogates that the moves' stages read (NULL: none).
  // They are not part of the target, so the sampler's own evaluations leave
  // them out: SMC with MCMC moves (which runs MCMC() too) evaluates them in
  // its first generation, and the moves keep them up to date after that
  void set_surrogate_index(const std::vector<size_t> &factors);
  const Index* get_surrogate_index() const { return this->surrogate_index.get(); }
  // (DA4, abc.md DA4a) smc_adapt = pass(eps, A): in SMC, the screen's
  // tolerance variable eps chosen before each step's moves so that A
  // particles are expected to pass the first stage (a pilot of trial
  // proposals, then discarded). NULL: none.
  struct ScreenPass
  {
    std::string variable;
    size_t passing = 0;
    // (Everitt & Rowińska's rule) the trials are the first moves: each
    // particle's trial proposal accepted or not through the stages at the
    // tolerance they chose (not exact given the population: the tolerance
    // depends on every particle's proposal, its own included)
    bool reuse = false;
  };
  void set_screen_pass(const std::string &variable, size_t passing, bool reuse = false);
  const ScreenPass* get_screen_pass() const { return this->screen_pass.get(); }
  // the first stage's factors (NULL without stages)
  const Index* first_stage_factors() const;
  // (DA4) a trial proposal from current for the pilot: its first stage's
  // factors evaluated (their draws made), and the proposal's own terms of
  // the first stage's log ratio; false if this move cannot make one
  virtual bool screen_trial(RandomNumberGenerator &rng, const Particle &current, Particle &trial,
                            double &log_proposal_terms) const { return false; }
  // (DA4, pass(…, reuse = TRUE)) the decision on a trial made by
  // screen_trial, as the move's own proposal; false if this move cannot
  virtual bool move_from_trial(RandomNumberGenerator &rng, Particle &particle, Particle &trial) const { return false; }
  // (DA2) gradient = [...] with screens: the factors (0-based positions)
  // whose gradient the move's proposal uses, in place of the move's own (a
  // surrogate's, for a trajectory or a drift on the cheap approximation; the
  // stages still correct for it)
  void set_gradient_factors(const std::vector<size_t> &factors);

  // (unbiased MCMC, dev/algorithms/unbiased-mcmc.md UM-2) How this move's proposals are
  // coupled in a pair of chains (automatic by default: the kernel's own choice).
  void set_coupling(const Coupling &coupling_in) { this->coupling = coupling_in; }
  const Coupling& get_coupling() const { return this->coupling; }
  // whether the move has a coupled step (why not, in why, if not), and whether
  // that step can make two different chains equal (a common-random-number
  // step alone brings them closer but cannot); a sweep needs every part to
  // couple and one part to meet
  virtual bool can_couple(std::string &why) const
  {
    why = "this kind of move cannot be coupled yet (unbiased MCMC couples metropolis, metropolis_hastings and independent_mh moves, "
          "and sweeps of them)";
    return false;
  }
  virtual bool can_meet() const { return false; }
  // (UM-27.6) whether two chains with equal parameters are also equal in the
  // state this move keeps between iterations (a PDMP's velocity); true by
  // default: moves that keep no state of the chain have nothing to compare
  virtual bool kept_states_equal(const Particle &x, const Particle &y) const { return true; }
  // (UM-8.6) checks that need a chain's state, made at the start of every
  // coupled pair before any move, so that a refusal does not depend on
  // whether the run reaches a coupled step (stops with the reason); nothing
  // by default, sweeps ask their parts
  virtual void check_coupled_start(const Particle &x) const {}
  // (unbiased-mcmc.md UM-38; Deligiannidis, Jacob, Khribch and Wang 2024,
  // Alg. 4) the pair can meet at tau = 1: X_0 and Y_0 are independent draws
  // from the move's independent proposal q, and X's step alone (lag 1) takes
  // Y_0 as its proposal (a draw from q, independent of X_0), so X_1 = Y_0 when
  // it is accepted. tau_one_starts draws X_0 and Y_0 (into x and y; drawn_y:
  // Y_0's proposed values) and returns false for a move that cannot;
  // tau_one_first_step is X's first step from drawn_y (or from y, Y_0, itself).
  void set_tau_one(bool tau_one_in) { this->tau_one = tau_one_in; }
  bool get_tau_one() const { return this->tau_one; }
  virtual bool tau_one_starts(RandomNumberGenerator &rng, Particle &x, Particle &y, Particle &scratch_x, Particle &scratch_y,
                              Parameters &drawn_y) const { return false; }
  virtual void tau_one_first_step(RandomNumberGenerator &rng, Particle &x, const Particle &y, const Parameters &drawn_y,
                                  Particle &scratch_x) const
  {
    ilike::stop("unbiased MCMC: this move cannot take its first proposal from the other chain.");
  }
  // one coupled step of the chains x and y: each moves by this move's kernel,
  // jointly (coupled proposals, common uniforms); scratch_x and scratch_y are
  // the chains' scratch particles, as in move_in_place
  virtual void coupled_move_in_place(RandomNumberGenerator &rng,
                                     Particle &x,
                                     Particle &y,
                                     Particle &scratch_x,
                                     Particle &scratch_y) const;
  // (UM-1) a lagged pair: x alone for lag steps, then coupled steps of
  // (X_t, Y_{t-lag}) until they meet, then x alone until time length. The
  // outputs hold X_0, ..., X_{max(length, tau)} and Y_0, ..., Y_{tau - lag}
  // (the starting states stored); returns the meeting time tau. (UM-12) With
  // cap > 0 (at least length and lag + 1), the coupled steps also stop at time
  // cap: then met is set false and the time returned is cap.
  size_t run_coupled_pair(RandomNumberGenerator &rng,
                          Particle &&x,
                          Particle &&y,
                          size_t length,
                          size_t lag,
                          size_t cap,
                          bool &met,
                          MoveOutput** x_output,
                          MoveOutput** y_output) const;

protected:

  // (BA-1) the rule of the move's accept step
  AcceptanceTest acceptance;
  // (BA-2) its bernoulli_factory factors' coins (NULL: none)
  std::shared_ptr<const BernoulliFactory> factory;
  // (DA1) its screens (NULL: none), and its stages: the screens and the
  // move's index, remade with index_with_cut whenever the index changes
  std::shared_ptr<const std::vector<std::vector<size_t>>> screens;
  std::shared_ptr<const AcceptanceStages> stages;
  // (DA1) the move's own index, for its stages (NULL for moves without them)
  virtual const Index* index_for_stages() const { return NULL; }
  // (DA1, DA2) the surrogates of the moves' screens (NULL: none)
  std::shared_ptr<const Index> surrogate_index;
  // (DA4) pass(eps, A) (NULL: none)
  std::shared_ptr<const ScreenPass> screen_pass;
  // (DA2) the proposal's gradient index (NULL: the move's own), given to the
  // proposal whenever the move's index is set (apply_gradient_index)
  std::shared_ptr<Index> gradient_index;
  virtual void apply_gradient_index() {}
  // (unbiased MCMC, UM-2) how its proposals are coupled in a pair of chains
  Coupling coupling;
  // (UM-38) X_0, Y_0 from the move's proposal, and X's first proposal Y_0
  bool tau_one = false;
  // (UM-8.4) the coupled step of the Metropolis-type moves: coupled proposals
  // (each chain's built in its scratch), then X's decision and Y's, with
  // common uniforms; decide(stream, uniforms, current, proposed) gives a
  // chain's decision, its own random numbers (a ratio step's draws) from
  // stream, one fresh stream per step for both chains; accept commits an
  // accepted proposal before it is swapped in. With factors whose value is an
  // estimate, both chains' estimates draw the same fresh random numbers.
  void coupled_step(RandomNumberGenerator &rng,
                    Particle &x,
                    Particle &y,
                    Particle &scratch_x,
                    Particle &scratch_y,
                    const ProposalKernel* proposal,
                    const Index* new_outputs_index,
                    const std::function<bool(RandomNumberGenerator&, AcceptUniforms&, const Particle&, Particle&)> &decide,
                    const std::function<void(Particle&)> &accept,
                    const Index* target_index = NULL) const;

  // Every thin-th iteration of a run is stored.
  size_t thin = 1;
  size_t burn_in = 0;
  bool fit_along_chain = false; // (DA5b)
  int refresh_mode = 0; // (DA6) 0: not given, 1: on, 2: off
  bool refresh_estimated_by_default = false; // (Q-DA6) MCMC()
  bool store_iterations = true;
  bool store_final_only = false; // (WP)
  
  friend StochasticScanMCMC;
  friend DeterministicScanMCMC;
  
  virtual StandardMCMCOutput* initialise_mcmc_output() const=0;
  
  virtual void specific_mcmc_adapt(const Particle &current_particle,
                                   size_t iteration_counter)=0;
  
  // Stored here.
  // owned (dev/plan.md 3.5, CH3)
  std::unique_ptr<MCMCTermination> termination;

  // Owned copy of the cut factors (NULL: none).
  // owned (dev/plan.md 3.5, CH3)
  std::unique_ptr<Index> cut_index;

  // Owned union of the move's index and cut_index (NULL when there is no cut):
  // the factors that get new outputs in a proposed particle.
  // owned (dev/plan.md 3.5, CH3)
  std::unique_ptr<Index> index_with_cut;

  // Recompute index_with_cut from the move's index; call whenever either
  // index changes.
  void update_index_with_cut(const Index* move_index);

  // Replace cut_index by a copy of cut_index_in (used by the subclasses'
  // set_cut_index, which then call update_index_with_cut).
  void store_cut_index(const Index* cut_index_in);

  // The factors that get new outputs in a proposed particle for this move.
  const Index* get_new_outputs_index(const Index* move_index) const;

  // Evaluate the cut factors of an accepted particle at its new parameters.
  void refresh_cut_factors(Particle &accepted_particle) const;
  void subsample_refresh_cut_factors(Particle &accepted_particle) const; // (C2300)

  // Optional check (off by default): after a move is accepted, stop if any
  // exact factor that was carried over (neither in the move's index nor cut)
  // changed value, i.e. it did not cancel in the acceptance ratio.
  bool check_factor_index;
  std::string move_label;
  void check_carried_over_factors(const Particle &accepted_particle,
                                  const Index* move_index) const;
  
  // stored here
  //Index* index;
  
  void make_copy(const MCMC &another);
  
};
// (A2) give each move of a cycle the cycle's moves (MCMC::link_kernel)
void link_cycle(const std::vector<std::unique_ptr<MCMC>> &moves);

}

#endif
