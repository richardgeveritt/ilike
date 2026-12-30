#ifndef INPLACEELEMENTSCANMCMC_H
#define INPLACEELEMENTSCANMCMC_H

#include "linear_algebra.h"
#include "hooks.h"

#include <memory>
#include <string>
#include <vector>
#include "deterministic_scan_mcmc.h"
#include "element_random_walk_proposal_kernel.h"

namespace ilike
{

class Index;

// A scan of Metropolis random-walk moves on the elements of one variable,
// made in place (dev/plan.md I4c-2). For each element: the element is changed
// in the current particle; each plate factor in the move's index recomputes
// only the terms reading that element (keeping their old values), and every
// other factor in the index gets a new output (keeping the old one); then
// the proposal is accepted, or the element, the terms and the outputs are
// restored. No particle is copied, so an update costs the terms it touches
// (and O(log n) to re-add each plate's terms). The random numbers, and so
// the chain, are those of the same moves made through proposed particles:
// those moves (the element moves this scan holds, as a DeterministicScanMCMC)
// are used instead wherever the in-place path does not apply (factors not
// held as a vector of outputs, ensemble factors, subsampling).
// With `states` given (gibbs(s[j]), I4c-3) each element is instead drawn
// from its full conditional over those states: each state is set in turn
// and the factors in the move's index evaluated (each costing the terms
// reading the element), then a state is drawn and kept. The factors must be
// exact (a Gibbs draw needs the exact conditional); there is no copy-based
// equivalent, so the in-place path must apply.
// With step normal_conditional (gibbs on a normal mean, C206) the element's
// full conditional is normal, so its log density is exactly quadratic: it is
// evaluated (as for states) at three values, the quadratic gives the
// conditional's mean and variance, and a draw from it is accepted with the
// Metropolis-Hastings ratio of that independent proposal (1 up to rounding;
// computed, so the chain stays exact whatever the rounding).
// With step gamma_, invgamma_ or beta_conditional (C215) the log full
// conditional is exactly a phi1(v) + b phi2(v) + c, with (phi1, phi2) =
// (log v, v), (log v, 1/v) or (log v, log(1 - v)): evaluated at three values
// inside the support, it gives a and b, hence the gamma, inverse gamma or
// beta conditional, drawn and accepted in the same way.
// (unbiased MCMC, unbiased-mcmc.md UM-8.5) the draws of one element scan of
// chain X, recorded, for chain Y's scan to follow: at each element Y completes
// the maximal coupling of its own law with X's from X's draw (its second
// half), and uses X's accept uniforms
struct CoupledElementDraws
{
  // a law: the probabilities over the states, or a family and two parameters
  enum Family : unsigned char { none, categorical, normal, gamma, invgamma, beta, uniform };
  struct Record
  {
    Family family = none;
    std::vector<double> probabilities;
    size_t chosen = 0;
    double first = 0.0;
    double second = 0.0;
    double value = 0.0;
    std::vector<double> uniforms;
    // (UM-27.3) X's uniform of a draw over states (for common random
    // numbers); the element, and X's value of it after its update (for
    // maximal_then_common)
    double uniform = 0.0;
    size_t row = 0;
    size_t column = 0;
    double after = 0.0;
  };
  // (UM-27.3) how Y follows: maximal couplings (the default), common random
  // numbers (Y's draw F_Y^-1(F_X(X's draw))), or maximal until the first
  // element whose two values differ, then common for the rest of the scan
  enum Mode : unsigned char { maximal, common, maximal_then_common };
  Mode mode = maximal;
  bool switched = false;
  bool following = false;
  std::vector<Record> records;
  size_t position = 0;
  // whether Y follows this element by common random numbers
  bool common_now() const { return this->following && ((this->mode == common) || this->switched); }
  // X: a new record; Y: X's record for the same element
  Record& next()
  {
    if (!this->following)
    {
      this->records.emplace_back();
      return this->records.back();
    }
    if (this->position >= this->records.size())
      ilike::stop("unbiased MCMC: the two chains' scans visited different elements.");
    return this->records[this->position++];
  }
};

class InPlaceElementScanMCMC : public DeterministicScanMCMC
{
public:
  void factor_needs(std::vector<FactorNeed> &needs) const; // (C2990)

  InPlaceElementScanMCMC();
  // element_moves_in: one MetropolisMCMC with an ElementRandomWalkProposalKernel
  // per element, in the same order (takes ownership)
  InPlaceElementScanMCMC(MCMCTermination* termination_in,
                         const std::vector<MCMC*> &element_moves_in,
                         const std::string &variable_in,
                         const std::vector<size_t> &rows_in,
                         const std::vector<size_t> &columns_in,
                         const std::vector<double> &scales_in,
                         ElementStep step_in,
                         const std::vector<double> &states_in = std::vector<double>());
  virtual ~InPlaceElementScanMCMC();

  InPlaceElementScanMCMC(const InPlaceElementScanMCMC &another);
  void operator=(const InPlaceElementScanMCMC &another);
  Kernel* duplicate() const;
  MCMC* mcmc_duplicate() const;
  DeterministicScanMCMC* deterministic_scan_mcmc_duplicate() const;

  Particle move(RandomNumberGenerator &rng,
                const Particle &particle) const;
  // the scan reads the factors' cached values in every mode (a Metropolis
  // denominator, a Gibbs conditional); a gibbs scan holds no element moves,
  // so the scan's default (asking its moves) would say it does not, and an
  // SMC would then not reset the particle's target from the cache after the
  // move (C206)
  bool reads_cached_factors() const { return true; }
  void move_in_place(RandomNumberGenerator &rng,
                     Particle &particle) const;
  void move_in_place(RandomNumberGenerator &rng,
                     Particle &particle,
                     Particle &scratch) const;

  void set_index(Index* index_in);
  void set_index_if_null(Index* index_in);
  void set_cut_index(const Index* cut_index_in);
  // (U5a) the elements in reverse order; each element's update (a Metropolis
  // move or a draw from its full conditional) is reversible
  void move_in_place_reversed(RandomNumberGenerator &rng, Particle &particle) const;
  bool reversible_parts(std::string &why) const { return true; }
  // (unbiased MCMC, unbiased-mcmc.md UM-8.5) X's scan recording its draws,
  // then Y's following them (maximal couplings of each element's draws)
  bool can_couple(std::string &why) const;
  bool can_meet() const;
  void coupled_move_in_place(RandomNumberGenerator &rng,
                             Particle &x,
                             Particle &y,
                             Particle &scratch_x,
                             Particle &scratch_y) const;
  // (BA-1) its accept tests use the scan's rule (set with its element moves');
  // not portkey, whose decision is the Bernoulli factory's
  bool takes_acceptance_rule(const AcceptanceTest &test, std::string &why) const
  {
    why = "moves on elements take accept = barker only (no portkey, and no bernoulli_factory factors)";
    return !test.is_portkey();
  }

  // adaptation (dev/plan.md, "adaptation of element moves"): along the chain
  // each element's kernel adapts its step from the element's acceptance
  // probability (an ElementScaleAdaptor); from SMC particles every element's
  // step is set at once to c times its conditional sd given all the other
  // parameters (one precision matrix for the scan)
  void adaptive_move_in_place(RandomNumberGenerator &rng,
                              Particle &particle,
                              Particle &scratch);
  void smc_adapt(SMCOutput* current_state);
  // (the elements' steps set from the particles are kept from run to run)
  bool starts_afresh() const { return (this->smc_constant <= 0.0) && DeterministicScanMCMC::starts_afresh(); }
  void ensemble_adapt(EnsembleKalmanOutput* current_state);
  void set_smc_constant(double constant_in) { this->smc_constant = constant_in; }
  // (T1 stage d) states 1..L of a target symmetric in the labels: one free
  // label stands for all (Neal's Algorithm 3)
  void set_free_labels(bool free_in) { this->free_labels = free_in; }
  // (C468) the variable's entries along `dimension` (0: rows, 1: columns)
  // beyond the model indicator's value are not in the target (a variable in
  // loops to k, k ~ categorical(…)): their updates are skipped, drawing no
  // random numbers, on every path (as the paper's TSMC, whose particles hold
  // only the current model's entries)
  void set_active_indicator(const std::string &indicator_in, size_t dimension_in)
  { this->active_indicator = indicator_in; this->active_dimension = dimension_in; }
  void append_adaptation_state(std::vector<std::string> *names,
                               std::vector<double> *values,
                               bool final,
                               const std::string &prefix) const;

protected:

  // false if the in-place path does not apply to this particle; with adapt,
  // each element's kernel adapts after its update
  // reversed: the elements in reverse order (move_in_place_reversed); an
  // argument, not a member, since threads share the scan (kernel = w; C5320)
  bool scan_in_place(RandomNumberGenerator &rng,
                     Particle &particle,
                     bool adapt = false,
                     CoupledElementDraws* coupled = NULL,
                     bool reversed = false) const;
  // element e's kernel (NULL for gibbs scans), and its current step
  ElementRandomWalkProposalKernel* element_kernel(size_t e) const;
  double step_scale(size_t e) const;
  // every element's step from the points of a population (all parameters)
  void set_steps_from(const arma::mat &points,
                      const arma::colvec &normalised_weights,
                      const std::vector<std::string> &names,
                      const std::vector<size_t> &offsets,
                      size_t number_of_rows);
  double smc_constant = 0.0; // > 0: smc_adapt = gaussian(c) on the elements

  std::string variable;
  std::vector<size_t> rows;
  std::vector<size_t> columns;
  std::vector<double> scales;
  ElementStep step_kind;
  std::vector<double> states;
  bool free_labels = false;
  bool balance_sqrt = false; // (C540) locally_balanced: g(t) = sqrt(t), else Barker's t/(1 + t)
  std::string active_indicator;
  size_t active_dimension = 0;
  // whether element e is in the target at these parameters
  bool active(size_t e, const Parameters &parameters) const;
  // the element moves in turn (the path through proposed particles), the
  // inactive ones skipped
  void scan_moves(RandomNumberGenerator &rng, Particle &particle, Particle *scratch, bool adapt, bool reversed) const;
  std::unique_ptr<Index> index;
  // a Gibbs draw (over states, or from a normal full conditional)
  bool is_gibbs() const
  {
    return !this->states.empty() || (this->step_kind == ElementStep::normal_conditional) ||
           (this->step_kind == ElementStep::gamma_conditional) || (this->step_kind == ElementStep::invgamma_conditional) ||
           (this->step_kind == ElementStep::beta_conditional);
  }

  void make_copy(const InPlaceElementScanMCMC &another);
public:
  void set_balance_sqrt(bool sqrt_in) { this->balance_sqrt = sqrt_in; } // (C540)
};

}

#endif
