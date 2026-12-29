#ifndef PDMPMCMC_H
#define PDMPMCMC_H

#include <RcppArmadillo.h>
#include "hooks.h"
using namespace Rcpp;

#include <string>
#include "metropolis_hastings_mcmc.h"
#include "hmc_proposal_kernel.h"
#include "subsampled_gradient.h"

namespace ilike
{

// (C521) bound = user(cpp::f): f(parameters, velocity, t_max, data), a bound on
// the total event rate (zig-zag's sum over coordinates, or BPS's) on
// [0, t_max] along x + v s, the parameters those at s = 0
typedef double (*PDMPBoundPtr)(const Parameters &parameters, const arma::colvec &velocity, double t_max, const Data &data);
// (C524) the same returning a matrix: 1 x 1 or 1 x 2 for the total rate,
// or (zig-zag) d x 1 or d x 2 for each coordinate's; a second column makes
// row k the affine bound (a_k + b_k s)^+ on [0, t_max]
typedef arma::mat (*PDMPBoundsPtr)(const Parameters &parameters, const arma::colvec &velocity, double t_max, const Data &data);
// (C536, pdmp.md W1-10) the same given the control variate's centre: its
// parameters and the full gradient of log pi there (ilike_gradient:v); empty
// before the centre is set
typedef double (*PDMPCentredBoundPtr)(const Parameters &parameters, const arma::colvec &velocity, double t_max, const Data &data,
                                      const Parameters &centre);
typedef arma::mat (*PDMPCentredBoundsPtr)(const Parameters &parameters, const arma::colvec &velocity, double t_max, const Data &data,
                                          const Parameters &centre);

// (C521, dev/algorithms/pdmp.md W1) the settings of a piecewise-deterministic
// move, move m = zig_zag(x, …) or bps(x, …): hmc's kernel for the variable
// and the gradient of log pi at a point, with the process, its run time and
// its bound. (C522) hmc's inverse mass C is the velocity's covariance:
// zig-zag's speeds are sqrt(diag C), v_i = +-s_i; BPS's v ~ N(0, C) = L z,
// C = L L'; mass = C, or learnt by adapt = am(…) (W1-6).
class PDMPProposalKernel : public HMCProposalKernel, public SubsamplingKernel
{
public:
  std::string kernel_name() const { return (this->process == Process::zig_zag) ? "zig_zag" : ((this->process == Process::bps) ? "bps" : ((this->process == Process::local_bps) ? "local_bps" : "boomerang")); } // (C2990) in messages
  // its rates follow the gradient of the current point's estimate for a whole run
  void trajectory_needs(std::vector<FactorNeed> &needs) const;
  // (C541, pdmp.md W1-11 (b)) boomerang: BPS's events and reflections with
  // the elliptical flow about a reference N(x*, C)
  enum class Process { zig_zag, bps, boomerang, local_bps }; // (local_bps: C541, W1-11 (c))
  // how the rate's bound on [0, h] is found (W1-4): automatic, by Brent's
  // maximisation with the end points (Corbella, Spencer & Roberts §3.2);
  // monotone, the larger of the rate at the end points (exact where the rate
  // is monotone or convex along the segment: BPS on a log-concave target)
  // user, the user's function (exact where it is a true bound)
  enum class Bound { automatic, monotone, user };
  PDMPProposalKernel(const std::string &variable_in, const arma::mat &mass_in, Process process_in, double time_in, bool random_time_in,
                     double horizon_in, Bound bound_in, double safety_in, double refresh_in)
  :HMCProposalKernel(variable_in, mass_in, 1.0, 1),
   process(process_in), time(time_in), random_time(random_time_in), horizon(horizon_in),
   bound(bound_in), safety(safety_in), refresh(refresh_in) {}
  PDMPProposalKernel(const PDMPProposalKernel &another) = default;
  Kernel* duplicate() const { return new PDMPProposalKernel(*this); }
  ProposalKernel* proposal_kernel_duplicate() const { return new PDMPProposalKernel(*this); }
  const std::string &get_variable() const { return this->variable; }
  // (C535, pdmp.md W1-9) subsample = m: each rate from a fresh minibatch
  // estimate of the gradient at the proposed time (Bierkens, Fearnhead &
  // Roberts 2019), centred once control_variate has set a centre; the bound
  // must hold for every minibatch
  SubsampledGradient subsampled;
  size_t bound_draws = 10;     // with subsample and bound = automatic: the fresh estimates per segment end
  std::vector<std::string> moved_variables() const { return std::vector<std::string>(1, this->variable); }
  // (C1769) zig-zag, BPS and the Boomerang on a variable in loops to a model
  // indicator run on the active entries alone (PDMPMCMC::run_process);
  // local_bps gives the other entries speed 0 (run_local_bps); by exact class
  bool set_active_indicator(const std::string &variable_in, const std::string &indicator, size_t dimension)
  {
    if ((typeid(*this) != typeid(PDMPProposalKernel)) || (variable_in != this->variable))
      return false;
    this->enable_active_indicator(variable_in, indicator, dimension);
    return true;
  }
  const Index* gradient_index() const { return this->index.get(); }
  size_t get_subsample() const { return this->subsampled.subsample; }
  void set_control_variate(std::shared_ptr<const ControlVariate> control_variate_in) { this->subsampled.control_variate = control_variate_in; }
  // (C525, pdmp.md "Rotated zig-zag") zig-zag's M: the diagonal of speeds
  // (none, C522), C's Cholesky factor L, or C^{1/2}; BPS always uses L (any
  // M with M M' = C gives the same BPS, its z being isotropic)
  enum class Rotation { none, cholesky, symmetric };
  Rotation rotation = Rotation::none;
  // M, with v = M z and the rates read from (z, M' g); is_diagonal: M is
  // returned as its diagonal (one column), and multiplies elementwise
  // (C545, F4) local_bps's speeds: sqrt(diag C)
  arma::colvec local_speeds(arma::uword n) const
  {
    const arma::mat &C = this->info.get_covariance();
    if (C.n_rows == 1)
      return arma::colvec(n, arma::fill::value(std::sqrt(C(0, 0))));
    if (C.n_rows != n)
      ilike::stop("ilike::local_bps: mass is " + std::to_string(C.n_rows) + " x " + std::to_string(C.n_cols) + ", but the variable has " +
                 std::to_string(n) + " elements.");
    return arma::sqrt(arma::colvec(C.diag()));
  }
  // ((C1769) active: the entries in the target when the variable is in loops
  // to a model indicator, M then from C's block for them)
  arma::mat velocity_matrix(arma::uword n, bool &is_diagonal, const arma::uvec* active = NULL) const
  {
    const arma::mat C = ((active != NULL) && (this->info.get_covariance().n_rows > 1))
      ? arma::mat(this->info.get_covariance().submat(*active, *active)) : this->info.get_covariance();
    is_diagonal = false;
    if (C.n_rows == 1)
    {
      is_diagonal = true;
      return arma::mat(n, 1, arma::fill::value(std::sqrt(C(0, 0))));
    }
    if ((this->process == Process::zig_zag) && (this->rotation == Rotation::none))
    {
      is_diagonal = true;
      return arma::mat(arma::sqrt(arma::colvec(C.diag())));
    }
    if ((this->process == Process::zig_zag) && (this->rotation == Rotation::symmetric))
    {
      arma::mat root;
      if (!arma::sqrtmat_sympd(root, C))
        ilike::stop("ilike::zig_zag: rotation = symmetric needs a positive definite covariance (mass, or the one am() learnt).");
      return root;
    }
    if (active != NULL)
      return arma::chol(C, "lower"); // (C1769)
    return this->info.get_chol_lower();
  }

  Process process = Process::zig_zag;
  double time = 1.0;          // Delta, or with random_time the rate eta of Delta ~ Exp(eta)
  bool random_time = false;
  double horizon = 1.0;       // t_max
  Bound bound = Bound::automatic;
  double safety = 1.0;        // r >= 1: the bound used is r times the one found
  double refresh = 0.0;       // BPS: the rate of full refreshments of v
  bool local_refreshment = false; // (C544) local_bps: refresh one factor's elements at a time
  bool skeleton = false;      // (C528) record each run's corners in the move state
  // (C541, W1-11 (a)) the box of x's support, the same for every element
  // (-inf, inf: none); the path is reflected at its faces
  double support_lower = -arma::datum::inf, support_upper = arma::datum::inf;
  void set_support(double lower_in, double upper_in) { this->support_lower = lower_in; this->support_upper = upper_in; }
  bool bounded() const { return std::isfinite(this->support_lower) || std::isfinite(this->support_upper); }
  // (C541, W1-11 (b)) the Boomerang's reference mean x*: given, or the mean
  // adapt = am() learns (the proposal's Gaussian mean); its covariance is C
  void set_reference_mean(const arma::colvec &mean_in) { this->info.set_mean(mean_in); this->reference_mean_given = true; }
  bool reference_mean_given = false;
  bool proposal_uses_gaussian_mean() const { return this->process == Process::boomerang; }
  arma::colvec reference_mean(arma::uword n) const
  {
    const arma::colvec &m = this->info.get_mean();
    // (none given and none learnt yet: the origin, a fixed reference; any
    // fixed reference leaves pi invariant, a good one makes few events)
    if (m.n_elem == 0)
      return arma::colvec(n, arma::fill::zeros);
    if (m.n_elem == n)
      return m;
    if (m.n_elem == 1)
      return arma::colvec(n, arma::fill::value(m(0)));
    ilike::stop("ilike::boomerang: the reference mean has " + std::to_string(m.n_elem) + " elements, x " + std::to_string(n) +
               " (give mean = …, or learn it with adapt = am()).");
  }
  PDMPBoundPtr user_bound = NULL;
  PDMPBoundsPtr user_bounds = NULL;
  PDMPCentredBoundPtr centred_bound = NULL;
  PDMPCentredBoundsPtr centred_bounds = NULL;
  const Data* data = NULL;
  // (C523, W1-Q5) t_max = tune(until = iterations(n), start = t0): in the
  // chain's first n iterations, horizons t0 2^k (k = -3, …, 3) in turn; over
  // the second half, each one's gradient evaluations and process time; at
  // the end the horizon with the fewest evaluations per unit time is kept.
  // (The process, and so its events per unit time, does not depend on t_max
  // when the bounds hold: the same choice as the automatic zig-zag paper's
  // evaluations per event, §3.3, made in the run.) Each chain tunes its own.
  size_t tune_iterations = 0;
  size_t tuned_so_far = 0;
  std::vector<double> tune_evaluations, tune_time;
  bool tuning() const { return this->tune_iterations > this->tuned_so_far; }
  static constexpr int tune_lowest = -3, tune_highest = 3;
  double tune_candidate(size_t k) const { return this->horizon*std::pow(2.0, double(int(k) + tune_lowest)); }
  // the horizon of the next run: the candidate in turn while tuning
  double next_horizon() const
  {
    if (!this->tuning())
      return this->horizon;
    return this->tune_candidate(this->tuned_so_far % size_t(tune_highest - tune_lowest + 1));
  }
  void note_run(double evaluations, double run_time)
  {
    if (!this->tuning())
      return;
    const size_t candidates = size_t(tune_highest - tune_lowest + 1);
    if (this->tune_evaluations.empty())
    {
      this->tune_evaluations.assign(candidates, 0.0);
      this->tune_time.assign(candidates, 0.0);
    }
    const size_t k = this->tuned_so_far % candidates;
    if (2*this->tuned_so_far >= this->tune_iterations)
    {
      this->tune_evaluations[k] += evaluations;
      this->tune_time[k] += run_time;
    }
    this->tuned_so_far = this->tuned_so_far + 1;
    if (!this->tuning())
    {
      double best_cost = arma::datum::inf, best = this->horizon;
      for (size_t c = 0; c < candidates; ++c)
        if (this->tune_time[c] > 0.0)
        {
          const double cost = this->tune_evaluations[c]/this->tune_time[c];
          if (cost < best_cost)
          {
            best_cost = cost;
            best = this->tune_candidate(c);
          }
        }
      this->horizon = best;
    }
  }
  void set_user_bound(PDMPBoundPtr user_bound_in, const Data* data_in)
  {
    this->bound = Bound::user;
    this->user_bound = user_bound_in;
    this->data = data_in;
  }
  void set_user_bounds(PDMPBoundsPtr user_bounds_in, const Data* data_in)
  {
    this->bound = Bound::user;
    this->user_bounds = user_bounds_in;
    this->data = data_in;
  }
  void set_centred_bound(PDMPCentredBoundPtr bound_in, const Data* data_in)
  {
    this->bound = Bound::user;
    this->centred_bound = bound_in;
    this->data = data_in;
  }
  void set_centred_bounds(PDMPCentredBoundsPtr bounds_in, const Data* data_in)
  {
    this->bound = Bound::user;
    this->centred_bounds = bounds_in;
    this->data = data_in;
  }
  // the user's bound as rows (a_k, b_k), checked: one row, or one per
  // coordinate (zig-zag); constant rows have b_k = 0 and a_k >= 0
  arma::mat user_bounds_at(const Parameters &point, const arma::colvec &v, double h, arma::uword n,
                           const std::string &label) const
  {
    const std::string usage = label + ": bound = user(cpp::f): f returns a double, or a matrix with one row (the total rate) " +
                              std::string(this->process == Process::zig_zag ? "or one row per coordinate " : "") +
                              "and one column (a constant) or two (a + b s)";
    arma::mat given;
    if ((this->centred_bound != NULL) || (this->centred_bounds != NULL))
    {
      // (C536) the centre once control_variate has set it, else empty
      static const Parameters no_centre;
      const Parameters &centre = (this->subsampled.control_variate != NULL) ? this->subsampled.control_variate->for_bounds : no_centre;
      if (this->centred_bounds != NULL)
        given = this->centred_bounds(point, v, h, *this->data, centre);
      else
        given = arma::mat(1, 1, arma::fill::value(this->centred_bound(point, v, h, *this->data, centre)));
    }
    else if (this->user_bounds != NULL)
      given = this->user_bounds(point, v, h, *this->data);
    else
      given = arma::mat(1, 1, arma::fill::value(this->user_bound(point, v, h, *this->data)));
    if (((given.n_rows != 1) && ((this->process != Process::zig_zag) || (given.n_rows != n))) ||
        ((given.n_cols != 1) && (given.n_cols != 2)))
      ilike::stop(usage + " (it returned " + std::to_string(given.n_rows) + " x " + std::to_string(given.n_cols) + ").");
    if (!given.is_finite())
      ilike::stop(usage + ": it returned a value that is not finite.");
    arma::mat rows(given.n_rows, 2, arma::fill::zeros);
    rows.col(0) = given.col(0);
    if (given.n_cols == 2)
      rows.col(1) = given.col(1);
    else if (arma::any(given.col(0) < 0.0))
      ilike::stop(usage + ": a constant bound is >= 0.");
    return rows;
  }
};

// (unbiased MCMC, UM-27.6; Corenflos, Sutton & Chopin, arXiv 2306.15422,
// section 3.2 and Algorithm 3, after Durmus et al.) the shared state of one
// coupled step of BPS or the Boomerang in a pair of chains. Refreshment times
// come from a common stream, as a Poisson process over the window, so both
// chains refresh at the same times. At each refreshment X draws its new
// velocity and records its position and its target point u (where it will be
// at the next refreshment if nothing happens before); Y draws its velocity
// from the reflection-maximal coupling of the two target points' laws, so
// with positive probability it aims at X's u. At the next refreshment a
// chain that has not bounced (nor met a face) since is put on its target
// exactly: if both aimed at the same u, their positions are equal, and the
// velocities drawn there are equal too. The stream of the bounces is seeded
// again at each refreshment from its index, so equal chains stay equal.
struct PDMPCoupledRun
{
  bool following = false;          // Y follows X's records
  RandomNumberGenerator refresh;   // the refreshment times (common)
  RandomNumberGenerator bounce;    // the run's other numbers, seeded again at each refreshment
  size_t bounce_seed = 0;
  size_t velocity_seed = 0;        // X's velocity at refreshment k: from a stream seeded from k
  size_t uniform_seed = 0;         // Y's coupling uniform at refreshment k
  double next_refresh = 0.0;       // the next refreshment's time in the window
  size_t index = 0;                // refreshments so far
  bool bounced = false;            // an event other than a refreshment since the last refreshment
  bool aiming = false;             // the chain has a target point
  arma::colvec target;
  // ((UM-36) with a model indicator: active, the entries X's process ran on
  // at that refreshment; Y couples to a record only with the same entries)
  struct Record { arma::colvec x, w, z, u; double gap = 0.0; arma::uvec active; };
  arma::uvec target_active;        // (UM-36) the entries of target
  std::vector<Record> records;
  static size_t mix(size_t seed, size_t k) { return seed ^ (0x9E3779B97F4A7C15ULL*(k + 1)); }
};

// A piecewise-deterministic Markov process run for a time Delta on the move's
// variable x, the other variables fixed, from (x, v), v kept between
// iterations in the particle's move_state; the state at Delta is the next
// point of the chain (W1-1). The process leaves pi(x | rest) mu(v) invariant,
// so the move does too, and it combines with any other move in a scan: with
// Delta ~ Exp(eta) and a move of the other variables, the scan is Sachs, Sen,
// Lu & Dunson's Gibbs zig-zag (arXiv 2004.04254, its Algorithm 1 and appendix).
// U = -log pi; g its negative gradient (the gradient of log pi). Between
// events x moves at velocity v.
//   zig_zag: v in {-1, 1}^d, mu uniform; coordinate i flips at rate
//            (v_i dU/dx_i)^+ = (-v_i g_i)^+.
//   bps:     v ~ N(0, I); v reflected in the gradient's hyperplane,
//            v - 2 (v'g / g'g) g, at rate (v'dU)^+ = (-v'g)^+; and redrawn
//            from N(0, I) at rate refresh.
// Events by thinning: from a state, a bound B >= rate on [0, h], h = min(t_max,
// time left); proposed times s ~ Exp(B) after the last; each evaluates the
// gradient at x + v s and is an event with probability rate(s)/B (for
// zig_zag, the coordinate flipped is chosen in proportion to its rate); none
// before h moves the state to x + v h and a new bound is found. A proposed
// time where rate(s) > B is a violation of the bound: counted, and reported
// after the run (the thinning is then not exact).
class PDMPMCMC : public MetropolisHastingsMCMC
{
public:

  // (mcmc-kernels.md BA-1) Metropolis only
  bool takes_acceptance_rule(const AcceptanceTest &test, std::string &why) const
  {
    why = "a piecewise deterministic move has no accept step";
    return false;
  }
  PDMPMCMC();
  PDMPMCMC(size_t number_of_iterations_in, PDMPProposalKernel* proposal_in);
  PDMPMCMC(MCMCTermination* termination_in, PDMPProposalKernel* proposal_in);
  virtual ~PDMPMCMC();
  PDMPMCMC(const PDMPMCMC &another);
  void operator=(const PDMPMCMC &another);
  Kernel* duplicate() const;
  MCMC* mcmc_duplicate() const;
  MetropolisHastingsMCMC* metropolis_hastings_mcmc_duplicate() const;

  Particle move(RandomNumberGenerator &rng, const Particle &particle) const;
  void move_in_place(RandomNumberGenerator &rng, Particle &particle) const;
  void move_in_place(RandomNumberGenerator &rng, Particle &particle, Particle &scratch) const;
  void adaptive_move_in_place(RandomNumberGenerator &rng, Particle &particle, Particle &scratch);
  Particle subsample_move(RandomNumberGenerator &rng, const Particle &particle) const;
  // per iteration: events, gradient evaluations, bound violations (the
  // last counted after the run, with a warning, as nuts's divergences)
  void diagnostic_names(std::vector<std::string> &names) const;
  void diagnostic_move_in_place(RandomNumberGenerator &rng, Particle &particle, Particle &scratch,
                                bool adapting, double* row);
  // (C523) with t_max = tune(…) the move adapts (each chain its own copy)
  // and warms up until its horizon is chosen
  bool adapts() const;
  bool warming_up() const;
  // (unbiased MCMC, UM-27.6) BPS and the Boomerang, coupled (above); the
  // velocity is part of the state two chains must share to have met
  bool can_couple(std::string &why) const;
  bool can_meet() const { return true; }
  void coupled_move_in_place(RandomNumberGenerator &rng, Particle &x, Particle &y,
                             Particle &scratch_x, Particle &scratch_y) const;
  bool kept_states_equal(const Particle &x, const Particle &y) const;

protected:
  void make_copy(const PDMPMCMC &another);
  // row: the iteration's diagnostics; horizon: t_max for this run (the kernel's
  // if negative); counts: (gradient evaluations, process time) of the run
  // (UM-27.6) pair: a coupled step's shared state (NULL outside a pair)
  Particle run_process(RandomNumberGenerator &rng, const Particle &particle, double* row,
                       double horizon = -1.0, double* counts = NULL, PDMPCoupledRun* pair = NULL) const;
  void tuned_run(RandomNumberGenerator &rng, Particle &particle, Particle &scratch, double* row);
  // (UM-27.6) a refreshment in a coupled pair: the chain put on its target if
  // it reached it, the new velocity (X's drawn, Y's coupled with it), the
  // next refreshment's time, and the bounce stream seeded again
  void coupled_refresh(PDMPCoupledRun &pair, bool boomerang, bool diagonal, const arma::mat &M, const arma::colvec &centre,
                       arma::colvec &x, arma::colvec &w, arma::colvec &z, RandomNumberGenerator &rng,
                       const arma::uvec *active = NULL, arma::uword n_full = 0, arma::colvec *inactive_velocity = NULL) const;
  // (C541, W1-11 (c)) run_process for local BPS
  Particle run_local_bps(RandomNumberGenerator &rng, const Particle &particle, double* row,
                         double horizon, double* counts) const;
  std::string key;
};

}

#endif
