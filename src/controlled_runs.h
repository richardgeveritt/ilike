#ifndef CONTROLLEDRUNS_H
#define CONTROLLEDRUNS_H

#include <RcppArmadillo.h>
#include "hooks.h"
using namespace Rcpp;

#include <vector>
#include "parameters.h"

namespace ilike
{

class SMCOutput;
class QuadraticPolicy;

// (TW5, dev/algorithms/state-space.md; shared since TW-S3,
// dev/algorithms/smc.md) the iterations of controlled SMC / the iterated
// APF: pilot runs, each followed by a fit of the policy, then the run whose
// estimate is returned. Stopping rules: a fixed number of fits (cSMC, P5);
// iAPF's (Guarniero, Johansen & Lee, Alg. 4: stop when the relative sd of
// the last k + 1 estimates is below tau; double the particles when they are
// not increasing); the ESS rule (cSMC: stop when the smallest relative ESS
// over time reaches a threshold or stops improving). Refinement: incremental
// (psi <- psi phi, phi fitted to the run's own twisted potentials; cSMC) or
// direct (psi refitted to the untwisted potentials; iAPF, P5).
struct ControlledSettings
{
  enum class Rule { iterations, iapf, ess };
  Rule rule = Rule::iterations;
  size_t iterations = 3;      // the fits (Rule::iterations); the most fits otherwise
  bool direct = false;
  size_t k = 3;               // iAPF
  double tau = 0.5;           // iAPF
  double ess = 0.9;           // the ESS rule's threshold (relative)
  bool diagonal = false;      // (TW-S3) fit diagonal A only
  // (WS, dev/algorithms/state-space.md) warm starts across runs (e.g. one
  // per θ in PMMH): none (from psi = 1 each run), fixed (the first run's fit
  // kept, no pilot runs after it: exact), previous (each run's iterations
  // start from the last policy: not exact)
  enum class WarmStart { none, fixed, previous };
  WarmStart warm_start = WarmStart::none;
  // (FN2, dev/algorithms/state-space.md) the policy a run's iterations start
  // from: psi = 1, or (a filter with bridges) fitted on points from the
  // filter without bridges
  enum class Start { none, coarse };
  Start start = Start::none;
};

// one step of a pilot run, for the fit: the points the step's policy psi_k
// twisted towards (one row each, stacked as the policy stacks them), the
// log of their potential (the twisted one for incremental refinement, the
// untwisted one for direct), the Gaussian moments of the next step's
// (untwisted) kernel at each point (empty at the last step), and a
// covariance of step k's own kernel at one of its starting points (to check
// that a fitted A keeps the twisted precision positive definite)
struct ControlledStep
{
  arma::mat X;
  arma::colvec log_potential;
  std::vector<arma::colvec> next_mean;
  std::vector<arma::mat> next_covariance;
  arma::mat check_covariance;
  // (SD3b) exact observations: the elements of the state fixed at this step
  // (the fit is on the others, and check_covariance is theirs), and those
  // fixed at the next step with their values (next_mean and
  // next_covariance then the free elements'); empty: none fixed
  arma::uvec fixed, free;
  arma::uvec next_fixed, next_free;
  arma::colvec next_values;
};

// what a sampler gives the iterations
class ControlledTarget
{
public:
  virtual ~ControlledTarget() {}
  // a whole run under the current policy, every generation kept, written nowhere
  virtual SMCOutput* controlled_pilot_run(const Parameters* conditioned_on_parameters) = 0;
  // the records of a pilot run's steps, one per step of the policy
  virtual std::vector<ControlledStep> controlled_records(const SMCOutput &run, bool direct) = 0;
  virtual size_t controlled_number_of_particles() const = 0;
  virtual void controlled_set_number_of_particles(size_t n) = 0;
  // after the iterations, before the run itself (the sampler's state at its start)
  virtual void controlled_after_iterations() = 0;
  // (FN2) the policy the iterations start from, in place of psi = 1
  // (start = coarse; refused by the builders where not written)
  virtual void controlled_start(QuadraticPolicy &policy, const Parameters* conditioned_on_parameters)
  { ilike::stop("controlled(start = \"coarse\") is not available here (internal error)."); }
};

class ControlledRuns
{
public:

  ControlledRuns() {}
  ControlledRuns(const ControlledSettings &settings_in, size_t particles_in)
  : settings(settings_in), particles(particles_in) {}

  // the pilot runs and fits, from psi = 1 and the initial number of particles
  void iterate(ControlledTarget* target, QuadraticPolicy &policy, const Parameters* conditioned_on_parameters);
  // the fit backwards over a pilot run's records
  void fit(QuadraticPolicy &policy, const std::vector<ControlledStep> &records);
  // (FN2) the same, with the refinement given (direct, for a start)
  void fit(QuadraticPolicy &policy, const std::vector<ControlledStep> &records, bool direct);

  const ControlledSettings& get_settings() const { return this->settings; }
  const std::vector<double>& get_pilot_log_estimates() const { return this->pilot_log_estimates; }
  size_t get_rejected_fits() const { return this->rejected_fits; }
  bool has_fitted() const { return this->fitted_once; }

private:

  ControlledSettings settings;
  size_t particles = 0;
  std::vector<double> pilot_log_estimates;
  size_t rejected_fits = 0;
  bool fitted_once = false; // (WS) a run's iterations have finished
  // (C616) the last fit's steps refused for having fewer points than the
  // policy has coefficients: how many, the fewest points, the coefficients
  // and variables of the largest such fit; warned about once per object
  // (once per filter call, or per chain when the filter is a factor)
  size_t too_few_steps = 0;
  size_t too_few_points = 0;
  size_t too_few_coefficients = 0;
  size_t too_few_variables = 0;
  bool warned_too_few = false;
  void warn_too_few(size_t steps) const;
};

// the smallest relative ESS over a run's stored generations
double smallest_relative_ess(const SMCOutput &run);

}

#endif
