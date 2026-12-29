#include <sstream>
#include "hooks.h"
#include <cmath>
#include <functional>
#include "pdmp_mcmc.h"
#include "move_state.h"
#include "distributions.h"
#include "mcmc_adaptor.h"
#include "transform.h"
#include <queue>
#include <algorithm>
#include "vector_factor_variables.h"
#include "plate_likelihood_estimator_output.h"
#include "likelihood_estimator_output.h"

namespace ilike
{

PDMPMCMC::PDMPMCMC()
:MetropolisHastingsMCMC(), key(new_move_state_key("pdmp_velocity"))
{
}

PDMPMCMC::PDMPMCMC(size_t number_of_iterations_in, PDMPProposalKernel* proposal_in)
:MetropolisHastingsMCMC(number_of_iterations_in, proposal_in), key(new_move_state_key("pdmp_velocity"))
{
}

PDMPMCMC::PDMPMCMC(MCMCTermination* termination_in, PDMPProposalKernel* proposal_in)
:MetropolisHastingsMCMC(termination_in, proposal_in), key(new_move_state_key("pdmp_velocity"))
{
}

PDMPMCMC::~PDMPMCMC()
{
}

PDMPMCMC::PDMPMCMC(const PDMPMCMC &another)
:MetropolisHastingsMCMC(another)
{
  this->make_copy(another);
}

void PDMPMCMC::operator=(const PDMPMCMC &another)
{
  if (this == &another)
    return;
  MetropolisHastingsMCMC::operator=(another);
  this->make_copy(another);
}

Kernel* PDMPMCMC::duplicate() const
{
  return new PDMPMCMC(*this);
}

MCMC* PDMPMCMC::mcmc_duplicate() const
{
  return new PDMPMCMC(*this);
}

MetropolisHastingsMCMC* PDMPMCMC::metropolis_hastings_mcmc_duplicate() const
{
  return new PDMPMCMC(*this);
}

void PDMPMCMC::make_copy(const PDMPMCMC &another)
{
  this->key = another.key;
}

// A factor estimated by simulation: a run follows the gradient of the current
// point's estimate, with its simulations, and the next run has new ones. Each run
// keeps the posterior of its own simulations, so the chain moves among those
// posteriors, and spreads wider than any of them. (With a short time a run moves
// little before the simulations change, and what is followed is their average.)
void PDMPProposalKernel::trajectory_needs(std::vector<FactorNeed> &needs) const
{
  if (this->spsa.active())
    return;
  FactorNeed need;
  need.kind = FactorNeed::Kind::same_again;
  need.only_warn = true;
  need.who = this->kernel_name() + "(" + stacked_display_name(this->variable) + ")";
  need.because = "a run of the move follows one set of simulations and the next run another, so with an estimated factor the chain spreads "
                 "wider than the posterior, the more so the fewer the simulations and the longer the time";
  need.advice = "Use langevin or barker, whose accept step allows for the estimate, or a short time with many simulations.";
  if (this->index != NULL)
  {
    need.given_factors = true;
    need.factors = std::vector<size_t>(this->index->begin(), this->index->end());
  }
  needs.push_back(need);
}

// The maximum of f on [0, h], with f(0) and f(h) given: Brent's minimisation
// of -f (golden section with parabolic steps; Brent 1973, "localmin"), the
// end points always included. f may be evaluated up to max_evaluations times.
static double maximise_on_segment(const std::function<double(double)> &f, double h, double f0, double fh,
                                   size_t max_evaluations)
{
  const double c = 0.5*(3.0 - std::sqrt(5.0));
  const double tolerance = 1e-3*h + 1e-12;
  double a = 0.0, b = h;
  double v = a + c*(b - a), w = v, x = v;
  double fx = -f(x);
  double fv = fx, fw = fx;
  double best = std::max(std::max(f0, fh), -fx);
  double d = 0.0, e = 0.0;
  for (size_t evaluation = 1; evaluation < max_evaluations; ++evaluation)
  {
    const double m = 0.5*(a + b);
    const double tol = 1e-8*std::fabs(x) + tolerance/3.0;
    const double t2 = 2.0*tol;
    if (std::fabs(x - m) <= t2 - 0.5*(b - a))
      break;
    double p = 0.0, q = 0.0, r = 0.0;
    if (std::fabs(e) > tol)
    {
      r = (x - w)*(fx - fv);
      q = (x - v)*(fx - fw);
      p = (x - v)*q - (x - w)*r;
      q = 2.0*(q - r);
      if (q > 0.0)
        p = -p;
      else
        q = -q;
      r = e;
      e = d;
    }
    if ((std::fabs(p) < std::fabs(0.5*q*r)) && (p > q*(a - x)) && (p < q*(b - x)))
    {
      d = p/q;
      const double u = x + d;
      if ((u - a < t2) || (b - u < t2))
        d = (x < m) ? tol : -tol;
    }
    else
    {
      e = (x < m) ? b - x : a - x;
      d = c*e;
    }
    const double u = (std::fabs(d) >= tol) ? x + d : ((d > 0.0) ? x + tol : x - tol);
    const double fu = -f(u);
    best = std::max(best, -fu);
    if (fu <= fx)
    {
      if (u < x) b = x; else a = x;
      v = w; fv = fw; w = x; fw = fx; x = u; fx = fu;
    }
    else
    {
      if (u < x) a = u; else b = u;
      if ((fu <= fw) || (w == x)) { v = w; fv = fw; w = u; fw = fu; }
      else if ((fu <= fv) || (v == x) || (v == w)) { v = u; fv = fu; }
    }
  }
  return best;
}

// (C524) the first time after s0 of a Poisson process with rate (a + b u)^+:
// the s with the integral of the rate from s0 to s equal to e ~ Exp(1);
// infinity if there is none (rate 0 from s0 on, or with b < 0 too little
// mass left). With A the rate at the start of its positive part, the
// solution of A t + b t^2 / 2 = e is 2 e / (A + sqrt(A^2 + 2 b e)), for any sign of b.
static double next_affine_arrival(double a, double b, double s0, double e)
{
  double start = s0;
  double rate = a + b*s0;
  if (rate <= 0.0)
  {
    if (b <= 0.0)
      return arma::datum::inf;
    start = -a/b; // where the rate becomes positive
    rate = 0.0;
  }
  const double discriminant = rate*rate + 2.0*b*e;
  if (discriminant < 0.0)
    return arma::datum::inf; // (b < 0: the remaining mass rate^2/(2|b|) is below e)
  const double denominator = rate + std::sqrt(discriminant);
  if (!(denominator > 0.0))
    return arma::datum::inf;
  return start + 2.0*e/denominator;
}

// the event rates at the standardised velocity z given gz = M' g, g = grad
// log pi (C525: v = M z, so v' g = z' gz): zig-zag's per coordinate of z,
// (-z_i gz_i)^+, Bertazzi & Bierkens's (theta_i (M' grad U)_i)^+; or BPS's
// one, (-z' gz)^+
static double total_rate(PDMPProposalKernel::Process process, const arma::colvec &z, const arma::colvec &gz,
                         arma::colvec *rates = NULL)
{
  if (process == PDMPProposalKernel::Process::zig_zag)
  {
    arma::colvec r = arma::clamp(-z % gz, 0.0, arma::datum::inf);
    if (rates != NULL)
      *rates = r;
    return arma::accu(r);
  }
  return std::max(0.0, -arma::dot(z, gz));
}

Particle PDMPMCMC::run_process(RandomNumberGenerator &rng, const Particle &particle, double* row,
                               double horizon, double* counts, PDMPCoupledRun* pair) const
{
  const Index* index = this->index.get();
  const Index* new_outputs = this->get_new_outputs_index(index);
  const PDMPProposalKernel* kernel = dynamic_cast<const PDMPProposalKernel*>(this->proposal.get());
  if (kernel == NULL)
    ilike::stop("zig_zag or bps: the move's kernel is missing.");
  if (kernel->process == PDMPProposalKernel::Process::local_bps)
    return this->run_local_bps(rng, particle, row, horizon, counts); // (C541)
  const PDMPProposalKernel::Process process = kernel->process;
  const bool zig_zag = (process == PDMPProposalKernel::Process::zig_zag);
  // (C541, pdmp.md W1-11 (b)) the Boomerang has BPS's rates and reflections,
  // with the elliptical flow about its reference
  const bool boomerang = (process == PDMPProposalKernel::Process::boomerang);
  const PDMPProposalKernel::Process rate_process = zig_zag ? PDMPProposalKernel::Process::zig_zag : PDMPProposalKernel::Process::bps;
  const std::string label = zig_zag ? "ilike::zig_zag" : (boomerang ? "ilike::boomerang" : "ilike::bps");
  // (C545, mcmc-kernels.md F5) with a transform the process runs on the
  // proposal's scale, where the kernel's gradient and density include the
  // Jacobian (as hmc's); its end point is mapped back by log_density_at
  const bool transformed = (kernel->get_transform() != NULL);
  const Parameters current = transformed ? Parameters(particle.get_transformed_parameters(kernel)) : particle.parameters;
  arma::colvec x = current.get_colvec(kernel->get_variable());
  const arma::uword n_full = x.n_elem;
  kernel->check_size(n_full);
  // (C1769) a variable in loops to a model indicator: the process runs on the
  // entries in the target alone (x, z, M and the Boomerang's centre theirs,
  // M from C's block for them); the others are fixed, the gradient is taken
  // at the whole point and read on the active entries, and the whole vector
  // is rebuilt for the target, the user's bound and the skeleton
  const arma::uvec inactive = kernel->trajectory_inactive(particle);
  const bool masked = (inactive.n_elem > 0);
  arma::uvec active;
  if (masked)
  {
    arma::uvec is_inactive(n_full, arma::fill::zeros);
    is_inactive.elem(inactive).ones();
    active = arma::find(is_inactive == 0);
  }
  const arma::colvec x_full = x;
  auto expand = [&](const arma::colvec &a) -> arma::colvec {
    if (!masked)
      return a;
    arma::colvec f = x_full;
    f.elem(active) = a;
    return f; };
  auto expand_zero = [&](const arma::colvec &a) -> arma::colvec {
    if (!masked)
      return a;
    arma::colvec f(n_full, arma::fill::zeros);
    f.elem(active) = a;
    return f; };
  if (masked)
    x = arma::colvec(x.elem(active));
  const arma::uword n = x.n_elem;

  // the standardised velocity z kept from the last iteration, or one drawn
  // from mu (C522: z is kept, not v, so speeds learnt while warming up apply)
  // ((C1769) kept whole; its active entries used)
  arma::colvec z, z_full;
  if (!find_move_state(particle, this->key, n_full, z_full))
  {
    if (zig_zag)
    {
      z_full.set_size(n_full);
      for (arma::uword i = 0; i < n_full; ++i)
        z_full(i) = (runif(rng) < 0.5) ? -1.0 : 1.0;
    }
    else
      z_full = arma::vectorise(rnorm(rng, std::pair<size_t, size_t>(n_full, 1)));
  }
  z = masked ? arma::colvec(z_full.elem(active)) : z_full;
  // (UM-36) the inactive entries' velocities, kept with the state (they are
  // the entries' velocities when they come into use): refreshed with the
  // others at each full refreshment, so that two coupled chains can make
  // them equal; their law (N(0, 1), independent of everything) is unchanged
  arma::colvec inactive_velocity;
  if (masked)
    inactive_velocity = arma::colvec(z_full.elem(inactive));
  // (C525) M once per run: C changes only between runs (am adapts after one)
  bool diagonal = false;
  const arma::mat M = kernel->velocity_matrix(n, diagonal, masked ? &active : NULL); // ((C1769) n: the active count)
  auto velocity_from = [&](const arma::colvec &w) -> arma::colvec {
    return diagonal ? arma::colvec(M.col(0) % w) : arma::colvec(M*w); };
  auto in_z = [&](const arma::colvec &g) -> arma::colvec {
    return diagonal ? arma::colvec(M.col(0) % g) : arma::colvec(M.t()*g); };
  arma::colvec v = velocity_from(z);

  // (C541, W1-11 (b)) the Boomerang's reference x* and w = M^-1 (x - x*): in
  // (w, z) its flow is the rotation (w, z) -> (w cos s + z sin s, z cos s - w sin s),
  // and M' C^-1 (x - x*) = w, so the gradient of log pi_E in z's coordinates is M' g + w
  arma::colvec centre, w;
  if (boomerang)
  {
    centre = kernel->reference_mean(n_full);
    if (masked)
      centre = arma::colvec(centre.elem(active)); // (C1769)
    w = diagonal ? arma::colvec((x - centre)/M.col(0)) : arma::colvec(arma::solve(arma::trimatl(M), x - centre));
  }
  // (C541, W1-11 (a)) the box of x's support, its faces reflecting the path
  // (C545: none with a transform, whose scale is unbounded)
  const bool bounded = kernel->bounded() && !transformed;
  const double lower = kernel->support_lower, upper = kernel->support_upper;
  if (bounded)
  {
    if (zig_zag && !diagonal)
      ilike::stop(label + ": a rotation (rotation = cholesky or symmetric) is not available for a variable with a bounded support "
                 "(the support's faces are not the rotated coordinates' planes).");
    for (arma::uword i = 0; i < n; ++i)
      if ((x(i) < lower) || (x(i) > upper))
        ilike::stop(label + ": " + kernel->get_variable() + " starts outside its support [" + std::to_string(lower) + ", " +
                   std::to_string(upper) + "].");
  }
  // the flow from the current state: the position and the standardised
  // velocity after a time s, and the gradient of the log target in z's
  // coordinates there
  auto position = [&](double s) -> arma::colvec {
    if (!boomerang)
      return x + s*v;
    return centre + velocity_from(w*std::cos(s) + z*std::sin(s)); };
  auto z_after = [&](double s) -> arma::colvec {
    if (!boomerang)
      return z;
    return z*std::cos(s) - w*std::sin(s); };
  auto gz_after = [&](double s, const arma::colvec &g) -> arma::colvec {
    if (!boomerang)
      return in_z(g);
    return in_z(g) + w*std::cos(s) + z*std::sin(s); };
  // on to the state at time s
  auto advance = [&](double s) {
    if (boomerang)
    {
      const arma::colvec w_s = w*std::cos(s) + z*std::sin(s);
      z = z*std::cos(s) - w*std::sin(s);
      w = w_s;
      x = centre + velocity_from(w);
      v = velocity_from(z);
    }
    else
      x = x + s*v;
  };

  size_t events = 0, evaluations = 0, violations = 0;
  // the gradient of log pi at a point, with the last point's kept (the state
  // after an event, or at the end of a segment, was evaluated already);
  // allow_infinite: return a gradient that is not finite (where the density
  // vanishes at a face of the support) instead of stopping
  arma::colvec cached_x, cached_g;
  auto gradient = [&](const arma::colvec &y_in, bool allow_infinite) -> arma::colvec {
    if ((cached_x.n_elem == y_in.n_elem) && arma::all(cached_x == y_in))
      return cached_g;
    const arma::colvec y = expand(y_in); // ((C1769) the whole point)
    arma::colvec g;
    if (kernel->subsampled.active())
    {
      // (C535) a fresh minibatch estimate at the point of the path
      Parameters block;
      block.set_stacked(kernel->get_variable(), y, current);
      Parameters point = current;
      point.deep_overwrite_with_variables_in_argument(block);
      if (transformed)
      {
        // (C546, pdmp.md W1-13 S1) on the model's scale, at the point mapped
        // back, then to the proposal's scale with the Jacobian's gradient
        // (exact, so the estimate stays unbiased)
        // (TE) the shared route
        g = kernel->subsampled.at_transformed(rng, particle.factor_variables.get(), kernel->gradient_index(), kernel->get_variable(),
                                              kernel->get_transform(), kernel->get_transform()->inverse_transform(point), point, label);
      }
      else
        g = kernel->subsampled.at(rng, particle.factor_variables.get(), kernel->gradient_index(), kernel->get_variable(), point);
    }
    else
      g = kernel->gradient_at(particle, current, y);
    if (masked && (g.n_elem == n_full))
      g = arma::colvec(g.elem(active)); // (C1769)
    evaluations = evaluations + 1;
    if (!g.is_finite())
    {
      if (allow_infinite)
        return g;
      ilike::stop(label + ": the gradient of the target is not finite at a point of the path (the samplers need a target with a finite "
                 "gradient inside its support; a support bounded by x's prior is reflected at its faces).");
    }
    cached_x = y_in;
    cached_g = g;
    return g;
  };
  auto rate_after = [&](double s, const arma::colvec &g, arma::colvec *rates) -> double {
    return total_rate(rate_process, z_after(s), gz_after(s, g), rates); };

  const double total_time = kernel->random_time ? rexp(rng, kernel->time) : kernel->time;
  double t = 0.0;
  // (UM-27.6) in a coupled pair: the first refreshment of the window, from
  // the common stream (memoryless: the law of the chain's refreshments is
  // the same as drawing one in each segment, as outside a pair)
  if (pair != NULL)
  {
    pair->next_refresh = rexp(pair->refresh, kernel->refresh);
    pair->index = 0;
    pair->bounced = false;
    pair->aiming = false;
  }
  // (C528) skeleton = true: the run's corners, rows (time, kind, x, v), the
  // time counted from the chain's first run of this move (kept in the state)
  std::vector<double> corners;
  double clock = 0.0;
  if (kernel->skeleton)
  {
    arma::colvec kept_clock;
    if (find_move_state(particle, this->key + "_clock", 1, kept_clock))
      clock = kept_clock(0);
  }
  auto corner = [&](double kind) {
    if (!kernel->skeleton)
      return;
    corners.push_back(clock + t);
    corners.push_back(kind);
    const arma::colvec x_whole = expand(x), v_whole = expand_zero(v); // (C1769)
    corners.insert(corners.end(), x_whole.begin(), x_whole.end());
    corners.insert(corners.end(), v_whole.begin(), v_whole.end());
  };
  // with a transform the path is straight on the proposal's scale: that scale is
  // recorded before the start, as a row of kind 3 with each element's limits in
  // the places of x (lower) and v (upper); NaN where it is not one of an element
  // alone. (The limits may read other variables, which this run leaves fixed)
  if (kernel->skeleton && transformed)
  {
    corners.push_back(clock + t);
    corners.push_back(3.0);
    std::vector<double> lowers, uppers;
    bool known = true;
    std::istringstream names(kernel->get_variable()); // (several variables: "a;b")
    std::string name;
    while (std::getline(names, name, ';'))
    {
      const arma::mat* value = particle.parameters.find_vector(name);
      for (arma::uword k = 0; (value != NULL) && (k < value->n_elem); ++k)
      {
        double lower, upper;
        known = kernel->get_transform()->scale_at(name, particle.parameters, k, lower, upper) && known;
        lowers.push_back(lower);
        uppers.push_back(upper);
      }
    }
    if (!known || (lowers.size() != n_full))
    {
      lowers.assign(n_full, arma::datum::nan);
      uppers.assign(n_full, arma::datum::nan);
    }
    corners.insert(corners.end(), lowers.begin(), lowers.end());
    corners.insert(corners.end(), uppers.begin(), uppers.end());
  }
  corner(0.0);
  while (t < total_time)
  {
    double h = std::min((horizon > 0.0) ? horizon : kernel->horizon, total_time - t);
    // (C541) the first face of the support the path reaches within h: the
    // segment ends there, and the velocity is reflected in the face
    bool at_face = false;
    arma::uword face = 0;
    double face_at = 0.0; // (its value: (C4980) the Boomerang can turn before it gets there, so the velocity now does not say which)
    if (bounded)
    {
      double first = arma::datum::inf;
      // (C545, mcmc-kernels.md F6) the Boomerang's coordinate i along its
      // ellipse: x_i(s) = c_i + R_i cos(s - psi_i), with A = M w, B = M z
      arma::colvec A, B;
      if (boomerang)
      {
        A = velocity_from(w);
        B = velocity_from(z);
      }
      for (arma::uword i = 0; i < n; ++i)
      {
        double tau = arma::datum::inf;
        double reaches = (v(i) > 0.0) ? upper : lower;
        if (boomerang)
        {
          const double R = std::sqrt(A(i)*A(i) + B(i)*B(i)), psi = std::atan2(B(i), A(i));
          for (double face_value : {lower, upper})
          {
            if (!std::isfinite(face_value) || !(R > 0.0))
              continue;
            const double q = (face_value - centre(i))/R;
            if (std::abs(q) > 1.0)
              continue;
            const double a = std::acos(q);
            for (double root : {psi + a, psi - a})
            {
              double s = std::fmod(root, 2.0*arma::datum::pi);
              if (s < 0.0)
                s += 2.0*arma::datum::pi;
              // (a root at the start is the face it was just reflected at)
              if (s < 1e-10)
                s += 2.0*arma::datum::pi;
              if (s < tau)
              {
                tau = s;
                reaches = face_value;
              }
            }
          }
        }
        else if ((v(i) > 0.0) && std::isfinite(upper))
          tau = (upper - x(i))/v(i);
        else if ((v(i) < 0.0) && std::isfinite(lower))
          tau = (lower - x(i))/v(i);
        tau = std::max(tau, 0.0);
        if (tau < first)
        {
          first = tau;
          face = i;
          face_at = reaches;
        }
      }
      if (first <= h)
      {
        h = first;
        at_face = true;
      }
    }
    // the bound on [0, h] from this state
    const arma::colvec g0 = gradient(x, false);
    const double rate0 = rate_after(0.0, g0, NULL);
    // (C546) a segment ending at a face: its end on the face exactly (x + v h
    // would miss it by rounding, and a vanishing density's rate there be huge)
    auto end_point = [&](double s) -> arma::colvec {
      arma::colvec e = position(s);
      if (at_face)
        e(face) = face_at;
      return e;
    };
    arma::colvec end_g = gradient(end_point(h), true);
    // (C541) where the density vanishes at the face the rate there is
    // infinite and the process turns back before it: the segment halved until
    // its end's rate is finite
    for (int halving = 0; (!end_g.is_finite()) && (halving < 60); ++halving)
    {
      h = h/2.0;
      at_face = false;
      end_g = gradient(end_point(h), true);
    }
    if (!end_g.is_finite())
      end_g = gradient(end_point(h), false);
    const double rate_h = rate_after(h, end_g, NULL);
    // (C524) the bound as clocks: row k is (a_k, b_k), clock k's rate
    // (a_k + b_k s)^+ on [0, h]; one row bounds the total rate, or (the user's,
    // zig-zag) one row per coordinate bounds that coordinate's rate
    arma::mat bounds(1, 2, arma::fill::zeros);
    bounds(0, 0) = std::max(rate0, rate_h);
    if ((kernel->bound == PDMPProposalKernel::Bound::automatic) && kernel->subsampled.active())
    {
      // (C535) with subsampling: the largest rate of bound_draws fresh
      // minibatch estimates at each end of the segment (a heuristic for a
      // bound over every minibatch, after Corbella, Spencer & Roberts §6, not
      // guaranteed: violations are counted)
      double largest = std::max(rate0, rate_h);
      for (size_t r = 0; r < kernel->bound_draws; ++r)
        for (double s : {0.0, h})
        {
          cached_x.reset(); // (a fresh draw, not the cached one)
          largest = std::max(largest, rate_after(s, gradient(position(s), false), NULL));
        }
      bounds(0, 0) = largest;
    }
    else if (kernel->bound == PDMPProposalKernel::Bound::automatic)
    {
      auto rate_at = [&](double s) -> double { return rate_after(s, gradient(position(s), false), NULL); };
      bounds(0, 0) = maximise_on_segment(rate_at, h, rate0, rate_h, 12);
    }
    else if (kernel->bound == PDMPProposalKernel::Bound::user)
    {
      // the user's bound, from the parameters at the start of the segment
      Parameters block;
      block.set_stacked(kernel->get_variable(), expand(x), current);
      Parameters point = current;
      point.deep_overwrite_with_variables_in_argument(block);
      bounds = kernel->user_bounds_at(point, expand_zero(v), h, n_full, label);
      // ((C1769) zig-zag's rows, one per coordinate: those of the active ones)
      if (masked && (bounds.n_rows == n_full) && (n_full > 1))
        bounds = arma::mat(bounds.rows(active));
      // (the rates at the segment's ends are known: a bound below them is wrong)
      arma::colvec rates0, rates_h;
      rate_after(0.0, g0, &rates0);
      rate_after(h, end_g, &rates_h);
      for (arma::uword k = 0; k < bounds.n_rows; ++k)
      {
        const double at0 = (bounds.n_rows == 1) ? rate0 : rates0(k);
        const double ath = (bounds.n_rows == 1) ? rate_h : rates_h(k);
        if ((std::max(0.0, bounds(k, 0)) < at0*(1.0 - 1e-10)) ||
            (std::max(0.0, bounds(k, 0) + bounds(k, 1)*h) < ath*(1.0 - 1e-10)))
          violations = violations + 1;
      }
    }
    bounds = kernel->safety*bounds;
    const bool per_coordinate = (bounds.n_rows > 1);
    // each clock's first arrival
    arma::colvec arrivals(bounds.n_rows);
    for (arma::uword k = 0; k < bounds.n_rows; ++k)
      arrivals(k) = next_affine_arrival(bounds(k, 0), bounds(k, 1), 0.0, rexp(rng, 1.0));
    // BPS and the Boomerang: a full refreshment, the first event of an independent clock
    // ((UM-27.6) in a pair, the next of the common refreshment times)
    const double refresh_at = (pair != NULL) ? (pair->next_refresh - t)
                            : (((!zig_zag) && (kernel->refresh > 0.0)) ? rexp(rng, kernel->refresh) : arma::datum::inf);

    bool event = false;
    while (true)
    {
      const arma::uword k = arrivals.index_min();
      const double s = arrivals(k);
      if (std::min(s, refresh_at) >= h)
        break;
      if (refresh_at < s)
      {
        // a refreshment before the next proposed time
        advance(refresh_at);
        t = t + refresh_at;
        if (pair != NULL)
        {
          t = pair->next_refresh;
          this->coupled_refresh(*pair, boomerang, diagonal, M, centre, x, w, z, rng, masked ? &active : NULL, n_full,
                                masked ? &inactive_velocity : NULL);
          cached_x.reset();
        }
        else if (masked)
        {
          // (UM-36) the whole velocity, the inactive entries' too
          const arma::colvec drawn = arma::vectorise(rnorm(rng, std::pair<size_t, size_t>(n_full, 1)));
          z = arma::colvec(drawn.elem(active));
          inactive_velocity = arma::colvec(drawn.elem(inactive));
        }
        else
          z = arma::vectorise(rnorm(rng, std::pair<size_t, size_t>(n, 1)));
        v = velocity_from(z);
        events = events + 1;
        event = true;
        corner(1.0);
        break;
      }
      const arma::colvec y = position(s);
      const arma::colvec g = gradient(y, false);
      arma::colvec rates;
      const arma::colvec gz = gz_after(s, g);
      const double rate_total = total_rate(rate_process, z_after(s), gz, &rates);
      const double rate = per_coordinate ? rates(k) : rate_total;
      const double bound = std::max(0.0, bounds(k, 0) + bounds(k, 1)*s);
      if (rate > bound*(1.0 + 1e-10))
        violations = violations + 1;
      if (runif(rng)*bound < rate)
      {
        advance(s);
        t = t + s;
        if (zig_zag)
        {
          // a coordinate clock flips its own; the total's, one in
          // proportion to its rate
          arma::uword i = k;
          if (!per_coordinate)
          {
            double u = runif(rng)*rate_total, sum = 0.0;
            for (i = 0; i + 1 < n; ++i)
            {
              sum = sum + rates(i);
              if (u < sum)
                break;
            }
          }
          // (a flip of z_i: with a rotation, every component of v changes)
          z(i) = -z(i);
          v = velocity_from(z);
        }
        else
        {
          // the reflection in z's coordinates: v' C^-1 v is kept
          const double gg = arma::dot(gz, gz);
          if (gg > 0.0)
          {
            z = z - (2.0*arma::dot(z, gz)/gg)*gz;
            v = velocity_from(z);
          }
        }
        events = events + 1;
        event = true;
        if (pair != NULL)
          pair->bounced = true;
        corner(1.0);
        break;
      }
      // rejected: this clock's next arrival (the others' still stand)
      arrivals(k) = next_affine_arrival(bounds(k, 0), bounds(k, 1), s, rexp(rng, 1.0));
    }
    if (!event)
    {
      // no event before h: on to the end of the segment (its gradient known)
      advance(h);
      t = t + h;
      cached_x = x;
      cached_g = end_g;
      if (at_face)
      {
        // (C541) at a face of the support: on it exactly, and v reflected in
        // it, keeping v' C^-1 v (v - 2 v_i C e_i / C_ii; with a diagonal M,
        // z_i reversed)
        x(face) = (v(face) > 0.0) ? upper : lower;
        if (diagonal)
          z(face) = -z(face);
        else
        {
          const arma::colvec m = M.row(face).t();
          z = z - (2.0*v(face)/arma::dot(m, m))*m;
        }
        v = velocity_from(z);
        // (C545) the Boomerang's w again from x, put on the face exactly
        if (boomerang)
          w = diagonal ? arma::colvec((x - centre)/M.col(0)) : arma::colvec(arma::solve(arma::trimatl(M), x - centre));
        cached_x.reset();
        events = events + 1;
        if (pair != NULL)
          pair->bounced = true;
        corner(1.0);
      }
    }
  }

  if (row != NULL)
  {
    row[0] = double(events);
    row[1] = double(evaluations);
    row[2] = double(violations);
    row[3] = (horizon > 0.0) ? horizon : kernel->horizon;
  }
  if (counts != NULL)
  {
    counts[0] = double(evaluations);
    counts[1] = total_time;
  }

  // the state at the end, with its factors evaluated for the moves after this
  std::shared_ptr<Particle> point;
  const double log_pi = kernel->log_density_at(particle, current, expand(x), index, new_outputs, point);
  if ((point == NULL) || !std::isfinite(log_pi))
    ilike::stop(label + ": the target is not finite where the process ended (the samplers need a target that is positive everywhere).");
  Particle next = *point;
  next.set_acceptance(kernel, true);
  if (masked)
  {
    z_full.elem(active) = z; // (C1769)
    z_full.elem(inactive) = inactive_velocity; // (UM-36)
  }
  else
    z_full = z;
  keep_move_state(next, this->key, z_full);
  if (kernel->skeleton)
  {
    t = total_time;
    corner(2.0);
    const arma::uword width = 2 + 2*n_full;
    keep_move_state(next, skeleton_state_prefix() + kernel->get_variable(),
                    arma::mat(arma::mat(corners.data(), width, corners.size()/width).t()));
    keep_move_state(next, this->key + "_clock", arma::mat(1, 1, arma::fill::value(clock + total_time)));
  }
  this->refresh_cut_factors(next);
  this->check_carried_over_factors(next, index);
  return next;
}

// (C541, pdmp.md W1-11 (c)) local BPS (Bouchard-Côté, Vollmer & Doucet 2018,
// §3): log pi = sum over factors f of log pi_f(x_{S_f}), each factor with its
// own clock at rate (-<v_{S_f}, grad log pi_f>)^+, thinned from a bound per
// factor (Brent on the factor's own rate along the path, as the automatic
// bound). At an event of f only v_{S_f} is reflected in grad log pi_f, and
// only the factors sharing an element with f get new clocks; a priority queue
// holds every factor's next time, and each element is moved lazily (its
// position and the time it was last moved). The factors: each term of each
// plate in the move's index (its gradient from the plate's gradient of chosen
// terms, the elements it reads from the plate's structure), and any other
// factor whole. v ~ N(0, I), refreshed whole at rate refresh; the state at
// time Delta is the chain's next point, v kept, as for bps.
Particle PDMPMCMC::run_local_bps(RandomNumberGenerator &rng, const Particle &particle, double* row,
                                 double horizon, double* counts) const
{
  const Index* index = this->index.get();
  const Index* new_outputs = this->get_new_outputs_index(index);
  const PDMPProposalKernel* kernel = dynamic_cast<const PDMPProposalKernel*>(this->proposal.get());
  const std::string label = "ilike::local_bps";
  const std::string &variable = kernel->get_variable();
  // (C546, pdmp.md W1-13 S2) with an elementwise transform the process runs on
  // the transformed scale: each factor's gradient chain-ruled there (which
  // scales its own elements only), and the log-Jacobian one more factor per element
  const Transform* transform = kernel->get_transform();
  const bool transformed = (transform != NULL);
  const Parameters current = transformed ? Parameters(particle.get_transformed_parameters(kernel)) : particle.parameters;
  arma::colvec x = current.get_colvec(variable);
  const arma::uword n = x.n_elem;
  if (transformed && (particle.parameters.get_colvec(variable).n_elem != n))
    ilike::stop(label + ": a transform that changes the variable's size (simplex, cov, corr) couples its elements; "
                       "local_bps takes elementwise transforms only (log, logit, lower, upper).");
  if (transformed && transform->limits_read(variable))
    ilike::stop(label + ": the limits of one of its variables read another, which couples their elements on the transformed scale; "
                       "use bps or zig_zag, or transform = none.");
  const arma::uword n_rows = current[variable].n_rows;
  kernel->check_size(n);
  VectorFactorVariables* factor_variables = dynamic_cast<VectorFactorVariables*>(particle.factor_variables.get());
  if ((factor_variables == NULL) || (index == NULL))
    ilike::stop(label + ": the move needs the model's factors.");

  // the factor graph
  struct Factor
  {
    LikelihoodEstimatorOutput* output;
    PlateLikelihoodEstimatorOutput* plate;
    size_t term;
    arma::uvec elements;
    bool jacobian = false; // (C546) element `term`'s log|dx/dz|
  };
  std::vector<Factor> factors;
  arma::uvec all = arma::regspace<arma::uvec>(0, n - 1);
  for (auto i = index->begin(); i != index->end(); ++i)
  {
    LikelihoodEstimatorOutput* output = factor_variables->get_output(*i);
    if (output == NULL)
      continue;
    PlateLikelihoodEstimatorOutput* plate = dynamic_cast<PlateLikelihoodEstimatorOutput*>(output);
    std::vector<std::vector<arma::uword>> lists;
    if ((plate != NULL) && plate->local_terms(variable, n_rows, n, lists))
    {
      for (size_t t = 0; t < lists.size(); ++t)
        if (!lists[t].empty())
          factors.push_back({output, plate, t, arma::uvec(lists[t])});
    }
    else
      factors.push_back({output, NULL, 0, all});
  }
  if (transformed)
    for (arma::uword i = 0; i < n; ++i)
      factors.push_back({NULL, NULL, size_t(i), arma::uvec({i}), true});
  const size_t F = factors.size();
  std::vector<std::vector<size_t>> of_element(n);
  for (size_t f = 0; f < F; ++f)
    for (arma::uword i : factors[f].elements)
      of_element[i].push_back(f);
  std::vector<std::vector<size_t>> neighbours(F);
  for (size_t f = 0; f < F; ++f)
  {
    std::vector<size_t> &list = neighbours[f];
    for (arma::uword i : factors[f].elements)
      list.insert(list.end(), of_element[i].begin(), of_element[i].end());
    std::sort(list.begin(), list.end());
    list.erase(std::unique(list.begin(), list.end()), list.end());
  }

  // (C545, mcmc-kernels.md F4) speeds s = sqrt(diag C), C the mass (given, or
  // learnt by am(), whose diagonal is used: a full C would couple every
  // element); v = s z, z ~ N(0, I) kept from the last iteration or drawn
  arma::colvec speeds = kernel->local_speeds(n);
  // (C1769) the entries beyond a model indicator: speed 0, so they stay where
  // they are (they are in no factor, so no event or reflection involves them,
  // and the active entries' process is unchanged)
  {
    const arma::uvec inactive = kernel->trajectory_inactive(particle);
    if (inactive.n_elem > 0)
      speeds.elem(inactive).zeros();
  }
  arma::colvec z;
  if (!find_move_state(particle, this->key, n, z))
    z = arma::vectorise(rnorm(rng, std::pair<size_t, size_t>(n, 1)));
  arma::colvec v = speeds % z;
  arma::colvec moved_at(n, arma::fill::zeros); // (each element's position x(i) is at time moved_at(i))
  size_t events = 0, evaluations = 0, violations = 0;
  // (C543) the point at which a factor is evaluated: the parameters with the
  // variable's own copy, whose elements the factor reads are set in place
  // before each evaluation (the others are stale, and no factor reads them);
  // a stacked variable through a copy at each evaluation, as before
  const bool single = (split_stacked_name(variable).size() == 1);
  Parameters at = current;
  arma::mat* own = NULL;
  if (single)
  {
    Parameters fresh;
    fresh[variable] = arma::mat(current[variable]);
    at.deep_overwrite_with_variables_in_argument(fresh);
    own = &at[variable];
  }
  arma::colvec point = x;

  // factor f's gradient (on its elements) at time s; allow_infinite: return a
  // gradient that is not finite (a density vanishing at a face) instead of stopping
  // (C546, pdmp.md W1-13 S4) the box of x's support (from its prior), not
  // with a transform: each element's face clock, the time its straight path
  // reaches a face, where its velocity is reversed
  const bool bounded = kernel->bounded() && !transformed;
  const double lower = kernel->support_lower, upper = kernel->support_upper;
  if (bounded)
    for (arma::uword i = 0; i < n; ++i)
      if ((x(i) < lower) || (x(i) > upper))
        ilike::stop(label + ": " + variable + " starts outside its support [" + std::to_string(lower) + ", " + std::to_string(upper) + "].");
  std::vector<size_t> face_version(n, 0);
  arma::colvec face_time(n, arma::fill::value(arma::datum::inf));
  // (C546) an element at or past its face time is on the face exactly: x + v t
  // would miss it by rounding, and near a face where the density vanishes the
  // rate there (about (a - 1)/u) would be finite but huge, the bound with it,
  // and the thinning would crawl
  auto position_at = [&](arma::uword i, double s) -> double {
    if (bounded && (s >= face_time(i) - 1e-12*(1.0 + std::abs(s))))
      return (v(i) > 0.0) ? upper : lower;
    return x(i) + v(i)*(s - moved_at(i));
  };
  auto factor_gradient = [&](const Factor &factor, double s, bool allow_infinite = false) -> arma::colvec {
    if (single)
      for (arma::uword i : factor.elements)
        (*own)(i) = position_at(i, s);
    else
    {
      for (arma::uword i : factor.elements)
        point(i) = position_at(i, s);
      Parameters block;
      block.set_stacked(variable, point, current);
      at = current;
      at.deep_overwrite_with_variables_in_argument(block);
    }
    arma::colvec g;
    if (factor.jacobian)
    {
      // (C546) log|dx/dz|'s gradient: the transform's map of a zero gradient
      arma::mat zero(n, 1, arma::fill::zeros);
      transform->gradient_to_transformed(variable, at, zero);
      g = arma::vectorise(zero);
    }
    else
    {
      const Parameters model_at = transformed ? transform->inverse_transform(at) : at;
      g = arma::vectorise((factor.plate != NULL) ? factor.plate->term_gradient(variable, model_at, factor.term)
                                                 : factor.output->get_gradient_of_log(variable, model_at));
      if (transformed)
      {
        // (C546) the chain rule alone (the map is affine in the gradient: the
        // map of g less that of zero, which is the Jacobian's part)
        arma::mat mapped = g, zero(n, 1, arma::fill::zeros);
        if (!transform->gradient_to_transformed(variable, at, mapped) || !transform->gradient_to_transformed(variable, at, zero))
          ilike::stop(label + ": this transform is not available (the built-in elementwise transforms are).");
        g = arma::vectorise(mapped) - arma::vectorise(zero);
      }
    }
    evaluations = evaluations + 1;
    if (g.n_elem != n)
      ilike::stop(label + ": a factor's gradient has " + std::to_string(g.n_elem) + " elements, " + variable + " " + std::to_string(n) + ".");
    const arma::colvec on = g.elem(factor.elements);
    if (!on.is_finite() && !allow_infinite)
      ilike::stop(label + ": the gradient of a factor of the target is not finite at a point of the path.");
    return on;
  };
  auto factor_rate = [&](const Factor &factor, double s, bool allow_infinite = false) -> double {
    const arma::colvec g = factor_gradient(factor, s, allow_infinite);
    if (!g.is_finite())
      return arma::datum::nan;
    return std::max(0.0, -arma::dot(arma::colvec(v.elem(factor.elements)), g)); };

  // the queue of the factors' next times: a candidate event, or the end of the
  // window its bound holds on (then a new bound); stale entries are skipped
  struct Entry
  {
    double time;
    size_t factor;   // (a face's: the element)
    size_t version;
    bool window_end;
    bool face = false; // (C546) element `factor` reaches a face of the support
    bool operator>(const Entry &other) const { return this->time > other.time; }
  };
  std::priority_queue<Entry, std::vector<Entry>, std::greater<Entry>> queue;
  std::vector<size_t> version(F, 0);
  std::vector<double> bound(F, 0.0), window_end(F, 0.0);
  const double total_time = kernel->random_time ? rexp(rng, kernel->time) : kernel->time;
  const double t_max = (horizon > 0.0) ? horizon : kernel->horizon;
  auto schedule_face = [&](arma::uword i, double now) {
    if (!bounded)
      return;
    face_version[i] = face_version[i] + 1;
    const double position = x(i) + v(i)*(now - moved_at(i));
    double tau = arma::datum::inf;
    if ((v(i) > 0.0) && std::isfinite(upper))
      tau = (upper - position)/v(i);
    else if ((v(i) < 0.0) && std::isfinite(lower))
      tau = (lower - position)/v(i);
    face_time(i) = now + std::max(tau, 0.0);
    if (std::isfinite(face_time(i)))
      queue.push({face_time(i), size_t(i), face_version[i], false, true});
  };
  auto schedule = [&](size_t f, double s0) {
    version[f] = version[f] + 1;
    double h = std::min(t_max, total_time - s0);
    const Factor &factor = factors[f];
    // (C546) the window ends before any of its elements reaches a face
    if (bounded)
      for (arma::uword i : factor.elements)
        h = std::min(h, face_time(i) - s0);
    if (!(h > 0.0))
      return;
    const double rate0 = factor_rate(factor, s0);
    double rate_h = factor_rate(factor, s0 + h, true);
    // (C546) a rate that is not finite at the window's end (a density
    // vanishing at a face): the window halved until it is
    for (int halving = 0; std::isnan(rate_h) && (halving < 60); ++halving)
    {
      h = h/2.0;
      rate_h = factor_rate(factor, s0 + h, true);
    }
    if (std::isnan(rate_h))
      rate_h = factor_rate(factor, s0 + h);
    if (kernel->bound == PDMPProposalKernel::Bound::monotone)
      bound[f] = kernel->safety*std::max(rate0, rate_h); // (C544: exact for a log-concave factor, whose rate does not decrease along the path)
    else
    {
      auto rate_at = [&](double s) -> double { return factor_rate(factor, s0 + s); };
      bound[f] = kernel->safety*maximise_on_segment(rate_at, h, rate0, rate_h, 12);
    }
    window_end[f] = s0 + h;
    const double arrival = (bound[f] > 0.0) ? s0 + rexp(rng, 1.0)/bound[f] : arma::datum::inf;
    if (arrival >= window_end[f])
      queue.push({window_end[f], f, version[f], true});
    else
      queue.push({arrival, f, version[f], false});
  };
  for (arma::uword i = 0; i < n; ++i)
    schedule_face(i, 0.0);
  for (size_t f = 0; f < F; ++f)
    schedule(f, 0.0);
  double refresh_at = (kernel->refresh > 0.0) ? rexp(rng, kernel->refresh) : arma::datum::inf;

  while (true)
  {
    while (!queue.empty() && (queue.top().version != (queue.top().face ? face_version[queue.top().factor] : version[queue.top().factor])))
      queue.pop();
    const double next = queue.empty() ? arma::datum::inf : queue.top().time;
    if (std::min(next, refresh_at) >= total_time)
      break;
    if (refresh_at < next)
    {
      const double now = refresh_at;
      events = events + 1;
      if (kernel->local_refreshment && (F > 0))
      {
        // (C544) a local refreshment: one factor, uniformly, its elements
        // moved to now and their velocities drawn again from N(0, 1) (which
        // keeps N(0, I) invariant); its neighbours' clocks anew
        const size_t f = std::min(size_t(std::floor(runif(rng)*double(F))), F - 1);
        for (arma::uword i : factors[f].elements)
        {
          x(i) = x(i) + v(i)*(now - moved_at(i));
          moved_at(i) = now;
          z(i) = rnorm(rng, 0.0, 1.0);
          v(i) = speeds(i)*z(i);
        }
        refresh_at = now + rexp(rng, kernel->refresh);
        for (arma::uword i : factors[f].elements)
          schedule_face(i, now);
        for (size_t other : neighbours[f])
          schedule(other, now);
        continue;
      }
      // a full refreshment: every element moved to now, v drawn again, every factor a new clock
      x = x + v % (refresh_at - moved_at);
      moved_at.fill(refresh_at);
      z = arma::vectorise(rnorm(rng, std::pair<size_t, size_t>(n, 1)));
      v = speeds % z;
      refresh_at = now + rexp(rng, kernel->refresh);
      for (arma::uword i = 0; i < n; ++i)
        schedule_face(i, now);
      for (size_t f = 0; f < F; ++f)
        schedule(f, now);
      continue;
    }
    const Entry entry = queue.top();
    queue.pop();
    if (entry.face)
    {
      // (C546) element i on its face, its velocity reversed; its face clock
      // and its factors' clocks anew
      const arma::uword i = entry.factor;
      x(i) = (v(i) > 0.0) ? upper : lower;
      moved_at(i) = entry.time;
      z(i) = -z(i);
      v(i) = -v(i);
      events = events + 1;
      schedule_face(i, entry.time);
      for (size_t other : of_element[i])
        schedule(other, entry.time);
      continue;
    }
    const size_t f = entry.factor;
    if (entry.window_end)
    {
      schedule(f, entry.time);
      continue;
    }
    const Factor &factor = factors[f];
    const arma::colvec g = factor_gradient(factor, entry.time);
    const arma::colvec vs = v.elem(factor.elements);
    const double rate = std::max(0.0, -arma::dot(vs, g));
    if (rate > bound[f]*(1.0 + 1e-10))
      violations = violations + 1;
    if (runif(rng)*bound[f] < rate)
    {
      // the factor's elements moved to now, their velocity reflected in its gradient
      for (arma::uword i : factor.elements)
      {
        x(i) = x(i) + v(i)*(entry.time - moved_at(i));
        moved_at(i) = entry.time;
      }
      // (in z's coordinates, the reflection in C's metric: v' C^-1 v kept)
      const arma::colvec zs = z.elem(factor.elements);
      const arma::colvec gz = arma::colvec(speeds.elem(factor.elements)) % g;
      const double gg = arma::dot(gz, gz);
      if (gg > 0.0)
      {
        z.elem(factor.elements) = zs - (2.0*arma::dot(zs, gz)/gg)*gz;
        v.elem(factor.elements) = arma::colvec(speeds.elem(factor.elements)) % arma::colvec(z.elem(factor.elements));
      }
      events = events + 1;
      for (arma::uword i : factor.elements)
        schedule_face(i, entry.time);
      for (size_t other : neighbours[f])
        schedule(other, entry.time);
    }
    else
    {
      // rejected: the next candidate under the same bound
      const double arrival = entry.time + rexp(rng, 1.0)/bound[f];
      if (arrival >= window_end[f])
        queue.push({window_end[f], f, version[f], true});
      else
        queue.push({arrival, f, version[f], false});
    }
  }
  x = x + v % (total_time - moved_at);

  if (row != NULL)
  {
    row[0] = double(events);
    row[1] = double(evaluations);
    row[2] = double(violations);
    row[3] = t_max;
  }
  if (counts != NULL)
  {
    counts[0] = double(evaluations);
    counts[1] = total_time;
  }
  std::shared_ptr<Particle> end_point;
  const double log_pi = kernel->log_density_at(particle, current, x, index, new_outputs, end_point);
  if ((end_point == NULL) || !std::isfinite(log_pi))
    ilike::stop(label + ": the target is not finite where the process ended.");
  Particle next = *end_point;
  next.set_acceptance(kernel, true);
  keep_move_state(next, this->key, z);
  this->refresh_cut_factors(next);
  this->check_carried_over_factors(next, index);
  return next;
}

Particle PDMPMCMC::move(RandomNumberGenerator &rng, const Particle &particle) const
{
  return this->run_process(rng, particle, NULL);
}

void PDMPMCMC::move_in_place(RandomNumberGenerator &rng, Particle &particle) const
{
  particle = this->run_process(rng, particle, NULL);
}

void PDMPMCMC::move_in_place(RandomNumberGenerator &rng, Particle &particle, Particle &scratch) const
{
  particle = this->run_process(rng, particle, NULL);
}

// (C522) adapt = am(…): the kernel's covariance C, the velocity's, from the
// chain's states (each chain adapts its own copy of the kernel, C98); a
// PDMP move has no rejections, so the step's acceptance probability is 1
static void adapt_after_run(ProposalKernel* proposal, RandomNumberGenerator &rng, Particle &particle, Particle &scratch)
{
  AdaptationStep step;
  step.previous = &scratch;
  step.proposed = &particle;
  step.current = &particle;
  step.acceptance_probability = 1.0;
  step.rng = &rng;
  proposal->mcmc_adapt(step);
}

// one run of an adapting move: t_max's candidate while tuning, then am's
// step if it has one
void PDMPMCMC::tuned_run(RandomNumberGenerator &rng, Particle &particle, Particle &scratch, double* row)
{
  PDMPProposalKernel* kernel = dynamic_cast<PDMPProposalKernel*>(this->proposal.get());
  const bool has_adaptor = this->proposal->has_mcmc_adaptor();
  if (has_adaptor)
    this->proposal->prepare_mcmc_adaptation();
  double counts[2] = {0.0, 0.0};
  Particle next = this->run_process(rng, particle, row, kernel->next_horizon(), counts);
  kernel->note_run(counts[0], counts[1]);
  scratch = particle;
  particle = next;
  if (has_adaptor)
    adapt_after_run(this->proposal.get(), rng, particle, scratch);
}

void PDMPMCMC::adaptive_move_in_place(RandomNumberGenerator &rng, Particle &particle, Particle &scratch)
{
  this->tuned_run(rng, particle, scratch, NULL);
}

bool PDMPMCMC::adapts() const
{
  const PDMPProposalKernel* kernel = dynamic_cast<const PDMPProposalKernel*>(this->proposal.get());
  return MetropolisHastingsMCMC::adapts() || ((kernel != NULL) && (kernel->tune_iterations > 0));
}

bool PDMPMCMC::warming_up() const
{
  const PDMPProposalKernel* kernel = dynamic_cast<const PDMPProposalKernel*>(this->proposal.get());
  return MetropolisHastingsMCMC::warming_up() || ((kernel != NULL) && kernel->tuning());
}

void PDMPMCMC::diagnostic_names(std::vector<std::string> &names) const
{
  names = {"events", "gradient_evaluations", "bound_violations", "t_max"};
}

void PDMPMCMC::diagnostic_move_in_place(RandomNumberGenerator &rng, Particle &particle, Particle &scratch,
                                        bool adapting, double* row)
{
  if (!adapting)
  {
    particle = this->run_process(rng, particle, row);
    return;
  }
  this->tuned_run(rng, particle, scratch, row);
}

Particle PDMPMCMC::subsample_move(RandomNumberGenerator &rng, const Particle &particle) const
{
  ilike::stop("zig_zag and bps with subsampling are not available yet.");
}

}

namespace ilike
{

// (unbiased MCMC, UM-27.6) BPS and the Boomerang in a pair of chains

void PDMPMCMC::coupled_refresh(PDMPCoupledRun &pair, bool boomerang, bool diagonal, const arma::mat &M, const arma::colvec &centre,
                               arma::colvec &x, arma::colvec &w, arma::colvec &z, RandomNumberGenerator &rng,
                               const arma::uvec *active, arma::uword n_full, arma::colvec *inactive_velocity) const
{
  // (UM-36) with a model indicator: this chain's active entries (empty
  // without one), compared with those of X's records
  const arma::uvec mine = (active != NULL) ? *active : arma::uvec();
  auto same_entries = [&](const arma::uvec &other) {
    return (other.n_elem == mine.n_elem) && ((mine.n_elem == 0) || arma::all(other == mine)); };
  const PDMPProposalKernel* kernel = dynamic_cast<const PDMPProposalKernel*>(this->proposal.get());
  const arma::uword n = x.n_elem;
  auto to_z = [&](const arma::colvec &d) -> arma::colvec {
    return diagonal ? arma::colvec(d/M.col(0)) : arma::colvec(arma::solve(arma::trimatl(M), d)); };
  auto from_z = [&](const arma::colvec &a) -> arma::colvec {
    return diagonal ? arma::colvec(M.col(0) % a) : arma::colvec(M*a); };
  // a chain that aimed at a target and met nothing on the way is there: put
  // on it exactly (it differs by rounding only), so that two chains that
  // aimed at the same point are equal
  if (pair.aiming && !pair.bounced && (pair.target.n_elem == n) && same_entries(pair.target_active))
  {
    x = pair.target;
    if (boomerang)
      w = to_z(x - centre);
  }
  const double gap = rexp(pair.refresh, kernel->refresh);
  const size_t k = pair.index;
  // where velocity zz leads after gap with no event: BPS x + gap M zz; the
  // Boomerang centre + M (w cos gap + zz sin gap)
  auto target_of = [&](const arma::colvec &zz) -> arma::colvec {
    if (boomerang)
      return centre + from_z(w*std::cos(gap) + zz*std::sin(gap));
    return x + gap*from_z(zz); };
  RandomNumberGenerator velocity;
  velocity.seed(PDMPCoupledRun::mix(pair.velocity_seed, k));
  // ((UM-36) with a model indicator, the whole vector's: the inactive
  // entries' velocities from the same numbers in both chains)
  arma::colvec drawn = arma::vectorise(rnorm(velocity, std::pair<size_t, size_t>((active != NULL) ? n_full : n, 1)));
  if (active != NULL)
  {
    arma::uvec is_active(n_full, arma::fill::zeros);
    is_active.elem(*active).ones();
    if (inactive_velocity != NULL)
      *inactive_velocity = arma::colvec(drawn.elem(arma::find(is_active == 0)));
    drawn = arma::colvec(drawn.elem(*active));
  }
  if (!pair.following)
  {
    z = drawn;
    PDMPCoupledRun::Record record;
    record.x = x;
    record.w = w;
    record.z = z;
    record.u = target_of(z);
    record.gap = gap;
    record.active = mine;
    pair.records.push_back(record);
    pair.target = record.u;
    pair.target_active = mine;
    pair.aiming = true;
  }
  else if ((k < pair.records.size()) && same_entries(pair.records[k].active))
  {
    // the reflection-maximal coupling of the two target points' laws, in z:
    // Y's velocity z_X + delta aims at X's target (BPS: delta = M^-1 (x_X -
    // x_Y)/gap; the Boomerang: (w_X - w_Y) cos(gap)/sin(gap)), taken with
    // probability min(1, phi(z_X + delta)/phi(z_X)), else z_X reflected in
    // the hyperplane orthogonal to delta; Y's velocity is N(0, I) either way
    const PDMPCoupledRun::Record &record = pair.records[k];
    arma::colvec delta;
    bool shift = true;
    if (boomerang)
    {
      const double s = std::sin(gap);
      if (std::abs(s) < 1e-8)
        shift = false;
      else
        delta = (record.w - w)*(std::cos(gap)/s);
    }
    else
      delta = to_z(record.x - x)/gap;
    pair.aiming = false;
    if (!shift || !delta.is_finite())
      z = record.z;
    else
    {
      RandomNumberGenerator uniform;
      uniform.seed(PDMPCoupledRun::mix(pair.uniform_seed, k));
      const arma::colvec shifted = record.z + delta;
      if (std::log(runif(uniform)) - 0.5*arma::dot(record.z, record.z) <= -0.5*arma::dot(shifted, shifted))
      {
        z = shifted;
        pair.target = record.u;
        pair.target_active = mine;
        pair.aiming = true;
      }
      else
      {
        const double length = arma::norm(delta);
        z = (length > 0.0) ? arma::colvec(record.z - (2.0*arma::dot(delta, record.z)/(length*length))*delta) : record.z;
      }
    }
  }
  else
  {
    z = drawn;
    pair.aiming = false;
  }
  pair.bounced = false;
  pair.index = k + 1;
  pair.next_refresh = pair.next_refresh + gap;
  // (UM-37) the bounce stream, seeded the same in both chains: the coupled
  // thinning that applies here (common numbers for the proposed bounce times
  // and their uniforms, so that two chains aiming at one point avoid a bounce
  // on the way together). Keep it common: with Y's stream independent, mean
  // meeting times rose from 20.5 to 490 (BPS, d = 20). The paper's maximal
  // coupling of bounce times (Corenflos, Sutton & Chopin, Alg. 4) is for
  // clocks that drift apart, which a shared refreshment clock prevents
  rng.seed(PDMPCoupledRun::mix(pair.bounce_seed, k + 1));
}

bool PDMPMCMC::can_couple(std::string &why) const
{
  const PDMPProposalKernel* kernel = dynamic_cast<const PDMPProposalKernel*>(this->proposal.get());
  if (kernel == NULL)
  {
    why = "the move's kernel is missing";
    return false;
  }
  if (kernel->process == PDMPProposalKernel::Process::zig_zag)
  {
    why = "zig_zag cannot be coupled: no coupling that makes two zig-zag processes meet is known (use bps or boomerang)";
    return false;
  }
  if (kernel->process == PDMPProposalKernel::Process::local_bps)
  {
    why = "local_bps cannot be coupled yet (use bps or boomerang)";
    return false;
  }
  if (!(kernel->refresh > 0.0))
  {
    why = std::string("its chains can meet only at refreshments of the velocity: give refresh = r > 0");
    return false;
  }
  if (kernel->subsampled.active())
  {
    why = "subsampled gradients cannot be coupled yet";
    return false;
  }
  if (this->adapts() || kernel->has_mcmc_adaptor())
  {
    why = "the move adapts as the chain runs (t_max = tune(…), adapt = …); the kernel of a coupled pair must stay the same";
    return false;
  }
  return true;
}

// (Corenflos, Sutton & Chopin, Algorithm 3) X runs its window recording its
// refreshments, then Y with the same streams following them
void PDMPMCMC::coupled_move_in_place(RandomNumberGenerator &rng, Particle &x, Particle &y,
                                     Particle &scratch_x, Particle &scratch_y) const
{
  PDMPCoupledRun pair;
  const size_t refresh_seed = size_t(rng());
  pair.bounce_seed = size_t(rng());
  pair.velocity_seed = size_t(rng());
  pair.uniform_seed = size_t(rng());
  pair.refresh.seed(refresh_seed);
  pair.bounce.seed(pair.bounce_seed);
  x = this->run_process(pair.bounce, x, NULL, -1.0, NULL, &pair);
  pair.following = true;
  pair.refresh.seed(refresh_seed);
  pair.bounce.seed(pair.bounce_seed);
  y = this->run_process(pair.bounce, y, NULL, -1.0, NULL, &pair);
}

bool PDMPMCMC::kept_states_equal(const Particle &x, const Particle &y) const
{
  if ((x.move_state == NULL) || (y.move_state == NULL))
    return (x.move_state == NULL) && (y.move_state == NULL);
  const std::vector<std::string> names_x = x.move_state->get_vector_variables();
  const bool in_x = std::find(names_x.begin(), names_x.end(), this->key) != names_x.end();
  const std::vector<std::string> names_y = y.move_state->get_vector_variables();
  const bool in_y = std::find(names_y.begin(), names_y.end(), this->key) != names_y.end();
  if (!in_x || !in_y)
    return in_x == in_y;
  const arma::mat &a = (*x.move_state)[this->key];
  const arma::mat &b = (*y.move_state)[this->key];
  return (a.n_rows == b.n_rows) && (a.n_cols == b.n_cols) && arma::approx_equal(a, b, "absdiff", 0.0);
}

}
