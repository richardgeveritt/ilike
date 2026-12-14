#ifndef STOCHASTICAPPROXIMATION_H
#define STOCHASTICAPPROXIMATION_H

#include <RcppArmadillo.h>
using namespace Rcpp;

#include <cmath>
#include <vector>
#include <functional>
#include "distributions.h"
#include "local_metric.h"

namespace ilike
{

// (SA, dev/algorithms/optimisation.md) the stochastic-approximation pieces
// shared by the optimisers (sgd, adam, newton) and the MCMC adaptors
// (controlled MCMC, Andrieu & Thoms 2008: theta <- theta + gamma_k H). Each
// piece is stateless: the caller holds the state (an optimiser in each
// particle's move state, an adaptor in itself). Each takes a direction H,
// not "a gradient": grad l to maximise, -grad l to minimise, or the function
// whose zero is sought (Robbins-Monro).

// the gain a_k = a (k + 1 + A)^-decay (Spall's form). Written as a*pow(…, -decay)
// so that with A = 0 it gives the same doubles as the adaptors' C*pow(n + 1, -kappa).
struct Gain
{
  double a = 1.0;
  double offset = 0.0;
  double decay = 0.0;
  double at(double k) const { return this->a*std::pow(k + 1.0 + this->offset, -this->decay); }
};

// Adam's direction (Kingma & Ba, Algorithm 1) at the k-th step (k from 0):
// m and v updated in place; returns m_hat/(sqrt(v_hat) + epsilon).
// (AM) With v_max, AMSGrad (Reddi, Kale & Kumar 2018): v_max = max(v_max, v)
// elementwise, kept in place, and its bias-corrected value in the
// denominator (the maximum of the raw v, corrected as Adam's v is: PyTorch's
// and Keras's form), so the effective step never grows
inline arma::colvec adam_direction(arma::colvec &m, arma::colvec &v, const arma::colvec &H, double k,
                                   double beta1, double beta2, double epsilon, arma::colvec* v_max = NULL)
{
  m = beta1*m + (1.0 - beta1)*H;
  v = beta2*v + (1.0 - beta2)*(H%H);
  const arma::colvec m_hat = m/(1.0 - std::pow(beta1, k + 1.0));
  if (v_max != NULL)
  {
    *v_max = arma::max(*v_max, v);
    return m_hat/(arma::sqrt(*v_max/(1.0 - std::pow(beta2, k + 1.0))) + epsilon);
  }
  const arma::colvec v_hat = v/(1.0 - std::pow(beta2, k + 1.0));
  return m_hat/(arma::sqrt(v_hat) + epsilon);
}

// Polyak-Ruppert averaging: the mean of the iterates after the n-th (a
// number, a vector or a matrix). (The adaptors' own averaging, written as
// weight*(x - average), is left as it is: a different rounding would change
// their outputs.)
template <class T>
inline void polyak_average(T &average, const T &x, double n)
{
  average = average + (x - average)/n;
}

// newton's M(Hbar)^-1 H (Spall 2000, (2.1a) and guideline 2), Hbar an estimate
// of -grad^2 l: sqrt ((Hbar^2)^1/2 + delta I), shift (Hbar + delta I; false
// when not positive definite) or diagonal (|diag Hbar| + delta). (Root
// finding, later: a Jacobian is neither symmetrised nor made positive
// definite, only kept away from singular; Spall's footnotes 3 and 5.)
// (R, dev/algorithms/optimisation.md) jacobian: root-finding's -Jbar, neither
// symmetrised nor made positive definite (a general h's Jacobian is neither),
// kept away from singular by a ridge delta times its largest singular value
enum class CurvatureMap { sqrt, shift, diagonal, jacobian };
inline bool curvature_step(const arma::mat &mean, const arma::colvec &H, CurvatureMap map, double delta, arma::colvec &step)
{
  const arma::uword n = H.n_elem;
  switch (map)
  {
    case CurvatureMap::sqrt:
    {
      // LocalMetric takes the Hessian of l, -Hbar
      LocalMetric metric = LocalMetric::from_hessian(-mean, delta, true);
      if (!metric.valid)
        return false;
      step = metric.sigma_times(H);
      return true;
    }
    case CurvatureMap::shift:
    {
      arma::mat R;
      if (!arma::chol(R, 0.5*(mean + mean.t()) + delta*arma::eye(n, n)))
        return false;
      step = arma::solve(arma::trimatu(R), arma::solve(arma::trimatl(R.t()), H));
      return true;
    }
    case CurvatureMap::jacobian:
    {
      if (!mean.is_finite())
        return false;
      const double largest = arma::norm(mean, 2);
      arma::mat A = mean + (delta*std::max(largest, 1e-300))*arma::eye(n, n);
      if (!arma::solve(step, A, H, arma::solve_opts::no_approx))
        return false;
      return step.is_finite();
    }
    default:
      step = H/(arma::abs(mean.diag()) + delta);
      return true;
  }
}

// (E, dev/algorithms/optimisation.md) a backtracking line search, shared by
// the exact optimisers (newton with line_search = true, lbfgs) and
// LaplaceApproximation's Newton's method: objective(t) gives the log
// objective at the trial point z + t p (and may keep the point; NaN or -inf
// where it is undefined); the first of t = 1, 1/2, 1/4, ... (at most 60
// halvings) with objective(t) >= f0 + c1 t slope - tolerance is accepted
// (slope = g'p; c1 > 0: Armijo's condition; c1 = 0: the objective rises,
// up to tolerance). false when none is; t, value and halvings are those of
// the last trial.
template <class Objective>
inline bool backtracking_search(Objective objective, double f0, double slope, double c1, double tolerance,
                                double &t, double &value, int &halvings)
{
  t = 1.0;
  value = -arma::datum::inf;
  for (halvings = 0; halvings < 60; ++halvings)
  {
    value = objective(t);
    if (std::isfinite(value) && (value >= f0 + c1*t*slope - tolerance))
      return true;
    t = 0.5*t;
  }
  return false;
}

// (E) the L-BFGS direction for ascent of l (Nocedal & Wright 2006, Algorithm
// 7.4, on -l): the columns of S and Y are the stored pairs, oldest first,
// s = z_{k+1} - z_k and y = g_k - g_{k+1} (g the gradient of l, so y is the
// change in the gradient of -l), each with s'y > 0. Returns H g, H the
// approximation of (-grad^2 l)^-1 started from gamma I with gamma = s'y/y'y
// of the newest pair (1 with no pairs).
inline arma::colvec lbfgs_direction(const arma::mat &S, const arma::mat &Y, const arma::colvec &g)
{
  const arma::uword m = S.n_cols;
  arma::colvec q = g, alpha(m), rho(m);
  for (arma::uword j = m; j-- > 0; )
  {
    rho(j) = 1.0/arma::dot(Y.col(j), S.col(j));
    alpha(j) = rho(j)*arma::dot(S.col(j), q);
    q = q - alpha(j)*Y.col(j);
  }
  const double gamma = (m > 0) ? arma::dot(S.col(m - 1), Y.col(m - 1))/arma::dot(Y.col(m - 1), Y.col(m - 1)) : 1.0;
  arma::colvec r = gamma*q;
  for (arma::uword j = 0; j < m; ++j)
  {
    const double beta = rho(j)*arma::dot(Y.col(j), r);
    r = r + (alpha(j) - beta)*S.col(j);
  }
  return r;
}

// (SA (d), C550; Venter 1967) the adaptive Robbins-Monro gain of a scalar
// recursion theta <- theta + gamma (alpha - target) towards a target
// acceptance rate (gain = venter(c, floor, decay)): the moves come in pairs
// at theta + c_k and theta - c_k (offset(), c_k = c (k + 1)^-decay, k the
// pairs done); each pair estimates the slope of the acceptance rate in theta,
// (alpha+ - alpha-)/(2 c_k), whose running mean sbar sets the step: at a
// pair's end, H = (mean alpha - target)/max(|sbar|, floor), the recursion's
// increment in place of alpha - target (the optimal gain 1/(k |h'|) when the
// gain is 1/k). No evaluations beyond the moves; two numbers of state.
struct VenterGain
{
  bool on = false;
  double c = 0.2;
  double c_decay = 0.101;
  double floor = 0.05;
  int phase = 0;        // 0: the move at theta + c_k; 1: at theta - c_k
  double first = 0.0;   // the pair's first acceptance probability
  double slope = 0.0;   // sbar
  size_t pairs = 0;
  double c_at() const { return this->c*std::pow(double(this->pairs) + 1.0, -this->c_decay); }
  // the perturbation of theta for the next move (0 when off)
  double offset() const { return this->on ? ((this->phase == 0) ? this->c_at() : -this->c_at()) : 0.0; }
  // after a move at offset(), with acceptance probability alpha: true at a
  // pair's end, with the increment H
  bool observe(double alpha, double target, double &H)
  {
    if (this->phase == 0)
    {
      this->first = alpha;
      this->phase = 1;
      return false;
    }
    const double estimate = (this->first - alpha)/(2.0*this->c_at());
    this->pairs = this->pairs + 1;
    this->slope = this->slope + (estimate - this->slope)/double(this->pairs);
    H = (0.5*(this->first + alpha) - target)/std::max(std::fabs(this->slope), this->floor);
    this->phase = 0;
    return true;
  }
};

// step blocking (Spall 2000, guideline 5a): a step longer than t (t <= 0: off)
inline bool exceeds(const arma::colvec &step, double t)
{
  return (t > 0.0) && (arma::norm(step) > t);
}

class Particle;

// (O2, O3, dev/algorithms/optimisation.md; Spall 1992, 1997, 2000) the
// settings of a simultaneous-perturbation estimate: a perturbation
// c_k = c/(k + 1)^decay along Delta, a vector of independent +-1 elements;
// repeats estimates averaged; common random numbers between the points of
// one estimate; two measurements (f(z + c Delta) and f(z - c Delta)) or one
// (f(z + c Delta), Spall 1997). Inactive while c = 0. decay is NaN when not
// given (each user has its default).
//
// (Z1, Liu et al. 2020) the zeroth-order family around it: directions
// Rademacher (SPSA's, phi = 1), Gaussian (phi = 1), uniform on the sphere
// (phi = d) or the coordinates e_1 … e_d (deterministic, d of them, phi = d,
// so the mean over them is their sum); and the forward difference
// [f(z + c u) - f(z)] u (f(z) shared by the directions) beside the central
// (measurements = 2) and the one-point (measurements = 1) forms.
struct SimultaneousPerturbation
{
  enum class Directions { rademacher, gaussian, sphere, coordinates };
  double c = 0.0;
  double decay = arma::datum::nan;
  size_t repeats = 1;
  bool common = true;
  size_t measurements = 2;
  Directions directions = Directions::rademacher;
  bool forward = false; // (Z1) with measurements = 2: f(z + c u) - f(z)
  // (Z2) factors = estimated: the exact gradient of the factors that have
  // one, the estimate only of the others (set for gradients by the built-ins)
  bool estimated_only = false;
  // (Z3) under an accept step: the directions fixed for the iteration
  bool adjusted = false;

  bool active() const { return this->c > 0.0; }
  // c_k, with default_decay where decay was not given
  double c_at(double k, double default_decay) const
  {
    const double gamma = std::isnan(this->decay) ? default_decay : this->decay;
    return this->c/std::pow(k + 1.0, gamma);
  }
};

// Delta: n independent +-1 elements (1/Delta_i = Delta_i)
inline arma::colvec rademacher(RandomNumberGenerator &rng, arma::uword n)
{
  arma::colvec delta(n);
  for (arma::uword i = 0; i < n; ++i)
    delta(i) = (runif(rng) < 0.5) ? -1.0 : 1.0;
  return delta;
}

// (Z1) the number of directions of one estimate (the coordinates: n)
size_t perturbation_count(const SimultaneousPerturbation &perturbation, arma::uword n);

class CommonRandomNumbers;

// (Z1) the points of one estimate, kept for newton's Stein Hessian (Z5):
// the directions (columns), f(z + c u_r), f(z - c u_r) (central only) and f(z)
// (NaN unless evaluated)
// With centre_wanted (central estimates): f(z) is evaluated too, and every
// point of the estimate shares f(z)'s random numbers, so that each second
// difference f(z + c u) + f(z - c u) - 2 f(z) is at common random numbers.
struct PerturbationPoints
{
  bool centre_wanted = false;
  arma::mat directions;
  arma::colvec plus, minus;
  double centre = arma::datum::nan;
};

// (Z1) the one zeroth-order estimate of the gradient of f at z, shared by
// langevin's family and the optimisers: c the perturbation (c_k), objective
// f at a point. Common random numbers (if on): the two points of a central
// estimate share them; a forward estimate's points all share f(z)'s.
// per_direction (if given): each direction's estimate as a column (Z6);
// points (if given): the points evaluated (Z5).
// given (if given): the directions to use, as columns, instead of drawing
// them (Z3: the same directions at both points of an accept/reject move).
arma::colvec perturbation_gradient(RandomNumberGenerator &rng, const SimultaneousPerturbation &perturbation,
                                   const arma::colvec &z, double c, const std::function<double(const arma::colvec&)> &objective,
                                   CommonRandomNumbers &common, arma::mat* per_direction = NULL, PerturbationPoints* points = NULL,
                                   const arma::mat* given = NULL);

// (Z3) the directions of one estimate, drawn as perturbation_gradient draws them
arma::mat draw_perturbation_directions(RandomNumberGenerator &rng, const SimultaneousPerturbation &perturbation, arma::uword n);

// (Z5, Balasubramanian & Ghadimi 2022) the second-order Gaussian Stein
// estimate of the Hessian of f from central points along Gaussian
// directions: mean over r of [f(z + c u_r) + f(z - c u_r) - 2 f(z)]/(2 c^2) (u_r u_r' - I)
arma::mat stein_hessian(const PerturbationPoints &points, double c);

// Common random numbers for the factors of a particle: the generators and
// seed counters their likelihood estimators draw from (each once), saved
// and restored so that estimates at nearby points use the same random
// numbers. Their noise then enters a difference of the estimates through
// the difference of two nearby estimates, not each estimate's own noise.
// Exact factors draw nothing: for them it does nothing.
class CommonRandomNumbers
{
public:
  CommonRandomNumbers(const Particle &particle, bool on);
  void save();
  void restore() const;
private:
  std::vector<RandomNumberGenerator*> generators;
  std::vector<size_t*> counters;
  std::vector<RandomNumberGenerator> saved_generators;
  std::vector<size_t> saved_counters;
};

}

#endif
