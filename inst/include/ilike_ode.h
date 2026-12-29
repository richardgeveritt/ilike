// Solving ordinary differential equations dy/dt = f(t, y), and passing
// derivatives back through the solution.
//
// Used by the models' ode(...) statements, by the flow of an sde(...)
// transition, and available to C++ code in a model file:
//
//   #include <ilike_ode.h>
//   ilike::OdeSolution<double> solution;
//   ilike::ode_solve([&](double t, const double *y, double *dy) { ... },
//                    initial, initial_time, times, ilike::OdeSolver(), solution);
//   // solution.at(n, k): element k of the state at times(n) (both from 0)
//
// For a stiff equation, set the solver's method to OdeSolver::implicit and give
// ode_solve one more argument, [&](double t, const double *y, arma::mat &J),
// which writes the derivatives J(i, j) of dy_i/dt in y_j.
//
// The solver is a template on the number type, so that it can be run on dual
// numbers for second derivatives. The steps are chosen from the values alone.

#ifndef ILIKE_ODE_H
#define ILIKE_ODE_H

#include "ilike_base.h"
#include <algorithm>
#include <atomic>
#include <cmath>
#include <cstring>
#include <map>
#include <memory>
#include <string>
#include <vector>

namespace ilike {

inline double ode_value(double a) { return a; }
template <class T> inline double ode_value(const T &a) { return value_of(a); } // (dual numbers: ilike_autodiff.h)

// which method, and its settings
struct OdeSolver
{
  enum Method { rk45, rk4, implicit };
  Method method = rk45;
  double tolerance = 1e-6;          // rk45, implicit: the relative error of a step
  double absolute_tolerance = 1e-6; // rk45, implicit: the absolute error of a step
  double max_steps = 100000;        // rk45, implicit: the most steps tried in one solution
  int steps = 10;                   // rk4: the steps between two times
};

// the Runge-Kutta methods: stage s is at t + c[s] h, at the point
// w_s = y + h sum_{j < s} a[s][j] k_j + h diagonal k_s, k_s the derivative
// there, and the step ends at y + h sum_j b[j] k_j. With diagonal = 0 each
// stage is computed from those before it (an explicit method); otherwise w_s is
// the solution of an equation (an implicit one)
struct OdeTableau
{
  int stages;
  double c[6];
  double a[6][5];
  double b[6];
  double diagonal;
};
// Dormand and Prince's fifth-order method, whose seventh stage is the first of
// the next step
inline const OdeTableau &ode_dormand_prince()
{
  static const OdeTableau m = {6, {0.0, 1.0/5.0, 3.0/10.0, 4.0/5.0, 8.0/9.0, 1.0},
    {{0.0}, {1.0/5.0}, {3.0/40.0, 9.0/40.0}, {44.0/45.0, -56.0/15.0, 32.0/9.0},
     {19372.0/6561.0, -25360.0/2187.0, 64448.0/6561.0, -212.0/729.0},
     {9017.0/3168.0, -355.0/33.0, 46732.0/5247.0, 49.0/176.0, -5103.0/18656.0}},
    {35.0/384.0, 0.0, 500.0/1113.0, 125.0/192.0, -2187.0/6784.0, 11.0/84.0}, 0.0};
  return m;
}
// its fifth-order solution minus its fourth-order one: the error's estimate
inline const double *ode_dormand_prince_error()
{
  static const double e[7] = {71.0/57600.0, 0.0, -71.0/16695.0, 71.0/1920.0, -17253.0/339200.0, 22.0/525.0, -1.0/40.0};
  return e;
}
// the classical fourth-order method
inline const OdeTableau &ode_classical()
{
  static const OdeTableau m = {4, {0.0, 0.5, 0.5, 1.0}, {{0.0}, {0.5}, {0.0, 0.5}, {0.0, 0.0, 1.0}}, {1.0/6.0, 1.0/3.0, 1.0/3.0, 1.0/6.0}, 0.0};
  return m;
}
// Hairer and Wanner's singly diagonally implicit method of order 4 (Solving
// Ordinary Differential Equations II, section IV.6), L-stable: the parts of a
// stiff equation that die out fast do so however long the step. Its last stage
// is the end of the step
inline const OdeTableau &ode_sdirk4()
{
  static const OdeTableau m = {5, {1.0/4.0, 3.0/4.0, 11.0/20.0, 1.0/2.0, 1.0},
    {{0.0}, {1.0/2.0}, {17.0/50.0, -1.0/25.0}, {371.0/1360.0, -137.0/2720.0, 15.0/544.0}, {25.0/24.0, -49.0/48.0, 125.0/16.0, -85.0/12.0}},
    {25.0/24.0, -49.0/48.0, 125.0/16.0, -85.0/12.0, 1.0/4.0}, 1.0/4.0};
  return m;
}
// its solution minus the one of order 3: the error's estimate
inline const double *ode_sdirk4_error()
{
  static const double e[5] = {25.0/24.0 - 59.0/48.0, -49.0/48.0 + 17.0/96.0, 125.0/16.0 - 225.0/32.0, 0.0, 1.0/4.0};
  return e;
}

// what is given for the Jacobian where there is none
struct OdeNoJacobian
{
  void operator()(double, const double*, arma::mat &) const { ilike::stop_in_header("ode: the implicit method needs the derivatives of dy/dt in y."); }
};
struct OdeNoPass
{
  template <class T> void operator()(double, const T*, const T*, T*) const {}
};
// how many more iterations the derivative parts of a number need, once the
// values are found (none for a double; two for the second derivatives)
template <class T> inline int ode_derivative_iterations() { return 2; }
template <> inline int ode_derivative_iterations<double>() { return 0; }

// (1 - h diagonal J)^{-1}, or its transpose; false if it does not exist
inline bool ode_implicit_inverse(const arma::mat &J, double scale, arma::mat &inverse)
{
  if (!J.is_finite())
    return false;
  const arma::uword d = J.n_rows;
  arma::mat M = -scale*J;
  M.diag() += 1.0;
  if (d > 12)
    return arma::inv(inverse, M) && inverse.is_finite();
  // (small: by elimination here, without the cost of calling LAPACK)
  inverse.eye(d, d);
  for (arma::uword c = 0; c < d; ++c)
  {
    arma::uword pivot = c;
    for (arma::uword r = c + 1; r < d; ++r)
      if (std::fabs(M.at(r, c)) > std::fabs(M.at(pivot, c)))
        pivot = r;
    if (M.at(pivot, c) == 0.0)
      return false;
    if (pivot != c)
      for (arma::uword j = 0; j < d; ++j)
      {
        std::swap(M.at(pivot, j), M.at(c, j));
        std::swap(inverse.at(pivot, j), inverse.at(c, j));
      }
    const double by = 1.0/M.at(c, c);
    for (arma::uword j = 0; j < d; ++j)
    {
      M.at(c, j) *= by;
      inverse.at(c, j) *= by;
    }
    for (arma::uword r = 0; r < d; ++r)
    {
      const double times = M.at(r, c);
      if ((r == c) || (times == 0.0))
        continue;
      for (arma::uword j = 0; j < d; ++j)
      {
        M.at(r, j) -= times*M.at(c, j);
        inverse.at(r, j) -= times*inverse.at(c, j);
      }
    }
  }
  return inverse.is_finite();
}

// the time of a stage: just after the start of a step, and just before its end,
// so that a rate which jumps at a time where a step ends or starts (a dose at
// t = 1, in ifelse(t >= 1, ...) or ifelse(t > 1, ...)) is on the step's own side
// of it at both
inline double ode_stage_time(double t, double h, double c)
{
  const double inside = std::max(1e-12*std::fabs(h), 1e-15*std::max(std::fabs(t), std::fabs(t + h)));
  if (c == 0.0)
    return (h >= 0.0) ? (t + inside) : (t - inside);
  if (c == 1.0)
    return (h >= 0.0) ? (t + h - inside) : (t + h + inside);
  return t + c*h;
}

// the solution at the times asked for and, if record is set before solving,
// what is needed to pass derivatives back through it: each step's start,
// length and stage points
template <class T>
struct OdeSolution
{
  bool record = false;
  bool solved = false;            // (ode_solve has been called)
  std::string failure;            // why there is no solution ("" if there is one)
  size_t dimension = 0;
  std::vector<T> values;          // the state at each time, one after another
  const OdeTableau *tableau = NULL;
  std::vector<double> start, length;
  std::vector<T> points;
  std::vector<size_t> ends;       // the number of steps taken by each time

  const T &at(size_t time, size_t element) const { return this->values[time*this->dimension + element]; }
  size_t number_of_times() const { return (this->dimension == 0) ? 0 : this->values.size()/this->dimension; }
};

// y, moved over one step of length h by the classical method (k, w: work space
// of 5 d elements). The operations are in the order of
// y + (h/6) (k1 + 2 k2 + 2 k3 + k4).
template <class T, class F>
void ode_classical_step(F &f, double t, double h, std::vector<T> &y, std::vector<T> &k, T *points)
{
  const size_t d = y.size();
  k.resize(5*d);
  T *k1 = k.data(), *k2 = k1 + d, *k3 = k2 + d, *k4 = k3 + d, *w = k4 + d;
  const double half = 0.5*h;
  if (points != NULL) std::copy(y.begin(), y.end(), points);
  f(ode_stage_time(t, h, 0.0), y.data(), k1);
  for (size_t i = 0; i < d; ++i) { const T a = half*k1[i]; w[i] = y[i] + a; }
  if (points != NULL) std::copy(w, w + d, points + d);
  f(t + half, w, k2);
  for (size_t i = 0; i < d; ++i) { const T a = half*k2[i]; w[i] = y[i] + a; }
  if (points != NULL) std::copy(w, w + d, points + 2*d);
  f(t + half, w, k3);
  for (size_t i = 0; i < d; ++i) { const T a = h*k3[i]; w[i] = y[i] + a; }
  if (points != NULL) std::copy(w, w + d, points + 3*d);
  f(ode_stage_time(t, h, 1.0), w, k4);
  const double sixth = h/6.0;
  for (size_t i = 0; i < d; ++i)
  {
    T a = 2.0*k2[i];
    a = k1[i] + a;
    const T b = 2.0*k3[i];
    a = a + b;
    a = a + k4[i];
    a = sixth*a;
    y[i] = y[i] + a;
  }
}

// the length of the first step: a hundredth of the time in which the state
// changes by its own size, and no longer than the first interval
template <class T>
double ode_first_step(const T *y, const T *slope_at, size_t d, double interval, const OdeSolver &solver)
{
  double size = 0.0, slope = 0.0;
  for (size_t i = 0; i < d; ++i)
  {
    const double scale = solver.absolute_tolerance + solver.tolerance*std::fabs(ode_value(y[i]));
    size = std::max(size, std::fabs(ode_value(y[i]))/scale);
    slope = std::max(slope, std::fabs(ode_value(slope_at[i]))/scale);
  }
  if (std::isfinite(slope) && (slope > 0.0))
    return std::min(interval, std::max(0.01*std::max(size, 1.0)/slope, 1e-10*interval));
  return interval;
}

// dy/dt = f(t, y) from initial at initial_time, at the times given (in
// increasing order, none before initial_time). f(t, y, dy) writes dy. If there
// is no solution (too many steps, or a value that is not finite), the reason
// is in solution.failure and the values are NaN.
template <class T, class F, class G>
void ode_solve_implicit(F &f, G &jacobian, std::vector<T> y, double t, const arma::mat &times, const OdeSolver &solver, OdeSolution<T> &solution);

template <class T, class F, class G = OdeNoJacobian>
void ode_solve(F f, const std::vector<T> &initial, double initial_time, const arma::mat &times, const OdeSolver &solver, OdeSolution<T> &solution,
               G jacobian = G())
{
  const size_t d = initial.size(), n = times.n_elem;
  solution.solved = true;
  solution.failure.clear();
  solution.dimension = d;
  solution.values.assign(n*d, T(std::numeric_limits<double>::quiet_NaN()));
  solution.start.clear();
  solution.length.clear();
  solution.points.clear();
  solution.ends.assign(n, 0);
  double t = initial_time;
  for (size_t m = 0; m < n; ++m)
  {
    if (!(times[m] >= t) || !std::isfinite(times[m]))
      ilike::stop_in_header("ode: the times must increase from the initial time (" + std::to_string(initial_time) + "); time " + std::to_string(m + 1) +
                 " is " + std::to_string(times[m]) + ".");
    t = times[m];
  }
  t = initial_time;
  std::vector<T> y(initial), k;
  auto finite = [&]() { for (size_t i = 0; i < d; ++i) if (!std::isfinite(ode_value(y[i]))) return false; return true; };
  if (!finite())
  {
    solution.failure = "the initial state is not finite";
    return;
  }
  if (solver.method == OdeSolver::rk4)
  {
    solution.tableau = &ode_classical();
    const int steps = std::max(solver.steps, 1);
    for (size_t m = 0; m < n; ++m)
    {
      if (times[m] > t)
      {
        const double h = (times[m] - t)/double(steps);
        for (int s = 0; s < steps; ++s)
        {
          T *points = NULL;
          const double at = t + s*h;
          if (solution.record)
          {
            solution.start.push_back(at);
            solution.length.push_back(h);
            solution.points.resize(solution.points.size() + 4*d);
            points = &solution.points[solution.points.size() - 4*d];
          }
          ode_classical_step(f, at, h, y, k, points);
        }
        t = times[m];
        if (!finite())
        {
          solution.failure = "the solution is not finite";
          solution.values.assign(n*d, T(std::numeric_limits<double>::quiet_NaN()));
          return;
        }
      }
      std::copy(y.begin(), y.end(), solution.values.begin() + m*d);
      solution.ends[m] = solution.length.size();
    }
    return;
  }

  if (solver.method == OdeSolver::implicit)
  {
    ode_solve_implicit(f, jacobian, y, t, times, solver, solution);
    return;
  }

  const OdeTableau &method = ode_dormand_prince();
  const double *error = ode_dormand_prince_error();
  solution.tableau = &method;
  std::vector<T> w(7*d); // (w: the stage points; k: the derivatives there)
  k.resize(7*d);
  double h = 0.0, tried = 0.0;
  for (size_t m = 0; m < n; ++m)
  {
    if (t < times[m]) // (the rate just after the last time, which may differ from that before it)
      f(ode_stage_time(t, times[m] - t, 0.0), y.data(), k.data());
    while (t < times[m])
    {
      if (h == 0.0)
        h = ode_first_step(y.data(), k.data(), d, times[m] - t, solver);
      if (++tried > solver.max_steps)
      {
        solution.failure = "more than " + std::to_string((long)solver.max_steps) + " steps";
        solution.values.assign(n*d, T(std::numeric_limits<double>::quiet_NaN()));
        return;
      }
      const double left = times[m] - t;
      const bool last = (1.0001*h >= left);
      const double step = last ? left : h;
      std::copy(y.begin(), y.end(), w.begin());
      for (int s = 1; s < 7; ++s)
      {
        const double *a = (s < 6) ? method.a[s] : method.b;
        for (size_t i = 0; i < d; ++i)
        {
          T v = y[i];
          for (int j = 0; j < s; ++j)
            if (a[j] != 0.0)
              v = v + (step*a[j])*k[j*d + i];
          w[s*d + i] = v;
        }
        f(ode_stage_time(t, step, (s < 6) ? method.c[s] : 1.0), &w[s*d], &k[s*d]);
      }
      double worst = 0.0;
      bool usable = true;
      for (size_t i = 0; i < d; ++i)
      {
        double e = 0.0;
        for (int s = 0; s < 7; ++s)
          e += error[s]*ode_value(k[s*d + i]);
        const double scale = solver.absolute_tolerance + solver.tolerance*std::max(std::fabs(ode_value(y[i])), std::fabs(ode_value(w[6*d + i])));
        const double r = std::fabs(step*e)/scale;
        usable = usable && std::isfinite(r);
        worst = std::max(worst, r);
      }
      if (!usable || (worst > 1.0))
      {
        h = step*(usable ? std::max(0.2, 0.9*std::pow(worst, -0.2)) : 0.1);
        if (!(t + h > t))
        {
          solution.failure = usable ? "the steps become too small" : "the solution is not finite";
          solution.values.assign(n*d, T(std::numeric_limits<double>::quiet_NaN()));
          return;
        }
        continue;
      }
      if (solution.record)
      {
        solution.start.push_back(t);
        solution.length.push_back(step);
        solution.points.insert(solution.points.end(), w.begin(), w.begin() + 6*d);
      }
      t = last ? times[m] : t + step;
      std::copy(w.begin() + 6*d, w.end(), y.begin());
      std::copy(k.begin() + 6*d, k.end(), k.begin());
      const double next = step*std::min(5.0, std::max(0.2, 0.9*std::pow(std::max(worst, 1e-10), -0.2)));
      h = last ? std::max(h, next) : next; // (a step cut to end at a time says little about the next)
    }
    std::copy(y.begin(), y.end(), solution.values.begin() + m*d);
    solution.ends[m] = solution.length.size();
  }
}

// the same by the implicit method. Each stage's point is found by Newton's
// method, with the matrix of the start of the step for all of them, or that of
// the point reached where this one converges slowly; the error's
// estimate is passed through that matrix too, or a stiff part that the step has
// already damped would be counted
template <class T, class F, class G>
void ode_solve_implicit(F &f, G &jacobian, std::vector<T> y, double t, const arma::mat &times, const OdeSolver &solver, OdeSolution<T> &solution)
{
  const size_t d = y.size(), n = times.n_elem;
  const OdeTableau &method = ode_sdirk4();
  const double *error = ode_sdirk4_error();
  const int stages = method.stages;
  solution.tableau = &method;
  std::vector<T> w(stages*d), k(stages*d), known(d), slope(d), residual(d);
  std::vector<double> values(d), scale(d);
  arma::mat J(d, d), inverse, J_here(d, d), inverse_here;
  auto jacobian_at = [&](double at, const T *point, arma::mat &out) {
    for (size_t i = 0; i < d; ++i)
      values[i] = ode_value(point[i]);
    out.zeros(d, d);
    jacobian(at, values.data(), out); };
  auto stop = [&](const std::string &why) {
    solution.failure = why;
    solution.values.assign(n*d, T(std::numeric_limits<double>::quiet_NaN())); };
  // w - (known + h diagonal f(w)), multiplied by the inverse and taken from w:
  // the size of the change, against the tolerance
  auto iterate = [&](double at, double hd, T *point, const arma::mat &by) {
    f(at, point, slope.data());
    for (size_t i = 0; i < d; ++i)
      residual[i] = point[i] - known[i] - hd*slope[i];
    double size = 0.0;
    for (size_t i = 0; i < d; ++i)
    {
      T change(0.0);
      for (size_t j = 0; j < d; ++j)
        change = change + by(i, j)*residual[j];
      point[i] = point[i] - change;
      const double r = std::fabs(ode_value(change))/scale[i];
      size = std::isfinite(r) ? std::max(size, r) : std::numeric_limits<double>::infinity();
      if (!std::isfinite(size))
        break;
    }
    return size; };
  std::vector<T> last_slope(d);
  double h = 0.0, tried = 0.0;
  bool fresh = false; // (J is that of the current point)
  for (size_t m = 0; m < n; ++m)
  {
    if (t < times[m])
    {
      f(ode_stage_time(t, times[m] - t, 0.0), y.data(), slope.data());
      last_slope = slope;
      fresh = false;
    }
    while (t < times[m])
    {
      if (h == 0.0)
        h = ode_first_step(y.data(), slope.data(), d, times[m] - t, solver);
      if (++tried > solver.max_steps)
        return stop("more than " + std::to_string((long)solver.max_steps) + " steps");
      const double left = times[m] - t;
      const bool last = (1.0001*h >= left);
      const double step = last ? left : h, hd = step*method.diagonal;
      if (!fresh)
        jacobian_at(ode_stage_time(t, step, 0.0), y.data(), J);
      fresh = true;
      for (size_t i = 0; i < d; ++i)
        scale[i] = solver.absolute_tolerance + solver.tolerance*std::fabs(ode_value(y[i]));
      bool usable = ode_implicit_inverse(J, hd, inverse);
      for (int s = 0; usable && (s < stages); ++s)
      {
        T *point = &w[s*d];
        const T *guess = (s == 0) ? last_slope.data() : &k[(s - 1)*d];
        for (size_t i = 0; i < d; ++i)
        {
          known[i] = y[i];
          for (int j = 0; j < s; ++j)
            if (method.a[s][j] != 0.0)
              known[i] = known[i] + (step*method.a[s][j])*k[j*d + i];
          point[i] = known[i] + hd*guess[i];
        }
        const double at = ode_stage_time(t, step, method.c[s]);
        double before = 0.0;
        bool found = false, renewed = false;
        for (int iteration = 0; iteration < 15; ++iteration)
        {
          const double size = iterate(at, hd, point, renewed ? inverse_here : inverse);
          if (!std::isfinite(size))
            break;
          // (a last change far below the step's own error, or below rounding)
          double rounding = 0.0;
          for (size_t i = 0; i < d; ++i)
            rounding = std::max(rounding, 1e-15*std::fabs(ode_value(point[i]))/scale[i]);
          if (size <= std::max(1e-5, rounding))
          {
            found = true;
            break;
          }
          if (iteration > 0)
          {
            if ((size >= 2.0*before) && renewed)
              break;
            if (size > 0.1*before) // (slow: the matrix of the point reached)
            {
              jacobian_at(at, point, J_here);
              if (!ode_implicit_inverse(J_here, hd, inverse_here))
                break;
              renewed = true;
            }
          }
          before = size;
        }
        usable = found;
        if (usable && (ode_derivative_iterations<T>() > 0))
        {
          jacobian_at(at, point, J_here);
          usable = ode_implicit_inverse(J_here, hd, inverse_here);
          for (int extra = 0; usable && (extra < 1 + ode_derivative_iterations<T>()); ++extra)
            iterate(at, hd, point, inverse_here);
        }
        for (size_t i = 0; usable && (i < d); ++i)
          k[s*d + i] = (1.0/hd)*(point[i] - known[i]);
      }
      double worst = 0.0;
      if (usable)
      {
        arma::colvec e(d, arma::fill::zeros);
        for (int s = 0; s < stages; ++s)
          for (size_t i = 0; i < d; ++i)
            e[i] += step*error[s]*ode_value(k[s*d + i]);
        e = inverse*e;
        for (size_t i = 0; i < d; ++i)
        {
          const double r = std::fabs(e[i])/(solver.absolute_tolerance + solver.tolerance*std::max(std::fabs(ode_value(y[i])), std::fabs(ode_value(w[(stages - 1)*d + i]))));
          usable = usable && std::isfinite(r);
          worst = std::max(worst, r);
        }
      }
      if (!usable || (worst > 1.0))
      {
        h = step*(usable ? std::max(0.2, 0.9*std::pow(worst, -0.25)) : 0.25);
        if (!(t + h > t))
          return stop(usable ? "the steps become too small" : "the solution is not finite");
        continue;
      }
      if (solution.record)
      {
        solution.start.push_back(t);
        solution.length.push_back(step);
        solution.points.insert(solution.points.end(), w.begin(), w.end());
      }
      t = last ? times[m] : t + step;
      std::copy(w.begin() + (stages - 1)*d, w.end(), y.begin());
      std::copy(k.begin() + (stages - 1)*d, k.end(), last_slope.begin());
      fresh = false;
      const double next = step*std::min(5.0, std::max(0.2, 0.9*std::pow(std::max(worst, 1e-10), -0.25)));
      h = last ? std::max(h, next) : next;
    }
    std::copy(y.begin(), y.end(), solution.values.begin() + m*d);
    solution.ends[m] = solution.length.size();
  }
}

// Derivatives passed back through a recorded solution: adjoint has the
// derivative of the final quantity in each value (as solution.values), and the
// function returns that in the initial state. pass(t, y, a, out) adds to out
// the derivative of sum_i a_i f_i(t, y) in y, and keeps those in anything else
// that f reads. The steps are held fixed: this is the exact derivative of the
// numbers computed, not an approximation to the equation's. For the implicit
// method, whose stages are solutions of equations, jacobian is that given to
// ode_solve, and state_pass adds to out what pass does, and keeps nothing.
template <class T, class P, class G = OdeNoJacobian, class Q = OdeNoPass>
std::vector<T> ode_pass_back(P pass, const OdeSolution<T> &solution, const std::vector<T> &adjoint, G jacobian = G(), Q state_pass = Q())
{
  const size_t d = solution.dimension, n = solution.number_of_times();
  std::vector<T> y(d, T(0.0));
  if (!solution.failure.empty() || (solution.tableau == NULL))
    return std::vector<T>(d, T(std::numeric_limits<double>::quiet_NaN()));
  const OdeTableau &method = *solution.tableau;
  const size_t stages = method.stages;
  std::vector<T> k(stages*d), w(d), full(d), out(d);
  std::vector<double> values(d);
  arma::mat J(d, d), inverse;
  size_t m = n;
  for (size_t q = solution.length.size() + 1; q-- > 0; )
  {
    // (q steps taken: the values at the times reached there)
    while ((m > 0) && (solution.ends[m - 1] == q))
    {
      --m;
      for (size_t i = 0; i < d; ++i)
        y[i] = y[i] + adjoint[m*d + i];
    }
    if (q == 0)
      break;
    const double h = solution.length[q - 1], t = solution.start[q - 1];
    const T *points = &solution.points[(q - 1)*stages*d];
    for (size_t s = 0; s < stages; ++s)
      for (size_t i = 0; i < d; ++i)
        k[s*d + i] = (h*method.b[s])*y[i];
    for (size_t s = stages; s-- > 0; )
    {
      if (method.diagonal != 0.0)
      {
        // the stage's point w = known + h diagonal f(w): the derivative v in it
        // is that of (k + h diagonal v) through f, a linear equation for v
        const double hd = h*method.diagonal, at = ode_stage_time(t, h, method.c[s]);
        for (size_t i = 0; i < d; ++i)
          values[i] = ode_value(points[s*d + i]);
        J.zeros(d, d);
        jacobian(at, values.data(), J);
        if (!ode_implicit_inverse(J, hd, inverse))
          return std::vector<T>(d, T(std::numeric_limits<double>::quiet_NaN()));
        std::fill(w.begin(), w.end(), T(0.0));
        for (int iteration = 0; iteration < 1 + ode_derivative_iterations<T>(); ++iteration)
        {
          for (size_t i = 0; i < d; ++i)
            full[i] = k[s*d + i] + hd*w[i];
          std::fill(out.begin(), out.end(), T(0.0));
          state_pass(at, points + s*d, full.data(), out.data());
          for (size_t i = 0; i < d; ++i)
            out[i] = out[i] - w[i];
          for (size_t i = 0; i < d; ++i)
            for (size_t j = 0; j < d; ++j)
              w[i] = w[i] + inverse(j, i)*out[j];
        }
        for (size_t i = 0; i < d; ++i)
          k[s*d + i] = k[s*d + i] + hd*w[i];
      }
      std::fill(out.begin(), out.end(), T(0.0));
      pass(ode_stage_time(t, h, method.c[s]), points + s*d, &k[s*d], out.data());
      if (method.diagonal == 0.0)
        w.swap(out);
      for (size_t i = 0; i < d; ++i)
      {
        y[i] = y[i] + w[i];
        for (size_t j = 0; j < s; ++j)
          if (method.a[s][j] != 0.0)
            k[j*d + i] = k[j*d + i] + (h*method.a[s][j])*w[i];
      }
    }
  }
  return y;
}

// The last few solutions of an equation, with the numbers that each was made
// from: a move that changes none of them (the scale of the errors, say) or goes
// back to the last point finds its solution here. Each thread has its own.
// which: the equation's number, where there is one for each of several subjects.
class OdeKept
{
public:
  typedef std::shared_ptr<const OdeSolution<double>> Pointer;
  OdeKept(size_t most_in) : most(most_in) {}
  Pointer find(int which, const std::vector<double> &key)
  {
    auto at = this->entries.find(which);
    if (at != this->entries.end())
      for (Entry &e : at->second)
        if ((e.key.size() == key.size()) && (key.empty() || (std::memcmp(e.key.data(), key.data(), key.size()*sizeof(double)) == 0)))
        {
          e.used = ++this->clock;
          return e.solution;
        }
    return Pointer();
  }
  void store(int which, const std::vector<double> &key, const Pointer &solution)
  {
    if (solution->points.size() > 200000) // (1.6 MB: solved again rather than kept)
      return;
    std::vector<Entry> &mine = this->entries[which];
    Entry entry = {key, solution, ++this->clock};
    if (mine.size() < this->most)
    {
      mine.push_back(entry);
      return;
    }
    size_t oldest = 0;
    for (size_t i = 1; i < mine.size(); ++i)
      if (mine[i].used < mine[oldest].used)
        oldest = i;
    mine[oldest] = entry;
  }
private:
  struct Entry
  {
    std::vector<double> key;
    Pointer solution;
    unsigned long used;
  };
  size_t most;
  unsigned long clock = 0;
  std::map<int, std::vector<Entry>> entries;
};
// a number, or a matrix with its size, added to a key
inline void ode_add(std::vector<double> &key, double x) { key.push_back(x); }
inline void ode_add(std::vector<double> &key, const arma::mat &x)
{
  key.push_back((double)x.n_rows);
  key.insert(key.end(), x.begin(), x.end());
}

// how many equations a model has solved, and at how many of the points there
// was no solution, since the counts were last set to 0
struct OdeCounts
{
  std::atomic<long> solved{0}, too_many_steps{0}, not_finite{0};
  void add(const OdeSolution<double> &solution)
  {
    this->solved.fetch_add(1, std::memory_order_relaxed);
    if (solution.failure.empty())
      return;
    if (solution.failure.compare(0, 9, "more than") == 0)
      this->too_many_steps.fetch_add(1, std::memory_order_relaxed);
    else
      this->not_finite.fetch_add(1, std::memory_order_relaxed);
  }
};

}

#endif
