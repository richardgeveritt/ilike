// Automatic differentiation for log densities written by the user as
// templates on the number type (gradient = autodiff).
// Included only in models whose C++ code uses ParametersT,
// so the package's own sources do not depend on it.
//
//   template <class T>
//   T log_lik(const ParametersT<T> &parameters, const Data &data) { ... }
//
// ilike instantiates the function with double, through a ParametersT<double>
// that is a view on the Parameters (the log density then costs what it costs
// when written with Parameters), and for the gradient with one of:
// - Var (reverse mode, the default): one evaluation records each operation
//   on a tape, and one sweep back along the tape gives the derivatives with
//   respect to every element of the variable;
// - Dual (forward mode, autodiff(forward)): a number carrying a value and its
//   derivative in one direction, one evaluation per element.
// For second derivatives (second_gradient = autodiff) the
// same template is instantiated with Dual2 (hyper-dual numbers):
// one evaluation gives one entry of the Hessian; with
// second_gradient = autodiff(reverse), with VarDual (forward-over-reverse):
// one evaluation and one sweep give one column.

#ifndef ILIKE_AUTODIFF_H
#define ILIKE_AUTODIFF_H

#include <cmath>
#include <limits>
#include <map>
#include <string>
#include <type_traits>
#include <vector>
#include <boost/math/special_functions/digamma.hpp>
#include <boost/math/special_functions/trigamma.hpp>
#include <boost/math/special_functions/polygamma.hpp>
#include "parameters.h"

namespace ilike {

// --- forward mode: dual numbers ---------------------------------------------------

// a value and its derivative in one direction: arithmetic on Duals applies
// the chain rule to the derivative alongside the value
struct Dual
{
  double value;
  double derivative;
  Dual(double value_in = 0.0, double derivative_in = 0.0) : value(value_in), derivative(derivative_in) {}
  Dual &operator+=(const Dual &b) { this->value += b.value; this->derivative += b.derivative; return *this; }
  Dual &operator-=(const Dual &b) { this->value -= b.value; this->derivative -= b.derivative; return *this; }
  Dual &operator*=(const Dual &b) { this->derivative = this->derivative * b.value + this->value * b.derivative; this->value *= b.value; return *this; }
  Dual &operator/=(const Dual &b) { this->derivative = (this->derivative * b.value - this->value * b.derivative) / (b.value * b.value); this->value /= b.value; return *this; }
  // the value, in an explicit cast only, as (int)x for an index or a
  // loop's bound in generated code (piecewise constant: no derivative); never
  // used in an implicit conversion, so overloads are chosen as before
  explicit operator double() const { return this->value; }
  explicit operator int() const { return (int)this->value; }
};

inline Dual operator+(const Dual &a) { return a; }
inline Dual operator-(const Dual &a) { return Dual(-a.value, -a.derivative); }
inline Dual operator+(const Dual &a, const Dual &b) { return Dual(a.value + b.value, a.derivative + b.derivative); }
inline Dual operator+(const Dual &a, double b) { return Dual(a.value + b, a.derivative); }
inline Dual operator+(double a, const Dual &b) { return Dual(a + b.value, b.derivative); }
inline Dual operator-(const Dual &a, const Dual &b) { return Dual(a.value - b.value, a.derivative - b.derivative); }
inline Dual operator-(const Dual &a, double b) { return Dual(a.value - b, a.derivative); }
inline Dual operator-(double a, const Dual &b) { return Dual(a - b.value, -b.derivative); }
inline Dual operator*(const Dual &a, const Dual &b) { return Dual(a.value * b.value, a.derivative * b.value + a.value * b.derivative); }
inline Dual operator*(const Dual &a, double b) { return Dual(a.value * b, a.derivative * b); }
inline Dual operator*(double a, const Dual &b) { return Dual(a * b.value, a * b.derivative); }
inline Dual operator/(const Dual &a, const Dual &b) { return Dual(a.value / b.value, (a.derivative * b.value - a.value * b.derivative) / (b.value * b.value)); }
inline Dual operator/(const Dual &a, double b) { return Dual(a.value / b, a.derivative / b); }
inline Dual operator/(double a, const Dual &b) { return Dual(a / b.value, -a * b.derivative / (b.value * b.value)); }

// functions: f(a) has derivative f'(a.value) a.derivative
inline Dual dual_function(const Dual &a, double value, double slope) { return Dual(value, slope * a.derivative); }

// --- second order: hyper-dual numbers --------------------------------------------

// a value, its derivatives in two directions (d1 along e_i, d2 along e_j) and
// the mixed second derivative d12 (Fike & Alonso's hyper-dual numbers: the
// dual numbers of dual numbers, with the two first-order parts kept apart).
// Seeding d1 = 1 at element i and d2 = 1 at element j, one evaluation of f
// gives d^2 f / dx_i dx_j in d12, exactly (no truncation error).
struct Dual2
{
  double value;
  double d1;
  double d2;
  double d12;
  Dual2(double value_in = 0.0, double d1_in = 0.0, double d2_in = 0.0, double d12_in = 0.0)
    : value(value_in), d1(d1_in), d2(d2_in), d12(d12_in) {}
  Dual2 &operator+=(const Dual2 &b) { value += b.value; d1 += b.d1; d2 += b.d2; d12 += b.d12; return *this; }
  Dual2 &operator-=(const Dual2 &b) { value -= b.value; d1 -= b.d1; d2 -= b.d2; d12 -= b.d12; return *this; }
  Dual2 &operator*=(const Dual2 &b);
  Dual2 &operator/=(const Dual2 &b);
  // the value, in an explicit cast only, as Dual's
  explicit operator double() const { return this->value; }
  explicit operator int() const { return (int)this->value; }
};

// f(a) for a function with derivatives f' (slope) and f'' (curvature) at a.value
inline Dual2 dual2_function(const Dual2 &a, double value, double slope, double curvature)
{
  return Dual2(value, slope * a.d1, slope * a.d2, slope * a.d12 + curvature * a.d1 * a.d2);
}

inline Dual2 operator+(const Dual2 &a) { return a; }
inline Dual2 operator-(const Dual2 &a) { return Dual2(-a.value, -a.d1, -a.d2, -a.d12); }
inline Dual2 operator+(const Dual2 &a, const Dual2 &b) { return Dual2(a.value + b.value, a.d1 + b.d1, a.d2 + b.d2, a.d12 + b.d12); }
inline Dual2 operator+(const Dual2 &a, double b) { return Dual2(a.value + b, a.d1, a.d2, a.d12); }
inline Dual2 operator+(double a, const Dual2 &b) { return Dual2(a + b.value, b.d1, b.d2, b.d12); }
inline Dual2 operator-(const Dual2 &a, const Dual2 &b) { return Dual2(a.value - b.value, a.d1 - b.d1, a.d2 - b.d2, a.d12 - b.d12); }
inline Dual2 operator-(const Dual2 &a, double b) { return Dual2(a.value - b, a.d1, a.d2, a.d12); }
inline Dual2 operator-(double a, const Dual2 &b) { return Dual2(a - b.value, -b.d1, -b.d2, -b.d12); }
inline Dual2 operator*(const Dual2 &a, const Dual2 &b)
{
  return Dual2(a.value * b.value, a.d1 * b.value + a.value * b.d1, a.d2 * b.value + a.value * b.d2,
               a.d12 * b.value + a.d1 * b.d2 + a.d2 * b.d1 + a.value * b.d12);
}
inline Dual2 operator*(const Dual2 &a, double b) { return Dual2(a.value * b, a.d1 * b, a.d2 * b, a.d12 * b); }
inline Dual2 operator*(double a, const Dual2 &b) { return Dual2(a * b.value, a * b.d1, a * b.d2, a * b.d12); }
// 1/b: slope -1/b^2, curvature 2/b^3
inline Dual2 reciprocal(const Dual2 &b)
{
  double r = 1.0 / b.value;
  return dual2_function(b, r, -r * r, 2.0 * r * r * r);
}
inline Dual2 operator/(const Dual2 &a, const Dual2 &b) { return a * reciprocal(b); }
inline Dual2 operator/(const Dual2 &a, double b) { return Dual2(a.value / b, a.d1 / b, a.d2 / b, a.d12 / b); }
inline Dual2 operator/(double a, const Dual2 &b) { return a * reciprocal(b); }
inline Dual2 &Dual2::operator*=(const Dual2 &b) { *this = *this * b; return *this; }
inline Dual2 &Dual2::operator/=(const Dual2 &b) { *this = *this / b; return *this; }

// --- reverse mode: numbers recorded on a tape -------------------------------------

// (forward-over-reverse) the reverse-mode number is a template on the number
// S it carries: double for gradients (Var), and Dual for second derivatives
// (VarDual), whose values and partials carry their derivative in one
// direction, so that the sweep back along the tape gives the gradient's
// derivative in that direction, a column of the Hessian

// helper: S in a parameter that does not take part in deducing S
template <class S> struct ad_identity { typedef S type; };

// one operation: the result's parents (-1: none) and its partial derivative
// with respect to each
template <class S> struct TapeNodeT
{
  int a;
  int b;
  S da;
  S db;
};
typedef TapeNodeT<double> TapeNode;

// the tape of the current thread, one for each S (its capacity is kept
// between gradients)
template <class S> inline std::vector<TapeNodeT<S>> &reverse_tape_of()
{
  thread_local std::vector<TapeNodeT<S>> tape;
  return tape;
}
inline std::vector<TapeNode> &reverse_tape() { return reverse_tape_of<double>(); }

// a value, its place on the tape (-1 for a constant, which is not recorded)
// and the tape (carried, so that an operation does not look up the thread's
// tape, a call on some platforms, for every operation)
template <class S> struct VarT
{
  S value;
  int index;
  std::vector<TapeNodeT<S>> *tape;
  VarT(double value_in = 0.0) : value(value_in), index(-1), tape(nullptr) {}
  template <class U = S, typename std::enable_if<!std::is_same<U, double>::value, int>::type = 0>
  VarT(const S &value_in) : value(value_in), index(-1), tape(nullptr) {}
  VarT(const S &value_in, int index_in, std::vector<TapeNodeT<S>> *tape_in) : value(value_in), index(index_in), tape(tape_in) {}
  VarT &operator+=(const VarT &b);
  VarT &operator-=(const VarT &b);
  VarT &operator*=(const VarT &b);
  VarT &operator/=(const VarT &b);
};
typedef VarT<double> Var;
typedef VarT<Dual> VarDual;

template <class S>
inline VarT<S> var_unary(typename ad_identity<S>::type value, const VarT<S> &a, typename ad_identity<S>::type da)
{
  if (a.index < 0)
    return VarT<S>(value);
  a.tape->push_back(TapeNodeT<S>{a.index, -1, da, S(0.0)});
  return VarT<S>(value, (int)a.tape->size() - 1, a.tape);
}

template <class S>
inline VarT<S> var_binary(typename ad_identity<S>::type value, const VarT<S> &a, typename ad_identity<S>::type da,
                          const VarT<S> &b, typename ad_identity<S>::type db)
{
  if (a.index < 0)
    return var_unary(value, b, db);
  if (b.index < 0)
    return var_unary(value, a, da);
  a.tape->push_back(TapeNodeT<S>{a.index, b.index, da, db});
  return VarT<S>(value, (int)a.tape->size() - 1, a.tape);
}

template <class S> inline VarT<S> operator+(const VarT<S> &a) { return a; }
template <class S> inline VarT<S> operator-(const VarT<S> &a) { return var_unary(-a.value, a, -1.0); }
template <class S> inline VarT<S> operator+(const VarT<S> &a, const VarT<S> &b) { return var_binary(a.value + b.value, a, 1.0, b, 1.0); }
template <class S> inline VarT<S> operator+(const VarT<S> &a, double b) { return var_unary(a.value + b, a, 1.0); }
template <class S> inline VarT<S> operator+(double a, const VarT<S> &b) { return var_unary(a + b.value, b, 1.0); }
template <class S> inline VarT<S> operator-(const VarT<S> &a, const VarT<S> &b) { return var_binary(a.value - b.value, a, 1.0, b, -1.0); }
template <class S> inline VarT<S> operator-(const VarT<S> &a, double b) { return var_unary(a.value - b, a, 1.0); }
template <class S> inline VarT<S> operator-(double a, const VarT<S> &b) { return var_unary(a - b.value, b, -1.0); }
template <class S> inline VarT<S> operator*(const VarT<S> &a, const VarT<S> &b) { return var_binary(a.value * b.value, a, b.value, b, a.value); }
template <class S> inline VarT<S> operator*(const VarT<S> &a, double b) { return var_unary(a.value * b, a, b); }
template <class S> inline VarT<S> operator*(double a, const VarT<S> &b) { return var_unary(a * b.value, b, a); }
template <class S> inline VarT<S> operator/(const VarT<S> &a, const VarT<S> &b) { return var_binary(a.value / b.value, a, 1.0 / b.value, b, -a.value / (b.value * b.value)); }
template <class S> inline VarT<S> operator/(const VarT<S> &a, double b) { return var_unary(a.value / b, a, 1.0 / b); }
template <class S> inline VarT<S> operator/(double a, const VarT<S> &b) { return var_unary(a / b.value, b, -a / (b.value * b.value)); }
template <class S> inline VarT<S> &VarT<S>::operator+=(const VarT<S> &b) { *this = *this + b; return *this; }
template <class S> inline VarT<S> &VarT<S>::operator-=(const VarT<S> &b) { *this = *this - b; return *this; }
template <class S> inline VarT<S> &VarT<S>::operator*=(const VarT<S> &b) { *this = *this * b; return *this; }
template <class S> inline VarT<S> &VarT<S>::operator/=(const VarT<S> &b) { *this = *this / b; return *this; }

template <class S> inline VarT<S> dual_function(const VarT<S> &a, typename ad_identity<S>::type value, typename ad_identity<S>::type slope)
{
  return var_unary(value, a, slope);
}

// --- what the two types share ------------------------------------------------------

inline double value_of(double a) { return a; }
inline double value_of(const Dual &a) { return a.value; }
inline double value_of(const Dual2 &a) { return a.value; }
template <class S> inline double value_of(const VarT<S> &a) { return value_of(a.value); }

// comparisons compare values (a branch on a value is constant near it)
#define ILIKE_AD_COMPARISON(N, op) \
  inline bool operator op(const N &a, const N &b) { return a.value op b.value; } \
  inline bool operator op(const N &a, double b) { return a.value op b; } \
  inline bool operator op(double a, const N &b) { return a op b.value; }
#define ILIKE_AD_COMPARISONS(N) \
  ILIKE_AD_COMPARISON(N, <) ILIKE_AD_COMPARISON(N, >) ILIKE_AD_COMPARISON(N, <=) \
  ILIKE_AD_COMPARISON(N, >=) ILIKE_AD_COMPARISON(N, ==) ILIKE_AD_COMPARISON(N, !=)
ILIKE_AD_COMPARISONS(Dual)
ILIKE_AD_COMPARISONS(Var)
ILIKE_AD_COMPARISONS(VarDual)
ILIKE_AD_COMPARISONS(Dual2)
#undef ILIKE_AD_COMPARISONS
#undef ILIKE_AD_COMPARISON

// functions: f(a) = f(a.value), with slope f'(a.value)
#define ILIKE_AD_FUNCTIONS(N) \
  inline N exp(const N &a) { double e = std::exp(a.value); return dual_function(a, e, e); } \
  inline N log(const N &a) { return dual_function(a, std::log(a.value), 1.0 / a.value); } \
  inline N sqrt(const N &a) { double s = std::sqrt(a.value); return dual_function(a, s, 0.5 / s); } \
  inline N log1p(const N &a) { return dual_function(a, std::log1p(a.value), 1.0 / (1.0 + a.value)); } \
  inline N expm1(const N &a) { return dual_function(a, std::expm1(a.value), std::exp(a.value)); } \
  inline N sin(const N &a) { return dual_function(a, std::sin(a.value), std::cos(a.value)); } \
  inline N cos(const N &a) { return dual_function(a, std::cos(a.value), -std::sin(a.value)); } \
  inline N tan(const N &a) { double t = std::tan(a.value); return dual_function(a, t, 1.0 + t * t); } \
  inline N sinh(const N &a) { return dual_function(a, std::sinh(a.value), std::cosh(a.value)); } \
  inline N cosh(const N &a) { return dual_function(a, std::cosh(a.value), std::sinh(a.value)); } \
  inline N tanh(const N &a) { double t = std::tanh(a.value); return dual_function(a, t, 1.0 - t * t); } \
  inline N atan(const N &a) { return dual_function(a, std::atan(a.value), 1.0 / (1.0 + a.value * a.value)); } \
  inline N abs(const N &a) { return (a.value < 0.0) ? -a : a; } /* (one-sided at 0) */ \
  inline N fabs(const N &a) { return abs(a); } \
  inline N lgamma(const N &a) { return dual_function(a, std::lgamma(a.value), boost::math::digamma(a.value)); } \
  inline N pow(const N &a, double b) \
  { \
    if (b == 0.0) \
      return N(1.0); \
    return dual_function(a, std::pow(a.value, b), b * std::pow(a.value, b - 1.0)); \
  } \
  inline N pow(double a, const N &b) { double p = std::pow(a, b.value); return dual_function(b, p, p * std::log(a)); }
ILIKE_AD_FUNCTIONS(Dual)
#undef ILIKE_AD_FUNCTIONS

// digamma, for the generated second derivatives of model statements
// (the gradient code calls it; on Dual its derivative is trigamma)
inline double digamma(double a) { return boost::math::digamma(a); }
inline Dual digamma(const Dual &a) { return dual_function(a, boost::math::digamma(a.value), boost::math::trigamma(a.value)); }
// and on Dual2, for the generated third derivatives through an integrated
// Laplace approximation: its second derivative is polygamma(2, a)
inline Dual2 digamma(const Dual2 &a)
{
  return dual2_function(a, boost::math::digamma(a.value), boost::math::trigamma(a.value), boost::math::polygamma(2, a.value));
}

// the same functions for Dual2, each with its second derivative
inline Dual2 exp(const Dual2 &a) { double e = std::exp(a.value); return dual2_function(a, e, e, e); }
inline Dual2 log(const Dual2 &a) { double r = 1.0 / a.value; return dual2_function(a, std::log(a.value), r, -r * r); }
inline Dual2 sqrt(const Dual2 &a) { double s = std::sqrt(a.value); return dual2_function(a, s, 0.5 / s, -0.25 / (s * a.value)); }
inline Dual2 log1p(const Dual2 &a) { double r = 1.0 / (1.0 + a.value); return dual2_function(a, std::log1p(a.value), r, -r * r); }
inline Dual2 expm1(const Dual2 &a) { double e = std::exp(a.value); return dual2_function(a, std::expm1(a.value), e, e); }
inline Dual2 sin(const Dual2 &a) { double s = std::sin(a.value); return dual2_function(a, s, std::cos(a.value), -s); }
inline Dual2 cos(const Dual2 &a) { double c = std::cos(a.value); return dual2_function(a, c, -std::sin(a.value), -c); }
inline Dual2 tan(const Dual2 &a) { double t = std::tan(a.value); double s = 1.0 + t * t; return dual2_function(a, t, s, 2.0 * t * s); }
inline Dual2 sinh(const Dual2 &a) { double s = std::sinh(a.value); return dual2_function(a, s, std::cosh(a.value), s); }
inline Dual2 cosh(const Dual2 &a) { double c = std::cosh(a.value); return dual2_function(a, c, std::sinh(a.value), c); }
inline Dual2 tanh(const Dual2 &a) { double t = std::tanh(a.value); double s = 1.0 - t * t; return dual2_function(a, t, s, -2.0 * t * s); }
inline Dual2 atan(const Dual2 &a) { double r = 1.0 / (1.0 + a.value * a.value); return dual2_function(a, std::atan(a.value), r, -2.0 * a.value * r * r); }
inline Dual2 abs(const Dual2 &a) { return (a.value < 0.0) ? -a : a; } // (one-sided at 0)
inline Dual2 fabs(const Dual2 &a) { return abs(a); }
inline Dual2 lgamma(const Dual2 &a) { return dual2_function(a, std::lgamma(a.value), boost::math::digamma(a.value), boost::math::trigamma(a.value)); }
inline Dual2 pow(const Dual2 &a, double b)
{
  if (b == 0.0)
    return Dual2(1.0);
  return dual2_function(a, std::pow(a.value, b), b * std::pow(a.value, b - 1.0), b * (b - 1.0) * std::pow(a.value, b - 2.0));
}
inline Dual2 pow(double a, const Dual2 &b)
{
  double p = std::pow(a, b.value), l = std::log(a);
  return dual2_function(b, p, p * l, p * l * l);
}
// both varying: a^b = exp(b log a); the exponent's part skipped where it does
// not vary (so a negative base with a constant exponent is fine)
inline Dual2 pow(const Dual2 &a, const Dual2 &b)
{
  if ((b.d1 == 0.0) && (b.d2 == 0.0) && (b.d12 == 0.0))
    return pow(a, b.value);
  return exp(b * log(a));
}

// pow with both arguments varying (the log term skipped where the exponent
// does not vary, so a negative base with a constant exponent is fine)
inline Dual pow(const Dual &a, const Dual &b)
{
  double p = std::pow(a.value, b.value);
  double from_a = (a.derivative == 0.0) ? 0.0 : b.value * std::pow(a.value, b.value - 1.0) * a.derivative;
  double from_b = (b.derivative == 0.0) ? 0.0 : p * std::log(a.value) * b.derivative;
  return Dual(p, from_a + from_b);
}

// trigamma, the slope of digamma on reverse-mode numbers
inline double trigamma(double a) { return boost::math::trigamma(a); }
inline Dual trigamma(const Dual &a) { return dual_function(a, boost::math::trigamma(a.value), boost::math::polygamma(2, a.value)); }

// the functions on reverse-mode numbers: f(a) = f(a.value), with slope
// f'(a.value), both computed on S (double, or Dual for second derivatives)
template <class S> inline VarT<S> exp(const VarT<S> &a) { using std::exp; S e = exp(a.value); return var_unary(e, a, e); }
template <class S> inline VarT<S> log(const VarT<S> &a) { using std::log; return var_unary(log(a.value), a, 1.0 / a.value); }
template <class S> inline VarT<S> sqrt(const VarT<S> &a) { using std::sqrt; S r = sqrt(a.value); return var_unary(r, a, 0.5 / r); }
template <class S> inline VarT<S> log1p(const VarT<S> &a) { using std::log1p; return var_unary(log1p(a.value), a, 1.0 / (1.0 + a.value)); }
template <class S> inline VarT<S> expm1(const VarT<S> &a) { using std::expm1; using std::exp; return var_unary(expm1(a.value), a, exp(a.value)); }
template <class S> inline VarT<S> sin(const VarT<S> &a) { using std::sin; using std::cos; return var_unary(sin(a.value), a, cos(a.value)); }
template <class S> inline VarT<S> cos(const VarT<S> &a) { using std::sin; using std::cos; return var_unary(cos(a.value), a, -sin(a.value)); }
template <class S> inline VarT<S> tan(const VarT<S> &a) { using std::tan; S t = tan(a.value); return var_unary(t, a, 1.0 + t * t); }
template <class S> inline VarT<S> sinh(const VarT<S> &a) { using std::sinh; using std::cosh; return var_unary(sinh(a.value), a, cosh(a.value)); }
template <class S> inline VarT<S> cosh(const VarT<S> &a) { using std::sinh; using std::cosh; return var_unary(cosh(a.value), a, sinh(a.value)); }
template <class S> inline VarT<S> tanh(const VarT<S> &a) { using std::tanh; S t = tanh(a.value); return var_unary(t, a, 1.0 - t * t); }
template <class S> inline VarT<S> atan(const VarT<S> &a) { using std::atan; return var_unary(atan(a.value), a, 1.0 / (1.0 + a.value * a.value)); }
template <class S> inline VarT<S> abs(const VarT<S> &a) { return (a.value < 0.0) ? -a : a; } // (one-sided at 0)
template <class S> inline VarT<S> fabs(const VarT<S> &a) { return abs(a); }
template <class S> inline VarT<S> lgamma(const VarT<S> &a) { using std::lgamma; return var_unary(lgamma(a.value), a, digamma(a.value)); }
template <class S> inline VarT<S> digamma(const VarT<S> &a) { return var_unary(digamma(a.value), a, trigamma(a.value)); }
template <class S> inline VarT<S> pow(const VarT<S> &a, double b)
{
  using std::pow;
  if (b == 0.0)
    return VarT<S>(1.0);
  return var_unary(pow(a.value, b), a, b * pow(a.value, b - 1.0));
}
template <class S> inline VarT<S> pow(double a, const VarT<S> &b) { using std::pow; S p = pow(a, b.value); return var_unary(p, b, p * std::log(a)); }

// whether a number carries a derivative (an exponent that does not is a
// constant: the log term is skipped, so a negative base is fine)
inline bool carries_derivative(double) { return false; }
inline bool carries_derivative(const Dual &a) { return a.derivative != 0.0; }

template <class S> inline VarT<S> pow(const VarT<S> &a, const VarT<S> &b)
{
  using std::pow;
  using std::log;
  if ((b.index < 0) && !carries_derivative(b.value))
    return pow(a, value_of(b.value));
  if ((a.index < 0) && !carries_derivative(a.value))
    return pow(value_of(a.value), b);
  S p = pow(a.value, b.value);
  return var_binary(p, a, b.value * pow(a.value, b.value - 1.0), b, p * log(a.value));
}

// --- log densities (as the double versions in distributions.h) ---------------------

// the number type of a call whose arguments are doubles or one autodiff type
// (no type, so the double versions are chosen, when no argument is one)
template <class T> struct is_autodiff : std::false_type {};
template <> struct is_autodiff<Dual> : std::true_type {};
template <class S> struct is_autodiff<VarT<S>> : std::true_type {};
template <> struct is_autodiff<Dual2> : std::true_type {};
struct autodiff_none {}; // (an argument that is neither a number nor the autodiff type)
template <class N, class T, class = void> struct autodiff_join { typedef autodiff_none type; };
template <class T> struct autodiff_join<void, T, typename std::enable_if<std::is_arithmetic<T>::value>::type> { typedef void type; };
template <class T> struct autodiff_join<void, T, typename std::enable_if<is_autodiff<T>::value>::type> { typedef T type; };
template <class N, class T> struct autodiff_join<N, T, typename std::enable_if<is_autodiff<N>::value && std::is_arithmetic<T>::value>::type> { typedef N type; };
template <class N> struct autodiff_join<N, N, typename std::enable_if<is_autodiff<N>::value>::type> { typedef N type; };
template <class N, class... T> struct autodiff_fold { typedef N type; };
template <class N, class T, class... R> struct autodiff_fold<N, T, R...>
  : autodiff_fold<typename autodiff_join<N, typename std::decay<T>::type>::type, R...> {};
// (type only when the arguments make an autodiff type: otherwise the
// template is set aside, without an error, and the double version is used)
template <class F, class = void> struct autodiff_found {};
template <class F> struct autodiff_found<F, typename std::enable_if<is_autodiff<F>::value>::type> { typedef F type; };
template <class... T> struct autodiff_number : autodiff_found<typename autodiff_fold<void, T...>::type> {};
template <class... T> using autodiff_t = typename autodiff_number<T...>::type;

template <class A, class N = autodiff_t<A>>
N dnorm(const A &x_in)
{
  N x(x_in);
  return -0.5 * std::log(2.0 * M_PI) - 0.5 * x * x;
}
template <class A, class B, class C, class N = autodiff_t<A, B, C>>
N dnorm(const A &x_in, const B &mean_in, const C &sd_in)
{
  N x(x_in), mean(mean_in), sd(sd_in);
  if (sd.value < 0.0)
    return N(NAN);
  if (sd.value == 0.0)
    return N((x.value == mean.value) ? arma::datum::inf : -arma::datum::inf);
  N z = (x - mean) / sd;
  return -log(sd) - 0.5 * std::log(2.0 * M_PI) - 0.5 * z * z;
}
template <class A, class B, class C, class N = autodiff_t<A, B, C>>
N dlnorm(const A &x_in, const B &meanlog_in, const C &sdlog_in)
{
  N x(x_in), meanlog(meanlog_in), sdlog(sdlog_in);
  if (sdlog.value < 0.0)
    return N(NAN);
  if (sdlog.value == 0.0)
    return N((x.value == meanlog.value) ? arma::datum::inf : -arma::datum::inf);
  N z = (log(x) - meanlog) / sdlog;
  return -log(x) - log(sdlog) - 0.5 * std::log(2.0 * M_PI) - 0.5 * z * z;
}
template <class A, class B, class N = autodiff_t<A, B>>
N dexp(const A &x_in, const B &rate_in)
{
  N x(x_in), rate(rate_in);
  if (rate.value <= 0.0)
    return N(NAN);
  if (x.value < 0.0)
    return N(-arma::datum::inf);
  return log(rate) - rate * x;
}
template <class A, class B, class C, class N = autodiff_t<A, B, C>>
N dgamma(const A &x_in, const B &shape_in, const C &rate_in)
{
  N x(x_in), shape(shape_in), rate(rate_in);
  if ((shape.value <= 0.0) || (rate.value <= 0.0))
    return N(NAN);
  if (x.value < 0.0)
    return N(-arma::datum::inf);
  return -lgamma(shape) + shape * log(rate) + (shape - 1.0) * log(x) - rate * x;
}
template <class A, class B, class N = autodiff_t<A, B>>
N dpois(const A &x_in, const B &rate_in)
{
  double x = value_of(x_in); // (a count: not differentiated)
  N rate(rate_in);
  if (rate.value <= 0.0)
    return N(NAN);
  if (x < 0.0)
    return N(-arma::datum::inf);
  return x * log(rate) - rate - std::lgamma(x + 1.0);
}
template <class A, class N = autodiff_t<A>>
N dunif(const A &x_in)
{
  double x = value_of(x_in);
  return N(((x < 0.0) || (x > 1.0)) ? -arma::datum::inf : 0.0);
}
template <class A, class B, class C, class N = autodiff_t<A, B, C>>
N dunif(const A &x_in, const B &lower_in, const C &upper_in)
{
  N lower(lower_in), upper(upper_in);
  double x = value_of(x_in);
  if ((x < lower.value) || (x > upper.value))
    return N(-arma::datum::inf);
  return -log(upper - lower);
}

// --- parameters seen by a templated log density -----------------------------------

template <class T> class ParametersT;

// with double: a view on the Parameters, giving their matrices as they are
template <> class ParametersT<double>
{
public:
  explicit ParametersT(const Parameters &parameters_in) : parameters(parameters_in) {}
  const arma::mat &operator[](const std::string &variable) const { return this->parameters[variable]; }
private:
  const Parameters &parameters;
};

// the elements of a variable as Duals: the seeded element has derivative 1,
// the others 0 (the elements of the other variables too)
class DualMatrix
{
public:
  DualMatrix(const arma::mat &values_in, arma::uword seeded_in)
    : n_rows(values_in.n_rows), n_cols(values_in.n_cols), n_elem(values_in.n_elem), values(&values_in), seeded(seeded_in) {}
  Dual operator[](arma::uword i) const { return Dual((*this->values)(i), (i == this->seeded) ? 1.0 : 0.0); }
  Dual operator()(arma::uword i) const { return (*this)[i]; }
  Dual operator()(arma::uword row, arma::uword column) const { return (*this)[row + column * this->n_rows]; }
  const arma::uword n_rows;
  const arma::uword n_cols;
  const arma::uword n_elem;
private:
  const arma::mat *values;
  arma::uword seeded;
};

// with Dual: the derivative with respect to one element of one variable
template <> class ParametersT<Dual>
{
public:
  ParametersT(const Parameters &parameters_in, const std::string &variable_in, arma::uword element_in)
    : parameters(parameters_in), variable(variable_in), element(element_in) {}
  DualMatrix operator[](const std::string &name) const
  {
    return DualMatrix(this->parameters[name], (name == this->variable) ? this->element : std::numeric_limits<arma::uword>::max());
  }
private:
  const Parameters &parameters;
  const std::string &variable;
  arma::uword element;
};

// the elements of a variable as Dual2s: element i of variable1 has
// d1 = 1, element j of variable2 has d2 = 1 (one element may have both)
class Dual2Matrix
{
public:
  Dual2Matrix(const arma::mat &values_in, arma::uword seed1_in, arma::uword seed2_in)
    : n_rows(values_in.n_rows), n_cols(values_in.n_cols), n_elem(values_in.n_elem), values(&values_in), seed1(seed1_in), seed2(seed2_in) {}
  Dual2 operator[](arma::uword i) const
  {
    return Dual2((*this->values)(i), (i == this->seed1) ? 1.0 : 0.0, (i == this->seed2) ? 1.0 : 0.0, 0.0);
  }
  Dual2 operator()(arma::uword i) const { return (*this)[i]; }
  Dual2 operator()(arma::uword row, arma::uword column) const { return (*this)[row + column * this->n_rows]; }
  const arma::uword n_rows;
  const arma::uword n_cols;
  const arma::uword n_elem;
private:
  const arma::mat *values;
  arma::uword seed1;
  arma::uword seed2;
};

// with Dual2: the second derivative with respect to element i of variable1
// and element j of variable2
template <> class ParametersT<Dual2>
{
public:
  ParametersT(const Parameters &parameters_in, const std::string &variable1_in, arma::uword i_in,
              const std::string &variable2_in, arma::uword j_in)
    : parameters(parameters_in), variable1(variable1_in), variable2(variable2_in), i(i_in), j(j_in) {}
  Dual2Matrix operator[](const std::string &name) const
  {
    const arma::uword none = std::numeric_limits<arma::uword>::max();
    return Dual2Matrix(this->parameters[name], (name == this->variable1) ? this->i : none,
                       (name == this->variable2) ? this->j : none);
  }
private:
  const Parameters &parameters;
  const std::string &variable1;
  const std::string &variable2;
  arma::uword i;
  arma::uword j;
};

// the elements of a variable as Vars: those of the variable differentiated
// are the tape's leaves 0, 1, ...; the others are constants
class VarMatrix
{
public:
  VarMatrix(const arma::mat &values_in, std::vector<TapeNode> *tape_in)
    : n_rows(values_in.n_rows), n_cols(values_in.n_cols), n_elem(values_in.n_elem), values(&values_in), tape(tape_in) {}
  Var operator[](arma::uword i) const { return (this->tape != nullptr) ? Var((*this->values)(i), (int)i, this->tape) : Var((*this->values)(i)); }
  Var operator()(arma::uword i) const { return (*this)[i]; }
  Var operator()(arma::uword row, arma::uword column) const { return (*this)[row + column * this->n_rows]; }
  const arma::uword n_rows;
  const arma::uword n_cols;
  const arma::uword n_elem;
private:
  const arma::mat *values;
  std::vector<TapeNode> *tape; // (nullptr: not the variable differentiated)
};

// with Var: the derivatives with respect to every element of one variable
template <> class ParametersT<Var>
{
public:
  ParametersT(const Parameters &parameters_in, const std::string &variable_in, std::vector<TapeNode> *tape_in)
    : parameters(parameters_in), variable(variable_in), tape(tape_in) {}
  VarMatrix operator[](const std::string &name) const
  {
    return VarMatrix(this->parameters[name], (name == this->variable) ? this->tape : nullptr);
  }
private:
  const Parameters &parameters;
  const std::string &variable;
  std::vector<TapeNode> *tape;
};

// the elements of a variable as VarDuals (second derivatives by
// forward-over-reverse): those of variable1 are the tape's leaves 0, 1, ...;
// element j of variable2 carries derivative 1 (the others 0); a variable may
// be both
class VarDualMatrix
{
public:
  VarDualMatrix(const arma::mat &values_in, std::vector<TapeNodeT<Dual>> *tape_in, arma::uword seeded_in)
    : n_rows(values_in.n_rows), n_cols(values_in.n_cols), n_elem(values_in.n_elem), values(&values_in), tape(tape_in), seeded(seeded_in) {}
  VarDual operator[](arma::uword i) const
  {
    Dual v((*this->values)(i), (i == this->seeded) ? 1.0 : 0.0);
    return (this->tape != nullptr) ? VarDual(v, (int)i, this->tape) : VarDual(v);
  }
  VarDual operator()(arma::uword i) const { return (*this)[i]; }
  VarDual operator()(arma::uword row, arma::uword column) const { return (*this)[row + column * this->n_rows]; }
  const arma::uword n_rows;
  const arma::uword n_cols;
  const arma::uword n_elem;
private:
  const arma::mat *values;
  std::vector<TapeNodeT<Dual>> *tape; // (nullptr: not variable1)
  arma::uword seeded;                 // (none: not variable2)
};

// with VarDual: the derivatives with respect to every element of variable1,
// carrying their derivative with respect to element j of variable2
template <> class ParametersT<VarDual>
{
public:
  ParametersT(const Parameters &parameters_in, const std::string &variable1_in, std::vector<TapeNodeT<Dual>> *tape_in,
              const std::string &variable2_in, arma::uword j_in)
    : parameters(parameters_in), variable1(variable1_in), variable2(variable2_in), tape(tape_in), j(j_in) {}
  VarDualMatrix operator[](const std::string &name) const
  {
    return VarDualMatrix(this->parameters[name], (name == this->variable1) ? this->tape : nullptr,
                         (name == this->variable2) ? this->j : std::numeric_limits<arma::uword>::max());
  }
  // the same seeds on other parameters (a transition's proposed parameters),
  // under the names they have there
  ParametersT<VarDual> on(const Parameters &other, const std::string &other1, const std::string &other2) const
  {
    return ParametersT<VarDual>(other, other1, this->tape, other2, this->j);
  }
private:
  const Parameters &parameters;
  const std::string &variable1;
  const std::string &variable2;
  std::vector<TapeNodeT<Dual>> *tape;
  arma::uword j;
};

// --- maps written as templates --------------------------------------------------------

// what a map written as a template returns (rj(…, gradient = autodiff)): each
// variable's elements, in column-major order
//   template <class T> ValuesT<T> map(const ParametersT<T> &parameters, const Data &data)
template <class T> using ValuesT = std::map<std::string, std::vector<T>>;

// the double instance's values as Parameters: a variable that `like` also has,
// with as many elements, takes its shape; otherwise a column
inline Parameters values_to_parameters(const ValuesT<double> &values, const Parameters &like)
{
  Parameters output;
  for (const auto &v : values)
  {
    const arma::mat* shape = like.find_vector(v.first);
    arma::mat m = ((shape != nullptr) && (shape->n_elem == v.second.size())) ? arma::mat(shape->n_rows, shape->n_cols)
                                                                              : arma::mat(v.second.size(), 1);
    for (arma::uword i = 0; i < m.n_elem; ++i)
      m(i) = v.second[i];
    output[v.first] = m;
  }
  return output;
}

// --- matrices written as templates -----------------------------------------------------

// what a matrix function written as a template returns: the matrix and
// covariance of linear_gaussian(…) and the covariance of nonlinear_gaussian(…)
// (transitions and data models), e.g. a transition matrix reading a
//   template <class T> MatrixT<T> A(const ParametersT<T> &parameters)
//   { MatrixT<T> m(1, 1); m(0, 0) = parameters["a"][0]; return m; }
// its elements numbered column by column, as arma::mat's; made with zeros
template <class T> class MatrixT
{
public:
  MatrixT(arma::uword n_rows_in, arma::uword n_cols_in)
    : n_rows(n_rows_in), n_cols(n_cols_in), n_elem(n_rows_in * n_cols_in), values(n_rows_in * n_cols_in, T(0.0)) {}
  T &operator[](arma::uword i) { return this->values[i]; }
  const T &operator[](arma::uword i) const { return this->values[i]; }
  T &operator()(arma::uword i) { return this->values[i]; }
  const T &operator()(arma::uword i) const { return this->values[i]; }
  T &operator()(arma::uword row, arma::uword column) { return this->values[row + column * this->n_rows]; }
  const T &operator()(arma::uword row, arma::uword column) const { return this->values[row + column * this->n_rows]; }
  arma::uword n_rows;
  arma::uword n_cols;
  arma::uword n_elem;
  std::vector<T> values;
};

// the double instance's matrix as an arma::mat
inline arma::mat matrix_to_arma(const MatrixT<double> &m)
{
  arma::mat output(m.n_rows, m.n_cols);
  for (arma::uword i = 0; i < m.n_elem; ++i)
    output(i) = m.values[i];
  return output;
}

// --- gradients ---------------------------------------------------------------------

// forward mode: one Dual evaluation of f (called as f(parameters_T)) per element
template <class F>
arma::mat forward_gradient(F f, const std::string &variable, const Parameters &parameters)
{
  const arma::mat &x = parameters[variable];
  arma::mat gradient(x.n_rows, x.n_cols);
  for (arma::uword k = 0; k < x.n_elem; ++k)
    gradient(k) = f(ParametersT<Dual>(parameters, variable, k)).derivative;
  return gradient;
}

// second derivatives by hyper-dual numbers: the block
// d^2 f / d variable1 d variable2 (one row per element of variable1, one
// column per element of variable2), one Dual2 evaluation of f per entry; for
// a variable with itself, the entries on and above the diagonal only (the
// Hessian is symmetric): d(d + 1)/2 evaluations
template <class F>
arma::mat forward_second_gradient(F f, const std::string &variable1, const std::string &variable2, const Parameters &parameters)
{
  const arma::mat &x1 = parameters[variable1];
  const arma::mat &x2 = parameters[variable2];
  arma::mat block(x1.n_elem, x2.n_elem);
  const bool same = (variable1 == variable2);
  for (arma::uword i = 0; i < x1.n_elem; ++i)
    for (arma::uword j = same ? i : 0; j < x2.n_elem; ++j)
    {
      block(i, j) = f(ParametersT<Dual2>(parameters, variable1, i, variable2, j)).d12;
      if (same)
        block(j, i) = block(i, j);
    }
  return block;
}

// reverse mode: one Var evaluation of f, recording its operations, then one
// sweep back along the tape, each node passing its adjoint (the derivative
// of the result with respect to it) to its parents through its partials
template <class F>
arma::mat reverse_gradient(F f, const std::string &variable, const Parameters &parameters)
{
  const arma::mat &x = parameters[variable];
  std::vector<TapeNode> &tape = reverse_tape();
  tape.clear();
  for (arma::uword k = 0; k < x.n_elem; ++k)
    tape.push_back(TapeNode{-1, -1, 0.0, 0.0}); // (the leaves)
  Var result = f(ParametersT<Var>(parameters, variable, &tape));
  arma::mat gradient(x.n_rows, x.n_cols, arma::fill::zeros);
  if (result.index < 0)
    return gradient; // (the result does not depend on the variable)
  thread_local std::vector<double> adjoint;
  adjoint.assign(tape.size(), 0.0);
  adjoint[result.index] = 1.0;
  for (int i = result.index; i >= (int)x.n_elem; --i)
  {
    const double a = adjoint[i];
    if (a == 0.0)
      continue;
    const TapeNode &node = tape[i];
    if (node.a >= 0)
      adjoint[node.a] += node.da * a;
    if (node.b >= 0)
      adjoint[node.b] += node.db * a;
  }
  for (arma::uword k = 0; k < x.n_elem; ++k)
    gradient(k) = adjoint[k];
  return gradient;
}

// second derivatives by forward-over-reverse: the block d^2 f / d variable1
// d variable2 (one row per element of variable1, one column per element of
// variable2), one column per evaluation: f is evaluated on VarDuals, element
// j of variable2 carrying derivative 1, recording its operations, and the
// sweep back along the tape, on Duals, gives each adjoint (the derivative of
// f in an element of variable1) with its derivative in element j. So the
// Hessian of a variable of d elements takes d evaluations and sweeps, where
// hyper-dual numbers take d(d + 1)/2 evaluations; for a variable with itself
// the block is made symmetric (it is, up to rounding)
template <class F>
arma::mat reverse_second_gradient(F f, const std::string &variable1, const std::string &variable2, const Parameters &parameters)
{
  const arma::mat &x1 = parameters[variable1];
  const arma::mat &x2 = parameters[variable2];
  arma::mat block(x1.n_elem, x2.n_elem, arma::fill::zeros);
  std::vector<TapeNodeT<Dual>> &tape = reverse_tape_of<Dual>();
  thread_local std::vector<Dual> adjoint;
  for (arma::uword j = 0; j < x2.n_elem; ++j)
  {
    tape.clear();
    for (arma::uword k = 0; k < x1.n_elem; ++k)
      tape.push_back(TapeNodeT<Dual>{-1, -1, Dual(0.0), Dual(0.0)}); // (the leaves)
    VarDual result = f(ParametersT<VarDual>(parameters, variable1, &tape, variable2, j));
    if (result.index < 0)
      continue; // (the result does not depend on variable1)
    adjoint.assign(tape.size(), Dual(0.0));
    adjoint[result.index] = Dual(1.0);
    for (int i = result.index; i >= (int)x1.n_elem; --i)
    {
      const Dual a = adjoint[i];
      if ((a.value == 0.0) && (a.derivative == 0.0))
        continue;
      const TapeNodeT<Dual> &node = tape[i];
      if (node.a >= 0)
        adjoint[node.a] += node.da * a;
      if (node.b >= 0)
        adjoint[node.b] += node.db * a;
    }
    for (arma::uword k = 0; k < x1.n_elem; ++k)
      block(k, j) = adjoint[k].derivative;
  }
  if (variable1 == variable2)
    block = 0.5 * (block + block.t());
  return block;
}

}

#endif
