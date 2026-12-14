// The closed forms of `integrate u with conjugate` (C390, C391, C394, C395):
// each family's group value g(S, h), constant, count term and item
// statistics s(a), written once as templates on the number type. The
// generated code calls them with double for the value (the same operations,
// in the same order, as the code generated before, so values are unchanged)
// and with forward-mode dual numbers for the partial derivatives that the
// factor's gradient needs (dev/algorithms/conditional-smc.md, step 2a): one
// evaluation per input, chained into the parameters by the generated code.
//
// Each function takes its inputs packed in one array x (statistics first,
// then hyperparameters or arguments); the validity checks are made by the
// generated code, on doubles, before the call.

#ifndef ILIKE_CONJUGATE_H
#define ILIKE_CONJUGATE_H

#include <cmath>
#include <vector>
#include "ilike_autodiff.h"

namespace ilike {

// --- the partial derivatives -------------------------------------------------

// the partials of a scalar function f of n inputs, at x: d[k] = ∂f/∂x_k
template <class F>
inline void conjugate_partials(F f, const double* x, size_t n, double* d)
{
  std::vector<Dual> xd(x, x + n);
  for (size_t k = 0; k < n; ++k)
  {
    xd[k].derivative = 1.0;
    d[k] = f(xd.data()).derivative;
    xd[k].derivative = 0.0;
  }
}

// (step 2b) only the partials at the positions at[0..count) (the others 0):
// for a formula with many inputs of which few are asked for
template <class F>
inline void conjugate_partials_at(F f, const double* x, size_t n, const size_t* at, size_t count, double* d)
{
  std::vector<Dual> xd(x, x + n);
  for (size_t k = 0; k < n; ++k)
    d[k] = 0.0;
  for (size_t q = 0; q < count; ++q)
  {
    const size_t k = at[q];
    xd[k].derivative = 1.0;
    d[k] = f(xd.data()).derivative;
    xd[k].derivative = 0.0;
  }
}

// an item's statistics s = f(x) (m of them, from n inputs): e[k] = Σ_j
// adjoint[j] ∂s_j/∂x_k, the item's contribution to the gradient in its inputs
template <class F>
inline void conjugate_item_partials(F f, const double* x, size_t n, size_t m, const double* adjoint, double* e)
{
  std::vector<Dual> xd(x, x + n), s(m);
  for (size_t k = 0; k < n; ++k)
  {
    xd[k].derivative = 1.0;
    f(xd.data(), s.data());
    double sum = 0.0;
    for (size_t j = 0; j < m; ++j)
      sum += adjoint[j] * s[j].derivative;
    e[k] = sum;
    xd[k].derivative = 0.0;
  }
}

// --- normal mean (norm family) ------------------------------------------------

// x: the statistics Στ, Στy, Στy², Σ(log τ − log 2π), n; the prior's mean m and sd s0
template <class T>
inline T conjugate_norm_group(const T* x)
{
  using std::log;
  const T tau0 = 1.0/(x[6]*x[6]), T_ = tau0 + x[0];
  const T M = (tau0*x[5] + x[1])/T_;
  return 0.5*x[3] + 0.5*(log(tau0) - log(T_)) - 0.5*(tau0*x[5]*x[5] + x[2] - T_*M*M);
}

// x: the datum y and its sd; s: τ, τy, τy², log τ − log 2π, 1
template <class T>
inline void conjugate_norm_item(const T* x, T* s)
{
  using std::log;
  const T tau = 1.0/(x[1]*x[1]);
  s[0] = tau; s[1] = tau*x[0]; s[2] = tau*x[0]*x[0];
  s[3] = log(tau) - std::log(2.0*M_PI); s[4] = 1.0;
}

// --- normal–inverse-gamma pair (nig family) -----------------------------------

// x: the statistics Σw, Σwy, Σwy², Σ(log w − log 2π), n; a, b; the mean's m and c0
template <class T>
inline T conjugate_nig_group(const T* x)
{
  using std::log; using std::lgamma;
  const T a = x[5], b = x[6], m = x[7], c0 = x[8];
  const T k0 = 1.0/(c0*c0), T_ = k0 + x[0];
  const T M = (k0*m + x[1])/T_;
  const T Q = k0*m*m + x[2] - T_*M*M;
  const T h = 0.5*x[4];
  return 0.5*x[3] + 0.5*(log(k0) - log(T_)) + a*log(b) - lgamma(a)
         + lgamma(a + h) - (a + h)*log(b + 0.5*Q);
}

// x: the datum y and the coefficient c of its sd; s: w, wy, wy², log w − log 2π, 1 (w = 1/c²)
template <class T>
inline void conjugate_nig_item(const T* x, T* s)
{
  using std::log;
  const T w = 1.0/(x[1]*x[1]);
  s[0] = w; s[1] = w*x[0]; s[2] = w*x[0]*x[0];
  s[3] = log(w) - std::log(2.0*M_PI); s[4] = 1.0;
}

// --- beta (beta family) -----------------------------------------------------------

// x: successes, failures, Σ log C(m, y), n; a, b
template <class T>
inline T conjugate_beta_group(const T* x)
{
  using std::lgamma;
  const T a = x[4], b = x[5];
  return lgamma(a + x[0]) + lgamma(b + x[1]) - lgamma(a + b + x[0] + x[1])
         - (lgamma(a) + lgamma(b) - lgamma(a + b)) + x[2];
}

// --- gamma and inverse gamma (gamma, invgamma families) ----------------------------

// x: A, B, C, n; a, b
template <class T>
inline T conjugate_gamma_group(const T* x)
{
  using std::log; using std::lgamma;
  const T a = x[4], b = x[5];
  return a*log(b) - lgamma(a) + lgamma(a + x[0]) - (a + x[0])*log(b + x[1]) + x[2];
}

// the items' statistics A, B, C, 1 (each datum's density exp(C) w^A e^{−Bw})
// x: y, the coefficient c
template <class T>
inline void conjugate_pois_item(const T* x, T* s)
{
  using std::log; using std::lgamma;
  s[0] = x[0]; s[1] = x[1]; s[2] = x[0]*log(x[1]) - lgamma(x[0] + 1.0); s[3] = 1.0;
}
// x: y, c
template <class T>
inline void conjugate_exp_item(const T* x, T* s)
{
  using std::log;
  s[0] = 1.0; s[1] = x[1]*x[0]; s[2] = log(x[1]); s[3] = 1.0;
}
// x: y, c, the shape
template <class T>
inline void conjugate_gamma_item(const T* x, T* s)
{
  using std::log; using std::lgamma;
  s[0] = x[2]; s[1] = x[1]*x[0];
  s[2] = x[2]*log(x[1]) + (x[2] - 1.0)*log(x[0]) - lgamma(x[2]); s[3] = 1.0;
}
// x: y (or log y), c, the location
template <class T>
inline void conjugate_norm_scale_item(const T* x, T* s)
{
  using std::log;
  const T d = x[0] - (x[2]);
  s[0] = 0.5; s[1] = d*d/(2.0*x[1]*x[1]);
  s[2] = -0.5*std::log(2.0*M_PI) - log(x[1]); s[3] = 1.0;
}
// x: log y, c, the location (lnorm: also − log y)
template <class T>
inline void conjugate_lnorm_scale_item(const T* x, T* s)
{
  using std::log;
  const T d = x[0] - (x[2]);
  s[0] = 0.5; s[1] = d*d/(2.0*x[1]*x[1]);
  s[2] = -0.5*std::log(2.0*M_PI) - log(x[1]) - x[0]; s[3] = 1.0;
}

// --- Dirichlet (finite mixture weights) -------------------------------------------

// x: n_k, α_k
template <class T>
inline T conjugate_dirichlet_group(const T* x)
{
  using std::lgamma;
  return lgamma(x[1] + x[0]) - lgamma(x[1]);
}

// x: Σα; n the number of items
template <class T>
inline T conjugate_dirichlet_constant(const T* x, double n)
{
  using std::lgamma;
  return lgamma(x[0]) - lgamma(x[0] + n);
}

// --- Dirichlet–categorical components (dircat family; step 2b) --------------------

// x: the counts per category n_1, ..., n_C, Σ log multinomial coefficients,
// the number of items; the concentrations β_1, ..., β_C
// g = log Γ(Σβ) − Σ_c log Γ(β_c) + Σ_c log Γ(β_c + n_c) − log Γ(Σβ + Σn) + C
template <class T>
inline T conjugate_dircat_group(const T* x, size_t C)
{
  using std::lgamma;
  T a = 0.0, n = 0.0, v = 0.0;
  for (size_t c = 0; c < C; ++c)
  {
    const T &b = x[C + 2 + c];
    a += b;
    n += x[c];
    v += lgamma(b + x[c]) - lgamma(b);
  }
  return v + lgamma(a) - lgamma(a + n) + x[C];
}

// --- multivariate normal mean, known covariance (mvnorm family; step 2b) ----------

// the lower Cholesky factor l of a symmetric positive definite D x D matrix a
// (both column-major), l l' = a
template <class T>
inline void conjugate_cholesky(const T* a, size_t D, T* l)
{
  using std::sqrt;
  for (size_t k = 0; k < D*D; ++k)
    l[k] = 0.0;
  for (size_t j = 0; j < D; ++j)
  {
    T s = a[j + j*D];
    for (size_t k = 0; k < j; ++k)
      s = s - l[j + k*D]*l[j + k*D];
    l[j + j*D] = sqrt(s);
    for (size_t i = j + 1; i < D; ++i)
    {
      T t = a[i + j*D];
      for (size_t k = 0; k < j; ++k)
        t = t - l[i + k*D]*l[j + k*D];
      l[i + j*D] = t/l[j + j*D];
    }
  }
}
// x = a^{-1} b, from a's Cholesky factor l
template <class T>
inline void conjugate_cholesky_solve(const T* l, size_t D, const T* b, T* x)
{
  std::vector<T> y(D);
  for (size_t i = 0; i < D; ++i)
  {
    T t = b[i];
    for (size_t k = 0; k < i; ++k)
      t = t - l[i + k*D]*y[k];
    y[i] = t/l[i + i*D];
  }
  for (size_t i = D; i-- > 0;)
  {
    T t = y[i];
    for (size_t k = i + 1; k < D; ++k)
      t = t - l[k + i*D]*x[k];
    x[i] = t/l[i + i*D];
  }
}
// log |a| from a's Cholesky factor
template <class T>
inline T conjugate_cholesky_log_determinant(const T* l, size_t D)
{
  using std::log;
  T v = 0.0;
  for (size_t j = 0; j < D; ++j)
    v += 2.0*log(l[j + j*D]);
  return v;
}

// the evidence of the rows y_i (i in the group) with y_i ~ N(mu, Σ), mu ~ N(m, S0):
// with Λ = Σ^{-1}, Λ0 = S0^{-1}, P = Λ0 + nΛ, b = Λ0 m + Λ Σy,
// g = −(nD/2) log 2π − (n/2) log|Σ| − ½ log|S0| − ½ log|P| − ½ (m'Λ0 m + tr(Λ Σyy') − b'P^{-1}b)
// x: n, Σy (D), Σyy' (its upper triangle by columns: (1,1), (1,2), (2,2), (1,3), …);
// m (D), S0 (D x D), Σ (D x D), the matrices column-major
template <class T>
inline T conjugate_mvnorm_group(const T* x, size_t D)
{
  using std::log;
  const size_t Q = D*(D + 1)/2;
  const T n = x[0];
  const T *sy = x + 1, *syy = x + 1 + D, *m = x + 1 + D + Q, *s0 = m + D, *sg = s0 + D*D;
  std::vector<T> l0(D*D), lg(D*D), lambda0(D*D), lambda(D*D), p(D*D), lp(D*D), e(D, T(0.0)), column(D), b(D), w(D);
  conjugate_cholesky(s0, D, l0.data());
  conjugate_cholesky(sg, D, lg.data());
  for (size_t j = 0; j < D; ++j)
  {
    e[j] = 1.0;
    conjugate_cholesky_solve(l0.data(), D, e.data(), column.data());
    for (size_t i = 0; i < D; ++i) lambda0[i + j*D] = column[i];
    conjugate_cholesky_solve(lg.data(), D, e.data(), column.data());
    for (size_t i = 0; i < D; ++i) lambda[i + j*D] = column[i];
    e[j] = 0.0;
  }
  for (size_t k = 0; k < D*D; ++k)
    p[k] = lambda0[k] + n*lambda[k];
  conjugate_cholesky(p.data(), D, lp.data());
  T quadratic = 0.0;
  for (size_t i = 0; i < D; ++i)
  {
    T t = 0.0;
    for (size_t j = 0; j < D; ++j)
      t += lambda0[i + j*D]*m[j] + lambda[i + j*D]*sy[j];
    b[i] = t;
    for (size_t j = 0; j < D; ++j)
      quadratic += m[i]*lambda0[i + j*D]*m[j];
  }
  for (size_t j = 0; j < D; ++j)
    for (size_t i = 0; i <= j; ++i)
      quadratic += ((i == j) ? 1.0 : 2.0)*lambda[i + j*D]*syy[j*(j + 1)/2 + i];
  conjugate_cholesky_solve(lp.data(), D, b.data(), w.data());
  for (size_t i = 0; i < D; ++i)
    quadratic = quadratic - b[i]*w[i];
  return -0.5*n*double(D)*std::log(2.0*M_PI) - 0.5*n*conjugate_cholesky_log_determinant(lg.data(), D) -
         0.5*conjugate_cholesky_log_determinant(l0.data(), D) - 0.5*conjugate_cholesky_log_determinant(lp.data(), D) - 0.5*quadratic;
}

// --- partition priors (Dirichlet process, Pitman–Yor) -----------------------------

// x: n_b, the discount d
template <class T>
inline T conjugate_partition_group(const T* x)
{
  using std::lgamma;
  return lgamma(x[0] - x[1]) - lgamma(1.0 - x[1]);
}

// x: α; n the number of items
template <class T>
inline T conjugate_partition_constant(const T* x, double n)
{
  using std::lgamma;
  return lgamma(x[0] + 1.0) - lgamma(x[0] + n);
}

// x: α, d; J labels used of K
template <class T>
inline T conjugate_partition_count(const T* x, double J, double K)
{
  using std::log;
  T v = 0.0;
  for (double j = 1.0; j < J; j = j + 1.0)
    v += log(x[0] + j*x[1]);
  return v - (std::lgamma(K + 1.0) - std::lgamma(K - J + 1.0));
}

}

#endif
