#ifndef ILIKE_STATEMENTS_H
#define ILIKE_STATEMENTS_H

// What the C++ made from a model's statements calls, besides distributions: reading
// the elements of variables, checked; matrices and their adjoints; Gaussian Markov
// random fields, kernels and spectra. Only that C++ includes it.

#include "ilike_distributions.h"
#include "ilike_spectral.h"
#include "parameters.h"
#include "utils.h"
#include <functional>
#include <initializer_list>
#include <map>
#include <set>
#include <stdexcept>
#include <string>
#include <unordered_map>
#include <vector>

namespace ilike
{

// the size of a data variable at run time: 0 its length, 1 its rows, 2 its columns
inline double ilike_model_data_size(const Data &data, const char *name, int which)
{
  const arma::mat &value = data[name];
  return (which == 0) ? (double)value.n_elem : ((which == 1) ? (double)value.n_rows : (double)value.n_cols);
}
// the model's file, for messages (set by R after loading: the generated code
// holds the marker @ILIKE_FILE@ instead, so that it does not depend on the path)
inline std::string &ilike_model_file()
{
  static std::string file;
  return file;
}
inline std::string ilike_model_where(const char *what)
{
  std::string text(what);
  size_t at = text.find("@ILIKE_FILE@");
  if (at != std::string::npos)
    text.replace(at, 12, ilike_model_file());
  return text;
}
inline void ilike_model_outside_index(const arma::mat &m, int i, int j, bool stochastic, const char *what)
{
  std::string message = ilike_model_where(what) + ": the index (" + std::to_string(i + 1) +
                        (j >= 0 ? ", " + std::to_string(j + 1) : std::string("")) + ") is outside the variable, which has " +
                        std::to_string(m.n_rows) + " row(s) and " + std::to_string(m.n_cols) + " column(s)";
  if (stochastic)
    throw ilike_model_outside(message + " (the index reads parameters, so this point has density 0).");
  stop_in_header(message + ".");
}
inline double ilike_model_at(const arma::mat &m, int i, bool stochastic, const char *what)
{
  if ((i < 0) || ((arma::uword)i >= m.n_elem))
    ilike_model_outside_index(m, i, -1, stochastic, what);
  return m(i);
}
// a variable read as one number (a name with no index where one number is
// expected) must have one element: otherwise only its first would be read
inline double ilike_model_one(const arma::mat &m, const char *what)
{
  if (m.n_elem != 1)
    stop_in_header(ilike_model_where(what) + " has " + std::to_string(m.n_rows) + " row(s) and " + std::to_string(m.n_cols) +
               " column(s), but is used as one number (a name with no index): write its elements, x[i], in a loop.");
  return m(0);
}
inline double ilike_model_at(const arma::mat &m, int i, int j, bool stochastic, const char *what)
{
  if ((i < 0) || (j < 0) || ((arma::uword)i >= m.n_rows) || ((arma::uword)j >= m.n_cols))
    ilike_model_outside_index(m, i, j, stochastic, what);
  return m(i, j);
}
// (step 2b) row i of m, read (x[e, ]): the index checked as an element's
inline arma::uword ilike_model_row_index(const arma::mat &m, int i, bool stochastic, const char *what)
{
  if ((i < 0) || ((arma::uword)i >= m.n_rows))
    ilike_model_outside_index(m, i, 0, stochastic, what);
  return (arma::uword)i;
}
// row i of m, written by a draw (x[e, ] ~ dirichlet(…), …): its elements in turn
struct ilike_model_row_ref
{
  arma::mat &m;
  arma::uword i;
  void operator=(const arma::mat &value)
  {
    if ((i >= m.n_rows) || (value.n_elem != m.n_cols))
      stop_in_header("a draw of " + std::to_string(value.n_elem) + " element(s) does not fit row " + std::to_string(i + 1) + " of a matrix with " +
                 std::to_string(m.n_rows) + " row(s) and " + std::to_string(m.n_cols) + " column(s).");
    for (arma::uword j = 0; j < m.n_cols; ++j)
      m(i, j) = value(j);
  }
};
inline ilike_model_row_ref ilike_model_row(arma::mat &m, int i)
{
  return ilike_model_row_ref{m, (arma::uword)i};
}
// gradients (I4e): an adjoint added to element i (or (i, j)) of the gradient
// of the variable asked for, with the same check as ilike_model_at
inline void ilike_model_add(arma::mat &g, int i, double a, bool stochastic, const char *what)
{
  if ((i < 0) || ((arma::uword)i >= g.n_elem))
    ilike_model_outside_index(g, i, -1, stochastic, what);
  g(i) += a;
}
inline void ilike_model_add(arma::mat &g, int i, int j, double a, bool stochastic, const char *what)
{
  if ((i < 0) || (j < 0) || ((arma::uword)i >= g.n_rows) || ((arma::uword)j >= g.n_cols))
    ilike_model_outside_index(g, i, j, stochastic, what);
  g(i, j) += a;
}
// a %*% b, R's matrix product: matrices multiply when they conform; a
// vector (kept as a column) is used as a row when that conforms (a vector
// times a matrix, or the inner product of two vectors of the same length),
// and a second vector as a row after a column (an outer product)
inline void ilike_model_promote(const arma::mat &a, const arma::mat &b, bool &ta, bool &tb, const char *what)
{
  ta = tb = false;
  if (a.n_cols == b.n_rows)
    return;
  if ((a.n_cols == 1) && (a.n_rows == b.n_rows))
  {
    ta = true;
    return;
  }
  if ((b.n_cols == 1) && (a.n_cols == 1))
  {
    tb = true;
    return;
  }
  stop_in_header(ilike_model_where(what) + ": the two sides of %*% do not conform (" + std::to_string(a.n_rows) + " x " +
             std::to_string(a.n_cols) + " and " + std::to_string(b.n_rows) + " x " + std::to_string(b.n_cols) + ").");
}
inline arma::mat ilike_model_matmul(const arma::mat &a, const arma::mat &b, const char *what)
{
  bool ta, tb;
  ilike_model_promote(a, b, ta, tb, what);
  return arma::mat((ta ? arma::mat(a.t()) : a)*(tb ? arma::mat(b.t()) : b));
}
// its adjoints: with adjoint G of the product, A' gets G B'^T and B' gets
// A'^T G (A', B' the sides as used), returned in the sides' own shapes
inline void ilike_model_matmul_adjoints(const arma::mat &a, const arma::mat &b, const arma::mat &g, arma::mat &ga, arma::mat &gb,
                                        const char *what)
{
  bool ta, tb;
  ilike_model_promote(a, b, ta, tb, what);
  const arma::mat ua = ta ? arma::mat(a.t()) : a, ub = tb ? arma::mat(b.t()) : b;
  const arma::mat da = g*ub.t(), db = ua.t()*g;
  ga = ta ? arma::mat(da.t()) : da;
  gb = tb ? arma::mat(db.t()) : db;
}
// (M5b) solve(A, b) and solve(A), R's: a singular A makes the log density
// -Inf there (ilike_model_outside), as a covariance that is not positive
// definite does
inline arma::mat ilike_model_solve(const arma::mat &a, const arma::mat &b, const char *what)
{
  if (a.n_rows != a.n_cols)
    stop_in_header(ilike_model_where(what) + ": solve: A is " + std::to_string(a.n_rows) + " x " + std::to_string(a.n_cols) + ", not square.");
  if (b.n_rows != a.n_rows)
    stop_in_header(ilike_model_where(what) + ": solve: b has " + std::to_string(b.n_rows) + " row(s), A " + std::to_string(a.n_rows) + ".");
  arma::mat x;
  if (!a.is_finite() || (arma::rcond(a) < 1e-14) || !arma::solve(x, a, b, arma::solve_opts::no_approx))
    throw ilike_model_outside(ilike_model_where(what) + ": solve: A is singular");
  return x;
}
inline arma::mat ilike_model_inverse(const arma::mat &a, const char *what)
{
  return ilike_model_solve(a, arma::mat(arma::eye(a.n_rows, a.n_rows)), what);
}
// (M5c) the adjoint of one element (or row) of a matrix node: a zero matrix
// of the value's size with the adjoint there; and an adjoint reshaped to the
// value's shape (a row node's row comes as a column)
inline arma::mat ilike_model_unit(const arma::mat &v, int i, double a, const char *what)
{
  if ((i < 0) || ((arma::uword)i >= v.n_elem))
    stop_in_header(ilike_model_where(what) + ": an element outside the node (index " + std::to_string(i + 1) + " of " + std::to_string(v.n_elem) + ").");
  arma::mat u(arma::size(v), arma::fill::zeros);
  u(i) = a;
  return u;
}
inline arma::mat ilike_model_unit(const arma::mat &v, int i, int j, double a, const char *what)
{
  if ((i < 0) || (j < 0) || ((arma::uword)i >= v.n_rows) || ((arma::uword)j >= v.n_cols))
    stop_in_header(ilike_model_where(what) + ": an element outside the node.");
  arma::mat u(arma::size(v), arma::fill::zeros);
  u(i, j) = a;
  return u;
}
// the same, added to a total (j = ilike_model_no_column where one index is written)
const int ilike_model_no_column = std::numeric_limits<int>::min();
inline void ilike_model_add_element(arma::mat &total, int i, int j, double a, const char *what)
{
  const bool one = (j == ilike_model_no_column);
  if ((i < 0) || (!one && (j < 0)) || (one ? ((arma::uword)i >= total.n_elem) : (((arma::uword)i >= total.n_rows) || ((arma::uword)j >= total.n_cols))))
    stop_in_header(ilike_model_where(what) + ": an element outside the node.");
  (one ? total(i) : total(i, j)) += a;
}
inline arma::mat ilike_model_row_unit(const arma::mat &v, int i, const arma::mat &a, const char *what)
{
  if ((i < 0) || ((arma::uword)i >= v.n_rows) || (a.n_elem != v.n_cols))
    stop_in_header(ilike_model_where(what) + ": a row outside the node, or of the wrong length.");
  arma::mat u(arma::size(v), arma::fill::zeros);
  for (arma::uword j = 0; j < v.n_cols; ++j)
    u(i, j) = a(j);
  return u;
}
inline arma::mat ilike_model_shaped(const arma::mat &a, const arma::mat &v, const char *what)
{
  if (a.n_elem != v.n_elem)
    stop_in_header(ilike_model_where(what) + ": the gradient has " + std::to_string(a.n_elem) + " element(s), the node " + std::to_string(v.n_elem) + ".");
  return arma::reshape(a, v.n_rows, v.n_cols);
}
// a number as a 1 x 1 matrix; a 1 x 1 matrix as a number
inline arma::mat ilike_model_number(double x)
{
  return arma::mat(1, 1, arma::fill::value(x));
}
inline double ilike_model_scalar(const arma::mat &m, const char *what)
{
  if (m.n_elem != 1)
    stop_in_header(ilike_model_where(what) + " is used as one number but has " + std::to_string(m.n_rows) + " row(s) and " +
               std::to_string(m.n_cols) + " column(s).");
  return m(0);
}
// row i of x times the vector b, as a number (x[e, ] %*% b), and its
// gradient in b given the adjoint a, added to g. Sizes that do not make a
// number go to the general product, which says what is wrong
inline double ilike_model_row_times(const arma::mat &x, int i, bool stochastic, const char *row, const arma::mat &b, const char *what)
{
  const arma::uword r = ilike_model_row_index(x, i, stochastic, row);
  if ((b.n_cols != 1) || (b.n_rows != x.n_cols))
    return ilike_model_scalar(ilike_model_matmul(arma::mat(x.row(r).t()), b, what), what);
  const double *from = x.memptr() + r, *by = b.memptr();
  const arma::uword n = x.n_cols, step = x.n_rows;
  double total = 0.0;
  for (arma::uword j = 0; j < n; ++j)
    total += from[j*step]*by[j];
  return total;
}
inline void ilike_model_add_row_times(arma::mat &g, const arma::mat &x, int i, bool stochastic, const char *row, double a, const char *what)
{
  const arma::uword r = ilike_model_row_index(x, i, stochastic, row);
  if ((g.n_cols != 1) || (g.n_rows != x.n_cols))
  {
    ilike_model_scalar(ilike_model_matmul(arma::mat(x.row(r).t()), g, what), what);
    return;
  }
  const double *from = x.memptr() + r;
  double *to = g.memptr();
  const arma::uword n = x.n_cols, step = x.n_rows;
  for (arma::uword j = 0; j < n; ++j)
    to[j] += a*from[j*step];
}
// a drawn variable against its declaration in the parameters
// section: its kind, sizes (-1: not stated) and range
const double ilike_model_inf = std::numeric_limits<double>::infinity();
inline void ilike_model_check_declared(const Parameters &parameters, const char *name, const char *type, double rows, double cols,
                                       double lower, double upper)
{
  const arma::mat &x = parameters[std::string(name)];
  const std::string t(type), n(name);
  const std::string size = std::to_string(x.n_rows) + " x " + std::to_string(x.n_cols);
  if (((t == "real") || (t == "int")) && (x.n_elem != 1))
    stop_in_header(ilike_model_where("@ILIKE_FILE@") + ": " + n + " is declared " + t + ", but the model gives it " + size + " values.");
  if ((t == "vector") && ((x.n_rows != 1) && (x.n_cols != 1)))
    stop_in_header(ilike_model_where("@ILIKE_FILE@") + ": " + n + " is declared a vector, but the model gives it a " + size + " matrix.");
  if ((t == "vector") && (rows >= 0.0) && (double(x.n_elem) != rows))
    stop_in_header(ilike_model_where("@ILIKE_FILE@") + ": " + n + " is declared vector[" + std::to_string(long(rows)) + "], but the model gives it " +
               std::to_string(x.n_elem) + " values.");
  if ((t == "matrix") && (((rows >= 0.0) && (double(x.n_rows) != rows)) || ((cols >= 0.0) && (double(x.n_cols) != cols))))
    stop_in_header(ilike_model_where("@ILIKE_FILE@") + ": " + n + " is declared matrix[" + (rows >= 0.0 ? std::to_string(long(rows)) : std::string("")) +
               ", " + (cols >= 0.0 ? std::to_string(long(cols)) : std::string("")) + "], but the model gives it " + size + " values.");
  for (arma::uword i = 0; i < x.n_elem; ++i)
  {
    if (std::isnan(x(i)))
      continue; // (a padded entry)
    if ((t == "int") && (x(i) != std::floor(x(i))))
      stop_in_header(ilike_model_where("@ILIKE_FILE@") + ": " + n + " is declared int, but the model gives it the value " + std::to_string(x(i)) + ".");
    if ((x(i) < lower) || (x(i) > upper))
      stop_in_header(ilike_model_where("@ILIKE_FILE@") + ": " + n + " is declared on [" + std::to_string(lower) + ", " + std::to_string(upper) +
                 "], but the model gives it the value " + std::to_string(x(i)) + ".");
  }
}
// +, -, * and / in a vector or matrix expression: element by element,
// a number (1 x 1) applying to every element, as in R; a product of two
// matrices is written %*%
inline arma::mat ilike_model_elementwise(const arma::mat &a, const arma::mat &b, char op, const char *what)
{
  const bool sa = (a.n_elem == 1), sb = (b.n_elem == 1);
  if (!sa && !sb && ((a.n_rows != b.n_rows) || (a.n_cols != b.n_cols)))
    stop_in_header(ilike_model_where(what) + ": the two sides of \"" + std::string(1, op) + "\" have different sizes (" +
               std::to_string(a.n_rows) + " x " + std::to_string(a.n_cols) + " and " + std::to_string(b.n_rows) + " x " +
               std::to_string(b.n_cols) + ").");
  if ((op == '*') && !sa && !sb)
    stop_in_header(ilike_model_where(what) + ": \"*\" between two matrices or vectors is not available (the matrix product is written %*%).");
  if ((op == '/') && !sb)
    stop_in_header(ilike_model_where(what) + ": a vector or matrix can be divided only by a number.");
  const arma::mat x = sa ? arma::mat(arma::size(b), arma::fill::value(a(0))) : a;
  const arma::mat y = sb ? arma::mat(arma::size(a), arma::fill::value(b(0))) : b;
  if (op == '+') return x + y;
  if (op == '-') return x - y;
  if (op == '*') return x % y;
  return x / y;
}
// its adjoints, summed over the elements a number was applied to
inline void ilike_model_elementwise_adjoints(const arma::mat &a, const arma::mat &b, const arma::mat &g, char op,
                                             arma::mat &ga, arma::mat &gb)
{
  const bool sa = (a.n_elem == 1), sb = (b.n_elem == 1);
  const arma::mat x = sa ? arma::mat(arma::size(g), arma::fill::value(a(0))) : a;
  const arma::mat y = sb ? arma::mat(arma::size(g), arma::fill::value(b(0))) : b;
  arma::mat da, db;
  if (op == '+') { da = g; db = g; }
  else if (op == '-') { da = g; db = -g; }
  else if (op == '*') { da = g % y; db = g % x; }
  else { da = g / y; db = -g % x / (y % y); }
  ga = sa ? ilike_model_number(arma::accu(da)) : da;
  gb = sb ? ilike_model_number(arma::accu(db)) : db;
}
// an adjoint added to a whole variable, or to its row i
inline void ilike_model_add_whole(arma::mat &g, const arma::mat &a, const char *what)
{
  if (g.n_elem != a.n_elem)
    stop_in_header(ilike_model_where(what) + ": the gradient has " + std::to_string(a.n_elem) + " element(s), the variable " +
               std::to_string(g.n_elem) + ".");
  g += arma::reshape(a, g.n_rows, g.n_cols);
}
inline void ilike_model_add_row(arma::mat &g, int i, const arma::mat &a, bool stochastic, const char *what)
{
  if ((i < 0) || ((arma::uword)i >= g.n_rows))
    ilike_model_outside_index(g, i, 0, stochastic, what);
  if (a.n_elem != g.n_cols)
    stop_in_header(ilike_model_where(what) + ": the gradient of a row has " + std::to_string(a.n_elem) + " element(s), the row " +
               std::to_string(g.n_cols) + ".");
  for (arma::uword j = 0; j < g.n_cols; ++j)
    g(i, j) += a(j);
}
// the variables whose gradients are asked for, and their gradients:
// find(name) is the gradient of name, or NULL if it is not asked for
struct ilike_model_gradients
{
  const std::vector<std::string> &names;
  std::vector<arma::mat> &values;
  std::unordered_map<std::string, size_t> index; // (only for many variables)
  ilike_model_gradients(const std::vector<std::string> &names_in, std::vector<arma::mat> &values_in,
                        const Parameters &parameters)
  : names(names_in), values(values_in)
  {
    this->values.resize(this->names.size());
    for (size_t k = 0; k < this->names.size(); ++k)
      this->values[k].zeros(arma::size(parameters[this->names[k]]));
    if (this->names.size() > 8)
      for (size_t k = 0; k < this->names.size(); ++k)
        this->index[this->names[k]] = k;
  }
  arma::mat* find(const char *name)
  {
    if (this->index.empty())
    {
      for (size_t k = 0; k < this->names.size(); ++k)
        if (this->names[k] == name)
          return &this->values[k];
      return NULL;
    }
    auto found = this->index.find(name);
    return (found == this->index.end()) ? NULL : &this->values[found->second];
  }
};
// the partial derivatives of log dtnorm(x, m, s, l, u) with respect to x, m, s, l, u
inline arma::colvec ilike_model_dtnorm_partials(double x, double m, double s, double l, double u)
{
  // phi(alpha)/Z and phi(beta)/Z as exp(log phi - log Z), with log Z from
  // log_normal_mass: accurate when both limits are far out on one side (
  // Z itself would underflow or cancel there)
  double alpha = (l - m)/s, beta = (u - m)/s;
  double log_Z = log_normal_mass(alpha, beta);
  double ra = std::isfinite(alpha) ? std::exp(ilike::maths::log_normal_density(alpha) - log_Z) : 0.0;
  double rb = std::isfinite(beta) ? std::exp(ilike::maths::log_normal_density(beta) - log_Z) : 0.0;
  double a_ra = std::isfinite(alpha) ? alpha*ra : 0.0, b_rb = std::isfinite(beta) ? beta*rb : 0.0;
  arma::colvec d(5);
  d[0] = -(x - m)/(s*s);
  d[1] = (x - m)/(s*s) + (rb - ra)/s;
  d[2] = -1.0/s + (x - m)*(x - m)/(s*s*s) + (b_rb - a_ra)/s;
  d[3] = ra/s;
  d[4] = -rb/s;
  return d;
}
// x ~ flat(lower, upper): an improper prior, which cannot be drawn from
inline double ilike_model_dflat(double x, double lower, double upper)
{
  return ((x >= lower) && (x <= upper)) ? 0.0 : -std::numeric_limits<double>::infinity();
}
inline double ilike_model_rflat(const char *name)
{
  stop_in_header(std::string("the prior of ") + name + " is flat, which is improper and cannot be drawn from: give initial values to MCMC, or a proposal "
             "distribution to importance sampling or SMC.");
  return 0.0;
}
// x ~ grid(values, log_weights): the value v_k with probability
// exp(w_k)/sum_j exp(w_j) (x is matched to a value to a relative 1e-10)
inline double ilike_model_grid_total(const arma::mat &values, const arma::mat &w)
{
  if ((values.n_elem != w.n_elem) || (w.n_elem == 0))
    stop_in_header("grid: the values (" + std::to_string(values.n_elem) + ") and their log weights (" + std::to_string(w.n_elem) + ") differ in number.");
  const double largest = w.max();
  double total = 0.0;
  for (arma::uword k = 0; k < w.n_elem; ++k) total += std::exp(w(k) - largest);
  return largest + std::log(total);
}
inline double ilike_model_dgrid(double x, const arma::mat &values, const arma::mat &w)
{
  const double total = ilike_model_grid_total(values, w);
  for (arma::uword k = 0; k < values.n_elem; ++k)
    if (std::abs(values(k) - x) <= 1e-10*std::max(1.0, std::abs(x))) return w(k) - total;
  return -std::numeric_limits<double>::infinity();
}
inline double ilike_model_rgrid(RandomNumberGenerator &rng, const arma::mat &values, const arma::mat &w)
{
  const double total = ilike_model_grid_total(values, w);
  double u = runif(rng);
  for (arma::uword k = 0; k + 1 < values.n_elem; ++k)
  {
    u -= std::exp(w(k) - total);
    if (u < 0.0) return values(k);
  }
  return values(values.n_elem - 1);
}
// 0 when x is one of the values declared for it (x[i] in {...}), and density 0 elsewhere
inline double ilike_model_in_domain(double x, std::initializer_list<double> values)
{
  for (double v : values) if (x == v) return 0.0;
  return -std::numeric_limits<double>::infinity();
}
// (T1 stage d) the Pitman–Yor partition prior on n labels 1..n (the
// Dirichlet process: discount 0): the EPPF
//   ∏_{j=1}^{J−1} (α + j d) / (α + 1)_{n−1} × ∏_b (1 − d)_{n_b − 1}
// times a uniform choice of the J blocks' labels, (n − J)!/n!
inline double ilike_model_dpitman_yor(const arma::colvec &z, double alpha, double d)
{
  const arma::uword n = z.n_elem;
  if (!(d >= 0.0) || !(d < 1.0) || !(alpha > -d)) return -std::numeric_limits<double>::infinity();
  std::vector<double> counts(n + 1, 0.0);
  for (arma::uword i = 0; i < n; ++i)
  {
    if ((z[i] < 1.0) || (z[i] > double(n)) || (z[i] != std::floor(z[i]))) return -std::numeric_limits<double>::infinity();
    counts[(arma::uword)z[i]] += 1.0;
  }
  double J = 0.0, value = std::lgamma(alpha + 1.0) - std::lgamma(alpha + double(n));
  for (arma::uword k = 1; k <= n; ++k)
    if (counts[k] > 0.0)
    {
      J = J + 1.0;
      value = value + std::lgamma(counts[k] - d) - std::lgamma(1.0 - d);
    }
  for (double j = 1.0; j < J; j = j + 1.0)
    value = value + std::log(alpha + j*d);
  return value - (std::lgamma(double(n) + 1.0) - std::lgamma(double(n) - J + 1.0));
}
inline arma::mat ilike_model_rpitman_yor(RandomNumberGenerator &rng, double alpha, double d, double size)
{
  const arma::uword n = (arma::uword)size;
  if (!(d >= 0.0) || !(d < 1.0) || !(alpha > -d) || (size != std::floor(size)) || (size < 1.0))
    stop_in_header("pitman_yor / dirichlet_process: a discount in [0, 1), a concentration above minus the discount, and a whole number of points are needed.");
  // the Chinese restaurant draw: point i joins block b with weight n_b − d,
  // or a new block with weight α + J d
  std::vector<double> sizes;
  std::vector<arma::uword> block(n);
  for (arma::uword i = 0; i < n; ++i)
  {
    // (the weights sum to i + α; the first point always starts a block)
    double u = runif(rng)*(double(i) + alpha), cumulative = 0.0;
    arma::uword b = sizes.size();
    for (arma::uword k = 0; k < sizes.size(); ++k)
    {
      cumulative = cumulative + sizes[k] - d;
      if (u < cumulative) { b = k; break; }
    }
    if (b == sizes.size()) sizes.push_back(0.0);
    sizes[b] += 1.0;
    block[i] = b;
  }
  // the blocks' labels: a uniform injection into 1..n
  std::vector<double> labels(n);
  for (arma::uword k = 0; k < n; ++k) labels[k] = double(k + 1);
  for (arma::uword k = 0; k < sizes.size(); ++k)
  {
    arma::uword j = k + (arma::uword)std::floor(runif(rng)*double(n - k));
    if (j >= n) j = n - 1;
    std::swap(labels[k], labels[j]);
  }
  arma::colvec z(n);
  for (arma::uword i = 0; i < n; ++i) z[i] = labels[block[i]];
  return z;
}
// besag(edges, s, n): the intrinsic GMRF on a graph given by its
// edges (rows (a, b), 1-based), scale s (an sd: precision 1/s^2), density
// s^-(n - c) (2 pi)^-(n - c)/2 exp(-sum_e (x_a - x_b)^2/(2 s^2)), c the number of
// connected parts (the generalised determinant of the graph's Laplacian, a
// constant, is left out); gmrf(Q, s): N(0, s^2 Q^-) for a precision Q given as
// data, possibly singular (rank r, log pseudo-determinant from its eigenvalues).
// (bym2) the edges may carry weights (a third column) and self rows
// (a, 0, w), a term w x_a^2: the scaled Besag field, besag(E, s, n, scaled =
// true), is the graph's Laplacian with each connected part's edges weighted
// by its scaling and a unit term on each isolated node
inline bool ilike_model_besag_self(const arma::mat &edges, arma::uword e) { return (edges.n_cols > 2) && (edges(e, 1) == 0.0); }
inline double ilike_model_besag_weight(const arma::mat &edges, arma::uword e) { return (edges.n_cols > 2) ? edges(e, 2) : 1.0; }
inline double ilike_model_besag_rank(const arma::mat &edges, arma::uword n)
{
  std::vector<arma::uword> parent(n);
  for (arma::uword i = 0; i < n; ++i) parent[i] = i;
  std::function<arma::uword(arma::uword)> root = [&](arma::uword i) { while (parent[i] != i) { parent[i] = parent[parent[i]]; i = parent[i]; } return i; };
  std::vector<char> proper(n, 0);
  for (arma::uword e = 0; e < edges.n_rows; ++e)
  {
    arma::uword a = arma::uword(edges(e, 0)) - 1;
    if (a >= n) stop_in_header("besag: an edge names a node outside 1..n.");
    if (ilike_model_besag_self(edges, e)) { proper[a] = 1; continue; }
    arma::uword b = arma::uword(edges(e, 1)) - 1;
    if (b >= n) stop_in_header("besag: an edge names a node outside 1..n.");
    a = root(a); b = root(b);
    if (a != b) { parent[a] = b; if (proper[a]) proper[b] = 1; }
  }
  for (arma::uword i = 0; i < n; ++i) if (proper[i]) proper[root(i)] = 1;
  double improper = 0.0;
  for (arma::uword i = 0; i < n; ++i) if ((root(i) == i) && !proper[i]) improper += 1.0;
  return double(n) - improper;
}
inline double ilike_model_besag_bilinear(const arma::mat &x, const arma::mat &t, const arma::mat &edges)
{
  double q = 0.0;
  for (arma::uword e = 0; e < edges.n_rows; ++e)
  {
    const arma::uword a = arma::uword(edges(e, 0)) - 1;
    const double w = ilike_model_besag_weight(edges, e);
    if (ilike_model_besag_self(edges, e)) { q += w*x(a)*t(a); continue; }
    const arma::uword b = arma::uword(edges(e, 1)) - 1;
    q += w*(x(a) - x(b))*(t(a) - t(b));
  }
  return q;
}
inline double ilike_model_besag_quadratic(const arma::mat &x, const arma::mat &edges)
{
  return ilike_model_besag_bilinear(x, x, edges);
}
inline double ilike_model_dbesag(const arma::mat &x, const arma::mat &edges, double s)
{
  if (!(s > 0.0)) return -std::numeric_limits<double>::infinity();
  const double r = ilike_model_besag_rank(edges, x.n_elem);
  return -r*std::log(s) - 0.5*r*std::log(2.0*M_PI) - 0.5*ilike_model_besag_quadratic(x, edges)/(s*s);
}
inline arma::colvec ilike_model_besag_gradient(const arma::mat &x, const arma::mat &edges, double s)
{
  arma::colvec g(x.n_elem, arma::fill::zeros);
  for (arma::uword e = 0; e < edges.n_rows; ++e)
  {
    const arma::uword a = arma::uword(edges(e, 0)) - 1;
    const double w = ilike_model_besag_weight(edges, e);
    if (ilike_model_besag_self(edges, e)) { g(a) -= w*x(a)/(s*s); continue; }
    const arma::uword b = arma::uword(edges(e, 1)) - 1;
    double d = w*(x(a) - x(b))/(s*s);
    g(a) -= d; g(b) += d;
  }
  return g;
}
// the scaled edges of a graph (Riebler et al. 2016; Freni-Sterrantino et
// al. 2018): each connected part of two or more nodes weighted by the
// geometric mean g of the marginal variances of N(0, L^-) under its sum-to-zero
// constraint (L^- = (L + J/m)^-1 - J/m, L the part's Laplacian, m its size),
// so that the scaled field's marginal variances have geometric mean 1; an
// isolated node a self row of weight 1 (N(0, 1)). Kept for the last edges seen.
inline arma::mat ilike_model_besag_scaled_edges(const arma::mat &edges, arma::uword n)
{
  thread_local arma::mat last_edges, last_result;
  thread_local arma::uword last_n = 0;
  if ((last_n == n) && (last_edges.n_rows == edges.n_rows) && (last_edges.n_cols == edges.n_cols) && arma::approx_equal(last_edges, edges, "absdiff", 0.0))
    return last_result;
  if (edges.n_cols != 2) stop_in_header("besag(…, scaled = true): the edges are a matrix with two columns.");
  std::vector<arma::uword> parent(n);
  for (arma::uword i = 0; i < n; ++i) parent[i] = i;
  std::function<arma::uword(arma::uword)> root = [&](arma::uword i) { while (parent[i] != i) { parent[i] = parent[parent[i]]; i = parent[i]; } return i; };
  for (arma::uword e = 0; e < edges.n_rows; ++e)
  {
    const arma::uword a = arma::uword(edges(e, 0)) - 1, b = arma::uword(edges(e, 1)) - 1;
    if ((a >= n) || (b >= n)) stop_in_header("besag: an edge names a node outside 1..n.");
    parent[root(a)] = root(b);
  }
  std::map<arma::uword, std::vector<arma::uword>> parts;
  for (arma::uword i = 0; i < n; ++i) parts[root(i)].push_back(i);
  std::vector<double> weight(n, 1.0);
  std::vector<arma::uword> isolated;
  for (const auto &kv : parts)
  {
    const std::vector<arma::uword> &nodes = kv.second;
    const arma::uword m = nodes.size();
    if (m == 1) { isolated.push_back(nodes[0]); continue; }
    std::map<arma::uword, arma::uword> place;
    for (arma::uword k = 0; k < m; ++k) place[nodes[k]] = k;
    arma::mat Lp(m, m, arma::fill::zeros);
    for (arma::uword e = 0; e < edges.n_rows; ++e)
    {
      const arma::uword a = arma::uword(edges(e, 0)) - 1, b = arma::uword(edges(e, 1)) - 1;
      if ((root(a) != kv.first) || (a == b)) continue;
      const arma::uword i = place[a], j = place[b];
      Lp(i, i) += 1.0; Lp(j, j) += 1.0; Lp(i, j) -= 1.0; Lp(j, i) -= 1.0;
    }
    const arma::mat J(m, m, arma::fill::value(1.0/double(m)));
    const arma::colvec v = arma::diagvec(arma::inv_sympd(Lp + J) - J);
    const double g = std::exp(arma::mean(arma::log(v)));
    for (arma::uword k = 0; k < m; ++k) weight[nodes[k]] = g;
  }
  arma::mat result(edges.n_rows + isolated.size(), 3);
  for (arma::uword e = 0; e < edges.n_rows; ++e)
  {
    result(e, 0) = edges(e, 0); result(e, 1) = edges(e, 1);
    result(e, 2) = weight[arma::uword(edges(e, 0)) - 1];
  }
  for (size_t k = 0; k < isolated.size(); ++k)
  {
    result(edges.n_rows + k, 0) = double(isolated[k] + 1); result(edges.n_rows + k, 1) = 0.0; result(edges.n_rows + k, 2) = 1.0;
  }
  last_edges = edges; last_result = result; last_n = n;
  return result;
}
inline double ilike_model_besag_scale_gradient(const arma::mat &x, const arma::mat &edges, double s)
{
  return -ilike_model_besag_rank(edges, x.n_elem)/s + ilike_model_besag_quadratic(x, edges)/(s*s*s);
}
// (PC) the PC prior for bym2's phi (Riebler et al. 2016): with gamma_k the
// eigenvalues of the scaled structure's generalised inverse (each connected
// part's L^+ divided by its scaling g; 0 on the part's constant direction; 1
// for an isolated node) and c_k = gamma_k - 1, 2 KLD(phi) = phi^2 B(phi),
// B = sum_k c_k^2 G(phi c_k), G(t) = (t - log(1 + t))/t^2 (a series near 0), so
// d(phi) = sqrt(2 KLD) = phi sqrt(B), finite in its derivatives at 0. The prior:
// d ~ Exp(lambda), with lambda from P(phi < u) = alpha.
inline arma::colvec ilike_model_pc_phi_c(const arma::mat &edges, arma::uword n)
{
  thread_local arma::mat last_edges;
  thread_local arma::colvec last_c;
  thread_local arma::uword last_n = 0;
  if ((last_n == n) && (last_edges.n_rows == edges.n_rows) && (last_edges.n_cols == edges.n_cols) && arma::approx_equal(last_edges, edges, "absdiff", 0.0))
    return last_c;
  if (edges.n_cols != 2) stop_in_header("pc_bym2_phi: the edges are a matrix with two columns.");
  std::vector<arma::uword> parent(n);
  for (arma::uword i = 0; i < n; ++i) parent[i] = i;
  std::function<arma::uword(arma::uword)> root = [&](arma::uword i) { while (parent[i] != i) { parent[i] = parent[parent[i]]; i = parent[i]; } return i; };
  for (arma::uword e = 0; e < edges.n_rows; ++e)
  {
    const arma::uword a = arma::uword(edges(e, 0)) - 1, b = arma::uword(edges(e, 1)) - 1;
    if ((a >= n) || (b >= n)) stop_in_header("pc_bym2_phi: an edge names a node outside 1..n.");
    parent[root(a)] = root(b);
  }
  std::map<arma::uword, std::vector<arma::uword>> parts;
  for (arma::uword i = 0; i < n; ++i) parts[root(i)].push_back(i);
  std::vector<double> gamma;
  for (const auto &kv : parts)
  {
    const std::vector<arma::uword> &nodes = kv.second;
    const arma::uword m = nodes.size();
    if (m == 1) { gamma.push_back(1.0); continue; }
    std::map<arma::uword, arma::uword> place;
    for (arma::uword k = 0; k < m; ++k) place[nodes[k]] = k;
    arma::mat Lp(m, m, arma::fill::zeros);
    for (arma::uword e = 0; e < edges.n_rows; ++e)
    {
      const arma::uword a = arma::uword(edges(e, 0)) - 1, b = arma::uword(edges(e, 1)) - 1;
      if ((root(a) != kv.first) || (a == b)) continue;
      const arma::uword i = place[a], j = place[b];
      Lp(i, i) += 1.0; Lp(j, j) += 1.0; Lp(i, j) -= 1.0; Lp(j, i) -= 1.0;
    }
    const arma::mat J(m, m, arma::fill::value(1.0/double(m)));
    const arma::mat inverse = arma::inv_sympd(Lp + J) - J;
    const double g = std::exp(arma::mean(arma::log(arma::diagvec(inverse))));
    arma::colvec values = arma::eig_sym(0.5*(inverse + inverse.t()))/g;
    // (the constant direction: an eigenvalue 0, kept as 0)
    const double tolerance = 1e-10*std::max(1.0, arma::abs(values).max());
    for (arma::uword k = 0; k < values.n_elem; ++k) gamma.push_back((std::abs(values(k)) < tolerance) ? 0.0 : values(k));
  }
  arma::colvec c(gamma.size());
  for (size_t k = 0; k < gamma.size(); ++k) c(k) = gamma[k] - 1.0;
  last_edges = edges; last_c = c; last_n = n;
  return c;
}
// (the value of a double, Dual or Dual2, without the autodiff header's value_of,
// which models without dual code do not include)
inline double ilike_model_pc_value(double v) { return v; }
template <class T> inline double ilike_model_pc_value(const T &v) { return v.value; }
// G(t), G'(t), G''(t) for G(t) = (t - log(1 + t))/t^2
template <class T> inline void ilike_model_pc_G(const T &t, T &G, T &G1, T &G2)
{
  using std::log;
  if (std::abs(ilike_model_pc_value(t)) < 1e-3)
  {
    G = 0.5 - t/3.0 + t*t/4.0 - t*t*t/5.0;
    G1 = -1.0/3.0 + t/2.0 - 3.0*t*t/5.0;
    G2 = 0.5 - 6.0*t/5.0;
    return;
  }
  const T h = log(1.0 + t);
  G = (t - h)/(t*t);
  const T N = t/(1.0 + t) - 2.0 + 2.0*h/t;
  G1 = N/(t*t);
  const T N1 = 1.0/((1.0 + t)*(1.0 + t)) + 2.0/(t*(1.0 + t)) - 2.0*h/(t*t);
  G2 = N1/(t*t) - 2.0*N/(t*t*t);
}
// d, d' and d'' at phi
template <class T> inline void ilike_model_pc_distance(const T &phi, const arma::colvec &c, T &d, T &d1, T &d2)
{
  using std::sqrt;
  T B = 0.0*phi, B1 = 0.0*phi, B2 = 0.0*phi;
  for (arma::uword k = 0; k < c.n_elem; ++k)
  {
    T G, G1, G2;
    ilike_model_pc_G(T(phi*c(k)), G, G1, G2);
    B = B + c(k)*c(k)*G;
    B1 = B1 + c(k)*c(k)*c(k)*G1;
    B2 = B2 + c(k)*c(k)*c(k)*c(k)*G2;
  }
  const T r = sqrt(B);
  d = phi*r;
  d1 = r + phi*B1/(2.0*r);
  d2 = B1/r + phi*(B2/(2.0*r) - B1*B1/(4.0*B*r));
}
// the rate lambda, and the distance d_one at the largest phi that is drawn. The
// distance has no upper limit as phi goes to 1, but a phi within 1e-12 of 1
// cannot be told from 1: the law is Exp(lambda) cut at d_one. lambda
// solves P(phi < u) = alpha for the law as it is cut,
//   (1 - exp(-lambda d(u)))/(1 - exp(-lambda d_one)) = alpha,
// which goes up from d(u)/d_one at lambda = 0 to 1, by bisection. The last one is
// kept: c, u and alpha are data and constants
inline double ilike_model_pc_rate(const arma::colvec &c, double u, double alpha, double &d_one)
{
  thread_local arma::colvec last_c;
  thread_local double last_u = -1.0, last_alpha = -1.0, last_rate = 0.0, last_one = 0.0;
  if ((u == last_u) && (alpha == last_alpha) && (last_c.n_elem == c.n_elem) && std::equal(c.begin(), c.end(), last_c.begin()))
  {
    d_one = last_one;
    return last_rate;
  }
  if (!(u > 0.0) || !(u < 1.0) || !(alpha > 0.0) || !(alpha < 1.0))
    stop_in_header("pc_bym2_phi(E, n, u, alpha): P(phi < u) = alpha with u and alpha in (0, 1).");
  double d, d1, d2;
  ilike_model_pc_distance(u, c, d, d1, d2);
  ilike_model_pc_distance(1.0 - 1e-12, c, d_one, d1, d2);
  if (!(alpha > d/d_one))
    stop_in_header("pc_bym2_phi(E, n, u, alpha): no prior of this kind has P(phi < " + std::to_string(u) + ") = " + std::to_string(alpha) +
               " on this graph, since it favours small phi: alpha must be above " + std::to_string(d/d_one) + ".");
  // (cutting takes from the values above u only, so the rate without it is an upper limit)
  double lower = 0.0, upper = -std::log1p(-alpha)/d;
  for (int k = 0; k < 100; ++k)
  {
    const double middle = 0.5*(lower + upper);
    if ((middle <= lower) || (middle >= upper)) break;
    if (std::expm1(-middle*d) > alpha*std::expm1(-middle*d_one)) lower = middle; else upper = middle;
  }
  last_c = c; last_u = u; last_alpha = alpha; last_one = d_one;
  last_rate = upper;
  return last_rate;
}
inline double ilike_model_dpc_bym2_phi(double phi, const arma::mat &edges, double n, double u, double alpha)
{
  if (!(phi > 0.0) || !(phi < 1.0)) return -std::numeric_limits<double>::infinity();
  const arma::colvec c = ilike_model_pc_phi_c(edges, arma::uword(n));
  double d, d1, d2, d_one;
  const double lambda = ilike_model_pc_rate(c, u, alpha, d_one);
  ilike_model_pc_distance(phi, c, d, d1, d2);
  if (d > d_one) return -std::numeric_limits<double>::infinity();
  return std::log(lambda) - lambda*d + std::log(d1) - std::log1p(-std::exp(-lambda*d_one));
}
// its derivative in phi, on doubles, Dual or Dual2 (so its second and third derivatives too)
template <class T> inline T ilike_model_dpc_bym2_phi_dphi(const T &phi, const arma::mat &edges, double n, double u, double alpha)
{
  const arma::colvec c = ilike_model_pc_phi_c(edges, arma::uword(n));
  double d_one;
  const double lambda = ilike_model_pc_rate(c, u, alpha, d_one);
  T d, d1, d2;
  ilike_model_pc_distance(phi, c, d, d1, d2);
  return -lambda*d1 + d2/d1;
}
inline double ilike_model_rpc_bym2_phi(RandomNumberGenerator &rng, const arma::mat &edges, double n, double u, double alpha)
{
  const arma::colvec c = ilike_model_pc_phi_c(edges, arma::uword(n));
  double d_one, d1, d2;
  const double lambda = ilike_model_pc_rate(c, u, alpha, d_one);
  // d ~ Exp(lambda), phi = d^-1 by bisection on (0, 1) (d increasing); a d past d_one is drawn again
  double target = d_one;
  for (int tries = 0; (tries < 1000) && !(target < d_one); ++tries)
    target = rexp(rng, lambda);
  double lower = 0.0, upper = 1.0;
  for (int k = 0; k < 60; ++k)
  {
    const double middle = 0.5*(lower + upper);
    double d;
    ilike_model_pc_distance(middle, c, d, d1, d2);
    if (d < target) lower = middle; else upper = middle;
  }
  return 0.5*(lower + upper);
}
// Q's rank and log pseudo-determinant, kept for the last Q seen (data: the same matrix at every evaluation).
// Its values are compared, not its address: an expression, gmrf(tau*Q, s), is a new matrix at the same address
inline void ilike_model_gmrf_constants(const arma::mat &Q, double &rank, double &log_pdet)
{
  thread_local arma::mat last; thread_local double last_rank = 0.0, last_log = 0.0;
  if ((last.n_rows != Q.n_rows) || (last.n_cols != Q.n_cols) || !std::equal(Q.begin(), Q.end(), last.begin()))
  {
    arma::colvec l = arma::eig_sym(0.5*(Q + Q.t()));
    const double tolerance = 1e-10*std::max(1.0, arma::abs(l).max());
    last_rank = 0.0; last_log = 0.0;
    for (arma::uword k = 0; k < l.n_elem; ++k)
      if (l(k) > tolerance) { last_rank += 1.0; last_log += std::log(l(k)); }
    last = Q;
  }
  rank = last_rank; log_pdet = last_log;
}
inline double ilike_model_dgmrf(const arma::mat &x, const arma::mat &Q, double s)
{
  if (!(s > 0.0) || (Q.n_rows != x.n_elem) || (Q.n_cols != x.n_elem)) return -std::numeric_limits<double>::infinity();
  double r, log_pdet;
  ilike_model_gmrf_constants(Q, r, log_pdet);
  arma::colvec v = arma::vectorise(x);
  return -r*std::log(s) - 0.5*r*std::log(2.0*M_PI) + 0.5*log_pdet - 0.5*arma::dot(v, Q*v)/(s*s);
}
inline arma::mat ilike_model_rgmrf(RandomNumberGenerator &rng, const arma::mat &Q, double s)
{
  // a draw when Q is positive definite; zeros otherwise (an intrinsic prior
  // cannot be drawn from: give initial values)
  arma::mat R;
  arma::colvec z(Q.n_rows);
  if (!arma::chol(R, 0.5*(Q + Q.t()))) return arma::mat(Q.n_rows, 1, arma::fill::zeros);
  for (arma::uword i = 0; i < z.n_elem; ++i) z(i) = rnorm(rng);
  return arma::mat(s*arma::solve(arma::trimatu(R), z));
}
// (for a draw that is used as one: stops when there is none)
inline arma::mat ilike_model_rgmrf_proper(RandomNumberGenerator &rng, const arma::mat &Q, double s, const char *message)
{
  const arma::mat x = ilike_model_rgmrf(rng, Q, s);
  if ((s != 0.0) && !arma::any(arma::vectorise(x) != 0.0))
    stop_in_header(message);
  return x;
}
inline void ilike_model_read(std::vector<double> &reads, double term, double variable, double row, double col)
{
  reads.push_back(term); reads.push_back(variable); reads.push_back(row); reads.push_back(col);
}
// drawing a variable's elements in the order they read each other: whether a term
// reads an element still to be drawn (a row read whole has column -1; an element
// read with one index has column 0)
inline bool ilike_model_must_wait(const std::vector<double> &reads, double variable, const std::vector<char> &waiting, size_t rows)
{
  for (size_t r = 0; r < reads.size(); r += 4)
  {
    if ((reads[r + 1] != variable) || (reads[r + 2] < 0.0))
      continue;
    const bool whole_row = reads[r + 3] < 0.0;
    for (size_t e = (size_t)reads[r + 2] + (whole_row ? 0 : (size_t)reads[r + 3]*rows); e < waiting.size(); e += rows)
    {
      if (waiting[e])
        return true;
      if (!whole_row)
        break;
    }
  }
  return false;
}
// the terms put off, each drawn once what it reads has been: forward and
// backward passes in turn, so that a recursion either way takes one or two
inline void ilike_model_draw_waiting(std::vector<std::function<bool()>> &later, const char *variable, std::vector<char> &waiting)
{
  for (char &w : waiting) // (every statement has had its turn: what is left of these is never drawn)
    if (w == 2)
      w = 0;
  for (bool forward = true; !later.empty(); forward = !forward)
  {
    std::vector<std::function<bool()>> left;
    for (size_t i = 0; i < later.size(); ++i)
    {
      std::function<bool()> &draw = later[forward ? i : later.size() - 1 - i];
      if (!draw())
        left.push_back(draw);
    }
    if (left.size() == later.size())
      stop_in_header(std::string("the prior of ") + variable + " cannot be drawn from: its elements depend on each other in a cycle.");
    if (!forward)
      std::reverse(left.begin(), left.end());
    later.swap(left);
  }
}
// the reads of one term, from position from on: where they have every
// element of a variable of known size, they are replaced by one of the whole
inline void ilike_model_whole_reads(std::vector<double> &reads, size_t from, const double (*sizes)[3], size_t n)
{
  static thread_local std::vector<char> seen;
  for (size_t s = 0; s < n; ++s)
  {
    const size_t rows = (size_t)sizes[s][1], size = rows*(size_t)sizes[s][2];
    if ((reads.size() - from)/4 < size)
      continue;
    seen.assign(size, 0);
    size_t found = 0;
    double term = 0.0;
    bool whole = false;
    for (size_t r = from; r < reads.size(); r += 4)
    {
      if (reads[r + 1] != sizes[s][0])
        continue;
      term = reads[r];
      if ((reads[r + 2] < 0.0) || (reads[r + 3] < 0.0))
        whole = true;
      else
      {
        const size_t e = (size_t)reads[r + 2] + (size_t)reads[r + 3]*rows;
        if ((e < size) && !seen[e])
        {
          seen[e] = 1;
          ++found;
        }
      }
    }
    if (!whole && (found < size))
      continue;
    size_t to = from;
    for (size_t r = from; r < reads.size(); r += 4)
      if (reads[r + 1] != sizes[s][0])
      {
        std::copy(reads.begin() + r, reads.begin() + r + 4, reads.begin() + to);
        to += 4;
      }
    reads.resize(to);
    ilike_model_read(reads, term, sizes[s][0], -1.0, -1.0);
  }
}
inline arma::mat ilike_model_table(const std::vector<double> &values, size_t width)
{
  arma::mat table(values.size()/width, width);
  for (size_t r = 0; r < table.n_rows; ++r)
    for (size_t c = 0; c < width; ++c)
      table(r, c) = values[r*width + c];
  return table;
}
// ABC kernels as distributions of observed data y given simulated s: scale
// is a standard deviation per element; at epsilon = Inf the
// kernel is 1 (log 0), so an SMC can start from the prior predictive
// the ABC kernels evaluate element by element from
// the matrices as they are (no copies: they are called for every point at
// every trial tolerance); scale is one number or one per element
inline const arma::mat &ilike_model_one()
{
  static const arma::mat one(1, 1, arma::fill::ones);
  return one;
}
inline void ilike_model_abc_check(const char *kernel, const arma::mat &y, const arma::mat &s, const arma::mat &scale)
{
  if (y.n_elem != s.n_elem)
    stop_in_header(std::string(kernel) + ": the data have " + std::to_string(y.n_elem) + " elements, the simulated data " + std::to_string(s.n_elem) + ".");
  if ((scale.n_elem != 1) && (scale.n_elem != y.n_elem))
    stop_in_header("abc kernel: scale has " + std::to_string(scale.n_elem) + " elements, the data " + std::to_string(y.n_elem) + ".");
}
// the kernels' summaries of a point: values[0] the
// scaled distance (uniform: the Lp distance; Gaussian: the sum of squares),
// values[1] the sum of the logs of the scale; the kernel at any tolerance is
// then a function of them alone (the densities below are made from these, so
// a value from a summary is the density's to the last bit)
inline void ilike_model_sabc_uniform(const arma::mat &y, const arma::mat &s, const arma::mat &scale, double p, double *values)
{
  ilike_model_abc_check("abc_uniform", y, s, scale);
  const arma::uword n = y.n_elem;
  const bool one_scale = (scale.n_elem == 1);
  double distance = 0.0, log_scale = 0.0;
  for (arma::uword k = 0; k < n; ++k)
  {
    const double sc = one_scale ? scale(0) : scale(k);
    const double d = std::abs(y(k) - s(k))/sc;
    if (!one_scale) log_scale += std::log(sc);
    if (std::isinf(p)) distance = std::max(distance, d);
    else if (p == 2.0) distance += d*d;
    else if (p == 1.0) distance += d;
    else distance += std::pow(d, p);
  }
  if (one_scale) log_scale = double(n)*std::log(scale(0));
  if (!std::isinf(p))
    distance = (p == 2.0) ? std::sqrt(distance) : ((p == 1.0) ? distance : std::pow(distance, 1.0/p));
  values[0] = distance;
  values[1] = log_scale;
}
inline double ilike_model_fabc_uniform(const double *values, double n, double epsilon, double p)
{
  if (std::isinf(epsilon)) return 0.0;
  if (!(values[0] <= epsilon)) return -std::numeric_limits<double>::infinity();
  // 1 / the volume of the scaled Lp ball of radius epsilon
  double log_unit_ball = std::isinf(p) ? n*std::log(2.0) : n*(std::log(2.0) + std::lgamma(1.0 + 1.0/p)) - std::lgamma(1.0 + n/p);
  return -log_unit_ball - n*std::log(epsilon) - values[1];
}
inline double ilike_model_dabc_uniform(const arma::mat &y, const arma::mat &s, double epsilon, const arma::mat &scale, double p)
{
  if (std::isinf(epsilon)) return 0.0;
  double values[2];
  ilike_model_sabc_uniform(y, s, scale, p, values);
  return ilike_model_fabc_uniform(values, double(y.n_elem), epsilon, p);
}
inline void ilike_model_sabc_gaussian(const arma::mat &y, const arma::mat &s, const arma::mat &scale, double *values)
{
  ilike_model_abc_check("abc_gaussian", y, s, scale);
  const arma::uword n = y.n_elem;
  const bool one_scale = (scale.n_elem == 1);
  double sum_d2 = 0.0, log_scale = 0.0;
  for (arma::uword k = 0; k < n; ++k)
  {
    const double sc = one_scale ? scale(0) : scale(k);
    const double d = (y(k) - s(k))/sc;
    sum_d2 += d*d;
    if (!one_scale) log_scale += std::log(sc);
  }
  if (one_scale) log_scale = double(n)*std::log(scale(0));
  values[0] = sum_d2;
  values[1] = log_scale;
}
inline double ilike_model_fabc_gaussian(const double *values, double n, double epsilon)
{
  if (std::isinf(epsilon)) return 0.0;
  return -0.5*n*std::log(2.0*M_PI) - n*std::log(epsilon) - values[1] - 0.5*values[0]/(epsilon*epsilon);
}
inline double ilike_model_dabc_gaussian(const arma::mat &y, const arma::mat &s, double epsilon, const arma::mat &scale)
{
  if (std::isinf(epsilon)) return 0.0;
  double values[2];
  ilike_model_sabc_gaussian(y, s, scale, values);
  return ilike_model_fabc_gaussian(values, double(y.n_elem), epsilon);
}
// (WH-D) element e's standard deviation and bounds of a truncated random walk
// (each a number, or one per element); the previous value inside the bounds
inline void ilike_model_truncated_rw_element(const arma::mat &x, const arma::mat &sd, const arma::mat &lo, const arma::mat &up, arma::uword e,
                                             const char *variable, double &s, double &a, double &b)
{
  auto pick = [&](const arma::mat &m, const char *what) {
    if (m.n_elem == 1)
      return m(0);
    if (m.n_elem != x.n_elem)
      stop_in_header(std::string("norm_rw(…, lower, upper) on ") + variable + ": " + what + " is a number or one per element (" +
                 std::to_string(x.n_elem) + "), here " + std::to_string(m.n_elem) + ".");
    return m(e);
  };
  s = pick(sd, "sd");
  a = pick(lo, "lower");
  b = pick(up, "upper");
  if (!(s > 0.0))
    stop_in_header(std::string("norm_rw(…, lower, upper) on ") + variable + ": sd is positive.");
  if (!(a < b))
    stop_in_header(std::string("norm_rw(…, lower, upper) on ") + variable + ": lower is below upper.");
  if ((x(e) < a) || (x(e) > b))
    stop_in_header(std::string("norm_rw(…, lower, upper) on ") + variable + ": the state (" + std::to_string(x(e)) + ") is outside its bounds [" +
               std::to_string(a) + ", " + std::to_string(b) + "]; give it an initial distribution inside them.");
}
// (WH-C) a node written element by element read whole: element (i, j) by
// its function, i, j from 1
template <class F>
inline arma::mat ilike_model_looped_node(int rows, int columns, F f)
{
  arma::mat m(rows, columns);
  for (int j = 1; j <= columns; ++j)
    for (int i = 1; i <= rows; ++i)
      m(i - 1, j - 1) = f(i, j);
  return m;
}
// (WH, state-space.md Q13) Whittle likelihoods. The periodogram of a series
// y_1..y_n at the Fourier frequencies w_k = 2 pi k/n, k = 1..floor(n/2):
// I_k = |sum_t y_t e^{-i w_k t}|^2/(2 pi n), so that E I_k ~ f(w_k) for the
// spectral density f on (-pi, pi] (integral = variance). Kept per thread for
// the last series seen (the data do not change between evaluations).
struct ilike_model_periodogram_values
{
  std::vector<double> y;
  arma::colvec I, omega;
};
inline const ilike_model_periodogram_values &ilike_model_periodogram(const arma::mat &y)
{
  thread_local ilike_model_periodogram_values cache;
  const arma::uword n = y.n_elem;
  if (n < 3)
    stop_in_header("whittle: the series has " + std::to_string(n) + " values; at least 3 are needed.");
  if ((cache.y.size() == n) && std::equal(cache.y.begin(), cache.y.end(), y.memptr()))
    return cache;
  arma::cx_colvec Y = arma::fft(arma::colvec(arma::vectorise(y)));
  const arma::uword m = n/2;
  cache.I.set_size(m);
  cache.omega.set_size(m);
  for (arma::uword k = 1; k <= m; ++k)
  {
    cache.I(k - 1) = std::norm(Y(k))/(2.0*M_PI*double(n));
    cache.omega(k - 1) = 2.0*M_PI*double(k)/double(n);
  }
  cache.y.assign(y.memptr(), y.memptr() + n);
  return cache;
}
// the ARMA(p, q) spectral density s2 |theta(e^{-iw})|^2/(2 pi |phi(e^{-iw})|^2),
// phi(z) = 1 - sum_j phi_j z^j, theta(z) = 1 + sum_j theta_j z^j, at w; with
// gradient, also |phi|^2, |theta|^2 and their derivatives in each coefficient
inline double ilike_model_arma_spectrum(double w, const arma::colvec &phi, const arma::colvec &theta, double s2,
                                        bool gradient, arma::colvec &dlog_phi, arma::colvec &dlog_theta)
{
  double pr = 1.0, pi_ = 0.0, tr = 1.0, ti = 0.0;
  for (arma::uword j = 0; j < phi.n_elem; ++j)
  {
    pr -= phi(j)*std::cos(double(j + 1)*w);
    pi_ += phi(j)*std::sin(double(j + 1)*w);
  }
  for (arma::uword j = 0; j < theta.n_elem; ++j)
  {
    tr += theta(j)*std::cos(double(j + 1)*w);
    ti += theta(j)*std::sin(double(j + 1)*w);
  }
  const double p2 = pr*pr + pi_*pi_, t2 = tr*tr + ti*ti;
  if (gradient)
  {
    // d log f/d phi_j = -(d|phi|^2/d phi_j)/|phi|^2, d|phi|^2/d phi_j = -2 pr cos(jw) + 2 pi sin(jw);
    // d log f/d theta_j = (2 tr cos(jw) + 2 ti sin(jw))/|theta|^2
    dlog_phi.set_size(phi.n_elem);
    dlog_theta.set_size(theta.n_elem);
    for (arma::uword j = 0; j < phi.n_elem; ++j)
      dlog_phi(j) = (2.0*pr*std::cos(double(j + 1)*w) - 2.0*pi_*std::sin(double(j + 1)*w))/p2;
    for (arma::uword j = 0; j < theta.n_elem; ++j)
      dlog_theta(j) = (2.0*tr*std::cos(double(j + 1)*w) + 2.0*ti*std::sin(double(j + 1)*w))/t2;
  }
  return s2*t2/(2.0*M_PI*p2);
}
// y ~ whittle(arma_spectrum(phi, theta, s2)): the Whittle approximation of the
// Gaussian log-likelihood of y, the zero frequency left out (so the mean of
// y does not matter): -(n/2) log 2 pi - sum_k c_k [log 2 pi f_k + I_k/f_k],
// c_k = 1 below n/2 and 1/2 at n/2 (even n). With gradient, the derivatives
// in phi, theta and s2.
// (WH, mean) whittle(spectrum, mean = mu): the zero frequency kept, with
// weight 1/2, its ordinate I_0 = n (ybar - mu)^2/(2 pi) (the other ordinates
// do not depend on mu): -1/2 [log 2 pi f(0) + I_0/f(0)] added, the term of
// the time-domain Whittle approximation for a series of mean mu.
inline double ilike_model_whittle_zero(const arma::mat &y, double mu, double f0)
{
  if (!(f0 > 0.0) || !std::isfinite(f0))
    return -std::numeric_limits<double>::infinity();
  const double n = double(y.n_elem), e = arma::accu(y)/n - mu;
  return -0.5*(std::log(2.0*M_PI*f0) + n*e*e/(2.0*M_PI*f0));
}
inline double ilike_model_whittle_arma(const arma::mat &y, const arma::mat &phi_in, const arma::mat &theta_in, double s2,
                                       bool gradient, arma::colvec &dphi, arma::colvec &dtheta, double &ds2,
                                       bool with_mean = false, double mu = 0.0, double *dmu = nullptr)
{
  const ilike_model_periodogram_values &p = ilike_model_periodogram(y);
  const arma::colvec phi = arma::vectorise(phi_in), theta = arma::vectorise(theta_in);
  const double n = double(y.n_elem);
  if (gradient)
  {
    dphi.zeros(phi.n_elem);
    dtheta.zeros(theta.n_elem);
    ds2 = 0.0;
  }
  if (!(s2 > 0.0))
    return -std::numeric_limits<double>::infinity();
  arma::colvec lp, lt;
  double value = -0.5*n*std::log(2.0*M_PI);
  for (arma::uword k = 0; k < p.I.n_elem; ++k)
  {
    const double c = ((2*(k + 1) == y.n_elem) ? 0.5 : 1.0);
    const double f = ilike_model_arma_spectrum(p.omega(k), phi, theta, s2, gradient, lp, lt);
    if (!(f > 0.0) || !std::isfinite(f))
      return -std::numeric_limits<double>::infinity();
    value -= c*(std::log(2.0*M_PI*f) + p.I(k)/f);
    if (gradient)
    {
      // d/d log f of the term: c (I/f - 1)
      const double g = c*(p.I(k)/f - 1.0);
      dphi += g*lp;
      dtheta += g*lt;
      ds2 += g/s2;
    }
  }
  if (with_mean)
  {
    const double f0 = ilike_model_arma_spectrum(0.0, phi, theta, s2, gradient, lp, lt);
    value += ilike_model_whittle_zero(y, mu, f0);
    if (gradient)
    {
      const double e = arma::accu(y)/n - mu, I0 = n*e*e/(2.0*M_PI);
      const double g = 0.5*(I0/f0 - 1.0);
      dphi += g*lp;
      dtheta += g*lt;
      ds2 += g/s2;
      if (dmu != nullptr)
        *dmu = n*e/(2.0*M_PI*f0);
    }
  }
  return value;
}
inline double ilike_model_dwhittle_arma(const arma::mat &y, const arma::mat &phi, const arma::mat &theta, double s2,
                                        bool with_mean = false, double mu = 0.0)
{
  arma::colvec a, b;
  double c;
  return ilike_model_whittle_arma(y, phi, theta, s2, false, a, b, c, with_mean, mu);
}
// S ~ whittle(f) or whittle(f, w): periodogram ordinates S_k independent
// exponential with mean f_k (the Whittle approximation in the frequency
// domain), tempered by w: w sum_k (-log f_k - S_k/f_k)
inline void ilike_model_whittle_check(const arma::mat &S, const arma::mat &f)
{
  if (S.n_elem != f.n_elem)
    stop_in_header("whittle: the periodogram has " + std::to_string(S.n_elem) + " values and the spectrum " + std::to_string(f.n_elem) +
               "; they are the same frequencies, so the lengths must be equal.");
}
inline double ilike_model_dwhittle(const arma::mat &S, const arma::mat &f, double w)
{
  ilike_model_whittle_check(S, f);
  double value = 0.0;
  for (arma::uword k = 0; k < S.n_elem; ++k)
  {
    if (!(f(k) > 0.0) || !std::isfinite(f(k)))
      return -std::numeric_limits<double>::infinity();
    value -= std::log(f(k)) + S(k)/f(k);
  }
  return w*value;
}
// the derivative of whittle(f, w)'s log density in each f_k: w (S_k/f_k - 1)/f_k
inline arma::mat ilike_model_dwhittle_df(const arma::mat &S, const arma::mat &f, double w)
{
  ilike_model_whittle_check(S, f);
  arma::mat d(arma::size(f));
  for (arma::uword k = 0; k < f.n_elem; ++k)
    d(k) = w*(S(k)/f(k) - 1.0)/f(k);
  return d;
}
// (WH stage 2, state-space.md Q13) local spectral estimates of a signal y for
// factor = local_whittle(…): one row per filter time r, at sample
// s_r = start + r hop (0-based), on the grid w_k = pi k/M, k = 1..M.
// method 0, the recursive estimate, is no longer made here: the filter
// carries it from time to time (ilike::RecursiveSpectrum in
// ilike_spectral.h, RecursiveSpectrumTransform in the package), and the
// factor reads the time's row from its data.
// method 1: the tapered periodogram of the window of L = a samples ending at
// s_r (demeaned; taper b = 1 Hann, 0 none): |sum_j h_j yb_j e^{-i w_k j}|^2/
// (2 pi sum_j h_j^2); start = L - 1. For p series (WH-F: y n x p, one row
// per sample) the cross-periodogram d_k d_k*/(2 pi sum_j h_j^2), d_k =
// sum_j h_j yb_j e^{-i w_k j} (each column demeaned), a row of the p x 2pM
// packing (Re, Im side by side) vectorised.
// Kept per thread for the series seen last (compared in full when the data
// object changes, which the filter does once per time).
struct ilike_model_local_estimate
{
  int method = -1;
  double a = 0.0, b = 0.0;
  arma::uword M = 0, hop = 0, p = 1;
  std::vector<double> y;
  const double *address = nullptr;
  arma::mat I;
  arma::colvec omega;
};
inline void ilike_model_local_compute(ilike_model_local_estimate &e)
{
  const arma::uword p = e.p, n = e.y.size()/p, M = e.M, hop = e.hop;
  e.omega = arma::linspace(M_PI/double(M), M_PI, M);
  if (e.method != 1)
    stop_in_header("internal: local estimate method " + std::to_string(e.method) + ".");
  {
    const arma::uword L = arma::uword(e.a);
    if ((L < 2) || (L > n))
      stop_in_header("local_whittle: short_time(window = " + std::to_string(L) + ") needs a window of 2 to " + std::to_string(n) +
                 " samples (the signal's length).");
    const arma::uword rows = (n - L)/hop + 1;
    e.I.zeros(rows, (p == 1) ? M : 2*p*p*M);
    arma::colvec h(L, arma::fill::ones);
    if (e.b > 0.5)
      for (arma::uword j = 0; j < L; ++j)
        h(j) = 0.5*(1.0 - std::cos(2.0*M_PI*(double(j) + 0.5)/double(L)));
    const double norm = 2.0*M_PI*arma::accu(h % h);
    arma::mat C(L, M), S(L, M);
    for (arma::uword j = 0; j < L; ++j)
      for (arma::uword k = 0; k < M; ++k)
      {
        C(j, k) = h(j)*std::cos(e.omega(k)*double(j));
        S(j, k) = h(j)*std::sin(e.omega(k)*double(j));
      }
    if (p > 1)
    {
      // (WH-F) several series: y held column by column (n x p)
      const arma::mat Y(e.y.data(), n, p);
      arma::mat packed(p, 2*p*M);
      for (arma::uword r = 0; r < rows; ++r)
      {
        arma::mat W = Y.rows(r*hop, r*hop + L - 1);
        W.each_row() -= arma::mean(W, 0);
        const arma::mat re = C.t()*W, im = S.t()*W;  // row k: Re and -Im of d_k'
        for (arma::uword k = 0; k < M; ++k)
        {
          const arma::colvec ak = re.row(k).t(), bk = im.row(k).t();
          // d_k = a - i b: d d* = a a' + b b' + i (a b' - b a')
          packed.cols(2*p*k, 2*p*k + p - 1) = (ak*ak.t() + bk*bk.t())/norm;
          packed.cols(2*p*k + p, 2*p*k + 2*p - 1) = (ak*bk.t() - bk*ak.t())/norm;
        }
        e.I.row(r) = arma::vectorise(packed).t();
      }
      return;
    }
    arma::colvec window(L);
    for (arma::uword r = 0; r < rows; ++r)
    {
      const arma::uword first = r*hop;
      for (arma::uword j = 0; j < L; ++j)
        window(j) = e.y[first + j];
      window -= arma::mean(window);
      const arma::rowvec re = window.t()*C, im = window.t()*S;
      e.I.row(r) = (re % re + im % im)/norm;
    }
  }
}
// the grid pi k/M, k = 1..M, of a factor whose estimate the filter carries
inline const arma::colvec &ilike_model_local_grid(arma::uword M)
{
  thread_local arma::colvec grid;
  if (grid.n_elem != M)
    grid = ilike::RecursiveSpectrum::grid(M);
  return grid;
}
inline const ilike_model_local_estimate &ilike_model_local_spectrum(const arma::mat &y, int method, double a, double b, double M, double hop)
{
  thread_local std::vector<ilike_model_local_estimate> cache;
  // one series (a vector), or several (WH-F: one column each, one row per sample)
  const arma::uword p = ((y.n_rows > 1) && (y.n_cols > 1)) ? y.n_cols : 1;
  const arma::uword n = y.n_elem;
  for (ilike_model_local_estimate &e : cache)
  {
    if ((e.method != method) || (e.a != a) || (e.b != b) || (double(e.M) != M) || (double(e.hop) != hop) || (e.y.size() != n) || (e.p != p))
      continue;
    if ((e.address == y.memptr()) && (n > 0) && (e.y[0] == y(0)) && (e.y[n/2] == y(n/2)) && (e.y[n - 1] == y(n - 1)))
      return e;
    if (std::equal(e.y.begin(), e.y.end(), y.memptr()))
    {
      e.address = y.memptr();
      return e;
    }
  }
  if ((M < 1.0) || (M != std::floor(M)))
    stop_in_header("local_whittle: frequencies = M is a whole number of at least 1.");
  if ((hop < 1.0) || (hop != std::floor(hop)))
    stop_in_header("local_whittle: hop is a whole number of samples, at least 1.");
  if (n < 2)
    stop_in_header("local_whittle: the signal has " + std::to_string(n) + " values.");
  if (y.has_nonfinite())
    stop_in_header("local_whittle: the signal has missing or infinite values.");
  ilike_model_local_estimate e;
  e.method = method;
  e.a = a;
  e.b = b;
  e.M = arma::uword(M);
  e.hop = arma::uword(hop);
  e.p = p;
  e.y.assign(y.memptr(), y.memptr() + n);
  e.address = y.memptr();
  ilike_model_local_compute(e);
  if (cache.size() >= 4)
    cache.erase(cache.begin());
  cache.push_back(std::move(e));
  return cache.back();
}
// the row of a filter time, with a message if the filter runs past the estimate
inline arma::rowvec ilike_model_local_row(const ilike_model_local_estimate &e, double index, const char *start)
{
  if ((index < 0.0) || (index >= double(e.I.n_rows)))
    stop_in_header(std::string("local_whittle: the filter's time ") + std::to_string((long)index) + " has no spectral estimate: the signal of " +
               std::to_string(e.y.size()/e.p) + " samples gives " + std::to_string(e.I.n_rows) + " (times 0 to " +
               std::to_string((long)e.I.n_rows - 1) + ", the estimate at sample " + start + " + time × hop), so the last index of ssm(…) is at most " +
               std::to_string((long)e.I.n_rows - 1) + ".");
  return e.I.row(arma::uword(index));
}
// the estimate at a filter time as the term reads it: a row of M for one
// series, the p x 2pM packing for several
inline arma::mat ilike_model_local_matrix(const ilike_model_local_estimate &e, double index, const char *start)
{
  const arma::rowvec row = ilike_model_local_row(e, index, start);
  if (e.p == 1)
    return arma::mat(row);
  return arma::reshape(row, e.p, 2*e.p*e.M);
}
// a sum of Lorentzian peaks plus a floor: c + sum_j a_j/(1 + (w - mu_j)^2/v_j)
inline arma::colvec ilike_model_lorentzian(const arma::colvec &omega, const arma::mat &a_in, const arma::mat &mu_in, const arma::mat &v_in, double c)
{
  const arma::colvec a = arma::vectorise(a_in), mu = arma::vectorise(mu_in), v = arma::vectorise(v_in);
  if ((a.n_elem != mu.n_elem) || (a.n_elem != v.n_elem))
    stop_in_header("lorentzian(a, mu, v, c): a, mu and v have one value per peak, so the same length (here " + std::to_string(a.n_elem) + ", " +
               std::to_string(mu.n_elem) + " and " + std::to_string(v.n_elem) + ").");
  arma::colvec f(omega.n_elem, arma::fill::value(c));
  for (arma::uword j = 0; j < a.n_elem; ++j)
    f += a(j)/(1.0 + arma::square(omega - mu(j))/v(j));
  return f;
}
inline arma::colvec ilike_model_arma_spectrum_grid(const arma::colvec &omega, const arma::mat &phi, const arma::mat &theta, double s2)
{
  const arma::colvec p = arma::vectorise(phi), t = arma::vectorise(theta);
  arma::colvec f(omega.n_elem), d1, d2;
  for (arma::uword k = 0; k < omega.n_elem; ++k)
    f(k) = ilike_model_arma_spectrum(omega(k), p, t, s2, false, d1, d2);
  return f;
}
// (WH stage 3) the spectrum of a linear SDE sampled every dt and observed
// through H with noise of variance R (ilike_spectral.h), at the frequencies
inline arma::colvec ilike_model_sde_spectrum_grid(const arma::colvec &omega, const arma::mat &A, const arma::mat &S, const arma::mat &H,
                                                  const arma::mat &R, double dt)
{
  return ilike::sampled_sde_spectrum(omega, A, S, H, R, dt);
}
// (WH-B) the discrete Fourier transforms of p series (a vector: one series;
// an n x p matrix: one row per time) at the Fourier frequencies w_k = 2 pi k/n,
// k = 1..floor(n/2), with the terms' weights (1/2 at n/2): kept per thread
// for the last series seen
struct ilike_model_dft_values
{
  std::vector<double> y;
  arma::uword rows = 0, columns = 0;
  arma::cx_mat D;
  arma::colvec omega, c;
  arma::rowvec mean;
  double n = 0.0;
};
inline const ilike_model_dft_values &ilike_model_dft(const arma::mat &y_in)
{
  thread_local ilike_model_dft_values cache;
  if ((cache.rows == y_in.n_rows) && (cache.columns == y_in.n_cols) && std::equal(cache.y.begin(), cache.y.end(), y_in.memptr()))
    return cache;
  const arma::mat y = ((y_in.n_rows == 1) || (y_in.n_cols == 1)) ? arma::mat(arma::vectorise(y_in)) : y_in;
  const arma::uword n = y.n_rows;
  if (n < 3)
    stop_in_header("whittle: the series has " + std::to_string(n) + " times; at least 3 are needed.");
  if (y.has_nonfinite())
    stop_in_header("whittle: the series has missing or infinite values.");
  const arma::cx_mat Y = arma::fft(y);
  const arma::uword m = n/2;
  cache.D = Y.rows(1, m);
  cache.omega.set_size(m);
  cache.c.ones(m);
  for (arma::uword k = 1; k <= m; ++k)
  {
    cache.omega(k - 1) = 2.0*M_PI*double(k)/double(n);
    if (2*k == n)
      cache.c(k - 1) = 0.5;
  }
  cache.mean = arma::mean(y, 0);
  cache.n = double(n);
  cache.rows = y_in.n_rows;
  cache.columns = y_in.n_cols;
  cache.y.assign(y_in.memptr(), y_in.memptr() + y_in.n_elem);
  return cache;
}
// y ~ whittle(sde_spectrum(…)): the Whittle log-likelihood of one series or of
// p series (ilike::sde_whittle, exact derivatives with gradient); with a mean
// mu (a number, or one per series) the zero frequency is kept with weight 1/2,
// its transform n (ybar - mu), so its derivative in mu is n P_0^{-1} (ybar - mu)
inline double ilike_model_sde_whittle(const arma::mat &y, const arma::mat &A, const arma::mat &S, const arma::mat &H, const arma::mat &R, double dt,
                                      bool with_mean, const arma::mat &mu, bool gradient,
                                      arma::mat &dA, arma::mat &dS, arma::mat &dH, arma::mat &dR, double &ddt, arma::mat *dmu)
{
  const ilike_model_dft_values &v = ilike_model_dft(y);
  if (!with_mean)
    return ilike::sde_whittle(v.D, v.omega, v.c, v.n, A, S, H, R, dt, gradient, dA, dS, dH, dR, ddt);
  const arma::uword p = v.D.n_cols;
  if ((mu.n_elem != 1) && (mu.n_elem != p))
    stop_in_header("whittle(…, mean = mu): mu is a number, or one mean per series (" + std::to_string(p) + ").");
  const arma::rowvec m = (mu.n_elem == 1) ? arma::rowvec(p, arma::fill::value(mu(0))) : arma::rowvec(arma::vectorise(mu).t());
  const arma::rowvec e = v.mean - m;
  const arma::cx_mat D = arma::join_cols(arma::cx_mat(v.n*e, arma::zeros<arma::rowvec>(p)), v.D);
  const arma::colvec omega = arma::join_cols(arma::colvec(1, arma::fill::zeros), v.omega);
  const arma::colvec c = arma::join_cols(arma::colvec(1, arma::fill::value(0.5)), v.c);
  const double value = ilike::sde_whittle(D, omega, c, v.n, A, S, H, R, dt, gradient, dA, dS, dH, dR, ddt);
  if (gradient && (dmu != nullptr))
  {
    // P_0 = H (I - Phi)^{-1} Q (I - Phi)^{-T} H' + R
    arma::mat Phi, Q;
    ilike::ou_step(A, S, dt, Phi, Q);
    const arma::mat Hm = ilike::sde_observation(H, A.n_rows);
    const arma::mat G = Hm*arma::inv(arma::eye(A.n_rows, A.n_rows) - Phi);
    const arma::mat P0 = G*Q*G.t() + ilike::sde_noise(R, p);
    const arma::colvec g = v.n*arma::solve(P0, arma::colvec(e.t()));
    *dmu = (mu.n_elem == 1) ? arma::mat(1, 1, arma::fill::value(arma::accu(g))) : arma::mat(arma::reshape(g, mu.n_rows, mu.n_cols));
  }
  return value;
}
inline double ilike_model_dwhittle_sde(const arma::mat &y, const arma::mat &A, const arma::mat &S, const arma::mat &H, const arma::mat &R, double dt,
                                       bool with_mean = false, const arma::mat &mu = arma::mat(1, 1, arma::fill::zeros))
{
  arma::mat a, b, c, d;
  double e;
  return ilike_model_sde_whittle(y, A, S, H, R, dt, with_mean, mu, false, a, b, c, d, e, nullptr);
}
// the local Whittle term: -w sum_k [log 2 pi f_k + I_k/f_k]
inline double ilike_model_local_whittle(const arma::rowvec &I, const arma::colvec &f, double w)
{
  if (f.n_elem != I.n_elem)
    stop_in_header("local_whittle: the spectrum has " + std::to_string(f.n_elem) + " values and the frequency grid " + std::to_string(I.n_elem) +
               "; a spectrum written in C++ returns its value at each frequency it is given.");
  double value = 0.0;
  for (arma::uword k = 0; k < f.n_elem; ++k)
  {
    if (!(f(k) > 0.0) || !std::isfinite(f(k)))
      return -std::numeric_limits<double>::infinity();
    value -= std::log(2.0*M_PI*f(k)) + I(k)/f(k);
  }
  return w*value;
}
// (WH-E) a spectrum as p x p x M cross-spectral matrices: one series' values,
// or the matrices themselves
inline arma::cx_cube ilike_model_as_cube(const arma::mat &f)
{
  const arma::colvec v = arma::vectorise(f);
  arma::cx_cube c(1, 1, v.n_elem);
  for (arma::uword k = 0; k < v.n_elem; ++k)
    c(0, 0, k) = v(k);
  return c;
}
inline arma::cx_cube ilike_model_as_cube(const arma::cx_cube &f) { return f; }
inline arma::cx_cube ilike_model_as_cube(const arma::cube &f) { return arma::cx_cube(f, arma::zeros<arma::cube>(arma::size(f))); }
// the local Whittle term for one series (I a row of M) or for p (I the p x p
// estimates packed as p x 2pM, Re and Im side by side):
// -w sum_k [log det 2 pi f_k + tr(f_k^{-1} I_k)]
inline double ilike_model_local_whittle_any(const arma::mat &I, const arma::cx_cube &f, double w)
{
  const arma::uword p = I.n_rows;
  if (f.n_rows != p)
    stop_in_header("local_whittle: the signal has " + std::to_string(p) + " series and the spectrum gives " + std::to_string(f.n_rows) +
               (f.n_rows == 1 ? " (ar_spectrum, arma_spectrum and lorentzian are spectra of one series; for several use sde_spectrum(…) with "
                                "observe of one row per series, or a C++ spectrum returning an arma::cx_cube of p x p x M)."
                              : " (sde_spectrum's observe has one row per series)."));
  if (p == 1)
  {
    arma::colvec g(f.n_slices);
    for (arma::uword k = 0; k < f.n_slices; ++k)
      g(k) = std::real(f(0, 0, k));
    return ilike_model_local_whittle(arma::rowvec(I), g, w);
  }
  const arma::uword M = I.n_cols/(2*p);
  if ((f.n_cols != p) || (f.n_slices != M))
    stop_in_header("local_whittle: the spectrum gives " + std::to_string(f.n_rows) + " x " + std::to_string(f.n_cols) + " matrices at " +
               std::to_string(f.n_slices) + " frequencies, and the frequency grid has " + std::to_string(M) + " for " + std::to_string(p) + " series.");
  double value = 0.0;
  for (arma::uword k = 0; k < M; ++k)
  {
    const arma::cx_mat Ik(I.cols(2*p*k, 2*p*k + p - 1), I.cols(2*p*k + p, 2*p*k + 2*p - 1));
    arma::cx_mat F = f.slice(k);
    F = 0.5*(F + F.t());
    if (!F.is_finite())
      return -std::numeric_limits<double>::infinity();
    arma::cx_mat L;
    if (!arma::chol(L, F, "lower"))
      return -std::numeric_limits<double>::infinity();
    double logdet = 0.0;
    for (arma::uword j = 0; j < p; ++j)
      logdet += 2.0*std::log(std::real(L(j, j)));
    const arma::cx_mat X = arma::solve(arma::trimatu(L.t()), arma::solve(arma::trimatl(L), Ik));
    value -= double(p)*std::log(2.0*M_PI) + logdet + std::real(arma::trace(X));
  }
  return w*value;
}
// a linear SDE's spectrum at the grid: one series' values, or the
// cross-spectral matrices for an observe of several rows
inline arma::cx_cube ilike_model_sde_spectrum_cube(const arma::colvec &omega, const arma::mat &A, const arma::mat &S, const arma::mat &H,
                                                   const arma::mat &R, double dt)
{
  if (ilike::sde_observation(H, A.n_rows).n_rows == 1)
    return ilike_model_as_cube(arma::mat(ilike::sampled_sde_spectrum(omega, A, S, H, R, dt)));
  return ilike::sampled_sde_spectrum_matrix(omega, A, S, H, R, dt);
}

}

#endif
