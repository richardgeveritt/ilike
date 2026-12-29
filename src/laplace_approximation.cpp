#include <algorithm>
#include "hooks.h"
#include <cmath>
#include "laplace_approximation.h"
#include "stochastic_approximation.h"
#include "transform.h"

namespace ilike
{

// (C558) helpers for an exact constraint A z = e
namespace
{
  // the nearest point of {A z = e}
  arma::colvec onto_constraint(const arma::mat &A, const arma::colvec &e, const arma::colvec &z)
  {
    if (A.n_rows == 0)
      return z;
    return z - A.t()*arma::solve(A*A.t(), A*z - e);
  }
  // g's part along {A z = e} (its stationarity there is this being 0)
  arma::colvec along_constraint(const arma::mat &A, const arma::colvec &g)
  {
    if (A.n_rows == 0)
      return g;
    return g - A.t()*arma::solve(A*A.t(), A*g);
  }
  // Newton's step on {A z = e} from X = P_c^-1 [g, A'], P_c = P + A'A (which
  // is P on the constraint's directions): the step P_c^-1 g corrected by
  // kriging, -W (A W)^-1 A P_c^-1 g with W = P_c^-1 A', so that A step = 0
  arma::colvec constrained_step(const arma::mat &A, const arma::mat &X)
  {
    const arma::colvec step = X.col(0);
    if (A.n_rows == 0)
      return step;
    const arma::mat W = X.cols(1, X.n_cols - 1);
    return step - W*arma::solve(A*W, A*step);
  }
  // L with L L' = S, S positive semidefinite (singular when conditioned)
  arma::mat semidefinite_root(const arma::mat &S)
  {
    arma::colvec values;
    arma::mat vectors;
    if (!arma::eig_sym(values, vectors, 0.5*(S + S.t())))
      ilike::stop("Laplace: the eigenvalues of the conditioned covariance could not be found.");
    const double top = std::max(values.max(), 0.0);
    for (arma::uword i = 0; i < values.n_elem; ++i)
    {
      if (values(i) < -1e-8*std::max(top, 1.0))
        ilike::stop("Laplace: the conditioned covariance is not positive semidefinite.");
      values(i) = (values(i) > 0.0) ? std::sqrt(values(i)) : 0.0;
    }
    return vectors*arma::diagmat(values);
  }
}

namespace
{
// (C559, I4) Takahashi's recurrences: Z = P_perm^-1 on the pattern of L, the
// factor of the permuted precision, P_perm = L L' (L D^-1/2 unit lower,
// D = diag(L)^2), L compressed; Z is aligned with L's values
std::vector<double> takahashi(const Eigen::SparseMatrix<double> &L)
{
  const int n = int(L.cols());
  const int* outer = L.outerIndexPtr();
  const int* inner = L.innerIndexPtr();
  const double* value = L.valuePtr();
  std::vector<double> Z(L.nonZeros(), 0.0);
  for (int i = 0; i < n; ++i)
    if ((outer[i] == outer[i + 1]) || (inner[outer[i]] != i))
      ilike::stop("Laplace: the sparse factor has no diagonal entry first in a column.");
  // Z(r, c), r and c both on the factor's pattern of a later column
  auto at = [&](int r, int c) -> double {
    if (r < c)
      std::swap(r, c);
    const int* begin = inner + outer[c];
    const int* end = inner + outer[c + 1];
    const int* found = std::lower_bound(begin, end, r);
    if ((found == end) || (*found != r))
      ilike::stop("Laplace: selected inversion needs an entry off the factor's pattern.");
    return Z[found - inner];
  };
  // Takahashi, from the last column back: with l_k = L(k, i)/L(i, i) for the
  // rows k > i of column i,
  //   Z(j, i) = -sum_k l_k Z(k, j)        (j a row of column i)
  //   Z(i, i) = 1/L(i, i)^2 - sum_k l_k Z(k, i)
  for (int i = n - 1; i >= 0; --i)
  {
    const int start = outer[i], stop = outer[i + 1];
    const double d = value[start];
    for (int p = start + 1; p < stop; ++p)
    {
      double sum = 0.0;
      for (int q = start + 1; q < stop; ++q)
        sum += (value[q]/d)*at(inner[q], inner[p]);
      Z[p] = -sum;
    }
    double sum = 0.0;
    for (int q = start + 1; q < stop; ++q)
      sum += (value[q]/d)*Z[q];
    Z[start] = 1.0/(d*d) - sum;
  }
  return Z;
}
}

arma::colvec selected_variances(const Eigen::SimplicialLLT<Eigen::SparseMatrix<double>> &llt, const arma::mat &U, const arma::mat &A)
{
  typedef Eigen::SparseMatrix<double> Sparse;
  Sparse L = llt.matrixL();
  L.makeCompressed();
  const int n = int(L.cols());
  const int* outer = L.outerIndexPtr();
  const std::vector<double> Z = takahashi(L);
  // back to the model's order: P_perm = Perm P Perm', so element j of the
  // field is row indices(j) of the permuted matrix
  const Eigen::VectorXi &indices = llt.permutationP().indices();
  arma::colvec variances(n);
  for (int j = 0; j < n; ++j)
    variances(j) = Z[outer[indices(j)]];
  auto solve = [&](const arma::mat &B) {
    Eigen::Map<const Eigen::MatrixXd> rhs(B.memptr(), B.n_rows, B.n_cols);
    Eigen::MatrixXd solution = llt.solve(rhs);
    return arma::mat(solution.data(), solution.rows(), solution.cols());
  };
  // (P + U U')^-1 = P^-1 - V C^-1 V', V = P^-1 U, C = I + U'V
  arma::mat V, C;
  if (U.n_cols > 0)
  {
    V = solve(U);
    C = arma::eye(U.n_cols, U.n_cols) + U.t()*V;
    variances = variances - arma::sum(V % arma::solve(C, V.t()).t(), 1);
  }
  // conditioned: minus diag(W (A W)^-1 W'), W = (P + U U')^-1 A'
  if (A.n_rows > 0)
  {
    arma::mat W = solve(A.t());
    if (U.n_cols > 0)
      W = W - V*arma::solve(C, U.t()*W);
    variances = variances - arma::sum(W % arma::solve(arma::mat(A*W), W.t()).t(), 1);
  }
  return variances;
}

arma::colvec LaplaceApproximation::gradient_at(const LaplaceTarget &target, const arma::colvec &z)
{
  if (!this->numeric_gradient)
    return target.gradient(z);
  const arma::uword d = z.n_elem;
  arma::colvec g(d);
  // (steps larger than for an exact function: the log target may itself be
  // an approximation with noise of order 1e-7, an inner Laplace
  // approximation's log determinant, C556)
  for (arma::uword j = 0; j < d; ++j)
  {
    const double h = 1e-3*std::max(1.0, std::fabs(z(j)));
    arma::colvec plus = z, minus = z;
    plus(j) += h;
    minus(j) -= h;
    g(j) = (target.log(plus) - target.log(minus))/(2.0*h);
  }
  return g;
}

arma::mat LaplaceApproximation::hessian_at(const LaplaceTarget &target, const arma::colvec &z)
{
  arma::mat H;
  if (this->numeric_gradient)
  {
    // second differences of log pi (h larger than the gradient's: the error
    // from rounding grows as 1/h^2)
    this->hessian_by_differences = true;
    const arma::uword d = z.n_elem;
    H.zeros(d, d);
    const double f0 = target.log(z);
    arma::colvec h(d);
    for (arma::uword j = 0; j < d; ++j)
      h(j) = 1e-2*std::max(1.0, std::fabs(z(j)));
    for (arma::uword i = 0; i < d; ++i)
      for (arma::uword j = i; j < d; ++j)
      {
        if (i == j)
        {
          arma::colvec plus = z, minus = z;
          plus(i) += h(i);
          minus(i) -= h(i);
          H(i, i) = (target.log(plus) - 2.0*f0 + target.log(minus))/(h(i)*h(i));
        }
        else
        {
          arma::colvec pp = z, pm = z, mp = z, mm = z;
          pp(i) += h(i); pp(j) += h(j);
          pm(i) += h(i); pm(j) -= h(j);
          mp(i) -= h(i); mp(j) += h(j);
          mm(i) -= h(i); mm(j) -= h(j);
          H(i, j) = H(j, i) = (target.log(pp) - target.log(pm) - target.log(mp) + target.log(mm))/(4.0*h(i)*h(j));
        }
      }
    return H;
  }
  if (target.hessian && target.hessian(z, H))
    return 0.5*(H + H.t());
  // central differences of the gradient
  this->hessian_by_differences = true;
  const arma::uword d = z.n_elem;
  H.zeros(d, d);
  for (arma::uword j = 0; j < d; ++j)
  {
    const double h = 1e-5*std::max(1.0, std::fabs(z(j)));
    arma::colvec plus = z, minus = z;
    plus(j) += h;
    minus(j) -= h;
    H.col(j) = (this->gradient_at(target, plus) - this->gradient_at(target, minus))/(2.0*h);
  }
  return 0.5*(H + H.t());
}

// (I3b, C556) Newton's method with sparse Hessians: P = -H factored by a
// sparse Cholesky (a multiple of the identity added until it is positive
// definite, for the steps only), the step P^-1 g halved until log pi rises;
// at the end log|P| from the factor, and the dense covariance when small
void LaplaceApproximation::fit_sparse(const LaplaceTarget &target, const arma::colvec &z0, double tolerance, size_t max_iterations)
{
  typedef Eigen::SparseMatrix<double> Sparse;
  const arma::uword d = z0.n_elem;
  arma::colvec z = z0;
  double f = target.log(z);
  if (!std::isfinite(f))
    ilike::stop("Laplace: the log target is not finite at the starting point.");
  const arma::mat &A = target.constraint;
  const arma::uword k = A.n_rows;
  if (k > 0)
  {
    z = onto_constraint(A, target.constraint_value, z);
    f = target.log(z);
    if (!std::isfinite(f))
      ilike::stop("Laplace: the log target is not finite at the starting point on the constraint.");
  }
  arma::colvec g = target.gradient(z);
  // the low-rank part U U' added to P: the soft term's u (part of the
  // Hessian) and the constraint's A' (P_c = P + A'A, which changes nothing
  // along the constraint, and makes P_c definite where P is only so there)
  arma::mat U;
  if (target.rank_one.n_elem > 0)
    U = arma::mat(target.rank_one);
  if (k > 0)
    U = (U.n_cols > 0) ? arma::mat(arma::join_rows(U, A.t())) : arma::mat(A.t());
  // (P + U U')^-1 B by Woodbury from P's factor; log|I + U'P^-1 U| added to
  // *log_det when given (the determinant lemma)
  auto solve_with = [&](Eigen::SimplicialLLT<Sparse> &llt, const arma::mat &B, arma::mat &X, double* log_det) -> bool {
    auto apply = [&](const arma::mat &R) {
      Eigen::Map<const Eigen::MatrixXd> rhs(R.memptr(), R.n_rows, R.n_cols);
      Eigen::MatrixXd solution = llt.solve(rhs);
      return arma::mat(solution.data(), solution.rows(), solution.cols());
    };
    X = apply(B);
    if (U.n_cols > 0)
    {
      const arma::mat W = apply(U);
      const arma::mat C = arma::eye(U.n_cols, U.n_cols) + U.t()*W;
      X = X - W*arma::solve(C, U.t()*X);
      if (log_det != NULL)
      {
        double value, sign;
        arma::log_det(value, sign, C);
        *log_det += value;
      }
    }
    return X.is_finite();
  };
  auto right_side = [&](const arma::colvec &gradient) {
    return (k > 0) ? arma::mat(arma::join_rows(gradient, A.t())) : arma::mat(gradient);
  };
  Sparse identity(d, d);
  identity.setIdentity();
  this->converged = false;
  this->iterations = 0;
  while (this->iterations < max_iterations)
  {
    if (!g.is_finite())
      ilike::stop("Laplace: the gradient of the log target is not finite.");
    if (arma::norm(along_constraint(A, g)) < tolerance)
    {
      this->converged = true;
      break;
    }
    Sparse H;
    target.sparse_hessian(z, H);
    Sparse P = -H;
    arma::mat X;
    double shift = 0.0;
    while (true)
    {
      Eigen::SimplicialLLT<Sparse> llt(P + shift*identity);
      if ((llt.info() == Eigen::Success) && solve_with(llt, right_side(g), X, NULL))
        break;
      shift = (shift == 0.0) ? 1e-8*std::max(1.0, Eigen::VectorXd(P.diagonal()).cwiseAbs().maxCoeff()) : 10.0*shift;
      if (shift > 1e12)
        ilike::stop("Laplace: the Hessian of the log target is not finite.");
    }
    const arma::colvec step = constrained_step(A, X);
    // (E) the shared backtracking search, with its test "the log target
    // rises" (c1 = 0, up to 1e-12 |f|)
    double t = 1.0, f_new = -arma::datum::inf;
    int halvings = 0;
    arma::colvec z_new;
    auto trial = [&](double s) { z_new = onto_constraint(A, target.constraint_value, z + s*step); return target.log(z_new); };
    if (!backtracking_search(trial, f, 0.0, 0.0, 1e-12*std::fabs(f), t, f_new, halvings))
      break;
    z = z_new;
    f = f_new;
    g = target.gradient(z);
    this->iterations = this->iterations + 1;
  }
  this->gradient_norm = arma::norm(along_constraint(A, g));
  if (this->gradient_norm < tolerance)
    this->converged = true;
  Sparse H;
  target.sparse_hessian(z, H);
  this->precision = -H;
  this->factor = std::make_shared<Eigen::SimplicialLLT<Sparse>>(this->precision);
  Eigen::SimplicialLLT<Sparse> &llt = *this->factor;
  // ((C587) with a low-rank part, P may be singular on its own: the caller's
  // dense route can then still work)
  if ((llt.info() != Eigen::Success) && (U.n_cols > 0))
    ilike::stop("Laplace (sparse route): the precision without its low-rank part (soft sum-to-zero terms, exact constraints) is not "
               "definite, which the sparse route cannot use (ilike_sparse_singular).");
  if (llt.info() != Eigen::Success)
    ilike::stop("Laplace: the Hessian of the log target at the mode is not negative definite, so there is no Gaussian "
               "approximation there (the mode may not have been reached: try more iterations, or another start; with an "
               "exact constraint, every connected part of the field needs data).");
  // log|P_c| = 2 sum log diag(L) + log|I + U'P^-1 U| (the determinant lemma);
  // with the constraint, the covariance on {A z = e} has
  // log|Sigma| = -log|P_c| - log|A P_c^-1 A'| (against the point mass at A z = e)
  Sparse L = llt.matrixL();
  double log_det_precision = 0.0;
  // (C587) the Woodbury form needs P (the sparse part, without the low-rank
  // part U U') itself definite: a pivot near 0 (P singular, e.g. two intrinsic
  // fields seen by the data only through their sum, made definite only by a
  // soft or exact constraint) gives wrong numbers silently; refused here (the
  // caller may use the dense route instead)
  {
    double smallest = arma::datum::inf, largest = 0.0;
    for (int c = 0; c < L.outerSize(); ++c)
    {
      const double pivot = L.coeff(c, c)*L.coeff(c, c);
      smallest = std::min(smallest, pivot);
      largest = std::max(largest, pivot);
    }
    if ((U.n_cols > 0) && !(smallest > 1e-10*largest))
      ilike::stop("Laplace (sparse route): the precision without its low-rank part (soft sum-to-zero terms, exact constraints) is singular, "
                 "which the sparse route cannot use (ilike_sparse_singular).");
  }
  for (int c = 0; c < L.outerSize(); ++c)
    log_det_precision += 2.0*std::log(L.coeff(c, c));
  arma::mat W;
  if (k > 0)
  {
    solve_with(llt, A.t(), W, &log_det_precision);
    double value, sign;
    arma::log_det(value, sign, arma::mat(A*W));
    log_det_precision += value;
  }
  else if (U.n_cols > 0)
  {
    arma::mat unused;
    solve_with(llt, U, unused, &log_det_precision);
  }
  this->mode = z;
  this->log_target = f;
  this->log_det_covariance = -log_det_precision;
  this->log_evidence = f + 0.5*double(d - k)*std::log(2.0*M_PI) + 0.5*this->log_det_covariance;
  this->sparse_used = true;
  this->dense_precision.reset();
  this->constraint_count = k;
  this->low_rank = U;
  this->constraint_rows = A;
  if (d <= this->dense_limit)
  {
    arma::mat inverse;
    solve_with(llt, arma::eye(d, d), inverse, NULL);
    if (k > 0)
      inverse = inverse - W*arma::solve(arma::mat(A*W), W.t());
    this->covariance = 0.5*(inverse + inverse.t());
    this->chol_lower.reset();
    this->factor.reset();
  }
  else
  {
    // (I4) the factor and the low-rank part kept, for Sigma b and Sigma's
    // entries; (C561) and for draws, with the Woodbury and kriging pieces
    this->low_rank = U;
    this->constraint_rows = A;
    this->woodbury_V.reset();
    this->woodbury_C.reset();
    this->kriging_W.reset();
    auto solve = [&](const arma::mat &B) {
      Eigen::Map<const Eigen::MatrixXd> rhs(B.memptr(), B.n_rows, B.n_cols);
      Eigen::MatrixXd solution = llt.solve(rhs);
      return arma::mat(solution.data(), solution.rows(), solution.cols());
    };
    if (U.n_cols > 0)
    {
      this->woodbury_V = solve(U);
      this->woodbury_C = arma::eye(U.n_cols, U.n_cols) + U.t()*this->woodbury_V;
    }
    if (k > 0)
    {
      this->kriging_W = solve(A.t());
      if (U.n_cols > 0)
        this->kriging_W = this->kriging_W - this->woodbury_V*arma::solve(this->woodbury_C, U.t()*this->kriging_W);
    }
    // (C559) too large for the dense covariance: the variances by selected inversion
    this->covariance.reset();
    this->chol_lower.reset();
    this->variances = selected_variances(llt, U, A);
  }
  if (d <= this->dense_limit)
    this->variances = this->covariance.diag();
  this->constrained = (k > 0);
}

arma::colvec LaplaceApproximation::covariance_times(const arma::colvec &b) const
{
  if (this->covariance.n_elem > 0)
    return this->covariance*b;
  if (this->factor == NULL)
    ilike::stop("Laplace: no covariance has been made.");
  const Eigen::SimplicialLLT<Eigen::SparseMatrix<double>> &llt = *this->factor;
  auto solve = [&](const arma::mat &B) {
    Eigen::Map<const Eigen::MatrixXd> rhs(B.memptr(), B.n_rows, B.n_cols);
    Eigen::MatrixXd solution = llt.solve(rhs);
    return arma::mat(solution.data(), solution.rows(), solution.cols());
  };
  const arma::mat &U = this->low_rank, &A = this->constraint_rows;
  // (P + U U')^-1 by Woodbury, then conditioned on A z = e (kriging), with
  // V, C and W made at the fit
  arma::colvec y = solve(arma::mat(b));
  if (U.n_cols > 0)
    y = y - this->woodbury_V*arma::solve(this->woodbury_C, U.t()*y);
  if (A.n_rows > 0)
    y = y - this->kriging_W*arma::solve(arma::mat(A*this->kriging_W), A*y);
  return y;
}

arma::colvec LaplaceApproximation::covariance_entries(const std::vector<arma::uword> &rows, const std::vector<arma::uword> &columns) const
{
  arma::colvec entries(rows.size());
  if (this->covariance.n_elem > 0)
  {
    for (size_t i = 0; i < rows.size(); ++i)
      entries(i) = this->covariance(rows[i], columns[i]);
    return entries;
  }
  if (this->factor == NULL)
    ilike::stop("Laplace: no covariance has been made.");
  typedef Eigen::SparseMatrix<double> Sparse;
  const Eigen::SimplicialLLT<Sparse> &llt = *this->factor;
  Sparse L = llt.matrixL();
  L.makeCompressed();
  const int* outer = L.outerIndexPtr();
  const int* inner = L.innerIndexPtr();
  const std::vector<double> Z = takahashi(L);
  const Eigen::VectorXi &indices = llt.permutationP().indices();
  // P^-1 at (a, b): Z at the permuted pair, which the factor's pattern holds
  // when (a, b) is on P's pattern
  for (size_t i = 0; i < rows.size(); ++i)
  {
    int r = indices(int(rows[i])), c = indices(int(columns[i]));
    if (r < c)
      std::swap(r, c);
    const int* begin = inner + outer[c];
    const int* end = inner + outer[c + 1];
    const int* found = std::lower_bound(begin, end, r);
    if ((found == end) || (*found != r))
      ilike::stop("Laplace: an entry of the covariance off the factor's pattern was asked for.");
    entries(i) = Z[found - inner];
  }
  const arma::mat &U = this->low_rank, &A = this->constraint_rows;
  // the corrections, as selected_variances's: - V C^-1 V' (Woodbury), then
  // - W (A W)^-1 W' (kriging), entry by entry (V, C and W made at the fit)
  if (U.n_cols > 0)
  {
    const arma::mat &V = this->woodbury_V;
    const arma::mat VC = V*arma::inv(this->woodbury_C);
    for (size_t i = 0; i < rows.size(); ++i)
      entries(i) -= arma::dot(VC.row(rows[i]), V.row(columns[i]));
  }
  if (A.n_rows > 0)
  {
    const arma::mat &W = this->kriging_W;
    const arma::mat WM = W*arma::inv(arma::mat(A*W));
    for (size_t i = 0; i < rows.size(); ++i)
      entries(i) -= arma::dot(WM.row(rows[i]), W.row(columns[i]));
  }
  return entries;
}

void LaplaceApproximation::fit(const LaplaceTarget &target, const arma::colvec &z0, double tolerance, size_t max_iterations)
{
  if (target.sparse_hessian)
  {
    this->fit_sparse(target, z0, tolerance, max_iterations);
    return;
  }
  const arma::mat &A = target.constraint;
  const arma::uword k = A.n_rows;
  arma::colvec z = onto_constraint(A, target.constraint_value, z0);
  double f = target.log(z);
  if (!std::isfinite(f))
    ilike::stop("Laplace: the log target is not finite at the starting point.");
  arma::colvec g = this->gradient_at(target, z);
  this->converged = false;
  this->iterations = 0;
  // (L3, dev/algorithms/optimisation.md) an exact gradient but no second
  // derivatives (and no constraint): Newton would make the Hessian by
  // differences of the gradient at every step (d gradients each); L-BFGS
  // (the shared lbfgs_direction and backtracking_search of C567) needs one
  // gradient a step, and the Hessian is made by differences once, at the
  // mode, for the Gaussian below. The same mode and covariance.
  // (only above 10 dimensions: below, Newton with the Hessian by differences
  // costs 2d gradients a step and converges in a few steps, so L-BFGS gains
  // nothing; and INLA's theta keeps Newton, its numbers unchanged)
  bool use_lbfgs = false;
  if (!this->numeric_gradient && (k == 0) && (z.n_elem > 10))
  {
    arma::mat probe;
    use_lbfgs = !(target.hessian && target.hessian(z, probe));
  }
  if (use_lbfgs)
  {
    const arma::uword memory_size = 10, n_z = z.n_elem;
    arma::mat S(n_z, memory_size), Y(n_z, memory_size);
    arma::uword pairs = 0;
    while (this->iterations < max_iterations)
    {
      if (!g.is_finite())
        ilike::stop("Laplace: the gradient of the log target is not finite.");
      if (arma::norm(g) < tolerance)
      {
        this->converged = true;
        break;
      }
      arma::colvec p = (pairs > 0) ? lbfgs_direction(S.cols(0, pairs - 1), Y.cols(0, pairs - 1), g) : arma::colvec(g/std::max(arma::norm(g), 1.0));
      if (!p.is_finite() || !(arma::dot(g, p) > 0.0))
      {
        pairs = 0;
        p = g/std::max(arma::norm(g), 1.0);
      }
      double t = 1.0, f_new = -arma::datum::inf;
      int halvings = 0;
      arma::colvec z_new;
      auto trial = [&](double s) { z_new = z + s*p; return target.log(z_new); };
      if (!backtracking_search(trial, f, arma::dot(g, p), 1e-4, 1e-12*std::fabs(f), t, f_new, halvings))
        break; // no step raises the log target: the mode as far as it can be found
      const arma::colvec g_new = this->gradient_at(target, z_new);
      const arma::colvec s_step = z_new - z, y_step = g - g_new;
      if (arma::dot(s_step, y_step) > 1e-10*arma::norm(s_step)*arma::norm(y_step))
      {
        if (pairs == memory_size)
        {
          S.cols(0, memory_size - 2) = S.cols(1, memory_size - 1);
          Y.cols(0, memory_size - 2) = Y.cols(1, memory_size - 1);
          pairs = memory_size - 1;
        }
        S.col(pairs) = s_step;
        Y.col(pairs) = y_step;
        pairs = pairs + 1;
      }
      z = z_new;
      f = f_new;
      g = g_new;
      this->iterations = this->iterations + 1;
    }
    this->search_by_lbfgs = true;
  }
  while (!use_lbfgs && (this->iterations < max_iterations))
  {
    if (!g.is_finite())
      ilike::stop("Laplace: the gradient of the log target is not finite. The log target may have no mode: in a hierarchical model the joint density grows without "
                 "bound as a scale goes to 0 with its latent variables (integrate them out with integrate x with laplace(…) instead).");
    if (arma::norm(along_constraint(A, g)) < tolerance)
    {
      this->converged = true;
      break;
    }
    // Newton's direction with the curvature made positive definite
    // ((H^2)^1/2 + delta I, the newton move's sqrt map), then halved until
    // the log target rises; (C558) with a constraint, P_c = -H + A'A made
    // definite by a multiple of I, and the step corrected onto the constraint
    arma::mat H = this->hessian_at(target, z);
    arma::colvec step;
    if (k > 0)
    {
      const arma::mat P = -H + A.t()*A;
      arma::mat R;
      double shift = 0.0;
      while (!P.is_finite() || !arma::chol(R, P + shift*arma::eye(arma::size(P))))
      {
        shift = (shift == 0.0) ? 1e-8*std::max(1.0, arma::abs(P.diag()).max()) : 10.0*shift;
        if (!P.is_finite() || (shift > 1e12))
          ilike::stop("Laplace: the Hessian of the log target is not finite.");
      }
      const arma::mat B = arma::join_rows(g, A.t());
      const arma::mat X = arma::solve(arma::trimatu(R), arma::solve(arma::trimatl(R.t()), B));
      step = constrained_step(A, X);
    }
    else if (!curvature_step(-H, g, CurvatureMap::sqrt, 1e-10, step))
      ilike::stop("Laplace: the Hessian of the log target is not finite. The log target may have no mode: in a hierarchical model the joint density grows without "
                 "bound as a scale goes to 0 with its latent variables (integrate them out with integrate x with laplace(…) instead).");
    // (C556) with derivatives by differences the gradient never reaches a
    // tight tolerance (the differences carry the target's noise): stop when
    // the Newton step's predicted gain in log pi is below 1e-8
    if (this->numeric_gradient && (0.5*arma::dot(g, step) < 1e-8))
    {
      this->converged = true;
      break;
    }
    // (E) the shared backtracking search, with its test "the log target
    // rises" (c1 = 0, up to 1e-12 |f|)
    double t = 1.0, f_new = -arma::datum::inf;
    int halvings = 0;
    arma::colvec z_new;
    auto trial = [&](double s) { z_new = onto_constraint(A, target.constraint_value, z + s*step); return target.log(z_new); };
    if (!backtracking_search(trial, f, 0.0, 0.0, 1e-12*std::fabs(f), t, f_new, halvings))
      break; // no step raises the log target: the mode as far as it can be found
    z = z_new;
    f = f_new;
    g = this->gradient_at(target, z);
    this->iterations = this->iterations + 1;
  }
  this->gradient_norm = arma::norm(along_constraint(A, g));
  if (this->gradient_norm < tolerance)
    this->converged = true;
  // the Gaussian at the point reached
  arma::mat precision = -this->hessian_at(target, z);
  this->constrained = (k > 0);
  this->dense_precision = precision;
  this->constraint_count = k;
  if (k > 0)
  {
    // (C558) conditioned on A z = e: Sigma = P_c^-1 - W (A W)^-1 W',
    // W = P_c^-1 A', and log|Sigma| = -log|P_c| - log|A W| (against the
    // point mass at A z = e)
    const arma::mat P = precision + A.t()*A;
    arma::mat R;
    if (!arma::chol(R, P))
      ilike::stop("Laplace: the Hessian of the log target at the mode is not negative definite along the constraint, so there is no "
                 "Gaussian approximation there (every connected part of the field needs data).");
    const arma::mat inverse = arma::inv_sympd(P);
    const arma::mat W = inverse*A.t();
    double value, sign;
    arma::log_det(value, sign, arma::mat(A*W));
    this->mode = z;
    this->log_target = f;
    this->covariance = inverse - W*arma::solve(arma::mat(A*W), W.t());
    this->covariance = 0.5*(this->covariance + this->covariance.t());
    this->chol_lower.reset();
    this->log_det_covariance = -2.0*arma::accu(arma::log(R.diag())) - value;
    this->log_evidence = f + 0.5*double(z.n_elem - k)*std::log(2.0*M_PI) + 0.5*this->log_det_covariance;
    this->variances = this->covariance.diag();
    return;
  }
  arma::mat R;
  if (!arma::chol(R, precision))
    ilike::stop("Laplace: the Hessian of the log target at the mode is not negative definite, so there is no Gaussian "
               "approximation there (the mode may not have been reached: try more iterations, or another start).");
  this->mode = z;
  this->log_target = f;
  this->covariance = arma::inv_sympd(precision);
  this->covariance = 0.5*(this->covariance + this->covariance.t());
  this->chol_lower.reset();
  this->log_det_covariance = -2.0*arma::accu(arma::log(R.diag()));
  this->variances = this->covariance.diag();
  const double d = double(z.n_elem);
  this->log_evidence = f + 0.5*d*std::log(2.0*M_PI) + 0.5*this->log_det_covariance;
}

const arma::mat& LaplaceApproximation::root() const
{
  if (this->chol_lower.n_elem == 0)
  {
    if (this->covariance.n_elem == 0)
      ilike::stop("Laplace: the covariance is not formed (more than dense_limit elements), so the Gaussian cannot be drawn from.");
    this->chol_lower = this->constrained ? semidefinite_root(this->covariance) : arma::mat(arma::chol(this->covariance, "lower"));
  }
  return this->chol_lower;
}

arma::colvec LaplaceApproximation::draw(RandomNumberGenerator &rng) const
{
  if ((this->covariance.n_elem == 0) && (this->factor != NULL))
  {
    // P = Perm' L L' Perm, so Perm' L e1 has covariance P, and with U e2 added
    // P + U U': Sigma times it has covariance (P + U U')^-1, and the kriging in
    // covariance_times conditions it exactly on A z = e
    const arma::uword n = this->mode.n_elem;
    Eigen::VectorXd e1(n);
    for (arma::uword i = 0; i < n; ++i)
      e1(i) = rnorm(rng);
    const Eigen::VectorXd product = this->factor->permutationPinv()*(this->factor->matrixL()*e1);
    arma::colvec b(n);
    for (arma::uword i = 0; i < n; ++i)
      b(i) = product(i);
    if (this->low_rank.n_cols > 0)
    {
      arma::colvec e2(this->low_rank.n_cols);
      for (arma::uword i = 0; i < e2.n_elem; ++i)
        e2(i) = rnorm(rng);
      b = b + this->low_rank*e2;
    }
    return this->mode + this->covariance_times(b);
  }
  arma::colvec e(this->mode.n_elem);
  for (arma::uword i = 0; i < e.n_elem; ++i)
    e(i) = rnorm(rng);
  return this->mode + this->root()*e;
}

double LaplaceApproximation::log_gaussian(const arma::colvec &z) const
{
  const arma::colvec w = z - this->mode;
  double quadratic = 0.0;
  if (this->dense_precision.n_elem > 0)
    quadratic = arma::dot(w, this->dense_precision*w);
  else
  {
    Eigen::Map<const Eigen::VectorXd> v(w.memptr(), w.n_elem);
    quadratic = v.dot(this->precision*v);
    if (this->low_rank.n_cols > 0)
      quadratic += arma::accu(arma::square(this->low_rank.t()*w));
  }
  return -0.5*double(w.n_elem - this->constraint_count)*std::log(2.0*M_PI) - 0.5*this->log_det_covariance - 0.5*quadratic;
}

double LaplaceApproximation::log_density(const arma::colvec &z) const
{
  if (this->constrained)
    ilike::stop("Laplace: the density of a Gaussian conditioned on a constraint is not available.");
  const arma::colvec w = arma::solve(arma::trimatl(this->root()), z - this->mode);
  return -0.5*double(z.n_elem)*std::log(2.0*M_PI) - 0.5*this->log_det_covariance - 0.5*arma::dot(w, w);
}

// --- the proposal ------------------------------------------------------------

LaplaceProposalKernel::LaplaceProposalKernel()
:IndependentProposalKernel()
{
}

LaplaceProposalKernel::LaplaceProposalKernel(const std::vector<std::string> &variables_in, const Parameters &shapes_in,
                                             const arma::colvec &mean_in, const arma::mat &covariance_in, const Transform* transform_in)
:IndependentProposalKernel(), variables(variables_in), shapes(shapes_in.deep_copy()), mean(mean_in)
{
  this->chol_lower = arma::chol(covariance_in, "lower");
  this->chol_inverse = arma::inv(arma::trimatl(this->chol_lower));
  this->log_normaliser = -0.5*double(mean_in.n_elem)*std::log(2.0*M_PI) - arma::accu(arma::log(this->chol_lower.diag()));
  if (transform_in != NULL)
    this->transform_held.reset(transform_in->duplicate());
}

void LaplaceProposalKernel::set_degrees_of_freedom(double degrees_of_freedom_in)
{
  if (this->source != NULL)
    ilike::stop("LaplaceProposalKernel: degrees of freedom are for a mean and covariance.");
  const double nu = degrees_of_freedom_in;
  const double d = double(this->mean.n_elem);
  if (!(nu > 0.0) || !std::isfinite(nu))
    ilike::stop("LaplaceProposalKernel: the degrees of freedom must be positive.");
  this->degrees_of_freedom = nu;
  this->log_normaliser = std::lgamma(0.5*(nu + d)) - std::lgamma(0.5*nu) - 0.5*d*std::log(nu*M_PI) - arma::accu(arma::log(this->chol_lower.diag()));
}

LaplaceProposalKernel::LaplaceProposalKernel(std::shared_ptr<const LaplaceApproximation> source_in, const std::string &variable_in,
                                             arma::uword rows_in, arma::uword cols_in)
:IndependentProposalKernel(), variables(1, variable_in), source(source_in), rows(rows_in), cols(cols_in)
{
}

LaplaceProposalKernel::LaplaceProposalKernel(std::shared_ptr<const LaplaceApproximation> source_in, const std::vector<std::string> &variables_in,
                                             const Parameters &shapes_in)
:IndependentProposalKernel(), variables(variables_in), shapes(shapes_in.deep_copy()), source(source_in)
{
}

LaplaceProposalKernel::~LaplaceProposalKernel()
{
}

LaplaceProposalKernel::LaplaceProposalKernel(const LaplaceProposalKernel &another)
:IndependentProposalKernel(another)
{
  this->make_copy(another);
}

void LaplaceProposalKernel::operator=(const LaplaceProposalKernel &another)
{
  if (this == &another)
    return;
  IndependentProposalKernel::operator=(another);
  this->make_copy(another);
}

void LaplaceProposalKernel::make_copy(const LaplaceProposalKernel &another)
{
  this->variables = another.variables;
  this->shapes = another.shapes.deep_copy();
  this->mean = another.mean;
  this->chol_lower = another.chol_lower;
  this->chol_inverse = another.chol_inverse;
  this->log_normaliser = another.log_normaliser;
  this->degrees_of_freedom = another.degrees_of_freedom;
  this->source = another.source;
  this->rows = another.rows;
  this->cols = another.cols;
  if (another.transform_held != NULL)
    this->transform_held.reset(another.transform_held->duplicate());
  else
    this->transform_held.reset();
}

Kernel* LaplaceProposalKernel::duplicate() const { return new LaplaceProposalKernel(*this); }
ProposalKernel* LaplaceProposalKernel::proposal_kernel_duplicate() const { return new LaplaceProposalKernel(*this); }
IndependentProposalKernel* LaplaceProposalKernel::independent_proposal_kernel_duplicate() const { return new LaplaceProposalKernel(*this); }

double LaplaceProposalKernel::evaluate_independent_kernel(const Parameters &proposed_particle) const
{
  // (A) through the approximation (C563's log_gaussian: on the constraint's
  // subspace when there is one)
  if (this->source != NULL)
    return this->source->log_gaussian(proposed_particle.get_colvec(this->variables)); // (it subtracts the mode)
  double jacobian = 0.0;
  Parameters z_parameters = proposed_particle;
  if (this->transform_held != NULL)
  {
    z_parameters = this->transform_held->transform(proposed_particle);
    jacobian = this->transform_held->log_abs_jacobian_determinant(proposed_particle); // log|dz/dx|
  }
  const arma::colvec z = z_parameters.get_colvec(this->variables);
  const arma::colvec w = this->chol_inverse*(z - this->mean);
  if (this->degrees_of_freedom > 0.0)
    return this->log_normaliser - 0.5*(this->degrees_of_freedom + double(w.n_elem))*std::log1p(arma::dot(w, w)/this->degrees_of_freedom) + jacobian;
  return this->log_normaliser - 0.5*arma::dot(w, w) + jacobian;
}

double LaplaceProposalKernel::subsample_evaluate_independent_kernel(const Parameters &proposed_particle) const
{
  return this->evaluate_independent_kernel(proposed_particle);
}

Parameters LaplaceProposalKernel::independent_simulate(RandomNumberGenerator &rng) const
{
  if (this->source != NULL)
  {
    Parameters output;
    if (this->variables.size() == 1)
    {
      output[this->variables[0]] = arma::reshape(this->source->draw(rng), this->rows, this->cols);
      return output;
    }
    // (B2) z split into the variables
    const arma::colvec z = this->source->draw(rng);
    arma::uword offset = 0;
    for (const std::string &variable : this->variables)
    {
      const arma::mat &shape = this->shapes[variable];
      output[variable] = arma::reshape(z.subvec(offset, offset + shape.n_elem - 1), shape.n_rows, shape.n_cols);
      offset = offset + shape.n_elem;
    }
    return output;
  }
  arma::colvec e(this->mean.n_elem);
  for (arma::uword i = 0; i < e.n_elem; ++i)
    e(i) = rnorm(rng);
  if (this->degrees_of_freedom > 0.0) // (a normal over sqrt(chi^2_nu/nu))
    e = e/std::sqrt(rgamma(rng, 0.5*this->degrees_of_freedom, 0.5*this->degrees_of_freedom));
  const arma::colvec z = this->mean + this->chol_lower*e;
  Parameters output;
  arma::uword offset = 0;
  for (const std::string &variable : this->variables)
  {
    const arma::mat &shape = this->shapes[variable];
    arma::mat value = arma::reshape(z.subvec(offset, offset + shape.n_elem - 1), shape.n_rows, shape.n_cols);
    output[variable] = value;
    offset = offset + shape.n_elem;
  }
  if (this->transform_held != NULL)
    return this->transform_held->inverse_transform(output);
  return output;
}

Parameters LaplaceProposalKernel::independent_simulate(RandomNumberGenerator &rng, const Parameters &conditioned_on_parameters) const
{
  return this->independent_simulate(rng);
}

Parameters LaplaceProposalKernel::subsample_independent_simulate(RandomNumberGenerator &rng) const
{
  return this->independent_simulate(rng);
}

Parameters LaplaceProposalKernel::subsample_independent_simulate(RandomNumberGenerator &rng, const std::string &variable) const
{
  return this->independent_simulate(rng);
}

Parameters LaplaceProposalKernel::subsample_independent_simulate(RandomNumberGenerator &rng, const Parameters &conditioned_on_parameters) const
{
  return this->independent_simulate(rng);
}

Parameters LaplaceProposalKernel::subsample_independent_simulate(RandomNumberGenerator &rng, const std::string &variable,
                                                                 const Parameters &conditioned_on_parameters) const
{
  return this->independent_simulate(rng);
}

arma::mat LaplaceProposalKernel::independent_gradient_of_log(const std::string &variable, const Parameters &proposed_particle)
{
  ilike::stop("The Laplace proposal has no gradient.");
  return arma::mat();
}

arma::mat LaplaceProposalKernel::subsample_independent_gradient_of_log(const std::string &variable, const Parameters &proposed_particle)
{
  ilike::stop("The Laplace proposal has no gradient.");
  return arma::mat();
}

void LaplaceProposalKernel::set_proposal_parameters(Parameters* proposal_parameters_in) {}
GradientEstimatorOutput* LaplaceProposalKernel::simulate_gradient_estimator_output() const { return NULL; }
std::vector<const ProposalKernel*> LaplaceProposalKernel::get_proposals() const { return std::vector<const ProposalKernel*>(1, this); }
void LaplaceProposalKernel::set_index(Index* index_in) {}
void LaplaceProposalKernel::set_index_if_null(Index* index_in) {}
bool LaplaceProposalKernel::can_be_evaluated() const { return true; }
void LaplaceProposalKernel::set_data(Data* data_in) {}

}
