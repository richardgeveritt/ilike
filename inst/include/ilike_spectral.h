// Spectral densities of linear stochastic differential equations, shared by
// the package (the sde transition's exact Ornstein-Uhlenbeck step) and by
// models (the Whittle likelihood's sde_spectrum).
#ifndef ILIKE_SPECTRAL_H
#define ILIKE_SPECTRAL_H

#include "ilike_base.h"
#include <algorithm>
#include <complex>
#include <limits>
#include <string>

namespace ilike
{

// The exact step of length h of dx = A x dt + Sigma dW: x(t + h) = e^{Ah} x(t)
// + N(0, C(h)), C(h) = int_0^h e^{As} Sigma Sigma' e^{A's} ds. Van Loan's block
// exponential of [[-A, Q], [0, A']] h, Q = Sigma Sigma', has the blocks
// F = e^{A'h} (bottom right) and G (top right), with C = F' G.
inline void ou_step(const arma::mat &A, const arma::mat &Sigma, double h, arma::mat &eAh, arma::mat &C)
{
  const arma::uword d = A.n_rows;
  arma::mat Q = Sigma*Sigma.t();
  if ((Q.n_rows != d) || (Q.n_cols != d))
    ilike::stop_in_header("sde: diffusion gives a covariance of " + std::to_string(Q.n_rows) + " x " + std::to_string(Q.n_cols) +
               " for a state of " + std::to_string(d) + " elements.");
  arma::mat M(2*d, 2*d, arma::fill::zeros);
  M.submat(0, 0, d - 1, d - 1) = -A*h;
  M.submat(0, d, d - 1, 2*d - 1) = Q*h;
  M.submat(d, d, 2*d - 1, 2*d - 1) = A.t()*h;
  arma::mat E = arma::expmat(M);
  arma::mat F = E.submat(d, d, 2*d - 1, 2*d - 1);
  arma::mat G = E.submat(0, d, d - 1, 2*d - 1);
  eAh = F.t();
  C = F.t()*G;
  C = 0.5*(C + C.t());
}

// The spectral density, on (-pi, pi] (integrating to the variance), of
// y_k = H x(k h) + e_k, x following dx = A x dt + Sigma dW and e_k independent
// N(0, R): sampled every h, x is the VAR(1) x_{k+1} = Phi x_k + N(0, Q),
// Phi = e^{Ah}, Q = C(h), so
//   f(w) = (1/2 pi) [H (I - Phi z)^{-1} Q (I - Phi z)^{-*} H' + R], z = e^{-iw}.
// With Phi = V diag(lambda) V^{-1}: H (I - Phi z)^{-1} = (H V) diag(1/(1 - lambda z)) V^{-1},
// so each frequency costs O(d^2) after one eigendecomposition (a solve per
// frequency when V is ill-conditioned). Infinite where the sampled process is
// not stationary (an eigenvalue of modulus 1 or more).
inline arma::colvec sampled_sde_spectrum(const arma::colvec &omega, const arma::mat &A, const arma::mat &Sigma,
                                         const arma::mat &H_in, const arma::mat &R, double h)
{
  const arma::uword d = A.n_rows;
  if (A.n_cols != d)
    ilike::stop_in_header("sde_spectrum: linear is a square matrix (here " + std::to_string(A.n_rows) + " x " + std::to_string(A.n_cols) + ").");
  if (H_in.n_elem != d)
    ilike::stop_in_header("sde_spectrum: observe has one coefficient per element of the state (" + std::to_string(d) + "), here " +
               std::to_string(H_in.n_elem) + "; the series observed is observe * x.");
  if (R.n_elem != 1)
    ilike::stop_in_header("sde_spectrum: noise is the variance of the series' measurement noise, a number.");
  if (!(h > 0.0))
    ilike::stop_in_header("sde_spectrum: time_step is positive.");
  const arma::rowvec H = arma::vectorise(H_in).t();
  arma::mat Phi, Q;
  ou_step(A, Sigma, h, Phi, Q);
  arma::colvec f(omega.n_elem);
  arma::cx_vec lambda;
  arma::cx_mat V;
  const bool decomposed = arma::eig_gen(lambda, V, Phi);
  if (!decomposed || arma::any(arma::abs(lambda) >= 1.0))
  {
    f.fill(std::numeric_limits<double>::infinity());
    return f;
  }
  const double noise = R(0);
  if (arma::cond(V) < 1e10)
  {
    arma::cx_mat Vi = arma::inv(V);
    arma::cx_rowvec a = arma::cx_rowvec(H, arma::zeros<arma::rowvec>(d))*V;
    arma::cx_mat B = Vi*arma::cx_mat(Q, arma::zeros<arma::mat>(d, d))*Vi.t();
    for (arma::uword k = 0; k < omega.n_elem; ++k)
    {
      const std::complex<double> z = std::exp(std::complex<double>(0.0, -omega(k)));
      arma::cx_rowvec g = a/(1.0 - lambda.st()*z);
      f(k) = (std::real(arma::as_scalar(g*B*g.t())) + noise)/(2.0*M_PI);
    }
  }
  else
  {
    const arma::cx_mat I = arma::eye<arma::cx_mat>(d, d), Phic(Phi, arma::zeros<arma::mat>(d, d));
    const arma::cx_mat Qc(Q, arma::zeros<arma::mat>(d, d));
    const arma::cx_rowvec Hc(H, arma::zeros<arma::rowvec>(d));
    for (arma::uword k = 0; k < omega.n_elem; ++k)
    {
      const std::complex<double> z = std::exp(std::complex<double>(0.0, -omega(k)));
      arma::cx_rowvec g = arma::solve((I - Phic*z).st(), Hc.st()).st();
      f(k) = (std::real(arma::as_scalar(g*Qc*g.t())) + noise)/(2.0*M_PI);
    }
  }
  return f;
}

// The adjoint of ou_step: given the adjoints PhiBar and CBar of e^{Ah} and
// C(h) (of a scalar function of them), those of A, Sigma and h. Van Loan's
// E = exp(Mb), Mb = [[-A h, Q h], [0, A' h]], gives Phi = F', C = sym(F' G)
// (F, G the bottom-right and top-right blocks of E); the adjoint passes to E
// by the chain rule, then to Mb by the exponential's adjoint Frechet
// derivative, L(Mb', EBar): the top-right block of exp([[Mb', EBar], [0, Mb']]).
inline void ou_step_adjoint(const arma::mat &A, const arma::mat &Sigma, double h, const arma::mat &PhiBar, const arma::mat &CBar,
                            arma::mat &ABar, arma::mat &SigmaBar, double &hBar)
{
  const arma::uword d = A.n_rows;
  const arma::mat Q = Sigma*Sigma.t();
  arma::mat Mb(2*d, 2*d, arma::fill::zeros);
  Mb.submat(0, 0, d - 1, d - 1) = -A*h;
  Mb.submat(0, d, d - 1, 2*d - 1) = Q*h;
  Mb.submat(d, d, 2*d - 1, 2*d - 1) = A.t()*h;
  const arma::mat E = arma::expmat(Mb);
  const arma::mat F = E.submat(d, d, 2*d - 1, 2*d - 1), G = E.submat(0, d, d - 1, 2*d - 1);
  const arma::mat CrawBar = 0.5*(CBar + CBar.t());
  arma::mat EBar(2*d, 2*d, arma::fill::zeros);
  EBar.submat(d, d, 2*d - 1, 2*d - 1) = G*CrawBar.t() + PhiBar.t();
  EBar.submat(0, d, d - 1, 2*d - 1) = F*CrawBar;
  arma::mat X(4*d, 4*d, arma::fill::zeros);
  X.submat(0, 0, 2*d - 1, 2*d - 1) = Mb.t();
  X.submat(2*d, 2*d, 4*d - 1, 4*d - 1) = Mb.t();
  X.submat(0, 2*d, 2*d - 1, 4*d - 1) = EBar;
  const arma::mat EX = arma::expmat(X);
  const arma::mat MbBar = EX.submat(0, 2*d, 2*d - 1, 4*d - 1);
  ABar = -h*MbBar.submat(0, 0, d - 1, d - 1) + h*MbBar.submat(d, d, 2*d - 1, 2*d - 1).t();
  const arma::mat QBar = h*MbBar.submat(0, d, d - 1, 2*d - 1);
  SigmaBar = (QBar + QBar.t())*Sigma;
  hBar = arma::accu(MbBar % Mb)/h;
}

// The observation matrix of sde_spectrum: p x d, or d coefficients (one
// observed series) in any shape
inline arma::mat sde_observation(const arma::mat &H, arma::uword d)
{
  if ((H.n_cols == d) && (H.n_rows >= 1))
    return H;
  if (H.n_elem == d)
    return arma::vectorise(H).t();
  ilike::stop_in_header("sde_spectrum: observe is a matrix with one column per element of the state (" + std::to_string(d) + "), one row per series "
             "observed (here " + std::to_string(H.n_rows) + " x " + std::to_string(H.n_cols) + "); the series are observe %*% x.");
}
// its noise covariance: a number (each series' variance), p variances, or p x p
inline arma::mat sde_noise(const arma::mat &R, arma::uword p)
{
  if (R.n_elem == 1)
    return R(0)*arma::eye(p, p);
  if ((R.n_elem == p) && ((R.n_rows == 1) || (R.n_cols == 1)))
    return arma::diagmat(arma::vectorise(R));
  if ((R.n_rows == p) && (R.n_cols == p))
    return R;
  ilike::stop_in_header("sde_spectrum: noise is the measurement noise of the " + std::to_string(p) + " series observed: a variance, " + std::to_string(p) +
             " variances, or a " + std::to_string(p) + " x " + std::to_string(p) + " covariance matrix.");
}
// the adjoint of sde_noise, in R's own shape
inline arma::mat sde_noise_adjoint(const arma::mat &R, const arma::mat &RBar)
{
  if (R.n_elem == 1)
    return arma::mat(1, 1, arma::fill::value(arma::trace(RBar)));
  if ((R.n_rows == 1) || (R.n_cols == 1))
    return arma::reshape(arma::diagvec(RBar), R.n_rows, R.n_cols);
  return RBar;
}

// The cross-spectral density matrix of p series y_k = H x(k h) + e_k (H p x d,
// e_k ~ N(0, R)) at each frequency: f(w) = (G Q G* + R)/(2 pi), G = H (I - Phi
// e^{-iw})^{-1}; a p x p x K cube (Inf where not stationary)
inline arma::cx_cube sampled_sde_spectrum_matrix(const arma::colvec &omega, const arma::mat &A, const arma::mat &Sigma,
                                                 const arma::mat &H_in, const arma::mat &R_in, double h)
{
  const arma::uword d = A.n_rows;
  if (A.n_cols != d)
    ilike::stop_in_header("sde_spectrum: linear is a square matrix (here " + std::to_string(A.n_rows) + " x " + std::to_string(A.n_cols) + ").");
  if (!(h > 0.0))
    ilike::stop_in_header("sde_spectrum: time_step is positive.");
  const arma::mat H = sde_observation(H_in, d);
  const arma::uword p = H.n_rows;
  const arma::mat R = sde_noise(R_in, p);
  arma::mat Phi, Q;
  ou_step(A, Sigma, h, Phi, Q);
  arma::cx_cube f(p, p, omega.n_elem);
  arma::cx_vec lambda = arma::eig_gen(Phi);
  if (arma::any(arma::abs(lambda) >= 1.0))
  {
    f.fill(std::complex<double>(std::numeric_limits<double>::infinity(), 0.0));
    return f;
  }
  const arma::cx_mat I = arma::eye<arma::cx_mat>(d, d), Phic(Phi, arma::zeros<arma::mat>(d, d));
  const arma::cx_mat Qc(Q, arma::zeros<arma::mat>(d, d)), Hc(H, arma::zeros<arma::mat>(p, d)), Rc(R, arma::zeros<arma::mat>(p, p));
  for (arma::uword k = 0; k < omega.n_elem; ++k)
  {
    const std::complex<double> z = std::exp(std::complex<double>(0.0, -omega(k)));
    const arma::cx_mat G = Hc*arma::inv(I - Phic*z);
    f.slice(k) = (G*Qc*G.t() + Rc)/(2.0*M_PI);
  }
  return f;
}

// The Whittle log-likelihood of p series observed from a linear SDE (as
// sampled_sde_spectrum, H p x d), from their discrete Fourier transforms
// D (K x p, D(k, .) = sum_t y_t e^{-i w_k t}) at the frequencies w_k, each
// term with weight c_k, n the series' length:
//   -(n p/2) log 2 pi - sum_k c_k [log det P_k + D_k* P_k^{-1} D_k/n],
// P_k = 2 pi f(w_k) = G Q G* + R, G = H (I - Phi z)^{-1}, z = e^{-i w_k}
// (log det 2 pi f + tr(f^{-1} I) with I = D D*/(2 pi n)). -Inf where the
// sampled process is not stationary or a P_k is not positive definite.
// With gradient, the exact derivatives in A, Sigma, H (p x d), R (its own
// shape) and h: with B_k = c_k (P^{-1} - P^{-1} D D* P^{-1}/n), the
// derivatives of the sum are Re(B) in R, Re(G* B G) in Q, 2 Re((M Q G* B)')
// in H and 2 Re(z (M Q G* B G)') in Phi, M = (I - Phi z)^{-1}, passed to A,
// Sigma and h by ou_step_adjoint; the value's are their negatives.
inline double sde_whittle(const arma::cx_mat &D, const arma::colvec &omega, const arma::colvec &c, double n,
                          const arma::mat &A, const arma::mat &Sigma, const arma::mat &H_in, const arma::mat &R_in, double h,
                          bool gradient, arma::mat &dA, arma::mat &dSigma, arma::mat &dH, arma::mat &dR, double &dh)
{
  const arma::uword d = A.n_rows;
  if (A.n_cols != d)
    ilike::stop_in_header("sde_spectrum: linear is a square matrix (here " + std::to_string(A.n_rows) + " x " + std::to_string(A.n_cols) + ").");
  if (!(h > 0.0))
    ilike::stop_in_header("sde_spectrum: time_step is positive.");
  const arma::mat H = sde_observation(H_in, d);
  const arma::uword p = H.n_rows;
  if (D.n_cols != p)
    ilike::stop_in_header("whittle(sde_spectrum(…)): the series has " + std::to_string(D.n_cols) + " column(s) and observe gives " + std::to_string(p) +
               " series (one per row of observe).");
  const arma::mat R = sde_noise(R_in, p);
  if (gradient)
  {
    dA.zeros(arma::size(A));
    dSigma.zeros(arma::size(Sigma));
    dH.zeros(arma::size(H_in));
    dR.zeros(arma::size(R_in));
    dh = 0.0;
  }
  const double minus_inf = -std::numeric_limits<double>::infinity();
  arma::mat Phi, Q;
  ou_step(A, Sigma, h, Phi, Q);
  arma::cx_vec lambda;
  arma::cx_mat V;
  if (!arma::eig_gen(lambda, V, Phi) || arma::any(arma::abs(lambda) >= 1.0))
    return minus_inf;
  const bool by_eigen = (arma::cond(V) < 1e10);
  arma::cx_mat Vi;
  if (by_eigen)
    Vi = arma::inv(V);
  const arma::cx_mat I = arma::eye<arma::cx_mat>(d, d), Phic(Phi, arma::zeros<arma::mat>(d, d));
  const arma::cx_mat Qc(Q, arma::zeros<arma::mat>(d, d)), Hc(H, arma::zeros<arma::mat>(p, d)), Rc(R, arma::zeros<arma::mat>(p, p));
  arma::cx_mat PhiBar(d, d, arma::fill::zeros), QBar(d, d, arma::fill::zeros), HBar(p, d, arma::fill::zeros), RBar(p, p, arma::fill::zeros);
  double value = -0.5*n*double(p)*std::log(2.0*M_PI);
  for (arma::uword k = 0; k < omega.n_elem; ++k)
  {
    const std::complex<double> z = std::exp(std::complex<double>(0.0, -omega(k)));
    arma::cx_mat M;
    if (by_eigen)
    {
      const arma::cx_vec one = arma::ones<arma::cx_vec>(d);
      const arma::cx_vec r = one/(one - lambda*z);
      M = V*arma::diagmat(r)*Vi;
    }
    else
      M = arma::inv(I - Phic*z);
    const arma::cx_mat G = Hc*M;
    arma::cx_mat P = G*Qc*G.t() + Rc;
    P = 0.5*(P + P.t());
    arma::cx_mat L;
    if (!arma::chol(L, P, "lower"))
      return minus_inf;
    const arma::cx_colvec Dk = D.row(k).st();
    const arma::cx_colvec u = arma::solve(arma::trimatl(L), Dk);
    double logdet = 0.0;
    for (arma::uword j = 0; j < p; ++j)
      logdet += 2.0*std::log(std::real(L(j, j)));
    const double quadratic = std::real(arma::cdot(u, u));
    value -= c(k)*(logdet + quadratic/n);
    if (gradient)
    {
      const arma::cx_mat Pi = arma::inv_sympd(P);
      const arma::cx_colvec a = Pi*Dk;
      const arma::cx_mat B = c(k)*(Pi - a*a.t()/n);
      RBar += B;
      QBar += G.t()*B*G;
      const arma::cx_mat MQGB = M*Qc*G.t()*B;
      HBar += 2.0*MQGB.st();
      PhiBar += 2.0*z*(MQGB*G).st();
    }
  }
  if (gradient)
  {
    // the value's derivatives: minus the sum's
    arma::mat SigmaBar, ABar;
    double hBar;
    ou_step_adjoint(A, Sigma, h, -arma::real(PhiBar), -arma::real(QBar), ABar, SigmaBar, hBar);
    dA = ABar;
    dSigma = SigmaBar;
    dh = hBar;
    const arma::mat HB = -arma::real(HBar);
    dH = ((H_in.n_cols == d) && (H_in.n_rows == p)) ? HB : arma::reshape(HB, H_in.n_rows, H_in.n_cols);
    dR = sde_noise_adjoint(R_in, -arma::real(RBar));
  }
  return value;
}

// The recursive local spectral estimate of a signal (Everitt, Andrieu & Davy,
// IEEE TSP 2013), with forgetting factor rho and lag window nu, on the grid
// w_k = pi k/M, k = 1..M. One sample at a time:
//   mu = (1 - rho) y + rho mu,  yb = y - mu,  Sigma = (1 - rho) yb^2 + rho Sigma,
//   A_k = (1 - rho) yb B_k + rho A_k,  B_k = nu e^{-i w_k} (yb + B_k),
// starting from mu = the first sample and Sigma = A = B = 0; the estimate is
// I_k = max(0, (Sigma + 2 Re A_k)/(2 pi)) (never negative when rho = nu).
// Its state is 2 + 4M numbers, so a filter can carry it from time to time.
class RecursiveSpectrum
{
public:
  RecursiveSpectrum() {}
  RecursiveSpectrum(double forgetting, double lag_window, arma::uword M)
    : rho(forgetting), omega(grid(M)), rotate(M), A(M, arma::fill::zeros), B(M, arma::fill::zeros)
  {
    for (arma::uword k = 0; k < M; ++k)
      this->rotate(k) = lag_window*std::exp(std::complex<double>(0.0, -this->omega(k)));
  }
  static arma::colvec grid(arma::uword M) { return arma::linspace(M_PI/double(M), M_PI, M); }
  // back to before the first sample
  void reset()
  {
    this->A.zeros();
    this->B.zeros();
    this->mu = 0.0;
    this->Sigma = 0.0;
    this->n = 0;
  }
  void add(double y)
  {
    if (this->n == 0)
      this->mu = y;
    else
    {
      const double rho = this->rho;
      this->mu = (1.0 - rho)*y + rho*this->mu;
      const double yb = y - this->mu;
      this->Sigma = (1.0 - rho)*yb*yb + rho*this->Sigma;
      for (arma::uword k = 0; k < this->A.n_elem; ++k)
      {
        this->A(k) = (1.0 - rho)*yb*this->B(k) + rho*this->A(k);
        this->B(k) = this->rotate(k)*(yb + this->B(k));
      }
    }
    ++this->n;
  }
  // the estimate after the samples added so far
  arma::rowvec estimate() const
  {
    arma::rowvec I(this->A.n_elem);
    for (arma::uword k = 0; k < this->A.n_elem; ++k)
      I(k) = std::max(0.0, (this->Sigma + 2.0*this->A(k).real())/(2.0*M_PI));
    return I;
  }
  // the number of samples added
  arma::uword samples() const { return this->n; }
  const arma::colvec &frequencies() const { return this->omega; }
private:
  double rho = 0.0;
  arma::colvec omega;
  arma::cx_colvec rotate, A, B;
  double mu = 0.0, Sigma = 0.0;
  arma::uword n = 0;
};

// (WH-E) The recursive estimate for p series observed together, y_t a row
// of p: per frequency a p x p matrix A_k and a p-vector B_k, and Sigma p x p,
//   mu = (1 - rho) y + rho mu,  yb = y - mu,  Sigma = (1 - rho) yb yb' + rho Sigma,
//   A_k = (1 - rho) yb B_k' + rho A_k,  B_k = nu e^{-i w_k} (yb + B_k),
// I_k = (Sigma + A_k + A_k*)/(2 pi), Hermitian (A_k accumulates
// nu^h e^{-i w_k h} yb_t yb_{t-h}', so I_k is the lag-window estimate of the
// cross-spectral matrix). With rho = nu it is positive semi-definite;
// otherwise its negative eigenvalues are set to 0 (for p = 1 the scalar
// estimate's floor). State: p + p^2 + M (p^2 + p) complex numbers.
class RecursiveCrossSpectrum
{
public:
  RecursiveCrossSpectrum() {}
  RecursiveCrossSpectrum(double forgetting, double lag_window, arma::uword M, arma::uword p_in)
    : rho(forgetting), p(p_in), omega(RecursiveSpectrum::grid(M)), rotate(M),
      mu(p_in, arma::fill::zeros), Sigma(p_in, p_in, arma::fill::zeros),
      A(p_in, p_in, M, arma::fill::zeros), B(p_in, M, arma::fill::zeros)
  {
    for (arma::uword k = 0; k < M; ++k)
      this->rotate(k) = lag_window*std::exp(std::complex<double>(0.0, -this->omega(k)));
  }
  void reset()
  {
    this->mu.zeros();
    this->Sigma.zeros();
    this->A.zeros();
    this->B.zeros();
    this->n = 0;
  }
  void add(const arma::colvec &y)
  {
    if (this->n == 0)
      this->mu = y;
    else
    {
      const double rho = this->rho;
      this->mu = (1.0 - rho)*y + rho*this->mu;
      const arma::colvec yb = y - this->mu;
      this->Sigma = (1.0 - rho)*yb*yb.t() + rho*this->Sigma;
      const arma::cx_colvec ybc(yb, arma::zeros<arma::colvec>(this->p));
      for (arma::uword k = 0; k < this->omega.n_elem; ++k)
      {
        this->A.slice(k) = (1.0 - rho)*ybc*this->B.col(k).st() + rho*this->A.slice(k);
        this->B.col(k) = this->rotate(k)*(ybc + this->B.col(k));
      }
    }
    ++this->n;
  }
  // the estimate packed as a real p x 2pM matrix: Re I_k and Im I_k side by side
  arma::mat estimate() const
  {
    const arma::uword p = this->p, M = this->omega.n_elem;
    arma::mat packed(p, 2*p*M);
    const arma::cx_mat S(this->Sigma, arma::zeros<arma::mat>(p, p));
    for (arma::uword k = 0; k < M; ++k)
    {
      arma::cx_mat I = (S + this->A.slice(k) + this->A.slice(k).t())/(2.0*M_PI);
      I = 0.5*(I + I.t());
      arma::vec lambda;
      arma::cx_mat V;
      if (arma::eig_sym(lambda, V, I) && arma::any(lambda < 0.0))
        I = V*arma::diagmat(arma::cx_vec(arma::clamp(lambda, 0.0, arma::datum::inf), arma::zeros<arma::vec>(p)))*V.t();
      packed.cols(2*p*k, 2*p*k + p - 1) = arma::real(I);
      packed.cols(2*p*k + p, 2*p*k + 2*p - 1) = arma::imag(I);
    }
    return packed;
  }
  arma::uword samples() const { return this->n; }
private:
  double rho = 0.0;
  arma::uword p = 1;
  arma::colvec omega;
  arma::cx_colvec rotate;
  arma::colvec mu;
  arma::mat Sigma;
  arma::cx_cube A;
  arma::cx_mat B;
  arma::uword n = 0;
};

}

#endif
