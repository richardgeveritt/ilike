// (WH stage 3, dev/algorithms/state-space.md Q13) the spectral density of a
// sampled linear SDE for R's sde_spectrum() (the same code as the Whittle
// likelihood's, ilike_spectral.h)
#include "linear_algebra.h"
#include "ilike_spectral.h"

// [[Rcpp::export]]
arma::colvec sampled_sde_spectrum_cpp(const arma::colvec &omega, const arma::mat &A, const arma::mat &Sigma,
                                      const arma::mat &H, const arma::mat &R, double h)
{
  return ilike::sampled_sde_spectrum(omega, A, Sigma, H, R, h);
}

// [[Rcpp::export]]
arma::cx_cube sampled_sde_spectrum_matrix_cpp(const arma::colvec &omega, const arma::mat &A, const arma::mat &Sigma,
                                              const arma::mat &H, const arma::mat &R, double h)
{
  return ilike::sampled_sde_spectrum_matrix(omega, A, Sigma, H, R, h);
}
