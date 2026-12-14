#include "elliptical_point_proposal_kernel.h"
#include "distributions.h"

namespace ilike
{

EllipticalPointProposalKernel::EllipticalPointProposalKernel()
:SlicePointProposalKernel()
{
}

EllipticalPointProposalKernel::~EllipticalPointProposalKernel()
{
}

EllipticalPointProposalKernel::EllipticalPointProposalKernel(const std::string &variable_in, const arma::colvec &mean_in,
                                                             const arma::mat &covariance_in)
:SlicePointProposalKernel(variable_in, 1.0, -arma::datum::inf, arma::datum::inf, 1)
{
  if ((covariance_in.n_rows != covariance_in.n_cols) || (covariance_in.n_rows != mean_in.n_elem))
    Rcpp::stop("ilike::elliptical: the mean has " + std::to_string(mean_in.n_elem) + " element(s) and the covariance is " +
               std::to_string(covariance_in.n_rows) + " x " + std::to_string(covariance_in.n_cols) + "; they must conform.");
  this->mean = mean_in;
  if (!arma::chol(this->chol_lower, arma::symmatu(covariance_in), "lower"))
    Rcpp::stop("ilike::elliptical: the covariance is not positive definite.");
}

EllipticalPointProposalKernel::EllipticalPointProposalKernel(const EllipticalPointProposalKernel &another)
:SlicePointProposalKernel(another)
{
  this->make_copy(another);
}

void EllipticalPointProposalKernel::operator=(const EllipticalPointProposalKernel &another)
{
  if (this == &another)
    return;
  SlicePointProposalKernel::operator=(another);
  this->make_copy(another);
}

Kernel* EllipticalPointProposalKernel::duplicate() const
{
  return new EllipticalPointProposalKernel(*this);
}

ProposalKernel* EllipticalPointProposalKernel::proposal_kernel_duplicate() const
{
  return new EllipticalPointProposalKernel(*this);
}

void EllipticalPointProposalKernel::make_copy(const EllipticalPointProposalKernel &another)
{
  this->mean = another.mean;
  this->chol_lower = another.chol_lower;
  this->f0 = another.f0;
  this->nu = another.nu;
  this->angle = another.angle;
}

void EllipticalPointProposalKernel::draw_ellipse(RandomNumberGenerator &rng, const arma::colvec &f) const
{
  if (f.n_elem != this->mean.n_elem)
    Rcpp::stop("ilike::elliptical: " + this->variable + " has " + std::to_string(f.n_elem) + " element(s), the mean " +
               std::to_string(this->mean.n_elem) + ".");
  this->f0 = f;
  arma::colvec z(f.n_elem);
  for (arma::uword k = 0; k < z.n_elem; ++k)
    z[k] = rnorm(rng);
  this->nu = this->chol_lower*z;
}

double EllipticalPointProposalKernel::log_reference(const arma::colvec &f) const
{
  arma::colvec z = arma::solve(arma::trimatl(this->chol_lower), f - this->mean);
  return -0.5*arma::dot(z, z);
}

Parameters EllipticalPointProposalKernel::simulate(RandomNumberGenerator &rng,
                                                   const Particle &particle) const
{
  // the point at angle `angle` on the ellipse through f0 (drawn by draw_ellipse)
  const Parameters &current = particle.get_transformed_parameters(this);
  arma::colvec f = this->mean + (this->f0 - this->mean)*std::cos(this->angle) + this->nu*std::sin(this->angle);
  Parameters output;
  output.set_stacked(this->variable, f, current);
  return output;
}

}
