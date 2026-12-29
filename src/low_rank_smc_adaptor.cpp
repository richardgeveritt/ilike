#include "low_rank_smc_adaptor.h"
#include "hooks.h"
#include "proposal_kernel.h"
#include "gaussian_proposal_info.h"
#include "covariance_tools.h"
#include "smc_output.h"
#include "particles.h"

namespace ilike
{

LowRankSMCAdaptor::LowRankSMCAdaptor(std::shared_ptr<SubspaceBasis> basis_in, const std::string &variable_in, double sd_in)
  : SMCAdaptor(), basis(basis_in), variable(variable_in), sd(sd_in)
{
}

LowRankSMCAdaptor::~LowRankSMCAdaptor()
{
}

LowRankSMCAdaptor::LowRankSMCAdaptor(const LowRankSMCAdaptor &another)
  : SMCAdaptor(another), basis(another.basis), variable(another.variable), sd(another.sd)
{
}

void LowRankSMCAdaptor::operator=(const LowRankSMCAdaptor &another)
{
  if (this == &another)
    return;
  SMCAdaptor::operator=(another);
  this->basis = another.basis;
  this->variable = another.variable;
  this->sd = another.sd;
}

SMCAdaptor* LowRankSMCAdaptor::duplicate() const
{
  return new LowRankSMCAdaptor(*this);
}

void LowRankSMCAdaptor::smc_adapt(SMCOutput* current_state)
{
  const std::string who = "smc_adapt = low_rank(" + this->basis->get_name() + ")";
  if (this->proposal == NULL)
    ilike::stop(who + ": not attached to a proposal.");
  if (!this->basis->is_estimated())
    return;
  if (this->variable != this->basis->get_variable())
    ilike::stop(who + ": the proposal moves " + this->variable + ", the subspace is of " + this->basis->get_variable() + ".");
  if (this->proposal->get_transform() != NULL)
    ilike::stop(who + ": the proposal moves on a transformed scale (transform = …); the preconditioner is on " + this->variable + "'s own scale.");
  GaussianProposalInfo* info = this->proposal->get_gaussian_proposal_info(this->variable);
  if (info == NULL)
    ilike::stop(who + ": the proposal has no covariance to set (langevin, hmc, mvnorm_rw).");
  Particles &generation = current_state->back();
  std::vector<std::string> names{this->variable};
  std::vector<size_t> offsets;
  arma::mat points = population_points(generation, names, offsets, NULL);
  if (points.n_rows < 2)
    return;
  arma::colvec weights;
  if (!population_weights(generation, points.n_rows, weights))
    return;
  const arma::mat &A = this->basis->block_matrix("active");
  const arma::mat &B = this->basis->block_matrix("inactive");
  const size_t d = A.n_rows, k = A.n_cols;
  if (points.n_cols < d)
    return;
  arma::mat theta = points.cols(0, d - 1);
  arma::mat a = (theta.each_row() - this->basis->get_centre().t())*A;
  arma::rowvec mean;
  arma::mat s_a;
  if (!weighted_covariance(a, weights, mean, s_a))
    return;
  // shrunk towards its diagonal, weight k / (N + k) (N the number of particles)
  double gamma = double(k)/(double(points.n_rows) + double(k));
  s_a = (1.0 - gamma)*s_a + gamma*arma::diagmat(s_a.diag());
  arma::mat other;
  if (this->sd >= 0.0)
    other = (this->sd*this->sd)*(arma::eye(d, d) - A*A.t());
  else
  {
    if (!this->basis->has_gaussian_prior())
      ilike::stop(who + ": without sd = s, the other directions take " + this->variable + "'s prior covariance, so its prior must be a "
                 "Gaussian known when compiling (" + this->variable + " ~ mvnorm(m, S), or for (j in 1:d) " + this->variable + "[j] ~ norm(m, s)).");
    arma::mat sigma_b = B.t()*this->basis->prior_covariance_matrix()*B;
    other = B*sigma_b*B.t();
  }
  arma::mat M = arma::symmatu(A*s_a*A.t() + other);
  if (M.is_sympd())
    info->set_covariance(M);
}

void LowRankSMCAdaptor::ensemble_adapt(EnsembleKalmanOutput* current_state)
{
  ilike::stop("smc_adapt = low_rank(…) is for SMC.");
}

}
