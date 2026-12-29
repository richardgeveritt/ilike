#include "coupled_draws.h"
#include "hooks.h"
#include "normal_block_proposal_kernel.h"

namespace ilike
{

NormalBlockProposalKernel::NormalBlockProposalKernel()
:HMCProposalKernel()
{
}

NormalBlockProposalKernel::~NormalBlockProposalKernel()
{
}

NormalBlockProposalKernel::NormalBlockProposalKernel(const std::string &variable_in)
:HMCProposalKernel(variable_in, arma::mat(1, 1, arma::fill::ones), 1.0, 1)
{
}

NormalBlockProposalKernel::NormalBlockProposalKernel(const NormalBlockProposalKernel &another)
:HMCProposalKernel(another)
{
}

void NormalBlockProposalKernel::operator=(const NormalBlockProposalKernel &another)
{
  if (this == &another)
    return;
  HMCProposalKernel::operator=(another);
}

Kernel* NormalBlockProposalKernel::duplicate() const
{
  return new NormalBlockProposalKernel(*this);
}

ProposalKernel* NormalBlockProposalKernel::proposal_kernel_duplicate() const
{
  return new NormalBlockProposalKernel(*this);
}

bool NormalBlockProposalKernel::conditional(const Particle &particle,
                                            const Parameters &current,
                                            arma::colvec &mean,
                                            arma::mat &upper) const
{
  arma::colvec x0 = current.get_colvec(this->variable);
  arma::uword d = x0.n_elem;
  arma::colvec g0 = this->gradient_at(particle, current, x0);
  if (!g0.is_finite())
    return false;
  // h: 1% of the block's scale (any h is exact for a quadratic; this keeps
  // the differences well above rounding)
  double h = 1e-2*std::max(1.0, arma::abs(x0).max());
  arma::mat Q(d, d);
  for (arma::uword k = 0; k < d; ++k)
  {
    arma::colvec x = x0;
    x[k] = x[k] + h;
    arma::colvec g = this->gradient_at(particle, current, x);
    Q.col(k) = -(g - g0)/h;
  }
  if (!Q.is_finite())
    return false;
  Q = 0.5*(Q + Q.t());
  if (!arma::chol(upper, Q))
    return false;
  // mean = x0 + Q^-1 g0
  mean = x0 + arma::solve(arma::trimatu(upper), arma::solve(arma::trimatl(upper.t()), g0));
  return mean.is_finite();
}

Parameters NormalBlockProposalKernel::trajectory(RandomNumberGenerator &rng,
                                                 const Particle &particle,
                                                 double &log_ratio) const
{
  const Parameters &current = particle.get_transformed_parameters(this);
  arma::colvec x0 = current.get_colvec(this->variable);
  arma::colvec mean;
  arma::mat upper;
  if (!this->conditional(particle, current, mean, upper))
    ilike::stop("gibbs(" + stacked_display_name(this->variable) + "): the log density of " + stacked_display_name(this->variable) +
               " given the rest is not a concave quadratic at its current value, so its full conditional is not normal "
               "(is every factor reading it normal in it?).");
  // x* = mean + U^-1 z, so that x* ~ N(mean, Q^-1)
  arma::colvec z = arma::vectorise(rnorm(rng, std::pair<size_t, size_t>(x0.n_elem, 1)));
  arma::colvec x = mean + arma::solve(arma::trimatu(upper), z);
  // log q(x0) - log q(x*), q = N(mean, Q^-1): -|U (x0 - mean)|^2/2 + |z|^2/2
  arma::colvec r0 = upper*(x0 - mean);
  log_ratio = -0.5*arma::dot(r0, r0) + 0.5*arma::dot(z, z);
  // (unbiased MCMC, UM-27.3) in a coupled pair: both chains drew z from the
  // same stream (common random numbers). X records its conditional and draw;
  // Y, when its conditional agrees with X's up to rounding, replaces its draw
  // by the second half of the maximal coupling of the two (X's draw kept
  // with probability min(1, q_Y/q_X) there, else a draw from Y's law accepted
  // where U q_Y > q_X; its extra numbers from the record's generator), and its
  // ratio is then that of its own law at the new value (only in a coupled
  // pair: other runs skip this)
  if (coupled_proposal_choice() != NULL)
  {
    // (the law: the mean and the Cholesky factor of the precision, stacked)
    const arma::uword d = x0.n_elem;
    const arma::colvec law = arma::join_cols(mean, arma::vectorise(upper));
    auto log_q = [d](const arma::colvec &v, const arma::colvec &l) {
      const arma::colvec m = l.head(d);
      const arma::mat u = arma::reshape(l.tail(d*d), d, d);
      const arma::colvec r = u*(v - m);
      return arma::accu(arma::log(u.diag())) - 0.5*arma::dot(r, r);
    };
    auto draw = [&](RandomNumberGenerator &generator) {
      return arma::colvec(mean + arma::solve(arma::trimatu(upper), arma::vectorise(rnorm(generator, std::pair<size_t, size_t>(d, 1)))));
    };
    if (coupled_block_draw("normal block", law, x, log_q, draw))
    {
      const arma::colvec r = upper*(x - mean);
      log_ratio = -0.5*arma::dot(r0, r0) + 0.5*arma::dot(r, r);
    }
  }
  Parameters output;
  output.set_stacked(this->variable, x, current);
  return output;
}

}
