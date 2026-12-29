#include "conjugate_block_proposal_kernel.h"
#include "hooks.h"
#include "coupled_draws.h" // (UM-30) coupled_block_draw
#include <boost/math/special_functions/gamma.hpp>
#include "conjugate_fit.h"

namespace ilike
{

static void block_needs(std::vector<FactorNeed> &needs, const std::string &variable)
{
  FactorNeed need;
  need.kind = FactorNeed::Kind::exact_value;
  need.who = "gibbs([" + stacked_display_name(variable) + "])";
  need.because = "a gibbs move draws from the exact conditional distribution";
  need.advice = "Use a metropolis move.";
  needs.push_back(need);
}

void DirichletBlockProposalKernel::factor_needs(std::vector<FactorNeed> &needs) const
{
  block_needs(needs, this->variable);
}

void NormalInverseGammaBlockProposalKernel::factor_needs(std::vector<FactorNeed> &needs) const
{
  block_needs(needs, this->variable);
}

// --- DirichletBlockProposalKernel -------------------------------------------

DirichletBlockProposalKernel::DirichletBlockProposalKernel()
:HMCProposalKernel()
{
}

DirichletBlockProposalKernel::~DirichletBlockProposalKernel()
{
}

DirichletBlockProposalKernel::DirichletBlockProposalKernel(const std::string &variable_in)
:HMCProposalKernel(variable_in, arma::mat(1, 1, arma::fill::ones), 1.0, 1)
{
}

DirichletBlockProposalKernel::DirichletBlockProposalKernel(const DirichletBlockProposalKernel &another)
:HMCProposalKernel(another)
{
}

void DirichletBlockProposalKernel::operator=(const DirichletBlockProposalKernel &another)
{
  if (this == &another)
    return;
  HMCProposalKernel::operator=(another);
}

Kernel* DirichletBlockProposalKernel::duplicate() const
{
  return new DirichletBlockProposalKernel(*this);
}

ProposalKernel* DirichletBlockProposalKernel::proposal_kernel_duplicate() const
{
  return new DirichletBlockProposalKernel(*this);
}

Parameters DirichletBlockProposalKernel::trajectory(RandomNumberGenerator &rng,
                                                    const Particle &particle,
                                                    double &log_ratio) const
{
  const Parameters &current = particle.get_transformed_parameters(this);
  arma::colvec p = current.get_colvec(this->variable);
  arma::uword K = p.n_elem;
  std::string name = stacked_display_name(this->variable);
  if (arma::any(p <= 0.0) || (std::abs(arma::accu(p) - 1.0) > 1e-8))
    ilike::stop("gibbs(" + name + "): the current value of " + name + " is not a probability vector with positive elements.");
  // (the fit shared with SAEM, conjugate_fit.h)
  arma::colvec c = fit_dirichlet_conditional([&](const arma::colvec &q) { return this->target_at(particle, current, q); }, p);
  arma::colvec alpha = c + 1.0;
  if (!alpha.is_finite() || arma::any(alpha <= 0.0))
    ilike::stop("gibbs(" + name + "): the log density of " + name + " given the rest is not that of a Dirichlet distribution.");
  arma::colvec x(K);
  for (arma::uword k = 0; k < K; ++k)
    x[k] = rgamma(rng, alpha[k], 1.0);
  x = x/arma::accu(x);
  // (UM-30) in a coupled pair (common random numbers): Y's draw from the
  // maximal coupling once its conditional agrees with X's up to rounding
  if (coupled_proposal_choice() != NULL)
  {
    auto log_q = [](const arma::colvec &v, const arma::colvec &a) {
      if (arma::any(v <= 0.0))
        return -arma::datum::inf;
      double value = boost::math::lgamma(arma::accu(a)) + arma::accu((a - 1.0) % arma::log(v));
      for (arma::uword k = 0; k < a.n_elem; ++k)
        value -= boost::math::lgamma(a[k]);
      return value;
    };
    auto draw = [&](RandomNumberGenerator &generator) {
      arma::colvec w(K);
      for (arma::uword k = 0; k < K; ++k)
        w[k] = rgamma(generator, alpha[k], 1.0);
      return arma::colvec(w/arma::accu(w));
    };
    coupled_block_draw("dirichlet block", alpha, x, log_q, draw);
  }
  // log q(p) - log q(p*), q = Dirichlet(alpha)
  log_ratio = arma::accu(c % (arma::log(p) - arma::log(x)));
  Parameters output;
  output.set_stacked(this->variable, x, current);
  return output;
}

// --- NormalInverseGammaBlockProposalKernel -----------------------------------

NormalInverseGammaBlockProposalKernel::NormalInverseGammaBlockProposalKernel()
:HMCProposalKernel(), mean_first(true)
{
}

NormalInverseGammaBlockProposalKernel::~NormalInverseGammaBlockProposalKernel()
{
}

NormalInverseGammaBlockProposalKernel::NormalInverseGammaBlockProposalKernel(const std::string &variable_in, bool mean_first_in)
:HMCProposalKernel(variable_in, arma::mat(1, 1, arma::fill::ones), 1.0, 1), mean_first(mean_first_in)
{
}

NormalInverseGammaBlockProposalKernel::NormalInverseGammaBlockProposalKernel(const NormalInverseGammaBlockProposalKernel &another)
:HMCProposalKernel(another), mean_first(another.mean_first)
{
}

void NormalInverseGammaBlockProposalKernel::operator=(const NormalInverseGammaBlockProposalKernel &another)
{
  if (this == &another)
    return;
  HMCProposalKernel::operator=(another);
  this->mean_first = another.mean_first;
}

Kernel* NormalInverseGammaBlockProposalKernel::duplicate() const
{
  return new NormalInverseGammaBlockProposalKernel(*this);
}

ProposalKernel* NormalInverseGammaBlockProposalKernel::proposal_kernel_duplicate() const
{
  return new NormalInverseGammaBlockProposalKernel(*this);
}

Parameters NormalInverseGammaBlockProposalKernel::trajectory(RandomNumberGenerator &rng,
                                                             const Particle &particle,
                                                             double &log_ratio) const
{
  const Parameters &current = particle.get_transformed_parameters(this);
  arma::colvec x0 = current.get_colvec(this->variable);
  if (x0.n_elem != 2)
    ilike::stop("gibbs([mean, variance]): the block has " + std::to_string(x0.n_elem) + " elements, not 2.");
  arma::uword im = this->mean_first ? 0 : 1, iv = this->mean_first ? 1 : 0;
  double mu0 = x0[im], v0 = x0[iv];
  std::string name = stacked_display_name(this->variable);
  // (the fit shared with SAEM, conjugate_fit.h; a starting variance outside
  // the support: fitted around 1)
  arma::colvec coefficients;
  bool solved = fit_normal_invgamma_conditional([&](double a, double b) {
    arma::colvec x(2);
    x[im] = a;
    x[iv] = b;
    return this->target_at(particle, current, x);
  }, mu0, v0, coefficients);
  double alpha = coefficients[0], beta = coefficients[1], gamma = coefficients[2], delta = coefficients[3];
  double shape = -alpha - 1.5, scale = -(beta - gamma*gamma/(4.0*delta));
  if (!solved || !(delta < 0.0) || !(shape > 0.0) || !(scale > 0.0) || !std::isfinite(shape) || !std::isfinite(scale))
    ilike::stop("gibbs(" + name + "): the log density given the rest is not that of a normal-inverse-gamma distribution.");
  double v = 1.0/rgamma(rng, shape, scale);
  double m = -gamma/(2.0*delta);
  double mu = rnorm(rng, m, std::sqrt(-v/(2.0*delta)));
  // (UM-30) in a coupled pair (common random numbers): Y's draw from the
  // maximal coupling once its conditional agrees with X's up to rounding.
  // The law (shape, scale, m, delta): v inverse gamma, mu given v normal
  if (coupled_proposal_choice() != NULL)
  {
    arma::colvec law = {shape, scale, m, delta};
    arma::colvec value = {mu, v};
    auto log_q = [](const arma::colvec &w, const arma::colvec &l) {
      const double a = l[0], b = l[1], centre = l[2], d = l[3], mean_value = w[0], variance = w[1];
      if (!(variance > 0.0))
        return -arma::datum::inf;
      return a*std::log(b) - boost::math::lgamma(a) - (a + 1.0)*std::log(variance) - b/variance +
             dnorm(mean_value, centre, std::sqrt(-variance/(2.0*d)));
    };
    auto draw = [&](RandomNumberGenerator &generator) {
      const double w_v = 1.0/rgamma(generator, shape, scale);
      return arma::colvec({rnorm(generator, m, std::sqrt(-w_v/(2.0*delta))), w_v});
    };
    if (coupled_block_draw("normal-inverse-gamma block", law, value, log_q, draw))
    {
      mu = value[0];
      v = value[1];
    }
  }
  // log q(mu0, v0) - log q(mu, v), q proportional to the fitted density
  auto log_q = [&](double a, double b) {
    if (!(b > 0.0))
      return -arma::datum::inf;
    return alpha*std::log(b) + (beta + gamma*a + delta*a*a)/b;
  };
  log_ratio = log_q(x0[im], x0[iv]) - log_q(mu, v);
  arma::colvec x(2);
  x[im] = mu;
  x[iv] = v;
  Parameters output;
  output.set_stacked(this->variable, x, current);
  return output;
}

}
