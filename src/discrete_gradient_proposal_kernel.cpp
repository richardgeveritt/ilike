#include <algorithm>
#include "hooks.h"
#include "discrete_gradient_proposal_kernel.h"
#include "zeroth_order.h"
#include "gradient_estimator.h"
#include "gradient_estimator_output.h"
#include "index.h"
#include "distributions.h"

namespace ilike
{

DiscreteGradientProposalKernel::DiscreteGradientProposalKernel()
:ProposalKernel()
{
}

DiscreteGradientProposalKernel::~DiscreteGradientProposalKernel()
{
}

DiscreteGradientProposalKernel::DiscreteGradientProposalKernel(const std::string &variable_in, Method method_in, double step_in,
                                                               GradientEstimator* gradient_estimator_in)
:ProposalKernel(), variable(variable_in), method(method_in), step(step_in)
{
  this->gradient_estimator.reset(gradient_estimator_in);
  this->gradient_estimator->set_proposal(this);
}

DiscreteGradientProposalKernel::DiscreteGradientProposalKernel(const DiscreteGradientProposalKernel &another)
:ProposalKernel(another)
{
  this->make_copy(another);
}

void DiscreteGradientProposalKernel::operator=(const DiscreteGradientProposalKernel &another)
{
  if (this == &another)
    return;
  ProposalKernel::operator=(another);
  this->make_copy(another);
}

Kernel* DiscreteGradientProposalKernel::duplicate() const
{
  return new DiscreteGradientProposalKernel(*this);
}

ProposalKernel* DiscreteGradientProposalKernel::proposal_kernel_duplicate() const
{
  return new DiscreteGradientProposalKernel(*this);
}

void DiscreteGradientProposalKernel::make_copy(const DiscreteGradientProposalKernel &another)
{
  this->variable = another.variable;
  this->method = another.method;
  this->step = another.step;
  if (another.gradient_estimator != NULL)
  {
    this->gradient_estimator.reset(another.gradient_estimator->duplicate());
    this->gradient_estimator->set_proposal(this);
  }
  else
    this->gradient_estimator.reset();
  this->index.reset((another.index != NULL) ? another.index->duplicate() : NULL);
  this->onehot = another.onehot;
  this->categories = another.categories;
  this->data = another.data;
}

void DiscreteGradientProposalKernel::categorical_changes(const Particle &particle, arma::colvec &x, arma::mat &D) const
{
  const std::string own = (this->method == Method::gibbs_with_gradients) ? "gibbs_with_gradients" : "discrete_langevin";
  const arma::uword K = this->categories;
  x = arma::vectorise(static_cast<const Parameters&>(particle.parameters)[this->variable]);
  for (arma::uword i = 0; i < x.n_elem; ++i)
    if ((x(i) < 1.0) || (x(i) > double(K)) || (x(i) != std::floor(x(i))))
      ilike::stop("ilike::" + own + "(" + this->variable + "): " + this->variable + " holds " + std::to_string(x(i)) +
                 ", which is not one of its categories 1, …, " + std::to_string(K) + ".");
  const Data empty;
  const arma::mat G = this->onehot(particle.parameters, (this->data != NULL) ? *this->data : empty, K);
  if ((G.n_rows != x.n_elem) || (G.n_cols != K))
    ilike::stop("ilike::" + own + "(" + this->variable + "): the one-hot gradient has the wrong size.");
  D.set_size(x.n_elem, K);
  for (arma::uword i = 0; i < x.n_elem; ++i)
  {
    const double at = G(i, arma::uword(x(i)) - 1);
    for (arma::uword k = 0; k < K; ++k)
      D(i, k) = (k + 1 == arma::uword(x(i))) ? 0.0 : G(i, k) - at;
  }
  D.replace(arma::datum::nan, -arma::datum::inf);
}

arma::mat DiscreteGradientProposalKernel::categorical_log_probabilities(const arma::colvec &x, const arma::mat &D) const
{
  arma::mat L(D.n_rows, D.n_cols);
  if (this->method == Method::gibbs_with_gradients)
  {
    // one change (i, k), k not i's own, with probability proportional to exp(D(i, k)/2)
    double top = -arma::datum::inf;
    for (arma::uword i = 0; i < D.n_rows; ++i)
      for (arma::uword k = 0; k < D.n_cols; ++k)
      {
        L(i, k) = (k + 1 == arma::uword(x(i))) ? -arma::datum::inf : D(i, k)/2.0;
        top = std::max(top, L(i, k));
      }
    if (top == -arma::datum::inf)
    {
      for (arma::uword i = 0; i < D.n_rows; ++i)
        for (arma::uword k = 0; k < D.n_cols; ++k)
          L(i, k) = (k + 1 == arma::uword(x(i))) ? -arma::datum::inf : -std::log(double(D.n_rows*(D.n_cols - 1)));
      return L;
    }
    double total = 0.0;
    for (arma::uword i = 0; i < L.n_elem; ++i)
      total += std::exp(L(i) - top);
    return L - (top + std::log(total));
  }
  // each element its category with probability proportional to
  // exp(D(i, k)/2 - [k not its own]/(2 step))
  for (arma::uword i = 0; i < D.n_rows; ++i)
  {
    double top = -arma::datum::inf;
    for (arma::uword k = 0; k < D.n_cols; ++k)
    {
      L(i, k) = (k + 1 == arma::uword(x(i))) ? 0.0 : D(i, k)/2.0 - 1.0/(2.0*this->step);
      top = std::max(top, L(i, k));
    }
    double total = 0.0;
    for (arma::uword k = 0; k < D.n_cols; ++k)
      total += std::exp(L(i, k) - top);
    L.row(i) -= top + std::log(total);
  }
  return L;
}

void DiscreteGradientProposalKernel::estimated_flips(const Particle &particle, arma::colvec &x, arma::colvec &d) const
{
  const std::string own = (this->method == Method::gibbs_with_gradients) ? "gibbs_with_gradients" : "discrete_langevin";
  x = arma::vectorise(static_cast<const Parameters&>(particle.parameters)[this->variable]);
  for (arma::uword i = 0; i < x.n_elem; ++i)
    if ((x(i) != 0.0) && (x(i) != 1.0))
      ilike::stop("ilike::" + own + "(" + this->variable + "): " + this->variable + " holds " + std::to_string(x(i)) +
                 "; it is for variables of 0/1 elements (bern), and categorical ones are not available yet.");
  GradientEstimatorOutput* output = particle.get_gradient_estimator_output(this);
  const arma::colvec g = arma::vectorise(output->get_gradient_of_log(this->variable, this->index.get(), particle));
  if (g.n_elem != x.n_elem)
    ilike::stop("ilike::" + own + "(" + this->variable + "): the gradient has " + std::to_string(g.n_elem) + " elements, " +
               this->variable + " " + std::to_string(x.n_elem) + ".");
  d = g % (1.0 - 2.0*x);
  // (a NaN gradient, e.g. outside a support: no flip is informed)
  d.replace(arma::datum::nan, -arma::datum::inf);
}

arma::colvec DiscreteGradientProposalKernel::log_flip(const arma::colvec &d) const
{
  if (this->method == Method::gibbs_with_gradients)
  {
    // log softmax(d/2)
    const arma::colvec a = d/2.0;
    const double largest = a.max();
    if (largest == -arma::datum::inf)
      return arma::colvec(d.n_elem, arma::fill::value(-std::log(double(d.n_elem))));
    return a - (largest + std::log(arma::accu(arma::exp(a - largest))));
  }
  // log inv_logit(d/2 - 1/(2 step)), stably
  arma::colvec out(d.n_elem);
  for (arma::uword i = 0; i < d.n_elem; ++i)
  {
    const double a = d(i)/2.0 - 1.0/(2.0*this->step);
    out(i) = (a > 0.0) ? -std::log1p(std::exp(-a)) : (a - std::log1p(std::exp(a)));
  }
  return out;
}

Parameters DiscreteGradientProposalKernel::simulate(RandomNumberGenerator &rng,
                                                    const Particle &particle) const
{
  if (this->onehot != NULL)
  {
    // (C545, F7) the categorical case
    arma::colvec x;
    arma::mat D;
    this->categorical_changes(particle, x, D);
    const arma::mat L = this->categorical_log_probabilities(x, D);
    arma::colvec y = x;
    if (this->method == Method::gibbs_with_gradients)
    {
      const double u = runif(rng);
      double cumulative = 0.0;
      arma::uword chosen = L.n_elem - 1;
      for (arma::uword j = 0; j < L.n_elem; ++j)
      {
        cumulative += std::exp(L(j));
        if (u < cumulative)
        {
          chosen = j;
          break;
        }
      }
      while ((chosen > 0) && (L(chosen) == -arma::datum::inf))
        --chosen;
      y(chosen % L.n_rows) = double(chosen/L.n_rows + 1);
    }
    else
      for (arma::uword i = 0; i < L.n_rows; ++i)
      {
        const double u = runif(rng);
        double cumulative = 0.0;
        arma::uword chosen = L.n_cols - 1;
        for (arma::uword k = 0; k < L.n_cols; ++k)
        {
          cumulative += std::exp(L(i, k));
          if (u < cumulative)
          {
            chosen = k;
            break;
          }
        }
        y(i) = double(chosen + 1);
      }
    const arma::mat &shape = static_cast<const Parameters&>(particle.parameters)[this->variable];
    Parameters output;
    output[this->variable] = arma::reshape(y, shape.n_rows, shape.n_cols);
    return output;
  }
  arma::colvec x, d;
  this->estimated_flips(particle, x, d);
  const arma::colvec lp = this->log_flip(d);
  arma::colvec y = x;
  if (this->method == Method::gibbs_with_gradients)
  {
    const double u = runif(rng);
    double cumulative = 0.0;
    arma::uword chosen = x.n_elem - 1;
    for (arma::uword i = 0; i < x.n_elem; ++i)
    {
      cumulative = cumulative + std::exp(lp(i));
      if (u < cumulative)
      {
        chosen = i;
        break;
      }
    }
    y(chosen) = 1.0 - x(chosen);
  }
  else
  {
    for (arma::uword i = 0; i < x.n_elem; ++i)
      if (std::log(runif(rng)) < lp(i))
        y(i) = 1.0 - x(i);
  }
  const arma::mat &shape = static_cast<const Parameters&>(particle.parameters)[this->variable];
  Parameters output;
  output[this->variable] = arma::reshape(y, shape.n_rows, shape.n_cols);
  return output;
}

double DiscreteGradientProposalKernel::specific_evaluate_kernel(const Particle &proposed_particle,
                                                                const Particle &old_particle) const
{
  if (this->onehot != NULL)
  {
    // (C545, F7) the categorical case
    arma::colvec x;
    arma::mat D;
    this->categorical_changes(old_particle, x, D);
    const arma::colvec y = arma::vectorise(static_cast<const Parameters&>(proposed_particle.parameters)[this->variable]);
    if (y.n_elem != x.n_elem)
      return -arma::datum::inf;
    const arma::mat L = this->categorical_log_probabilities(x, D);
    auto category = [&](double value) -> long long {
      return ((value >= 1.0) && (value <= double(this->categories)) && (value == std::floor(value))) ? (long long)(value) - 1 : -1;
    };
    if (this->method == Method::gibbs_with_gradients)
    {
      const arma::uvec changed = arma::find(y != x);
      if (changed.n_elem != 1)
        return -arma::datum::inf;
      const long long k = category(y(changed(0)));
      return (k < 0) ? -arma::datum::inf : L(changed(0), arma::uword(k));
    }
    double total = 0.0;
    for (arma::uword i = 0; i < x.n_elem; ++i)
    {
      const long long k = category(y(i));
      if (k < 0)
        return -arma::datum::inf;
      total += L(i, arma::uword(k));
    }
    return total;
  }
  arma::colvec x, d;
  this->estimated_flips(old_particle, x, d);
  const arma::colvec y = arma::vectorise(static_cast<const Parameters&>(proposed_particle.parameters)[this->variable]);
  if (y.n_elem != x.n_elem)
    return -arma::datum::inf;
  const arma::colvec lp = this->log_flip(d);
  if (this->method == Method::gibbs_with_gradients)
  {
    const arma::uvec changed = arma::find(y != x);
    if (changed.n_elem != 1)
      return -arma::datum::inf;
    return lp(changed(0));
  }
  double total = 0.0;
  for (arma::uword i = 0; i < x.n_elem; ++i)
  {
    if (y(i) != x(i))
      total = total + lp(i);
    else
    {
      // log(1 - p) from log p
      const double l = lp(i);
      total = total + ((l > -0.693147180559945) ? std::log(-std::expm1(l)) : std::log1p(-std::exp(l)));
    }
  }
  return total;
}

double DiscreteGradientProposalKernel::specific_subsample_evaluate_kernel(const Particle &proposed_particle,
                                                                          const Particle &old_particle) const
{
  return this->specific_evaluate_kernel(proposed_particle, old_particle);
}

Parameters DiscreteGradientProposalKernel::subsample_simulate(RandomNumberGenerator &rng,
                                                              const Particle &particle) const
{
  ilike::stop("DiscreteGradientProposalKernel::subsample_simulate - not written yet.");
}

Parameters DiscreteGradientProposalKernel::subsample_simulate(RandomNumberGenerator &rng,
                                                              const std::string &variable,
                                                              const Particle &particle) const
{
  ilike::stop("DiscreteGradientProposalKernel::subsample_simulate - not written yet.");
}

arma::mat DiscreteGradientProposalKernel::specific_gradient_of_log(const std::string &variable,
                                                                   const Particle &proposed_particle,
                                                                   const Particle &old_particle)
{
  ilike::stop("DiscreteGradientProposalKernel::specific_gradient_of_log - not written yet.");
}

arma::mat DiscreteGradientProposalKernel::specific_subsample_gradient_of_log(const std::string &variable,
                                                                             const Particle &proposed_particle,
                                                                             const Particle &old_particle)
{
  ilike::stop("DiscreteGradientProposalKernel::specific_subsample_gradient_of_log - not written yet.");
}

void DiscreteGradientProposalKernel::set_proposal_parameters(Parameters* proposal_parameters_in)
{
}

GradientEstimatorOutput* DiscreteGradientProposalKernel::simulate_gradient_estimator_output() const
{
  GradientEstimatorOutput* current_output = this->gradient_estimator->initialise();
  current_output->simulate_auxiliary_variables();
  return current_output;
}

std::vector<const ProposalKernel*> DiscreteGradientProposalKernel::get_proposals() const
{
  std::vector<const ProposalKernel*> output;
  output.push_back(this);
  return output;
}

void DiscreteGradientProposalKernel::factor_needs(std::vector<FactorNeed> &needs) const
{
  gradient_kernel_needs(needs, this->index.get(), std::string((this->method == Method::gibbs_with_gradients) ? "gibbs_with_gradients" : "discrete_langevin") +
                        "(" + this->variable + ")", false, false);
}

void DiscreteGradientProposalKernel::set_index(Index* index_in)
{
  this->index.reset((index_in != NULL) ? index_in->duplicate() : NULL);
}

void DiscreteGradientProposalKernel::set_index_if_null(Index* index_in)
{
  if ((this->index == NULL) && (index_in != NULL))
    this->index.reset(index_in->duplicate());
}

bool DiscreteGradientProposalKernel::can_be_evaluated() const
{
  return true;
}

void DiscreteGradientProposalKernel::set_data(Data* data_in)
{
}

}
