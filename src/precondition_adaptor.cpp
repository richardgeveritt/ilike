#include "precondition_adaptor.h"
#include "hooks.h"
#include "langevin_proposal_kernel.h"
#include "gaussian_proposal_info.h"
#include "particle.h"

namespace ilike
{

PreconditionAdaptor::PreconditionAdaptor(bool from_gradients_in, double epsilon_in, bool dense_in)
:MCMCAdaptor(), from_gradients(from_gradients_in), epsilon(epsilon_in), dense(dense_in)
{
  this->rng.seed(1);
}

PreconditionAdaptor::~PreconditionAdaptor()
{
}

PreconditionAdaptor::PreconditionAdaptor(const PreconditionAdaptor &another)
:MCMCAdaptor(another), from_gradients(another.from_gradients), epsilon(another.epsilon), seen(another.seen), counted(another.counted),
 first(another.first), second(another.second), gradient_sum(another.gradient_sum), cross(another.cross), mass(another.mass),
 dense(another.dense), outer(another.outer), cross_outer(another.cross_outer), dense_mass(another.dense_mass), rng(another.rng)
{
}

MCMCAdaptor* PreconditionAdaptor::duplicate() const
{
  return new PreconditionAdaptor(*this);
}

void PreconditionAdaptor::adapt(const AdaptationStep &step)
{
  LangevinProposalKernel* kernel = dynamic_cast<LangevinProposalKernel*>(this->proposal);
  if (kernel == NULL)
    ilike::stop("ilike::precondition goes with langevin (under unadjusted(…) or metropolis_hastings(…)) or adaptive_langevin.");
  // (C3880) with a metric that depends on the position langevin does not use
  // its covariance: the mass learnt was set and never read. (Checked here: the
  // metric is given to the kernel after its adaptor.)
  if (kernel->uses_local_metric())
    ilike::stop("ilike::precondition: the proposal's metric is local (metric = hierarchical or expanded_mean), so it has no mass to set; "
               "adapt its step with scale(), or learn a hierarchical metric with score_fit().");
  const size_t warm_up = this->warm_up_length();
  if (warm_up == 0)
    ilike::stop("ilike::precondition needs until = iterations(n): the mass is learnt over the first n iterations, then fixed.");
  this->seen = this->seen + 1;
  const std::vector<std::string> variables = kernel->moved_variables();
  if (2*this->seen > warm_up)
  {
    for (const std::string &v : variables)
    {
      const arma::colvec x = step.current->get_transformed_parameters(kernel).get_colvec(v);
      if (!x.is_finite())
        ilike::stop("ilike::precondition: the draw of " + v + " is not finite.");
      const bool fresh = (this->second.find(v) == this->second.end());
      this->first[v] = fresh ? x : arma::colvec(this->first[v] + x);
      this->second[v] = fresh ? arma::colvec(x%x) : arma::colvec(this->second[v] + x%x);
      if (this->dense)
        this->outer[v] = fresh ? arma::mat(x*x.t()) : arma::mat(this->outer[v] + x*x.t());
      if (this->from_gradients)
      {
        const arma::colvec g = kernel->gradient_estimate(this->rng, *step.current, v);
        if (!g.is_finite())
          ilike::stop("ilike::precondition: the gradient at a point of " + v + " is not finite.");
        this->gradient_sum[v] = fresh ? g : arma::colvec(this->gradient_sum[v] + g);
        this->cross[v] = fresh ? arma::colvec(x%g) : arma::colvec(this->cross[v] + x%g);
        if (this->dense)
          this->cross_outer[v] = fresh ? arma::mat(x*g.t()) : arma::mat(this->cross_outer[v] + x*g.t());
      }
    }
    this->counted = this->counted + 1;
  }
  if (this->seen != warm_up)
    return;
  const double c = double(std::max<size_t>(this->counted, 1));
  for (const std::string &v : variables)
  {
    GaussianProposalInfo* info = kernel->get_gaussian_proposal_info(v);
    if (info == NULL)
      ilike::stop("ilike::precondition: the move has no mass for " + v + ".");
    const arma::colvec mean = this->first[v]/c;
    const arma::colvec raw_variance = this->second[v]/c - mean%mean;
    const arma::colvec variance = arma::clamp(raw_variance, this->epsilon, arma::datum::inf);
    // the mass the move had (a number for all elements, or a matrix's diagonal)
    const arma::mat &current = info->get_covariance();
    arma::colvec diagonal = variance;
    for (arma::uword i = 0; i < diagonal.n_elem; ++i)
    {
      const double before = (current.n_rows == 1) ? current(0, 0) : current(i, i);
      // (the owner's guard, 2026-12-13) a coordinate the warm-up did not move
      // (its variance below 1e-12 of the mass it had): the ratio would be
      // noise, so its mass is kept
      if (!(raw_variance(i) > 1e-12*before))
      {
        diagonal(i) = before;
        continue;
      }
      if (this->from_gradients)
      {
        const double covariance = this->cross[v](i)/c - mean(i)*(this->gradient_sum[v](i)/c);
        if (covariance < 0.0)
          diagonal(i) = std::max(variance(i)/(-covariance), this->epsilon);
      }
    }
    arma::mat chosen = arma::diagmat(diagonal);
    // (L2) the matrix form, where it is positive definite
    if (this->dense)
    {
      const arma::mat variance_matrix = this->outer[v]/c - mean*mean.t();
      arma::mat candidate = variance_matrix;
      bool ok = true;
      if (this->from_gradients)
      {
        const arma::mat covariance_matrix = this->cross_outer[v]/c - mean*(this->gradient_sum[v]/c).t();
        arma::mat inverse;
        ok = arma::inv(inverse, -covariance_matrix);
        // (C = Cov(x, g) = E[(x - xbar)(g - gbar)'] is -Var(x) Sigma^-1 for a
        // Gaussian, so Sigma = (-C)^-1 Var(x))
        if (ok)
          candidate = inverse*variance_matrix;
      }
      candidate = 0.5*(candidate + candidate.t());
      arma::mat R;
      if (ok && candidate.is_finite() && arma::chol(R, candidate))
      {
        chosen = candidate;
        this->dense_mass[v] = candidate;
      }
    }
    info->set_covariance(chosen);
    this->mass[v] = arma::diagvec(chosen);
  }
}

void PreconditionAdaptor::append_state(std::vector<std::string> *names, std::vector<double> *values, bool final, const std::string &prefix) const
{
  // the diagonal mass, in the final state only (a trace's columns are fixed
  // from the first iteration, and the mass's size is known only once set: a
  // thermostat's default mass is one number)
  if (!final)
  {
    // one fixed column: whether the mass has been set (the writer stores an
    // adaptor's state when it has trace columns)
    if (names != NULL)
      names->push_back(prefix + "precondition_set");
    if (values != NULL)
      values->push_back(this->mass.empty() ? 0.0 : 1.0);
    return;
  }
  for (const auto &kv : this->mass)
    for (arma::uword i = 0; i < kv.second.n_elem; ++i)
    {
      if (names != NULL)
        names->push_back(prefix + "mass_" + kv.first + "_" + std::to_string(i + 1));
      if (values != NULL)
        values->push_back(kv.second(i));
    }
  // (L2) a dense mass's off-diagonal elements
  for (const auto &kv : this->dense_mass)
    for (arma::uword i = 0; i < kv.second.n_rows; ++i)
      for (arma::uword j = i + 1; j < kv.second.n_cols; ++j)
      {
        if (names != NULL)
          names->push_back(prefix + "mass_" + kv.first + "_" + std::to_string(i + 1) + "_" + std::to_string(j + 1));
        if (values != NULL)
          values->push_back(kv.second(i, j));
      }
}

}
