#include "pro_factors.h"
#include "plate_likelihood_estimator.h"
#include "independent_proposal_kernel.h"

namespace ilike
{

Parameters pro_copy(const Parameters &parameters, const std::vector<std::string> &variables, arma::uword j)
{
  // (a deep copy: a Parameters' variables are shared between copies of it,
  // so writing to a shallow copy would change the caller's)
  Parameters copy = parameters.deep_copy();
  for (const std::string &variable : variables)
  {
    const arma::mat &values = parameters[variable];
    if (j >= values.n_elem)
      Rcpp::stop("pro(…): " + variable + " has " + std::to_string(values.n_elem) + " copies, fewer than needed.");
    copy[variable] = arma::mat(1, 1, arma::fill::value(values(j)));
  }
  return copy;
}

// --- the log score -------------------------------------------------------------

ProLogScoreFactor::ProLogScoreFactor(PlateLikelihoodEstimator* plate_in, size_t copies_in,
                                     const std::vector<std::string> &variables_in, double rate_in, Data* data_in)
:LikelihoodFactor(data_in)
{
  this->plate.reset(plate_in);
  delete this->plate->initialise(); // (the plate's terms are built with its first output)
  this->copies = copies_in;
  this->variables = variables_in;
  this->rate = rate_in;
}

ProLogScoreFactor::~ProLogScoreFactor()
{
}

ProLogScoreFactor::ProLogScoreFactor(const ProLogScoreFactor &another)
:LikelihoodFactor(another)
{
  this->make_copy(another);
}

void ProLogScoreFactor::operator=(const ProLogScoreFactor &another)
{
  if (this == &another)
    return;
  LikelihoodFactor::operator=(another);
  this->make_copy(another);
}

Factor* ProLogScoreFactor::duplicate() const
{
  return new ProLogScoreFactor(*this);
}

LikelihoodFactor* ProLogScoreFactor::likelihood_factor_duplicate() const
{
  return new ProLogScoreFactor(*this);
}

void ProLogScoreFactor::make_copy(const ProLogScoreFactor &another)
{
  this->plate = another.plate; // (shared: the plate is not changed by evaluating its terms)
  this->copies = another.copies;
  this->variables = another.variables;
  this->rate = another.rate;
}

double ProLogScoreFactor::likelihood_evaluate(const Parameters &input) const
{
  // log p(y_i | theta_j): one column per copy
  arma::mat terms;
  for (arma::uword j = 0; j < this->copies; ++j)
  {
    std::vector<double> values = this->plate->term_values(pro_copy(input, this->variables, j));
    if (j == 0)
      terms.set_size(values.size(), this->copies);
    terms.col(j) = arma::colvec(values);
  }
  // sum_i log mean_j exp(terms(i, j))
  double total = 0.0;
  for (arma::uword i = 0; i < terms.n_rows; ++i)
  {
    const double top = terms.row(i).max();
    if (!std::isfinite(top))
      return (top > 0.0) ? arma::datum::inf : -arma::datum::inf;
    total += top + std::log(arma::accu(arma::exp(terms.row(i) - top))/double(this->copies));
  }
  return this->rate*total;
}

arma::mat ProLogScoreFactor::likelihood_evaluate_gradient(const std::string &variable, const Parameters &input) const
{
  Rcpp::stop("pro(…): gradients are not available yet; use moves without gradients.");
}

void ProLogScoreFactor::specific_set_data()
{
}

// --- the simulations of the mixture -------------------------------------------

CopiesSimulator::CopiesSimulator(IndependentProposalKernel* inner_in, size_t copies_in, const std::vector<std::string> &variables_in)
:CustomIndependentProposalKernel(SimulateIndependentProposalPtr(NULL))
{
  this->inner.reset(inner_in);
  this->copies = copies_in;
  this->variables = variables_in;
}

CopiesSimulator::~CopiesSimulator()
{
}

CopiesSimulator::CopiesSimulator(const CopiesSimulator &another)
:CustomIndependentProposalKernel(another)
{
  this->make_copy(another);
}

void CopiesSimulator::operator=(const CopiesSimulator &another)
{
  if (this == &another)
    return;
  CustomIndependentProposalKernel::operator=(another);
  this->make_copy(another);
}

Kernel* CopiesSimulator::duplicate() const
{
  return new CopiesSimulator(*this);
}

ProposalKernel* CopiesSimulator::proposal_kernel_duplicate() const
{
  return new CopiesSimulator(*this);
}

IndependentProposalKernel* CopiesSimulator::independent_proposal_kernel_duplicate() const
{
  return new CopiesSimulator(*this);
}

void CopiesSimulator::make_copy(const CopiesSimulator &another)
{
  // (its own inner simulator: setting the proposal parameters must not reach other copies)
  this->inner.reset(another.inner->independent_proposal_kernel_duplicate());
  this->copies = another.copies;
  this->variables = another.variables;
}

// one simulation, at the first copy (used to learn the simulated variables'
// names; the mixture's simulations are drawn together, below)
Parameters CopiesSimulator::independent_simulate(RandomNumberGenerator &rng, const Parameters &conditioned_on_parameters) const
{
  return this->inner->independent_simulate(rng, pro_copy(conditioned_on_parameters, this->variables, 0));
}

void CopiesSimulator::set_proposal_parameters(Parameters* proposal_parameters_in)
{
  CustomIndependentProposalKernel::set_proposal_parameters(proposal_parameters_in);
  this->inner->set_proposal_parameters(proposal_parameters_in);
}

void CopiesSimulator::independent_simulate_many(RandomNumberGenerator &rng, const Parameters &conditioned_on_parameters,
                                                size_t number_of_points, std::vector<Parameters> &output) const
{
  if (number_of_points % this->copies != 0)
    Rcpp::stop("pro(…): the simulations are not a multiple of the copies.");
  const size_t each = number_of_points/this->copies;
  for (arma::uword j = 0; j < this->copies; ++j)
    this->inner->independent_simulate_many(rng, pro_copy(conditioned_on_parameters, this->variables, j), each, output);
}

Parameters CopiesSimulator::subsample_independent_simulate(RandomNumberGenerator &rng, const Parameters &conditioned_on_parameters) const
{
  return this->independent_simulate(rng, conditioned_on_parameters);
}

}
