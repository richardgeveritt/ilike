#include <algorithm>
#include "hooks.h"
#include "pro_factors.h"
#include "plate_likelihood_estimator.h"
#include "likelihood_estimator_output.h"
#include "independent_proposal_kernel.h"

namespace ilike
{

Parameters pro_copy(const Parameters &parameters, const std::vector<std::string> &variables, arma::uword j)
{
  // (a deep copy: a Parameters' variables are shared between copies of it,
  // so writing to a shallow copy would change the caller's)
  Parameters copy = parameters.deep_copy();
  // (GB9) each copied variable holds one row per copy (a scalar's copies
  // are a column), and copy j's value is its row j as a column
  for (const std::string &variable : variables)
  {
    // (generalised-bayes.md GB-17) a matrix's copies are parameters of their
    // own, <variable>_1 … <variable>_m (the name itself is no parameter):
    // copy j's matrix is <variable>_(j + 1), under the name
    if (parameters.find_vector(variable) == NULL)
    {
      const std::string own = variable + "_" + std::to_string(j + 1);
      if (parameters.find_vector(own) == NULL)
        ilike::stop("pro(…): neither " + variable + " nor its copy " + own + " is a parameter.");
      copy[variable] = arma::mat(parameters[own]);
      continue;
    }
    const arma::mat &values = parameters[variable];
    if (j >= values.n_rows)
      ilike::stop("pro(…): " + variable + " has " + std::to_string(values.n_rows) + " copies (rows), fewer than needed.");
    copy[variable] = arma::mat(values.row(j).t());
  }
  return copy;
}

// (GB-17) whether variable is copy j (from 0) of a copied matrix: <name>_(j + 1)
// with <name> among the copied variables and not itself a parameter
bool pro_matrix_copy(const std::string &variable, const std::vector<std::string> &variables, const Parameters &parameters,
                     std::string &name, arma::uword &j)
{
  const size_t at = variable.rfind('_');
  if ((at == std::string::npos) || (at + 1 >= variable.size()))
    return false;
  const std::string base = variable.substr(0, at), number = variable.substr(at + 1);
  if (number.find_first_not_of("0123456789") != std::string::npos)
    return false;
  if ((std::find(variables.begin(), variables.end(), base) == variables.end()) || (parameters.find_vector(base) != NULL))
    return false;
  const unsigned long k = std::stoul(number);
  if (k == 0)
    return false;
  name = base;
  j = arma::uword(k - 1);
  return true;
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

// (GB13) each observation's rated log mixture, w log(m^-1 sum_j p(y_i | theta_j)),
// whose sum is the factor's value (untempered)
std::vector<double> ProLogScoreFactor::term_values(const Parameters &input) const
{
  arma::mat terms;
  for (arma::uword j = 0; j < this->copies; ++j)
  {
    std::vector<double> values = this->plate->term_values(pro_copy(input, this->variables, j));
    if (j == 0)
      terms.set_size(values.size(), this->copies);
    terms.col(j) = arma::colvec(values);
  }
  std::vector<double> out(terms.n_rows);
  for (arma::uword i = 0; i < terms.n_rows; ++i)
  {
    const double top = terms.row(i).max();
    out[i] = std::isfinite(top) ? this->rate*(top + std::log(arma::accu(arma::exp(terms.row(i) - top))/double(this->copies)))
                                : this->rate*top;
  }
  return out;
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
  // sum_i c_i log mean_j exp(terms(i, j)), c_i the terms' weights under data
  // tempering (GB11), else 1
  const arma::colvec c = this->term_weights(input, terms.n_rows);
  double total = 0.0;
  for (arma::uword i = 0; i < terms.n_rows; ++i)
  {
    if (c(i) == 0.0)
      continue;
    const double top = terms.row(i).max();
    if (!std::isfinite(top))
      return (top > 0.0) ? arma::datum::inf : -arma::datum::inf;
    total += c(i)*(top + std::log(arma::accu(arma::exp(terms.row(i) - top))/double(this->copies)));
  }
  return this->rate*total;
}

// (GB10) d/d theta_j of w sum_i log(m^-1 sum_k p(y_i | theta_k)) is
// w sum_i r_ij d log p(y_i | theta_j) / d theta_j, with the responsibilities
// r_ij = p(y_i | theta_j) / sum_k p(y_i | theta_k): row j of the gradient
arma::mat ProLogScoreFactor::likelihood_evaluate_gradient(const std::string &variable, const Parameters &input) const
{
  const arma::mat &value = input[variable];
  // (GB-17) a copied matrix's copy j: the gradient of copy j's terms only
  std::string matrix_name;
  arma::uword matrix_copy = 0;
  const bool matrix = pro_matrix_copy(variable, this->variables, input, matrix_name, matrix_copy);
  if (!matrix && (std::find(this->variables.begin(), this->variables.end(), variable) == this->variables.end()))
    return arma::zeros(arma::size(value));
  arma::mat terms;
  std::vector<Parameters> copy(this->copies);
  for (arma::uword j = 0; j < this->copies; ++j)
  {
    copy[j] = pro_copy(input, this->variables, j);
    std::vector<double> values = this->plate->term_values(copy[j]);
    if (j == 0)
      terms.set_size(values.size(), this->copies);
    terms.col(j) = arma::colvec(values);
  }
  const arma::colvec c = this->term_weights(input, terms.n_rows); // (GB11)
  arma::mat responsibility(arma::size(terms), arma::fill::zeros);
  for (arma::uword i = 0; i < terms.n_rows; ++i)
  {
    if (c(i) == 0.0)
      continue;
    const double top = terms.row(i).max();
    if (!std::isfinite(top))
      continue; // (every copy impossible for this observation: the target is 0 there)
    arma::rowvec r = arma::exp(terms.row(i) - top);
    responsibility.row(i) = c(i)*r/arma::accu(r);
  }
  arma::mat gradient(arma::size(value), arma::fill::zeros);
  std::vector<arma::mat> term_gradients;
  if (matrix)
  {
    if (matrix_copy >= this->copies)
      return gradient;
    if (!this->plate->term_gradients_at(matrix_name, copy[matrix_copy], term_gradients))
      ilike::stop("pro(…): the gradient needs each term's gradient, which this likelihood's statements do not give (they are "
                 "generated for statements on numbers and elements); use moves without gradients.");
    for (arma::uword i = 0; i < term_gradients.size(); ++i)
      if (responsibility(i, matrix_copy) > 0.0)
        gradient += responsibility(i, matrix_copy)*arma::reshape(term_gradients[i], value.n_rows, value.n_cols);
    return this->rate*gradient;
  }
  for (arma::uword j = 0; j < this->copies; ++j)
  {
    if (!this->plate->term_gradients_at(variable, copy[j], term_gradients))
      ilike::stop("pro(…): the gradient needs each term's gradient, which this likelihood's statements do not give (they are "
                 "generated for statements on numbers and elements); use moves without gradients.");
    arma::rowvec row(value.n_cols, arma::fill::zeros);
    for (arma::uword i = 0; i < term_gradients.size(); ++i)
      if (responsibility(i, j) > 0.0)
        row += responsibility(i, j)*arma::rowvec(arma::vectorise(term_gradients[i]).t());
    gradient.row(j) = row;
  }
  return this->rate*gradient;
}

void ProLogScoreFactor::specific_set_data()
{
}

// (GB11) data tempering: the plate's terms (in its order, random or given) are
// taken in as its tempering point says, the first k whole and the next with
// the share r
arma::colvec ProLogScoreFactor::term_weights(const Parameters &input, arma::uword n) const
{
  if (!this->plate->is_tempered())
    return arma::colvec(n, arma::fill::ones);
  size_t k;
  double r;
  this->plate->tempering_point(input, k, r);
  arma::colvec c(n, arma::fill::zeros);
  for (arma::uword t = 0; t < n; ++t)
    c(t) = (t < k) ? 1.0 : ((t == k) ? r : 0.0);
  return c;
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
    ilike::stop("pro(…): the simulations are not a multiple of the copies.");
  const size_t each = number_of_points/this->copies;
  for (arma::uword j = 0; j < this->copies; ++j)
    this->inner->independent_simulate_many(rng, pro_copy(conditioned_on_parameters, this->variables, j), each, output);
}

Parameters CopiesSimulator::subsample_independent_simulate(RandomNumberGenerator &rng, const Parameters &conditioned_on_parameters) const
{
  return this->independent_simulate(rng, conditioned_on_parameters);
}

}
