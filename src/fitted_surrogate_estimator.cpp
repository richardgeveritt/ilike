#include "fitted_surrogate_estimator.h"
#include "hooks.h"
#include "likelihood_estimator_output.h"
#include "distributions.h"

namespace ilike
{
// (DA5) the output: the quadratic at the particle's variables, computed at
// each evaluation (cheap), so a refit reaches every particle when evaluated
class FittedSurrogateEstimatorOutput : public LikelihoodEstimatorOutput
{
public:
  FittedSurrogateEstimatorOutput() : LikelihoodEstimatorOutput() {}
  FittedSurrogateEstimatorOutput(FittedSurrogateEstimator* estimator_in) : LikelihoodEstimatorOutput(), estimator(estimator_in) {}
  virtual ~FittedSurrogateEstimatorOutput() {}
  FittedSurrogateEstimatorOutput(const FittedSurrogateEstimatorOutput &another) : LikelihoodEstimatorOutput(another), estimator(another.estimator) {}
  LikelihoodEstimatorOutput* duplicate() const { return new FittedSurrogateEstimatorOutput(*this); }
  void simulate() {}
  void simulate(const Parameters &parameters) {}
  void evaluate_smcfixed_part(const Parameters &parameters) {}
  void evaluate_smcadaptive_part_given_smcfixed(const Parameters &parameters)
  {
    this->log_likelihood = this->estimator->value(parameters);
  }
  void subsample_simulate(const Parameters &parameters) {}
  void subsample_evaluate_smcfixed_part(const Parameters &parameters) {}
  void subsample_evaluate_smcadaptive_part_given_smcfixed(const Parameters &parameters)
  {
    this->log_likelihood = this->estimator->value(parameters);
  }
  LikelihoodEstimator* get_likelihood_estimator() const { return this->estimator; }
  arma::mat get_gradient_of_log(const std::string &variable, const Parameters &x) { return this->estimator->gradient(variable, x); }
  arma::mat subsample_get_gradient_of_log(const std::string &variable, const Parameters &x) { return this->estimator->gradient(variable, x); }
  void forget_you_were_already_written_to_file() {}
  void close_ofstreams() {}
protected:
  void write_to_file(const std::string &directory_name, const std::string &index = "") {}
  FittedSurrogateEstimator* estimator = NULL; // (not owned)
};

FittedSurrogateEstimator::FittedSurrogateEstimator()
:LikelihoodEstimator()
{
}

FittedSurrogateEstimator::FittedSurrogateEstimator(RandomNumberGenerator* rng_in, size_t* seed_in, Data* data_in,
                                                   size_t target_factor_in, const std::vector<std::string> &variables_in)
:LikelihoodEstimator(rng_in, seed_in, data_in, Parameters(), false)
{
  if (variables_in.empty())
    ilike::stop("fitted(lik, variables = [...]): the variables the surrogate is a quadratic in.");
  this->target_factor = target_factor_in;
  this->variables = variables_in;
  this->coefficients = std::make_shared<arma::colvec>();
}

FittedSurrogateEstimator::~FittedSurrogateEstimator()
{
}

FittedSurrogateEstimator::FittedSurrogateEstimator(const FittedSurrogateEstimator &another)
:LikelihoodEstimator(another)
{
  this->make_copy(another);
}

void FittedSurrogateEstimator::operator=(const FittedSurrogateEstimator &another)
{
  if (this == &another)
    return;
  LikelihoodEstimator::operator=(another);
  this->make_copy(another);
}

LikelihoodEstimator* FittedSurrogateEstimator::duplicate() const
{
  return new FittedSurrogateEstimator(*this);
}

void FittedSurrogateEstimator::make_copy(const FittedSurrogateEstimator &another)
{
  this->target_factor = another.target_factor;
  this->variables = another.variables;
  this->coefficients = another.coefficients; // (shared: one fit for every copy)
}

LikelihoodEstimatorOutput* FittedSurrogateEstimator::initialise()
{
  return new FittedSurrogateEstimatorOutput(this);
}

LikelihoodEstimatorOutput* FittedSurrogateEstimator::initialise(const Parameters &parameters)
{
  return new FittedSurrogateEstimatorOutput(this);
}

arma::colvec FittedSurrogateEstimator::features(const Parameters &parameters) const
{
  std::vector<double> x;
  for (const std::string &name : this->variables)
  {
    const arma::mat* value = parameters.find_vector(name);
    if (value == NULL)
      ilike::stop("fitted(…, variables = [...]): " + name + " is not a numeric parameter of the model.");
    x.insert(x.end(), value->begin(), value->end());
  }
  const size_t d = x.size();
  arma::colvec f(1 + d + d*(d + 1)/2);
  f(0) = 1.0;
  for (size_t i = 0; i < d; ++i)
    f(1 + i) = x[i];
  size_t k = 1 + d;
  for (size_t i = 0; i < d; ++i)
    for (size_t j = i; j < d; ++j)
      f(k++) = x[i]*x[j];
  return f;
}

double FittedSurrogateEstimator::value(const Parameters &parameters) const
{
  if (!this->fitted())
    return 0.0;
  const arma::colvec f = this->features(parameters);
  if (f.n_elem != this->coefficients->n_elem)
    ilike::stop("fitted(…): the variables changed size since the fit.");
  return arma::dot(f, *this->coefficients);
}

arma::mat FittedSurrogateEstimator::gradient(const std::string &variable, const Parameters &parameters) const
{
  const arma::mat* own = parameters.find_vector(variable);
  if (own == NULL)
    ilike::stop("fitted(…): no gradient in " + variable + ".");
  arma::mat result(own->n_rows, own->n_cols, arma::fill::zeros);
  if (!this->fitted())
    return result;
  // the flattened variables, and where this one starts
  std::vector<double> x;
  size_t start = 0;
  bool found = false;
  for (const std::string &name : this->variables)
  {
    const arma::mat* value = parameters.find_vector(name);
    if (name == variable)
    {
      start = x.size();
      found = true;
    }
    x.insert(x.end(), value->begin(), value->end());
  }
  if (!found)
    return result; // (the surrogate does not read it)
  const size_t d = x.size();
  const arma::colvec &c = *this->coefficients;
  arma::colvec g(d, arma::fill::zeros);
  for (size_t i = 0; i < d; ++i)
    g(i) = c(1 + i);
  size_t k = 1 + d;
  for (size_t i = 0; i < d; ++i)
    for (size_t j = i; j < d; ++j)
    {
      if (i == j)
        g(i) += 2.0*c(k)*x[i];
      else
      {
        g(i) += c(k)*x[j];
        g(j) += c(k)*x[i];
      }
      ++k;
    }
  for (arma::uword e = 0; e < result.n_elem; ++e)
    result(e) = g(start + e);
  return result;
}

bool FittedSurrogateEstimator::refit(const arma::mat &feature_rows, const arma::colvec &y)
{
  const arma::uword p = feature_rows.n_cols;
  if ((feature_rows.n_rows < 2*p) || (y.n_elem != feature_rows.n_rows))
    return false;
  // a small ridge term, relative to the scale of the features' Gram matrix
  arma::mat G = feature_rows.t()*feature_rows;
  const double ridge = 1e-8*std::max(1.0, arma::trace(G)/double(p));
  G.diag() += ridge;
  arma::colvec solution;
  if (!arma::solve(solution, G, feature_rows.t()*y, arma::solve_opts::no_approx))
    return false;
  if (!solution.is_finite())
    return false;
  *this->coefficients = solution;
  return true;
}
}
