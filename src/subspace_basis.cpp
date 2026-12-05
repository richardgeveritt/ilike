#include "subspace_basis.h"
#include "smc_output.h"
#include "particles.h"
#include "particle.h"
#include "factors.h"
#include "vector_factor_variables.h"
#include "likelihood_estimator_output.h"
#include "index.h"
#include "covariance_tools.h"
#include "move_output.h"
#include <random>

namespace ilike
{

SubspaceBasis::SubspaceBasis(const std::string &name_in,
                             const std::string &variable_in,
                             const std::vector<double> &k_in,
                             bool adaptive_in,
                             size_t draws_in,
                             const arma::colvec &prior_mean_in,
                             const arma::mat &prior_covariance_in,
                             bool gaussian_prior_in)
  : name(name_in), variable(variable_in), k_spec(k_in), adaptive(adaptive_in), draws(draws_in),
    gaussian_prior(gaussian_prior_in), prior_mean(prior_mean_in), prior_covariance(prior_covariance_in)
{
  if (this->k_spec.empty())
    this->k_spec.push_back(0.9);
  if ((this->draws > 0) && !this->gaussian_prior)
    Rcpp::stop("subspace " + this->name + ": draws = n needs " + this->variable + "'s prior to be a Gaussian known when compiling.");
}

std::string SubspaceBasis::block_variable(const std::string &block) const
{
  return "ilike_subspace_" + this->name + "_" + block;
}

const arma::mat& SubspaceBasis::block_matrix(const std::string &block) const
{
  return (block == "active") ? this->A : this->B;
}

// the gradient of the log likelihood at a point (the factors of the index)
static arma::colvec likelihood_gradient(const Parameters &point, Factors* factors, Index* index,
                                        const std::string &variable)
{
  Particle particle(point, factors, NULL, NULL);
  particle.evaluate_smcfixed_part_of_likelihoods(index);
  particle.evaluate_smcadaptive_part_given_smcfixed_likelihoods(index);
  VectorFactorVariables *factor_variables = dynamic_cast<VectorFactorVariables*>(particle.factor_variables.get());
  if (factor_variables == NULL)
    Rcpp::stop("active_subspace in an SMC: not available for this model.");
  const arma::mat &value = static_cast<const Parameters&>(particle.parameters)[variable];
  arma::mat gradient(arma::size(value), arma::fill::zeros);
  for (auto i = index->begin(); i != index->end(); ++i)
  {
    LikelihoodEstimatorOutput *output = factor_variables->get_output(*i);
    if (output != NULL)
      gradient = gradient + output->get_gradient_of_log(variable, particle.parameters);
  }
  return arma::vectorise(gradient);
}

void SubspaceBasis::estimate(SMCOutput* current_state,
                             Factors* factors,
                             Index* likelihood_index,
                             const std::string &annealing_variable)
{
  const size_t this_step = this->step++;
  const bool first = !this->estimated;
  if (first || this->adaptive)
  {
    Particles &generation = current_state->back();
    size_t n = generation.is_flat() ? generation.flat_points.size() : generation.particles.size();
    if (n == 0)
      return;
    arma::colvec weights;
    if (first && !this->adaptive)
      weights = arma::colvec(n, arma::fill::value(1.0/double(n))); // the initial particles: prior draws
    else
    {
      std::vector<std::string> names{this->variable};
      std::vector<size_t> offsets;
      arma::mat points = population_points(generation, names, offsets, NULL);
      if (!population_weights(generation, points.n_rows, weights))
        return;
    }
    std::mt19937_64 engine(1);
    std::normal_distribution<double> normal(0.0, 1.0);
    arma::mat prior_root;
    if (this->draws > 0)
      prior_root = arma::chol(arma::symmatu(this->prior_covariance), "lower");
    size_t m_points = (this->draws > 0) ? this->draws : n;
    arma::mat C;
    for (size_t m = 0; m < m_points; ++m)
    {
      Parameters point = (generation.is_flat() ? generation.flat_points.parameters_at(m % n)
                                               : generation.particles[m % n]->back().parameters).deep_copy();
      const arma::mat &theta = static_cast<const Parameters&>(point)[this->variable];
      if (m == 0)
      {
        this->rows = theta.n_rows;
        this->cols = theta.n_cols;
        C.zeros(theta.n_elem, theta.n_elem);
        if (this->gaussian_prior && (this->prior_mean.n_elem != theta.n_elem))
          Rcpp::stop("subspace " + this->name + ": " + this->variable + "'s prior has " + std::to_string(this->prior_mean.n_elem) +
                     " elements, but " + this->variable + " has " + std::to_string(theta.n_elem) + ".");
      }
      if (this->draws > 0)
      {
        arma::colvec z(theta.n_elem);
        for (arma::uword j = 0; j < z.n_elem; ++j)
          z[j] = normal(engine);
      {
        point.erase_variable(this->variable);
        point.overwrite_variable(this->variable, arma::reshape(arma::mat(this->prior_mean + prior_root*z), this->rows, this->cols));
      }
      }
      if (!annealing_variable.empty() && (point.find_vector(annealing_variable) != NULL))
      {
        // (the sequence's variable may be fixed in the particles: a new entry)
        point.erase_variable(annealing_variable);
        point.overwrite_variable(annealing_variable, arma::mat(1, 1, arma::fill::value(1.0)));
      }
      arma::colvec g = likelihood_gradient(point, factors, likelihood_index, this->variable);
      double w = (this->draws > 0) ? 1.0/double(m_points) : weights[m];
      C += w*(g*g.t());
    }
    this->decompose(C);
  }
  this->choose_k(this_step, first);
}

void SubspaceBasis::estimate_from(const arma::mat &C)
{
  const size_t this_step = this->step++;
  const bool first = !this->estimated;
  if (first || this->adaptive)
  {
    this->rows = this->number_of_points;
    this->cols = C.n_rows;
    this->decompose(C);
  }
  this->choose_k(this_step, first);
}

void SubspaceBasis::decompose(const arma::mat &C)
{
  arma::colvec values;
  arma::mat vectors;
  if (!arma::eig_sym(values, vectors, arma::symmatu(C)))
    Rcpp::stop("subspace " + this->name + ": the eigendecomposition of the gradients' outer products failed.");
  // decreasing, each vector with its largest element positive
  this->eigenvalues = arma::flipud(values);
  this->eigenvectors = arma::fliplr(vectors);
  for (arma::uword j = 0; j < this->eigenvectors.n_cols; ++j)
  {
    arma::uword largest = arma::index_max(arma::abs(this->eigenvectors.col(j)));
    if (this->eigenvectors(largest, j) < 0.0)
      this->eigenvectors.col(j) *= -1.0;
  }
  this->centre = this->gaussian_prior ? this->prior_mean : arma::colvec(this->eigenvectors.n_rows, arma::fill::zeros);
  this->estimated = true;
}

void SubspaceBasis::choose_k(size_t this_step, bool first)
{
  // k: the rule, a fixed number, or the step's entry of a schedule
  const size_t d = this->eigenvectors.n_rows;
  double spec = this->k_spec[std::min(this_step, this->k_spec.size() - 1)];
  size_t k_now;
  if (spec < 1.0)
  {
    double total = arma::accu(arma::clamp(this->eigenvalues, 0.0, arma::datum::inf));
    double running = 0.0;
    k_now = d;
    for (size_t j = 0; j < d; ++j)
    {
      running += std::max(this->eigenvalues[j], 0.0);
      if ((total <= 0.0) || (running >= spec*total))
      {
        k_now = j + 1;
        break;
      }
    }
    k_now = std::min<size_t>(k_now, 50);
  }
  else
    k_now = size_t(spec);
  k_now = std::max<size_t>(1, std::min(k_now, d - 1));
  if (first || this->adaptive || (k_now != this->k))
    this->set_basis(k_now);
}

void SubspaceBasis::set_basis(size_t k_in)
{
  this->k = k_in;
  this->A = this->eigenvectors.cols(0, this->k - 1);
  this->B = this->eigenvectors.cols(this->k, this->eigenvectors.n_cols - 1);
  ++this->version;
}

void SubspaceBasis::block_prior(const std::string &block, arma::mat &gain, arma::mat &covariance) const
{
  if (!this->gaussian_prior)
    Rcpp::stop("subspace " + this->name + ": a move from the prior on a block needs " + this->variable + "'s prior to be a Gaussian known when compiling.");
  const arma::mat &Q = (block == "active") ? this->A : this->B;
  const arma::mat &R = (block == "active") ? this->B : this->A;
  arma::mat s_qq = Q.t()*this->prior_covariance*Q;
  arma::mat s_qr = Q.t()*this->prior_covariance*R;
  arma::mat s_rr = R.t()*this->prior_covariance*R;
  // the block given the other (both centred at the prior mean)
  gain = s_qr*arma::inv_sympd(arma::symmatu(s_rr));
  covariance = arma::symmatu(s_qq - gain*s_qr.t());
}

}
