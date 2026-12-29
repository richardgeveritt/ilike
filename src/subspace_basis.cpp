#include "subspace_basis.h"
#include "hooks.h"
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
#include <functional>
#include <map>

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
    ilike::stop("subspace " + this->name + ": draws = n needs " + this->variable + "'s prior to be a Gaussian known when compiling.");
  // (AS8) the prior's factorisation: a diagonal covariance (the papers'
  // isotropic priors) needs only its diagonal
  if (this->gaussian_prior && (this->prior_covariance.n_elem > 0))
  {
    const arma::uword d = this->prior_covariance.n_rows;
    arma::colvec variance = this->prior_covariance.diag();
    this->prior_diagonal = arma::approx_equal(this->prior_covariance, arma::mat(arma::diagmat(variance)), "absdiff", 0.0);
    if (this->prior_diagonal)
    {
      this->prior_sd = arma::sqrt(variance);
      this->prior_inverse_variance = 1.0/variance;
      this->prior_log_normaliser = -0.5*(double(d)*std::log(2.0*M_PI) + arma::accu(arma::log(variance)));
    }
    else
    {
      this->prior_root = arma::chol(arma::symmatu(this->prior_covariance), "lower");
      this->prior_precision = arma::inv_sympd(arma::symmatu(this->prior_covariance));
      this->prior_log_normaliser = -0.5*(double(d)*std::log(2.0*M_PI) + 2.0*arma::accu(arma::log(this->prior_root.diag())));
    }
  }
}

arma::colvec SubspaceBasis::conditional_draw(RandomNumberGenerator &rng, const arma::colvec &x, double rho) const
{
  const arma::uword d = this->centre.n_elem;
  arma::colvec z(d);
  for (arma::uword j = 0; j < d; ++j)
    z[j] = rnorm(rng, 0.0, 1.0);
  arma::colvec xi = this->prior_diagonal ? arma::colvec(this->prior_sd % z) : arma::colvec(this->prior_root*z);
  arma::colvec epsilon = xi - this->conditioner*(this->A.t()*xi);
  arma::colvec mu = this->centre + this->conditioner*(this->A.t()*(x - this->centre));
  return mu + rho*(x - mu) + std::sqrt(1.0 - rho*rho)*epsilon;
}

double SubspaceBasis::active_prior_log_density(const arma::colvec &x) const
{
  arma::colvec a = this->A.t()*(x - this->centre);
  return -0.5*(double(a.n_elem)*std::log(2.0*M_PI) + this->active_log_determinant + arma::as_scalar(a.t()*this->active_precision*a));
}

void SubspaceBasis::need_active_conditional()
{
  if (!this->gaussian_prior || (this->prior_covariance.n_elem == 0))
    ilike::stop("subspace " + this->name + ": the active part drawn given the inactive one needs " + this->variable +
               "'s prior to be a Gaussian known when compiling.");
  this->active_conditional_needed = true;
  if (this->k > 0)
    this->make_active_conditional();
}

void SubspaceBasis::make_active_conditional()
{
  arma::mat QA = this->prior_diagonal ? arma::mat(this->A.each_col() % this->prior_inverse_variance)
                                      : arma::mat(this->prior_precision*this->A);
  arma::mat P = arma::symmatu(this->A.t()*QA);
  arma::mat L = arma::chol(P, "lower");                     // P = L L'
  arma::mat L_inverse = arma::inv(arma::trimatl(L));
  this->active_given_root = L_inverse.t();                  // R R' = L^-T L^-1 = P^-1
  this->active_given_gain = L_inverse.t()*(L_inverse*QA.t()); // P^-1 A'Q
}

arma::colvec SubspaceBasis::active_conditional_draw(RandomNumberGenerator &rng, const arma::colvec &x, double rho) const
{
  if (!this->active_conditional_needed || (this->active_given_root.n_rows != this->k))
    ilike::stop("subspace " + this->name + ": the draw of the active part given the inactive one was not prepared.");
  arma::colvec a = this->A.t()*(x - this->centre);
  arma::colvec r = x - this->A*a - this->prior_mean;
  arma::colvec z(this->k);
  for (arma::uword j = 0; j < this->k; ++j)
    z[j] = rnorm(rng, 0.0, 1.0);
  arma::colvec a_new = -this->active_given_gain*r;
  if (rho == 0.0)
    a_new += this->active_given_root*z;
  else
    a_new += rho*(a - a_new) + std::sqrt(1.0 - rho*rho)*(this->active_given_root*z);
  return x + this->A*(a_new - a);
}

double SubspaceBasis::prior_log_density(const arma::colvec &x) const
{
  arma::colvec centred = x - this->centre;
  double quadratic = this->prior_diagonal ? arma::accu(centred % centred % this->prior_inverse_variance)
                                          : arma::as_scalar(centred.t()*this->prior_precision*centred);
  return this->prior_log_normaliser - 0.5*quadratic;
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
    ilike::stop("active_subspace in an SMC: not available for this model.");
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

// (AS9) log l at the current target of each row of X (theta's vectorised
// value), the other variables a particle's: the likelihood at power 1 times
// the target's power, as the reprojection weighs its points
static arma::colvec target_log_likelihoods(const Parameters &particle_parameters, const arma::mat &X,
                                           const std::string &variable, arma::uword rows, arma::uword cols,
                                           Factors* factors, Index* index,
                                           const std::string &annealing_variable, double power)
{
  arma::colvec values(X.n_rows);
  for (arma::uword r = 0; r < X.n_rows; ++r)
  {
    Parameters point = particle_parameters.deep_copy();
    point.erase_variable(variable);
    point.overwrite_variable(variable, arma::reshape(arma::mat(X.row(r).t()), rows, cols));
    if (!annealing_variable.empty())
    {
      point.erase_variable(annealing_variable);
      point.overwrite_variable(annealing_variable, arma::mat(1, 1, arma::fill::value(1.0)));
    }
    Particle particle(point, factors, NULL, NULL);
    particle.evaluate_smcfixed_part_of_likelihoods(index);
    values[r] = power*particle.evaluate_smcadaptive_part_given_smcfixed_likelihoods(index);
  }
  return values;
}

void SubspaceBasis::estimate(SMCOutput* current_state,
                             Factors* factors,
                             Index* likelihood_index,
                             const std::string &annealing_variable,
                             const Parameters &schedule_parameters,
                             RandomNumberGenerator* rng)
{
  const size_t this_step = this->step++;
  const bool first = !this->estimated;
  Particles &generation = current_state->back();
  const size_t n_members = generation.is_flat() ? generation.flat_points.size() : generation.particles.size();
  // (AS9) the population for the ESS rule: every particle's theta, its
  // weight, and log l at the current target
  SubspacePopulation population;
  const bool by_ess = this->uses_ess_rule() && (n_members > 0);
  if (by_ess)
  {
    std::vector<std::string> names{this->variable};
    std::vector<size_t> offsets;
    population.points = population_points(generation, names, offsets, NULL);
    // (every vector variable, theta first: theta's columns)
    const size_t theta_size = (offsets.size() > 1) ? offsets[1] : population.points.n_cols;
    population.points = arma::mat(population.points.cols(0, theta_size - 1));
    if (!population_weights(generation, population.points.n_rows, population.weights))
      population.weights = arma::colvec(population.points.n_rows, arma::fill::value(1.0/double(population.points.n_rows)));
    double power = 1.0;
    if (!annealing_variable.empty())
      if (const arma::mat* p = schedule_parameters.find_vector(annealing_variable))
        power = (*p)[0];
    population.rng = rng;
    population.log_likelihood = [&generation, this, factors, likelihood_index, &annealing_variable, power](size_t m, const arma::mat &X) {
      Parameters particle_parameters = generation.is_flat() ? generation.flat_points.parameters_at(m)
                                                            : generation.particles[m]->back().parameters;
      return target_log_likelihoods(particle_parameters, X, this->variable, this->rows, this->cols,
                                    factors, likelihood_index, annealing_variable, power);
    };
  }
  if (first || this->adaptive)
  {
    size_t n = n_members;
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
    auto point_of = [&generation, n](size_t m) -> Parameters {
      return (generation.is_flat() ? generation.flat_points.parameters_at(m % n)
                                   : generation.particles[m % n]->back().parameters).deep_copy();
    };
    auto weight_of = [&weights](size_t m) { return weights[m]; };
    this->decompose(this->gradient_outer_products((this->draws > 0) ? this->draws : n, point_of, weight_of,
                                                  factors, likelihood_index, annealing_variable));
  }
  this->choose_k(this_step, first, by_ess ? &population : NULL);
}

// C = sum_m w_m g_m g_m', g_m the likelihood's gradient at point m (the
// annealing variable, if any, set to 1); with draws > 0, point m is point_of(m)
// with the variable replaced by the m-th draw from its Gaussian prior (one
// generator, seed 1) and w_m = 1/draws, else point_of(m) itself with weight
// weight_of(m). (AS8) the rows sqrt(w_m) g_m', and C = G'G in one product
// (not a d x d outer product per point)
arma::mat SubspaceBasis::gradient_outer_products(size_t m_points,
                                                 const std::function<Parameters(size_t)> &point_of,
                                                 const std::function<double(size_t)> &weight_of,
                                                 Factors* factors,
                                                 Index* likelihood_index,
                                                 const std::string &annealing_variable)
{
  std::mt19937_64 engine(1);
  std::normal_distribution<double> normal(0.0, 1.0);
  arma::mat prior_root;
  if (this->draws > 0)
    prior_root = arma::chol(arma::symmatu(this->prior_covariance), "lower");
  arma::mat G;
  for (size_t m = 0; m < m_points; ++m)
  {
    Parameters point = point_of(m);
    const arma::mat &theta = static_cast<const Parameters&>(point)[this->variable];
    if (m == 0)
    {
      this->rows = theta.n_rows;
      this->cols = theta.n_cols;
      G.zeros(m_points, theta.n_elem);
      if (this->gaussian_prior && (this->prior_mean.n_elem != theta.n_elem))
        ilike::stop("subspace " + this->name + ": " + this->variable + "'s prior has " + std::to_string(this->prior_mean.n_elem) +
                   " elements, but " + this->variable + " has " + std::to_string(theta.n_elem) + ".");
    }
    if (this->draws > 0)
    {
      arma::colvec z(theta.n_elem);
      for (arma::uword j = 0; j < z.n_elem; ++j)
        z[j] = normal(engine);
      point.erase_variable(this->variable);
      point.overwrite_variable(this->variable, arma::reshape(arma::mat(this->prior_mean + prior_root*z), this->rows, this->cols));
    }
    if (!annealing_variable.empty() && (point.find_vector(annealing_variable) != NULL))
    {
      // (the sequence's variable may be fixed in the particles: a new entry)
      point.erase_variable(annealing_variable);
      point.overwrite_variable(annealing_variable, arma::mat(1, 1, arma::fill::value(1.0)));
    }
    double w = (this->draws > 0) ? 1.0/double(m_points) : weight_of(m);
    if (!(w > 0.0))
      continue;
    arma::colvec g = likelihood_gradient(point, factors, likelihood_index, this->variable);
    if (g.is_finite())
      G.row(m) = std::sqrt(w)*g.t();
  }
  return arma::mat(G.t()*G);
}

// (AS13) a prior subspace estimated before a run that has no particles yet
// (MCMC): from `draws` draws from the prior, the other variables as in
// template_parameters; the same draws and weights as estimate() with
// estimate = prior
void SubspaceBasis::estimate_from_prior_draws(const Parameters &template_parameters,
                                              Factors* factors,
                                              Index* likelihood_index,
                                              const std::string &annealing_variable)
{
  if (this->adaptive || (this->draws == 0) || !this->gaussian_prior)
    ilike::stop("subspace " + this->name + ": estimated before the run only from draws from a Gaussian prior (estimate = prior, draws = n).");
  const bool first = !this->estimated;
  const size_t this_step = this->step++;
  auto point_of = [&template_parameters](size_t) -> Parameters { return template_parameters.deep_copy(); };
  auto weight_of = [](size_t) { return 1.0; };
  this->decompose(this->gradient_outer_products(this->draws, point_of, weight_of, factors, likelihood_index, annealing_variable));
  this->choose_k(this_step, first, NULL);
}

void SubspaceBasis::estimate_from(const arma::mat &C, const SubspacePopulation* population, bool before_first_target)
{
  const size_t this_step = before_first_target ? this->step : this->step++;
  const bool first = !this->estimated;
  if (first || this->adaptive)
  {
    this->rows = this->number_of_points;
    this->cols = C.n_rows;
    this->decompose(C);
  }
  this->choose_k(this_step, first, population);
}

void SubspaceBasis::decompose(const arma::mat &C)
{
  arma::colvec values;
  arma::mat vectors;
  if (!arma::eig_sym(values, vectors, arma::symmatu(C)))
    ilike::stop("subspace " + this->name + ": the eigendecomposition of the gradients' outer products failed.");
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

void SubspaceBasis::set_ess_rule(const SubspaceEssRule &rule)
{
  if (!this->gaussian_prior)
    ilike::stop("subspace " + this->name + ": k = ess(…) draws the inactive directions from " + this->variable +
               "'s prior given the active ones, so it needs that prior to be a Gaussian known when compiling.");
  this->ess_rule = rule;
}

// the ESS of weights given by their logs, as a fraction of their number
static double ess_fraction(const arma::colvec &log_weights)
{
  const double top = log_weights.max();
  if (!std::isfinite(top))
    return 0.0;
  arma::colvec w = arma::exp(log_weights - top);
  w.elem(arma::find_nonfinite(w)).zeros();
  const double s = arma::accu(w), s2 = arma::accu(w % w);
  return (s2 > 0.0) ? (s*s/s2)/double(log_weights.n_elem) : 0.0;
}

size_t SubspaceBasis::choose_k_by_ess(const SubspacePopulation &population)
{
  const SubspaceEssRule &rule = this->ess_rule;
  const size_t d = this->eigenvectors.n_rows;
  const size_t M = population.points.n_rows;
  if ((population.rng == NULL) || (M == 0))
    ilike::stop("subspace " + this->name + ": k = ess(…) has no population to choose k from.");
  // k < d, and k < N (the covariance of a needs more particles than its size)
  const size_t cap = std::max<size_t>(1, std::min(d - 1, M - 1));
  std::vector<size_t> grid;
  for (size_t g : rule.grid)
    if (g <= cap)
      grid.push_back(g);
  if (grid.empty())
    grid.push_back(cap);
  RandomNumberGenerator &rng = *population.rng;
  // the members, by the weights (with replacement)
  arma::colvec cumulative = arma::cumsum(population.weights/arma::accu(population.weights));
  std::vector<size_t> members(rule.particles);
  for (size_t j = 0; j < rule.particles; ++j)
  {
    double v = runif(rng);
    arma::uvec above = arma::find(cumulative > v, 1);
    members[j] = above.n_elem ? above[0] : M - 1;
  }
  // common random numbers: each member's draws xi ~ N(0, S), once for every k
  std::vector<arma::mat> xi(rule.particles);
  for (size_t j = 0; j < rule.particles; ++j)
  {
    arma::mat z(d, rule.draws);
    for (arma::uword e = 0; e < z.n_elem; ++e)
      z[e] = rnorm(rng, 0.0, 1.0);
    xi[j] = this->prior_diagonal ? arma::mat(z.each_col() % this->prior_sd) : arma::mat(this->prior_root*z);
  }
  // the median ESS fraction at grid entry g (each found once)
  std::map<size_t, double> found;
  auto median_at = [&](size_t g) -> double {
    auto known = found.find(g);
    if (known != found.end())
      return known->second;
    const size_t k_try = grid[g];
    const arma::mat Ak = this->eigenvectors.cols(0, k_try - 1);
    const arma::mat SA = this->prior_diagonal ? arma::mat(Ak.each_col() % arma::square(this->prior_sd)) : arma::mat(this->prior_covariance*Ak);
    const arma::mat G = SA*arma::inv_sympd(arma::symmatu(Ak.t()*SA));
    arma::colvec fractions(rule.particles);
    for (size_t j = 0; j < rule.particles; ++j)
    {
      const arma::colvec x = population.points.row(members[j]).t();
      const arma::colvec mu = this->centre + G*(Ak.t()*(x - this->centre));
      arma::mat X = xi[j] - G*(Ak.t()*xi[j]);
      X.each_col() += mu;
      fractions[j] = ess_fraction(population.log_likelihood(members[j], arma::mat(X.t())));
    }
    const double median = arma::median(fractions);
    found[g] = median;
    return median;
  };
  size_t chosen = grid.size();
  if (rule.from_previous && (this->k > 0))
  {
    // from k_{t-1}: down while the floor holds, else up until it does
    size_t g = 0;
    for (size_t h = 0; h < grid.size(); ++h)
      if (grid[h] <= this->k)
        g = h;
    if (median_at(g) >= rule.floor)
    {
      while ((g > 0) && (median_at(g - 1) >= rule.floor))
        --g;
      chosen = g;
    }
    else
      for (size_t h = g + 1; h < grid.size(); ++h)
        if (median_at(h) >= rule.floor)
        {
          chosen = h;
          break;
        }
  }
  else
    for (size_t h = 0; h < grid.size(); ++h)
      if (median_at(h) >= rule.floor)
      {
        chosen = h;
        break;
      }
  if (chosen == grid.size())
  {
    // no k reaches the floor: the largest allowed
    chosen = grid.size() - 1;
    if (!this->warned_floor)
    {
      double best = 0.0;
      for (auto &kv : found)
        best = std::max(best, kv.second);
      ilike::warning("subspace " + this->name + ": k = ess(" + std::to_string(rule.floor) + "): no k on the grid up to " +
                    std::to_string(grid.back()) + " reached the floor (the best median ESS fraction was " + std::to_string(best) +
                    "); k = " + std::to_string(grid.back()) + " was used. (Warned once per run.)");
      this->warned_floor = true;
    }
  }
  this->median_ess = median_at(chosen);
  return grid[chosen];
}

void SubspaceBasis::choose_k(size_t this_step, bool first, const SubspacePopulation* population)
{
  // k: the rule, a fixed number, or the step's entry of a schedule
  const size_t d = this->eigenvectors.n_rows;
  size_t k_now;
  // (AS9) the ESS rule; without a population (e.g. a step with no particles)
  // k stays
  if (this->uses_ess_rule())
  {
    if (population == NULL)
    {
      if (first)
        ilike::stop("subspace " + this->name + ": k = ess(…) needs the particles to choose k.");
      if (this->adaptive)
        this->set_basis(this->k);
      return;
    }
    k_now = this->choose_k_by_ess(*population);
    if (first || this->adaptive || (k_now != this->k))
      this->set_basis(k_now);
    return;
  }
  double spec = this->k_spec[std::min(this_step, this->k_spec.size() - 1)];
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
  // (AS8) the prior given the active coordinates
  if (this->gaussian_prior && (this->prior_covariance.n_rows == this->A.n_rows))
  {
    arma::mat SA = this->prior_diagonal ? arma::mat(this->A.each_col() % (this->prior_sd % this->prior_sd))
                                        : arma::mat(this->prior_covariance*this->A);
    arma::mat S_a = arma::symmatu(this->A.t()*SA);
    this->active_precision = arma::inv_sympd(S_a);
    this->active_log_determinant = arma::log_det_sympd(S_a);
    this->conditioner = SA*this->active_precision;
  }
  if (this->active_conditional_needed)
    this->make_active_conditional();
  ++this->version;
}

void SubspaceBasis::block_prior(const std::string &block, arma::mat &gain, arma::mat &covariance) const
{
  if (!this->gaussian_prior)
    ilike::stop("subspace " + this->name + ": a move from the prior on a block needs " + this->variable + "'s prior to be a Gaussian known when compiling.");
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
