#include <algorithm>
#include "hooks.h"
#include "unnormalised_normaliser_estimator.h"
#include "unnormalised_normaliser_estimator_output.h"
#include "particles.h"
#include "covariance_tools.h"

namespace ilike
{

UnnormalisedNormaliserEstimator::UnnormalisedNormaliserEstimator()
  :LikelihoodEstimator()
{
  this->potential = NULL;
  this->exact = NULL;
  this->sweep = NULL;
  this->sweeps = 0;
  this->points = 1;
}

UnnormalisedNormaliserEstimator::UnnormalisedNormaliserEstimator(RandomNumberGenerator* rng_in,
                                                                 size_t* seed_in,
                                                                 Data* data_in,
                                                                 const std::string &variable_in,
                                                                 UnnormalisedPotentialPtr potential_in,
                                                                 UnnormalisedExactFunctionPtr exact_in,
                                                                 UnnormalisedSweepFunctionPtr sweep_in,
                                                                 size_t sweeps_in,
                                                                 size_t points_in,
                                                                 const std::vector<std::string> &normaliser_in,
                                                                 const std::vector<double> &at_in,
                                                                 bool smcfixed_flag_in)
  :LikelihoodEstimator(rng_in, seed_in, data_in, Parameters(), smcfixed_flag_in)
{
  this->variable = variable_in;
  this->potential = potential_in;
  this->exact = exact_in;
  this->sweep = sweep_in;
  this->sweeps = sweeps_in;
  this->points = std::max(points_in, size_t(1));
  this->normaliser = normaliser_in;
  this->at = at_in;
}

UnnormalisedNormaliserEstimator::~UnnormalisedNormaliserEstimator()
{
}

UnnormalisedNormaliserEstimator::UnnormalisedNormaliserEstimator(const UnnormalisedNormaliserEstimator &another)
  :LikelihoodEstimator(another)
{
  this->make_copy(another);
}

void UnnormalisedNormaliserEstimator::operator=(const UnnormalisedNormaliserEstimator &another)
{
  if (this == &another)
    return;
  LikelihoodEstimator::operator=(another);
  this->make_copy(another);
}

LikelihoodEstimator* UnnormalisedNormaliserEstimator::duplicate() const
{
  return new UnnormalisedNormaliserEstimator(*this);
}

void UnnormalisedNormaliserEstimator::make_copy(const UnnormalisedNormaliserEstimator &another)
{
  this->variable = another.variable;
  this->potential = another.potential;
  this->exact = another.exact;
  this->sweep = another.sweep;
  this->sweeps = another.sweeps;
  this->points = another.points;
  this->normaliser = another.normaliser;
  this->at = another.at;
  this->bridges = another.bridges;
  this->bridge_sweeps = another.bridge_sweeps;
  this->resampling_threshold = another.resampling_threshold;
  this->log_normaliser_at = another.log_normaliser_at;
  this->at_adaptive = another.at_adaptive;
  this->at_set = another.at_set;
  this->adaptations = another.adaptations;
  this->normalise_on = another.normalise_on;
  this->normalise_particles = another.normalise_particles;
  this->normalise_steps = another.normalise_steps;
  this->normalise_sweeps = another.normalise_sweeps;
  this->normalise_seed = another.normalise_seed;
  this->normalise_threshold = another.normalise_threshold;
  this->path_on = another.path_on;
  this->path_neighbours = another.path_neighbours;
  this->path_generations = another.path_generations;
  this->cache_points = another.cache_points;
  this->cache_statistics = another.cache_statistics;
  this->cache_generations = another.cache_generations;
  this->pending_points = another.pending_points;
  this->pending_statistics = another.pending_statistics;
  this->path_V = another.path_V;
  this->tree = another.tree;
  this->path_fresh = another.path_fresh;
  this->path_exact = another.path_exact;
  this->fresh_statistics = another.fresh_statistics;
  this->linearity_checked = another.linearity_checked;
  this->replicates = another.replicates;
  this->tempering_variable = another.tempering_variable;
  this->engine_single = another.engine_single;
  this->engine_population = another.engine_population;
  this->population_scheme = another.population_scheme;
  this->normalise_scheme = another.normalise_scheme;
  this->plugin_scheme = another.plugin_scheme;
  this->engine_normalise = another.engine_normalise;
  this->plugin = another.plugin;
  this->plugin_particles = another.plugin_particles;
  this->plugin_steps = another.plugin_steps;
  this->plugin_sweeps = another.plugin_sweeps;
  this->plugin_resampling = another.plugin_resampling;
  this->roulette = another.roulette;
  this->roulette_continue = another.roulette_continue;
  this->roulette_scale = another.roulette_scale;
  this->block_poisson = another.block_poisson;
  this->block_poisson_blocks = another.block_poisson_blocks;
  this->block_poisson_mean = another.block_poisson_mean;
  this->block_poisson_lower = another.block_poisson_lower;
  this->block_poisson_correlated = another.block_poisson_correlated;
  this->taylor = another.taylor;
  this->taylor_cycling = another.taylor_cycling;
  this->taylor_pilot = another.taylor_pilot;
  this->taylor_level = another.taylor_level;
  this->taylor_alpha = another.taylor_alpha;
  this->taylor_continue = another.taylor_continue;
  this->taylor_joint = another.taylor_joint;
}

double UnnormalisedNormaliserEstimator::draw_replicate_log_estimate(const Parameters &parameters, double *sign) const
{
  if (sign != NULL)
    *sign = 1.0;
  // (M2) along a path through the cache's points
  if (this->path_on)
    return this->path_log_estimate(parameters) - this->log_normaliser_at;
  // (dev/plan.md 3.22 U9 R1) the plug-in: -log Zhat(theta), from the base measure
  if (this->plugin)
  {
    Parameters end;
    for (const std::string &name : this->normaliser)
      end[name] = parameters[name];
    if (this->taylor)
      return this->taylor_log_estimate(parameters, 1, sign);
    if (!this->roulette)
      return -this->base_log_evidence(*this->rng, end, this->plugin_particles, this->plugin_steps, this->plugin_sweeps,
                                      this->plugin_resampling, this->plugin_scheme);
    // (dev/plan.md 3.22 U9 R2) Russian roulette: the scale from a pilot
    // estimate, then the randomly truncated series
    auto log_z = [&]() {
      return this->base_log_evidence(*this->rng, end, this->plugin_particles, this->plugin_steps, this->plugin_sweeps,
                                     this->plugin_resampling, this->plugin_scheme);
    };
    const double log_c = -std::log(this->roulette_scale) - log_z();
    double total = 1.0, product = 1.0, survival = 1.0;
    for (size_t n = 1; n <= 100000; ++n)
    {
      if (!(runif(*this->rng) < this->roulette_continue))
        break;
      product = product * (1.0 - std::exp(log_c + log_z()));
      survival = survival * this->roulette_continue;
      total = total + product / survival;
    }
    if (sign != NULL)
      *sign = (total < 0.0) ? -1.0 : 1.0;
    return log_c + std::log(std::abs(total));
  }
  // (dev/plan.md 3.22 U3c) each point an annealed importance sampling run
  // along the path to theta_hat (with no bridges, gamma(u | theta_hat)/gamma(u | theta));
  // with resampling, the runs moved together (an SMC)
  if (this->resampling_threshold > 0.0)
  {
    // the M runs moved together, with resampling (dev/plan.md 3.22 U3c)
    std::vector<Parameters> states(this->points);
    for (size_t m = 0; m < this->points; ++m)
    {
      arma::mat field = this->draw(parameters);
      if (field.has_nan())
        return -arma::datum::inf;
      states[m] = parameters.deep_copy();
      states[m][this->variable] = field;
    }
    // (resampling when the effective sample size falls below half)
    if (this->engine_population)
      return this->engine_population->population(*this->rng, states, parameters, this->at_parameters()) - this->log_normaliser_at;
    return this->path().population(*this->rng, states, parameters, this->at_parameters(), this->resampling_threshold) - this->log_normaliser_at;
  }
  std::vector<double> log_weights(this->points);
  for (size_t m = 0; m < this->points; ++m)
    log_weights[m] = this->annealed_log_weight(this->draw(parameters), parameters);
  return log_mean_exp(log_weights) - this->log_normaliser_at;
}

size_t UnnormalisedNormaliserEstimator::active_replicates(const Parameters &parameters) const
{
  if (this->tempering_variable.empty())
    return this->replicates;
  const std::vector<std::string> names = parameters.get_vector_variables();
  if (std::find(names.begin(), names.end(), this->tempering_variable) == names.end())
    return this->replicates;
  double whole = parameters[this->tempering_variable][0] * double(this->replicates);
  double k = std::round(whole);
  if (std::abs(whole - k) > 1e-8)
    ilike::stop("normaliser = sav(…) with replicates under data tempering: the sequence must add whole replicates (data(…, anneal = false) "
               "with a schedule of multiples of 1/replicates); the estimate of a fraction of a replicate's normalising constant is not available.");
  return std::min(size_t(std::max(k, 0.0)), this->replicates);
}

void UnnormalisedNormaliserEstimator::set_normalise(size_t particles_in, size_t steps_in, size_t sweeps_in, size_t seed_value,
                                                    double resampling_threshold_in)
{
  this->normalise_on = true;
  this->normalise_particles = particles_in;
  this->normalise_steps = steps_in;
  this->normalise_sweeps = sweeps_in;
  this->normalise_seed = seed_value;
  this->normalise_threshold = resampling_threshold_in;
  // (at = adaptive: estimated at each theta_hat, in smc_adapt)
  if (this->at_adaptive)
    return;
  RandomNumberGenerator rng;
  rng.seed(seed_value ^ 0x9e3779b97f4a7c15ULL);
  this->log_normaliser_at = this->base_log_evidence(rng, this->at_parameters(), particles_in, steps_in, sweeps_in, resampling_threshold_in,
                                                    this->normalise_scheme);
}

// (M1, dev/algorithms/unnormalised.md) at = adaptive: theta_hat the weighted
// mean of the constant's parameters over the generation (Everitt, Prangle,
// Maybank & Bell 2017, arXiv 1710.04382, Algorithm 1), with the weights the generation
// has for its current target, before resampling (as smc_adapt = gaussian()).
// Every estimate made until the next call uses this theta_hat, so within an
// SMC step all particles' estimates have the same expectation Z(theta_hat)/Z(theta).
void UnnormalisedNormaliserEstimator::smc_adapt(const Particles &generation)
{
  if (!this->at_adaptive)
    return;
  std::vector<std::string> names = this->normaliser;
  std::vector<size_t> offsets;
  arma::mat points = population_points(generation, names, offsets);
  if (points.n_rows == 0)
    ilike::stop("sav(at = adaptive): the generation has no particles to take theta_hat from.");
  arma::colvec weights;
  if (!population_weights(generation, points.n_rows, weights))
    ilike::stop("sav(at = adaptive): the generation's weights are not usable (all zero), so theta_hat cannot be set.");
  for (size_t j = 0; j < this->normaliser.size(); ++j)
  {
    if ((j + 1 < offsets.size()) && (offsets[j + 1] - offsets[j] != 1))
      ilike::stop("sav(at = adaptive): " + this->normaliser[j] + " is not a scalar; each parameter of the normalising constant is a scalar for now.");
    this->at[j] = arma::dot(weights, points.col(offsets[j]));
  }
  this->at_set = true;
  if (this->normalise_on)
  {
    // log Z(theta_hat) again, with its own generator: seeded from the run's
    // seed and the number of adaptations, so a run is reproducible
    RandomNumberGenerator rng;
    rng.seed((this->normalise_seed + 1000003 * (this->adaptations + 1)) ^ 0x9e3779b97f4a7c15ULL);
    this->log_normaliser_at = this->base_log_evidence(rng, this->at_parameters(), this->normalise_particles, this->normalise_steps,
                                                      this->normalise_sweeps, this->normalise_threshold, this->normalise_scheme);
  }
  // (M2) the path: this step's draws join the cache (the oldest generations
  // beyond L leave it), V from their statistics, the tree to the new theta_hat
  if (this->path_on)
  {
    if (!this->pending_points.empty())
    {
      const size_t d = this->normaliser.size();
      arma::mat points(this->pending_points.size(), d), statistics(this->pending_statistics.size(), d);
      for (size_t i = 0; i < this->pending_points.size(); ++i)
      {
        points.row(i) = this->pending_points[i];
        statistics.row(i) = this->pending_statistics[i];
      }
      // (the paper: the empirical covariance of S over the newest draws)
      if (statistics.n_rows > 1)
        this->path_V = arma::cov(statistics);
      this->cache_points = arma::join_cols(this->cache_points, points);
      this->cache_statistics = arma::join_cols(this->cache_statistics, statistics);
      this->cache_generations.insert(this->cache_generations.end(), points.n_rows, this->adaptations);
      this->pending_points.clear();
      this->pending_statistics.clear();
    }
    if (this->adaptations + 1 > this->path_generations)
    {
      const size_t oldest = this->adaptations + 1 - this->path_generations;
      std::vector<arma::uword> keep;
      for (size_t i = 0; i < this->cache_generations.size(); ++i)
        if (this->cache_generations[i] >= oldest)
          keep.push_back(i);
      if (keep.size() < this->cache_generations.size())
      {
        arma::uvec rows(keep);
        this->cache_points = arma::mat(this->cache_points.rows(rows));
        this->cache_statistics = arma::mat(this->cache_statistics.rows(rows));
        std::vector<size_t> generations;
        for (arma::uword i : keep)
          generations.push_back(this->cache_generations[i]);
        this->cache_generations = generations;
      }
    }
    this->fresh_statistics.clear();
    this->build_tree();
  }
  this->adaptations++;
}

void UnnormalisedNormaliserEstimator::set_path(size_t neighbours_in, size_t generations_in)
{
  this->path_on = true;
  this->path_neighbours = std::max(neighbours_in, size_t(1));
  this->path_generations = std::max(generations_in, size_t(1));
  const size_t d = this->normaliser.size();
  this->cache_points = arma::mat(0, d);
  this->cache_statistics = arma::mat(0, d);
  this->cache_generations.clear();
}

void UnnormalisedNormaliserEstimator::build_tree()
{
  this->tree = PathTree();
  if (this->cache_points.n_rows == 0)
    return;
  const size_t d = this->normaliser.size();
  if (this->path_V.n_rows != d)
    this->path_V = arma::eye(d, d);
  this->tree.build(this->cache_points, arma::rowvec(this->at), this->path_V, this->path_neighbours);
}

arma::rowvec UnnormalisedNormaliserEstimator::constant_of(const Parameters &parameters) const
{
  arma::rowvec values(this->normaliser.size());
  for (size_t j = 0; j < this->normaliser.size(); ++j)
  {
    const arma::mat value = parameters[this->normaliser[j]];
    if (value.n_elem != 1)
      ilike::stop("sav(…, path = …): " + this->normaliser[j] + " is not a scalar; each parameter of the normalising constant is a scalar for now.");
    values[j] = value(0);
  }
  return values;
}

Parameters UnnormalisedNormaliserEstimator::with_constant(const Parameters &parameters, const arma::rowvec &values) const
{
  Parameters result = parameters.deep_copy();
  for (size_t j = 0; j < this->normaliser.size(); ++j)
    result[this->normaliser[j]] = arma::mat(1, 1, arma::fill::value(values[j]));
  return result;
}

// S(x) with log gamma(x | theta) = theta^T S(x) + log h(x): S_j = log gamma(x |
// e_j) - log gamma(x | 0), from the potential. The first call checks that the
// log density is linear in the constant's parameters (at 2 e_j and e_j + e_k).
arma::rowvec UnnormalisedNormaliserEstimator::statistic(const arma::mat &field, const Parameters &parameters) const
{
  if (this->potential == NULL)
    ilike::stop("sav(…, path = …) needs the log density of the field (its potential), which this distribution does not give.");
  const size_t d = this->normaliser.size();
  arma::rowvec values(d, arma::fill::zeros);
  const double base = this->potential(field, this->with_constant(parameters, values), *this->current_data);
  arma::rowvec S(d);
  for (size_t j = 0; j < d; ++j)
  {
    values.zeros();
    values[j] = 1.0;
    S[j] = this->potential(field, this->with_constant(parameters, values), *this->current_data) - base;
  }
  if (!this->linearity_checked)
  {
    auto close = [](double a, double b) { return std::abs(a - b) <= 1e-8 * (1.0 + std::abs(a) + std::abs(b)); };
    for (size_t j = 0; j < d; ++j)
      for (size_t k = j; k < d; ++k)
      {
        values.zeros();
        values[j] += 1.0;
        values[k] += 1.0;
        double value = this->potential(field, this->with_constant(parameters, values), *this->current_data) - base;
        if (!close(value, S[j] + S[k]))
          ilike::stop("sav(…, path = …): the log density of " + this->variable + " is not linear in the parameters of its normalising constant (" +
                     this->normaliser[j] + (j == k ? "" : ", " + this->normaliser[k]) + "), so the path estimate, which uses its sufficient "
                     "statistic, does not apply; write the distribution in its natural parameters (e.g. ising(beta, …), not ising(exp(b), …)).");
      }
    this->linearity_checked = true;
  }
  return S;
}

// (M2) log of the estimate of Z(theta_hat)/Z(theta) along the path: the first
// hop with this particle's own new draw, the others with the points' draws
// (cached, or fresh once per step)
double UnnormalisedNormaliserEstimator::path_log_estimate(const Parameters &parameters) const
{
  int node = -1;
  double first = 0.0;
  return this->path_log_estimate(parameters, node, first);
}

// node: the path's first point (-1: straight to theta_hat); first: the first
// hop's log ratio, from this particle's own new draw. The estimate is first
// plus path_tail(node), so the tail can be remade with fresh draws (M3).
double UnnormalisedNormaliserEstimator::path_log_estimate(const Parameters &parameters, int &node, double &first, arma::rowvec *own_statistic) const
{
  if (this->points != 1)
    ilike::stop("sav(…, path = …) uses one draw per point (points = 1).");
  if (!this->tempering_variable.empty())
    ilike::stop("sav(…, path = …) under data tempering is not written yet.");
  node = -1;
  first = -arma::datum::inf;
  arma::mat field = this->draw(parameters);
  if (field.has_nan())
    return -arma::datum::inf;
  const arma::rowvec theta = this->constant_of(parameters);
  const arma::rowvec S = this->statistic(field, parameters);
  this->pending_points.push_back(theta);
  this->pending_statistics.push_back(S);
  if (own_statistic != NULL)
    *own_statistic = S;
  return this->path_refresh(parameters, S, node, first);
}

double UnnormalisedNormaliserEstimator::path_refresh(const Parameters &parameters, const arma::rowvec &own_statistic, int &node, double &first) const
{
  this->at_parameters(); // (stops if theta_hat is not set: at = adaptive outside SMC_marginal and SMC_with_MCMC)
  const arma::rowvec theta = this->constant_of(parameters);
  const arma::rowvec root(this->at);
  node = -1;
  if (this->tree.built())
  {
    double score = 0.0;
    node = this->tree.first_node(theta, score);
  }
  first = arma::dot(((node < 0) ? root : this->tree.node(size_t(node))) - theta, own_statistic);
  return first + this->path_tail(node, parameters);
}

// the log of the product of the hops from point n to theta_hat, each with its
// point's draw: the cache's, or (path_fresh) a new one made once per step
double UnnormalisedNormaliserEstimator::path_tail(int n, const Parameters &parameters) const
{
  const arma::rowvec root(this->at);
  double log_estimate = 0.0;
  while (n >= 0)
  {
    int next = this->tree.parent(size_t(n));
    const arma::rowvec here = this->tree.node(size_t(n));
    arma::rowvec statistics;
    if (this->path_fresh)
    {
      auto found = this->fresh_statistics.find(n);
      if (found == this->fresh_statistics.end())
      {
        Parameters at_node = this->with_constant(parameters, here);
        arma::mat node_field = this->draw(at_node);
        if (node_field.has_nan())
          ilike::stop("sav(…, path = …): a draw at a point of the cache failed.");
        found = this->fresh_statistics.insert(std::make_pair(n, this->statistic(node_field, at_node))).first;
      }
      statistics = found->second;
    }
    else
      statistics = this->cache_statistics.row(size_t(n));
    log_estimate += arma::dot(((next < 0) ? root : this->tree.node(size_t(next))) - here, statistics);
    n = next;
  }
  return log_estimate;
}

double UnnormalisedNormaliserEstimator::path_score(const Parameters &parameters, size_t &hops) const
{
  const arma::rowvec theta = this->constant_of(parameters);
  hops = 1;
  if (!this->tree.built())
  {
    PathTree direct;
    const size_t d = this->normaliser.size();
    direct.build(arma::mat(0, d), arma::rowvec(this->at), (this->path_V.n_rows == d) ? this->path_V : arma::mat(arma::eye(d, d)), 1);
    return direct.score(theta, arma::rowvec(this->at));
  }
  double score = 0.0;
  int n = this->tree.first_node(theta, score);
  while (n >= 0)
  {
    ++hops;
    n = this->tree.parent(size_t(n));
  }
  return score;
}

void UnnormalisedNormaliserEstimator::set_path_cache(const arma::mat &points_in, const arma::rowvec &root, const arma::mat &V,
                                                     const Parameters &base)
{
  const size_t d = this->normaliser.size();
  if ((points_in.n_cols != d) || (root.n_elem != d) || (V.n_rows != d) || (V.n_cols != d))
    ilike::stop("path cache: points, root and V must have one column per parameter of the normalising constant.");
  this->at = arma::conv_to<std::vector<double>>::from(root);
  this->at_set = true;
  this->cache_points = points_in;
  this->cache_statistics = arma::mat(points_in.n_rows, d);
  for (size_t i = 0; i < points_in.n_rows; ++i)
  {
    Parameters at_point = this->with_constant(base, points_in.row(i));
    arma::mat field = this->draw(at_point);
    this->cache_statistics.row(i) = this->statistic(field, at_point);
  }
  this->cache_generations.assign(points_in.n_rows, 0);
  this->path_V = V;
  this->fresh_statistics.clear();
  this->pending_points.clear();
  this->pending_statistics.clear();
  this->build_tree();
}

void UnnormalisedNormaliserEstimator::set_roulette(double continue_in, double scale_in)
{
  this->roulette = true;
  this->roulette_continue = continue_in;
  this->roulette_scale = scale_in;
}

void UnnormalisedNormaliserEstimator::set_block_poisson(size_t blocks_in, double mean_in, double lower_in, bool correlated_in)
{
  if (this->replicates > 1)
    ilike::stop("debias = block_poisson(…) with replicates is not available yet.");
  this->block_poisson = true;
  this->block_poisson_blocks = std::max(blocks_in, size_t(1));
  this->block_poisson_mean = mean_in;
  this->block_poisson_lower = lower_in;
  this->block_poisson_correlated = correlated_in;
}

void UnnormalisedNormaliserEstimator::set_taylor(bool cycling_in, size_t pilot_in, double level_in, double alpha_in,
                                                 double continue_in, bool joint_in)
{
  this->taylor = true;
  this->taylor_cycling = cycling_in;
  this->taylor_pilot = std::max(pilot_in, size_t(2));
  this->taylor_level = level_in;
  this->taylor_alpha = alpha_in;
  this->taylor_continue = continue_in;
  this->taylor_joint = joint_in;
}

// (dev/plan.md 3.22 U9 R4) The sum estimate of f(m) = m^-n, m = Z(theta),
// from independent SMC estimates X_i of m (2403.20313, eq. (def_sumest) and
// Algorithm 1; 2510.03587, section 3):
//   sum_{k=0}^R gamma_k U_{R,k} / P(R >= k),  gamma_k = (-1)^k C(n+k-1, k) x0^-n,
// R ~ Geometric(p) on {0, 1, ...} (P(R >= k) = (1 - p)^k), U_{R,k} unbiased
// for (m/x0 - 1)^k: simple, prod_{i <= k} (X_i/x0 - 1); cycling, the average
// of that product over the R circular shifts of X_1, ..., X_R. x0 and p are
// chosen from n0 pilot estimates, independent of the X_i, so that the
// estimate is unbiased given them, hence unbiased. The arithmetic is on
// X_i/mhat (mhat the pilot mean): x0 and the U's scale with mhat, and the
// estimate is mhat^-n times that of the scaled problem.
double UnnormalisedNormaliserEstimator::taylor_log_estimate(const Parameters &parameters, size_t n, double *sign) const
{
  if (sign != NULL)
    *sign = 1.0;
  RandomNumberGenerator &rng = *this->rng;
  const size_t n0 = this->taylor_pilot;
  // the pilot, scaled to mean 1
  std::vector<double> pilot(n0);
  for (size_t i = 0; i < n0; ++i)
    pilot[i] = this->plugin_log_z(rng, parameters);
  const double log_mhat = ilike::log_mean_exp(pilot);
  if (!std::isfinite(log_mhat))
    return -arma::datum::inf;
  arma::colvec y(n0);
  for (size_t i = 0; i < n0; ++i)
    y(i) = std::exp(pilot[i] - log_mhat);
  const double s2 = arma::var(y);
  double x0, p;
  if (this->taylor_alpha > 0.0)
  {
    // 2510.03587: x0 = mhat/alpha (here 1/alpha), so that m/x0 is near alpha
    x0 = 1.0 / this->taylor_alpha;
    p = (this->taylor_continue > 0.0) ? 1.0 - this->taylor_continue : 1.0 / double(n0 + 1);
  }
  else
  {
    // 2403.20313 Algorithm 1: x0* = (m^2 + s^2)/m, and the (1 - level)
    // quantile of 200 bootstrap replicates of x0min = m/2 + s^2/(2m), the
    // smallest x0 with beta^2 = s^2/x0^2 + (m/x0 - 1)^2 below 1
    const double x0_star = 1.0 + s2;
    const size_t B = 200;
    std::vector<double> x0_min(B);
    for (size_t b = 0; b < B; ++b)
    {
      arma::colvec yb(n0);
      for (size_t i = 0; i < n0; ++i)
        yb(i) = y(std::min(size_t(runif(rng) * double(n0)), n0 - 1));
      const double mb = arma::mean(yb), s2b = arma::var(yb);
      x0_min[b] = mb / 2.0 + s2b / (2.0 * mb);
    }
    std::sort(x0_min.begin(), x0_min.end());
    const size_t q = std::min(size_t(std::ceil((1.0 - this->taylor_level) * double(B))), B) - 1;
    x0 = std::max(x0_min[q], x0_star);
    const double beta2 = s2 / (x0 * x0) + (1.0 / x0 - 1.0) * (1.0 / x0 - 1.0);
    p = std::min(1.0 - beta2, 1.0 / double(n0 + 1));
    if (this->taylor_continue > 0.0)
      p = 1.0 - this->taylor_continue;
  }
  if (!(p > 0.0) || !(p < 1.0))
    p = 1.0 / double(n0 + 1);
  // R ~ Geometric(p): the number of failures before the first success
  size_t R = 0;
  {
    double u = runif(rng);
    double r = std::floor(std::log(u) / std::log(1.0 - p));
    R = (std::isfinite(r) && (r < 100000.0)) ? size_t(r) : size_t(100000);
  }
  std::vector<double> d(R);
  for (size_t i = 0; i < R; ++i)
    d[i] = std::exp(this->plugin_log_z(rng, parameters) - log_mhat) / x0 - 1.0;
  // the series: sum_k (-1)^k C(n+k-1, k) U_k / (1 - p)^k
  double total = 1.0, coefficient = 1.0, survival = 1.0;
  std::vector<double> windows(this->taylor_cycling ? R : 0, 1.0);
  double simple_product = 1.0;
  for (size_t k = 1; k <= R; ++k)
  {
    coefficient = coefficient * double(n + k - 1) / double(k);
    survival = survival * (1.0 - p);
    double U;
    if (this->taylor_cycling)
    {
      // the products of the windows of length k starting at each s (circular)
      double sum = 0.0;
      for (size_t s0 = 0; s0 < R; ++s0)
      {
        windows[s0] = windows[s0] * d[(s0 + k - 1) % R];
        sum += windows[s0];
      }
      U = sum / double(R);
    }
    else
    {
      simple_product = simple_product * d[k - 1];
      U = simple_product;
    }
    const double term = ((k % 2 == 1) ? -1.0 : 1.0) * coefficient * U / survival;
    total = total + term;
  }
  if (sign != NULL)
    *sign = (total < 0.0) ? -1.0 : 1.0;
  return -double(n) * (std::log(x0) + log_mhat) + std::log(std::abs(total));
}

double UnnormalisedNormaliserEstimator::plugin_log_z(RandomNumberGenerator &rng, const Parameters &parameters) const
{
  Parameters end;
  for (const std::string &name : this->normaliser)
    end[name] = parameters[name];
  return this->base_log_evidence(rng, end, this->plugin_particles, this->plugin_steps, this->plugin_sweeps,
                                 this->plugin_resampling, this->plugin_scheme);
}

void UnnormalisedNormaliserEstimator::set_plugin(size_t particles_in, size_t steps_in, size_t sweeps_in, double resampling_threshold_in)
{
  this->plugin = true;
  this->plugin_particles = particles_in;
  this->plugin_steps = steps_in;
  this->plugin_sweeps = sweeps_in;
  this->plugin_resampling = resampling_threshold_in;
}

double UnnormalisedNormaliserEstimator::base_log_evidence(RandomNumberGenerator &rng, const Parameters &end, size_t particles_in,
                                                          size_t steps_in, size_t sweeps_in, double resampling_threshold_in,
                                                          ResamplingScheme scheme_in) const
{
  if (this->engine_normalise)
  {
    // the general engine: an SMC from the base measure to `end`
    return this->engine_normalise->log_evidence(rng, end);
  }
  const size_t P = std::max(particles_in, size_t(2));
  const size_t T = std::max(steps_in, size_t(1));
  // the path from 0 to `end` in the normaliser's parameters
  Parameters start;
  for (size_t j = 0; j < this->normaliser.size(); ++j)
    start[this->normaliser[j]] = arma::mat(arma::size(end[this->normaliser[j]]), arma::fill::zeros);
  // P draws from the base measure: a sweep at beta = 0 (from an empty field,
  // the generated sweep first fills it from the base measure)
  std::vector<Parameters> states(P);
  for (size_t i = 0; i < P; ++i)
  {
    states[i] = start.deep_copy();
    this->sweep(rng, states[i], *this->current_data);
  }
  // an SMC with resampling along the path (the shared engine, dev/plan.md 3.22 U3c)
  FieldPath path(this->variable, this->potential, this->sweep, NULL, this->normaliser, T - 1, sweeps_in, false, this->current_data);
  path.set_resampling_scheme(scheme_in);
  return path.population(rng, states, start, end, resampling_threshold_in);
}

void UnnormalisedNormaliserEstimator::set_bridges(size_t bridges_in, size_t bridge_sweeps_in)
{
  this->bridges = bridges_in;
  this->bridge_sweeps = std::max(bridge_sweeps_in, size_t(1));
}

LikelihoodEstimatorOutput* UnnormalisedNormaliserEstimator::initialise()
{
  return new UnnormalisedNormaliserEstimatorOutput(this);
}

LikelihoodEstimatorOutput* UnnormalisedNormaliserEstimator::initialise(const Parameters &parameters)
{
  return this->initialise();
}

void UnnormalisedNormaliserEstimator::setup()
{
}

void UnnormalisedNormaliserEstimator::setup(const Parameters &parameters)
{
}

void UnnormalisedNormaliserEstimator::specific_change_data(Data* new_data)
{
}

arma::mat UnnormalisedNormaliserEstimator::draw(const Parameters &parameters) const
{
  if (this->exact != NULL)
  {
    Parameters drawn = this->exact(*this->rng, parameters, *this->current_data);
    return drawn[this->variable];
  }
  if (this->engine_single || this->engine_population)
  {
    // the general engine: its kernel at the parameters, from the latent field
    // or from a draw from the base measure
    const SMCPath *engine = this->engine_single ? this->engine_single.get() : this->engine_population.get();
    Parameters state = parameters.deep_copy();
    if (state.find_vector(this->variable) == NULL)
      state[this->variable] = engine->draw_base(*this->rng, parameters)[this->variable];
    engine->draw(*this->rng, state, parameters, std::max(this->sweeps, size_t(1)));
    return state[this->variable];
  }
  // sweeps (approximate): from the field in the parameters if it is there (a
  // latent field), otherwise from the base measure
  Parameters state = parameters.deep_copy();
  for (size_t k = 0; k < std::max(this->sweeps, size_t(1)); ++k)
    this->sweep(*this->rng, state, *this->current_data);
  return state[this->variable];
}


double UnnormalisedNormaliserEstimator::log_mean_exp(const std::vector<double> &log_weights)
{
  return ilike::log_mean_exp(log_weights);
}

// Annealed importance sampling (Neal 2001) from the field at theta to the
// auxiliary distribution at theta_hat: with vartheta_k = theta + k/(K+1)
// (theta_hat - theta), k = 0, ..., K+1, u_0 = field (drawn at theta) and u_k
// made from u_{k-1} by sweeps that leave the field at vartheta_k invariant,
// the weight sum_{k=0}^{K} log gamma(u_k | vartheta_{k+1}) - log gamma(u_k | vartheta_k)
// has exp(weight) unbiased for Z(theta_hat)/Z(theta). (For ising and potts,
// whose potentials are linear in beta, this straight path is the geometric
// bridge gamma(.|theta)^(1-s) gamma(.|theta_hat)^s.)
double UnnormalisedNormaliserEstimator::annealed_log_weight(const arma::mat &field, const Parameters &parameters) const
{
  if (field.has_nan())
    return -arma::datum::inf;
  Parameters state = parameters.deep_copy();
  state[this->variable] = field;
  if (this->engine_single)
    return this->engine_single->single(*this->rng, state, parameters, this->at_parameters());
  return this->path().single(*this->rng, state, parameters, this->at_parameters());
}

FieldPath UnnormalisedNormaliserEstimator::path() const
{
  FieldPath path(this->variable, this->potential, this->sweep, NULL, this->normaliser, this->bridges, this->bridge_sweeps, false, this->current_data);
  path.set_resampling_scheme(this->population_scheme); // (C384)
  return path;
}

Parameters UnnormalisedNormaliserEstimator::at_parameters() const
{
  if (!this->at_set)
    ilike::stop("normaliser = sav(…, at = adaptive): theta_hat is set from the particles at each step of SMC_marginal (or of "
               "SMC_with_MCMC, with path = nodes(…)), so this factor can only be used there; elsewhere give at = a value.");
  Parameters end;
  for (size_t j = 0; j < this->normaliser.size(); ++j)
    end[this->normaliser[j]] = arma::mat(1, 1, arma::fill::value(this->at[j]));
  return end;
}

void UnnormalisedNormaliserEstimator::set_resampling_schemes(ResamplingScheme population_in, ResamplingScheme normalise_in,
                                                             ResamplingScheme plugin_in)
{
  this->population_scheme = population_in;
  this->normalise_scheme = normalise_in;
  this->plugin_scheme = plugin_in;
}

void UnnormalisedNormaliserEstimator::set_engine(SMCPath* single_in, SMCPath* population_in, SMCPath* normalise_in, size_t draw_sweeps_in)
{
  // ((C384) the general engine's paths take the same schemes)
  if (population_in != NULL)
    population_in->set_resampling_scheme(this->population_scheme);
  if (normalise_in != NULL)
    normalise_in->set_resampling_scheme(this->normalise_scheme); // (estimate(smc(…))'s too: the recipe sets both)
  this->engine_single.reset(single_in);
  this->engine_population.reset(population_in);
  this->engine_normalise.reset(normalise_in);
  this->sweeps = std::max(draw_sweeps_in, size_t(1));
}

}
