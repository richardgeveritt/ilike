#ifndef SUBSPACEBASIS_H
#define SUBSPACEBASIS_H

#include "linear_algebra.h"

#include <string>
#include <vector>
#include <memory>
#include "distributions.h"
#include "parameters.h"
#include <functional>

namespace ilike
{

class SMCOutput;
class Factors;
class Index;

// The generator of the prior draws that a subspace is found from (estimate = prior,
// draws = n): the same in every run, whatever the run's seed, so that runs that differ
// in their seed have the same subspace. Its own seed is odd and above 2^53, so it is not
// a number that R can give as a run's seed. (Seed 1, or a jump from it, would be the
// stream of a run with seed = 1, or of one of its chunks: chunk_streams.)
inline RandomNumberGenerator subspace_draws_generator()
{
  return RandomNumberGenerator(0xA0761D6478BD642FULL);
}

// (dev/algorithms/active-subspaces.md R2a) The basis of an active subspace of
// a vector variable theta, declared in an SMC algorithm section
// (subspace s = active_subspace(theta, k = …, estimate = …)) and shared by
// the moves that name it (subspace = s.active | s.inactive). It is state of
// the sampler: estimated before the moves of each SMC step (adaptive), or
// once from the initial particles (prior), from the weighted outer products
// of the likelihood's gradients at the particles. A = the first k
// eigenvectors (the active directions), B = the others; the coordinates of
// theta are s_active = A'(theta - c) and s_inactive = B'(theta - c), c the
// prior mean (or 0). For a fixed basis every move on one block given the
// other is a change of coordinates with Jacobian 1, so it keeps its target.
// (AS9) k = ess(floor, …): k_t the smallest k on the grid for which the
// median, over `particles` members drawn from the weighted population, of the
// ESS fraction of `draws` importance weights l_t(c + A a + inactive draw) is
// at least the floor (the SMC paper's rule)
struct SubspaceEssRule
{
  double floor = 0.0;               // 0: not this rule
  size_t particles = 50;
  size_t draws = 100;
  std::vector<size_t> grid;          // increasing
  bool from_previous = true;         // the search starts at k_{t-1} (default), or at 1
};

// (AS9) the population the ESS rule reads: one point (theta's vectorised
// value) per member, their weights, and log l at the current target of the
// rows of a matrix of points, for member m
struct SubspacePopulation
{
  arma::mat points;                  // members x d
  arma::colvec weights;
  std::function<arma::colvec(size_t, const arma::mat&)> log_likelihood;
  RandomNumberGenerator* rng = NULL;
};

class SubspaceBasis
{
public:

  SubspaceBasis(const std::string &name_in,
                const std::string &variable_in,
                const std::vector<double> &k_in,
                bool adaptive_in,
                size_t draws_in,
                const arma::colvec &prior_mean_in,
                const arma::mat &prior_covariance_in,
                bool gaussian_prior_in);

  // before the moves of an SMC step: the basis from the current (reweighted)
  // generation, which approximates the current target (see the note in
  // SMCMCMCMove::simulate_smc). factors and the likelihood index give the gradients of the
  // log likelihood (the annealing variable, if any, set to 1 for them)
  void estimate(SMCOutput* current_state,
                Factors* factors,
                Index* likelihood_index,
                const std::string &annealing_variable,
                const Parameters &schedule_parameters,
                RandomNumberGenerator* rng);

  // (AS13) a prior subspace estimated before a run with no particles yet (MCMC)
  void estimate_from_prior_draws(const Parameters &template_parameters,
                                 Factors* factors,
                                 Index* likelihood_index,
                                 const std::string &annealing_variable);

  // (AS9) the ESS rule for k
  void set_ess_rule(const SubspaceEssRule &rule);
  bool uses_ess_rule() const { return this->ess_rule.floor > 0.0; }
  // the current k, and (AS9) the median ESS fraction at it (NaN when k was
  // not chosen by the ESS rule)
  size_t get_k() const { return this->k; }
  double get_median_ess() const { return this->median_ess; }

  const std::string& get_name() const { return this->name; }
  const std::string& get_variable() const { return this->variable; }
  std::string block_variable(const std::string &block) const;
  bool has_gaussian_prior() const { return this->gaussian_prior; }
  const arma::mat& prior_covariance_matrix() const { return this->prior_covariance; }
  bool is_estimated() const { return this->estimated; }
  // (AS11) estimate = adaptive or prior; prior: the number of prior draws (0:
  // the initial particles) and the prior's mean
  bool is_adaptive() const { return this->adaptive; }
  size_t prior_draws() const { return this->draws; }
  const arma::colvec& prior_mean_vector() const { return this->prior_mean; }

  // the coordinates' matrices: A (block "active") or B ("inactive")
  const arma::mat& block_matrix(const std::string &block) const;
  const arma::colvec& get_centre() const { return this->centre; }
  // the shape of theta (rows, columns)
  arma::uword theta_rows() const { return this->rows; }
  arma::uword theta_cols() const { return this->cols; }
  // changes whenever the basis (or its k) changes
  size_t get_version() const { return this->version; }

  // the prior of one block's coordinates given the other's (Gaussian
  // prior): mean = gain * other, covariance cov
  void block_prior(const std::string &block, arma::mat &gain, arma::mat &covariance) const;

  // (AS7) a subspace of a points variable T (N rows, each a point in theta's
  // space): its coordinates are a = A'(T_1 - c), common to the rows, and
  // P_n = B'(T_n - c), one row per point; it is estimated by the
  // reprojection that names it (from the points' own weights), not by
  // estimate()
  void set_points(size_t number_of_points_in) { this->number_of_points = number_of_points_in; }
  size_t points() const { return this->number_of_points; }
  // a new estimate from the weighted outer products C of the gradients (d x d).
  // before_first_target: the initial reprojection, on the prior draws before
  // the first target: it uses the first entry of a schedule of k without
  // using it up, so that target t uses k_t, as for a vector's subspace
  // (estimated first at target 1)
  void estimate_from(const arma::mat &C, const SubspacePopulation* population = NULL, bool before_first_target = false);

  // (AS8) theta's Gaussian prior N(c, S) given its active coordinates
  // a = A'(x - c), without B (O(dk) beyond a draw from the prior): the
  // conditional mean is c + G a, G = S A (A'S A)^-1, and by Matheron's rule
  // xi - G A' xi, xi ~ N(0, S), is a draw from the conditional covariance.
  // conditional_draw: the pCN step from x with its active part kept,
  // mu + rho (x - mu) + sqrt(1 - rho^2) (xi - G A' xi), mu = c + G A'(x - c)
  arma::colvec conditional_draw(RandomNumberGenerator &rng, const arma::colvec &x, double rho) const;
  // (C458) the conditional mean c + G A'(x - c)
  arma::colvec conditional_mean(const arma::colvec &x) const
  {
    return this->centre + this->conditioner*(this->A.t()*(x - this->centre));
  }
  // log N(x; c, S), with the factorisation made once
  double prior_log_density(const arma::colvec &x) const;
  // the prior of the active coordinates, N(0, A'S A): its precision and log
  // determinant (made when the basis changes)
  const arma::mat& active_prior_precision() const { return this->active_precision; }
  double active_prior_log_determinant() const { return this->active_log_determinant; }
  // (AS12) log N(a; 0, A'S A), a = A'(x - c): the prior of x's active coordinates
  double active_prior_log_density(const arma::colvec &x) const;
  // (AS13 step 3) the mirror of conditional_draw: x with its inactive
  // coordinates i = B'(x - c) kept and its active ones drawn from the prior's
  // a | i, without B (O(dk) for a diagonal prior): precision P = A'QA (Q the
  // prior's precision), mean -P^-1 A'Q r, r = x - AA'(x - c) - mu; the result
  // x + A(a' - a). With rho > 0 the pCN step for that distribution, as in
  // conditional_draw: a' = m + rho (a - m) + sqrt(1 - rho^2) R z, m its mean and
  // R R' its covariance. need_active_conditional: made from then on whenever the
  // basis changes (only the moves that use it pay for it)
  void need_active_conditional();
  arma::colvec active_conditional_draw(RandomNumberGenerator &rng, const arma::colvec &x, double rho = 0.0) const;

private:
  arma::mat gradient_outer_products(size_t m_points,
                                    const std::function<Parameters(size_t)> &point_of,
                                    const std::function<double(size_t)> &weight_of,
                                    Factors* factors,
                                    Index* likelihood_index,
                                    const std::string &annealing_variable);

  void set_basis(size_t k);
  void decompose(const arma::mat &C);
  void choose_k(size_t this_step, bool first, const SubspacePopulation* population);
  size_t choose_k_by_ess(const SubspacePopulation &population);
  size_t number_of_points = 0;

  std::string name;
  std::string variable;
  std::vector<double> k_spec;
  bool adaptive;
  size_t draws;
  bool gaussian_prior;
  arma::colvec prior_mean;
  arma::mat prior_covariance;

  arma::colvec centre;
  arma::mat eigenvectors;   // all, decreasing eigenvalues
  arma::colvec eigenvalues;
  arma::mat A, B;
  // (AS8) the prior's factorisation (once) and its conditional given the
  // active coordinates (each time the basis changes)
  bool prior_diagonal = false;
  arma::colvec prior_sd, prior_inverse_variance;
  arma::mat prior_root, prior_precision;
  double prior_log_normaliser = 0.0;
  arma::mat conditioner;         // G = S A (A'S A)^-1
  arma::mat active_precision;    // (A'S A)^-1
  double active_log_determinant = 0.0;
  // (AS13 step 3) a | i: P^-1 A'Q (k x d) and the root R (k x k, R R' = P^-1)
  bool active_conditional_needed = false;
  arma::mat active_given_gain, active_given_root;
  void make_active_conditional();
  arma::uword rows = 0, cols = 0;
  size_t k = 0;
  SubspaceEssRule ess_rule;
  double median_ess = arma::datum::nan;
  bool warned_floor = false;
  size_t step = 0;          // the number of SMC steps estimated at
  size_t version = 0;
  bool estimated = false;
};

// (R2b) the subspace of the SMC whose moves are being built (recipe_mcmc.cpp)
std::shared_ptr<SubspaceBasis> find_building_subspace(const std::string &name);
// (AS7) the same, or NULL when no SMC's subspaces are being built
std::shared_ptr<SubspaceBasis> find_building_subspace_if_any(const std::string &name);

}

#endif
