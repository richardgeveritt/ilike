#ifndef SUBSPACEBASIS_H
#define SUBSPACEBASIS_H

#include <RcppArmadillo.h>
using namespace Rcpp;

#include <string>
#include <vector>
#include <memory>

namespace ilike
{

class SMCOutput;
class Factors;
class Index;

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
  // generation. factors and the likelihood index give the gradients of the
  // log likelihood (the annealing variable, if any, set to 1 for them)
  void estimate(SMCOutput* current_state,
                Factors* factors,
                Index* likelihood_index,
                const std::string &annealing_variable);

  const std::string& get_name() const { return this->name; }
  const std::string& get_variable() const { return this->variable; }
  std::string block_variable(const std::string &block) const;
  bool has_gaussian_prior() const { return this->gaussian_prior; }
  const arma::mat& prior_covariance_matrix() const { return this->prior_covariance; }
  bool is_estimated() const { return this->estimated; }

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
  // a new estimate from the weighted outer products C of the gradients (d x d)
  void estimate_from(const arma::mat &C);

private:

  void set_basis(size_t k);
  void decompose(const arma::mat &C);
  void choose_k(size_t this_step, bool first);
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
  arma::uword rows = 0, cols = 0;
  size_t k = 0;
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
