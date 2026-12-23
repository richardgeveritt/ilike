#ifndef LAPLACELIKELIHOODESTIMATOR_H
#define LAPLACELIKELIHOODESTIMATOR_H

#include <RcppArmadillo.h>
using namespace Rcpp;

#include <functional>
#include <memory>
#include <vector>
#include <Eigen/Sparse>
#include <string>
#include "likelihood_estimator.h"
#include "likelihood_estimator_output.h"
#include "ilike_header.h"

namespace ilike
{

class Factors;
class Index;
class VectorFactorVariables;
class LaplaceLikelihoodEstimatorOutput;
class LaplaceApproximation;

// (I4 (c)) the importance check at one point: draws x from the Laplace
// approximation's Gaussian, weighted by exp(f(x)) / N(x), f the inner log density
struct LaplaceCheck
{
  size_t draws = 0;
  RandomNumberGenerator* rng = NULL;
  arma::colvec log_weights;   // one per draw
  double laplace = 0.0;       // the Laplace value at the point
  arma::colvec mean, second;  // the weighted mean and second moment of each element
  // (A) the annealed check: an SMC sampler of `draws` particles from the
  // Gaussian to the inner density (pCN moves about the Gaussian, `moves` per
  // step, autocorrelation rho), giving log_evidence (in log_weights' place),
  // the number of tempering steps and the final effective sample size
  bool annealed = false;
  size_t moves = 5;
  double rho = 0.5;
  bool adapt = true; // (L1) rho tuned per particle by esjd (false: fixed at rho)
  double log_evidence = arma::datum::nan;
  size_t steps = 0;
  double ess = arma::datum::nan;
};

// (I1, C553, dev/algorithms/optimisation.md) integrate x with laplace(…): the
// factor of x's prior and the terms reading x, integrated over x by the
// Laplace approximation at the outer parameters theta,
//   log p~(y_x | theta) = log p(y_x, xhat | theta) + (d/2) log 2 pi - (1/2) log|H|,
// xhat the mode of x given y and theta, H the negative Hessian of the inner
// log density there (LaplaceApproximation, C552). Deterministic (no random
// numbers): the Laplace-approximate likelihood, exact when x given y and
// theta is Gaussian. The inner factors' gradient and Hessian in x are the
// model's (generated for statements; differences of the gradient otherwise).
// Each output keeps xhat; a proposed point's search starts from the current
// point's xhat (carry_over_from), so a move on theta costs a few Newton steps.
class LaplaceLikelihoodEstimator : public LikelihoodEstimator
{
public:
  LaplaceLikelihoodEstimator();
  // inner_factors_in: the inner model's factors (taken)
  LaplaceLikelihoodEstimator(RandomNumberGenerator* rng_in, size_t* seed_in, Data* data_in,
                             Factors* inner_factors_in, const std::string &variable_in,
                             double tolerance_in, size_t max_iterations_in, SimulateIndependentProposalPtr simulate_in,
                             bool smcfixed_flag_in, const std::string &sparse_in = "auto", int rank_one_factor_in = -1);
  virtual ~LaplaceLikelihoodEstimator();
  LaplaceLikelihoodEstimator(const LaplaceLikelihoodEstimator &another);
  void operator=(const LaplaceLikelihoodEstimator &another);
  LikelihoodEstimator* duplicate() const;

  LikelihoodEstimatorOutput* initialise();
  LikelihoodEstimatorOutput* initialise(const Parameters &parameters);
  void setup();
  void setup(const Parameters &parameters);

  // the approximation at the outer parameters, from start (x's starting
  // value; empty: zeros of x's shape, found from a draw-free first call)
  // (I4) with gradient_variable: also the gradient of the value in that outer
  // parameter, through the inner mode, into *gradient (in its shape)
  // (C561) with large: above the dense limit, the approximation itself (its
  // sparse factor), for draws; reset otherwise
  double log_approximation(const Parameters &parameters, arma::mat &start, arma::mat &mode, arma::mat &covariance,
                           arma::colvec &variances, const std::string* gradient_variable = NULL, arma::mat* gradient = NULL,
                           std::shared_ptr<const LaplaceApproximation>* large = NULL,
                           const arma::uvec* simplified_elements = NULL, arma::mat* simplified = NULL,
                           LaplaceCheck* check = NULL) const;
  const std::string& get_variable() const { return this->variable; }
  // (B2, dev/algorithms/optimisation.md) integrate [x, u] with laplace(…): the
  // latent field is z = (vec x, vec u, …); variable is the names joined by
  // commas, names the list (one name for a single variable)
  const std::vector<std::string>& get_names() const { return this->names; }
  bool joint() const { return this->names.size() > 1; }
  // z written into the parameters, variable by variable (one variable: z in
  // its shape); the shapes are those found when the approximation was made
  void write_latent(Parameters &parameters, const arma::mat &z) const;
  // each element of z: its variable and its (1-based) element number
  void latent_labels(std::vector<std::string> &variables, std::vector<int> &elements) const;
  // (B2) the exact constraints per variable ("none", "sum" or "components:E"),
  // and the variable of a soft sum-to-zero term (the rank-one part)
  void set_constraints(const std::vector<std::string> &constraints_in) { this->constraints = constraints_in; this->constraint_rows.reset(); }
  void set_rank_one_variable(const std::string &variable_in) { this->rank_one_variable = variable_in; }
  // (C587) more soft sum-to-zero terms, each of another variable of the list:
  // their inner factors' places and variables (left out of the sparse
  // pattern, each a column of the low-rank part)
  void set_extra_soft_terms(const std::vector<int> &factors_in, const std::vector<std::string> &variables_in);
  // (C565, dev/algorithms/conditional-smc.md B2) when a sample_path(x) move
  // draws x for the chain, a chain started without x gets its first x drawn
  // here, from the Laplace approximation at the starting parameters (as the
  // first sample_path move would draw it), so initial_values need not give x
  void set_draws_at_start(bool draws_in) { this->draws_at_start = draws_in; }
  bool has_missing(const Parameters &parameters) const
  {
    if (!this->draws_at_start)
      return false;
    for (const std::string &name : this->names)
      if (parameters.find_vector(name) == NULL)
        return true;
    return false;
  }
  double draw_missing(RandomNumberGenerator &rng, Parameters &parameters, bool weighted);

protected:
  friend LaplaceLikelihoodEstimatorOutput;
  void specific_change_data(Data* new_data);
  void make_copy(const LaplaceLikelihoodEstimator &another);
  std::unique_ptr<Factors> inner_factors;
  std::unique_ptr<Index> inner_index;
  std::string variable;
  // (B2) the variables of the latent field, their exact constraints, the
  // variable of the soft term, and their shapes (found at the first
  // approximation: rows, columns)
  std::vector<std::string> names;
  std::vector<std::string> constraints;
  std::string rank_one_variable;
  mutable double simplified_cutoff = 0.0;
  mutable size_t simplified_passes = 0;
  mutable std::vector<arma::uword> shape_rows, shape_columns;
  void find_shapes(const Parameters &parameters, const std::string &who) const;
  arma::uword offset_of(size_t k) const;
  // (B2 stage 2) a direction over z written as "<prefix><v>" for each
  // variable v (its slice, in its shape); and T[., d1, d2] over z from the
  // factors in rest, stacking each variable's rows (the directions already in
  // with)
  void set_direction(Parameters &with, const std::string &prefix, const arma::colvec &z) const;
  arma::colvec third_rows(const VectorFactorVariables* outputs, const Index* rest, const Parameters &with, arma::uword n,
                          const std::function<void(const std::exception&)> &refuse) const;
  // (B2) where the soft term's variable sits in z (one variable: all of z)
  arma::uword rank_one_block_start(const std::string &variable) const
  {
    if (this->names.size() < 2)
      return 0;
    for (size_t k = 0; k < this->names.size(); ++k)
      if (this->names[k] == variable)
        return this->offset_of(k);
    return 0;
  }
  arma::uword rank_one_block_size(const std::string &variable, arma::uword n) const
  {
    if (this->names.size() < 2)
      return n;
    for (size_t k = 0; k < this->names.size(); ++k)
      if (this->names[k] == variable)
        return this->shape_rows[k]*this->shape_columns[k];
    return n;
  }
  std::vector<int> extra_soft_factors;
  std::vector<std::string> extra_soft_variables;
  mutable std::vector<double> extra_soft_c;
  double tolerance = 1e-8;
  size_t max_iterations = 100;
  SimulateIndependentProposalPtr simulate = NULL; // x's generated simulator: its shape, once
  // (I3b, C556) sparse = auto (above 200 elements) | true | false: the Hessian
  // in x from differences of the exact gradient along the colours of its
  // sparsity pattern (found once, then kept), and a sparse Cholesky factor
  std::string sparse = "auto";
  // (C556) the inner factor that is a soft sum-to-zero term (-1: none): left
  // out of the sparse pattern and taken as c (sum x)^2 / -2, c found once
  int rank_one_factor = -1;
  std::unique_ptr<Index> sparse_index; // the inner factors without it
  mutable double rank_one_c = -1.0;
  mutable std::vector<std::vector<arma::uword>> pattern; // each column's rows
  mutable std::vector<std::vector<arma::uword>> colours; // columns sharing no row
  mutable bool pattern_found = false;
  // (C557) H v, exactly: each factor's generated second derivatives in the
  // directional mode (one dual pass), or its full block times v
  typedef std::function<arma::colvec(const arma::colvec&, const arma::colvec&)> HessianVector;
  void find_pattern(const HessianVector &hessian_vector, const arma::colvec &x) const;
  void sparse_hessian(const HessianVector &hessian_vector, const arma::colvec &x, Eigen::SparseMatrix<double> &H) const;
  // (C557) hessian = exact (default: a factor without second derivatives is
  // refused) or differences (of the exact gradient, when asked for)
  std::string hessian_kind = "exact";
  // (C558) an exact constraint on x: "none", "sum" (sum(x) = 0: rw1/rw2 with
  // constraint = exact) or "components:E" (sum 0 over each connected part of
  // the graph whose edges are the data E: besag with constraint = exact); its
  // rows A, made once for x's length
  std::string constraint = "none";
  bool draws_at_start = false; // (C565)
  mutable arma::mat constraint_rows;
  arma::mat gradient_through_mode(const LaplaceApproximation &laplace, const std::function<Parameters(const arma::colvec&)> &at,
                                  const std::string &theta, const std::string &who) const;
  // (I4 (b)) per element asked for: the mean's shift and the skewness of the
  // simplified Laplace marginal
  arma::mat simplified_terms(const LaplaceApproximation &laplace, const std::function<Parameters(const arma::colvec&)> &at,
                             const arma::uvec &elements, const std::string &who) const;
  void check_terms(const LaplaceApproximation &laplace, const std::function<Parameters(const arma::colvec&)> &at,
                   LaplaceCheck &check) const;
  // (A) the annealed check: tempered SMC from N(xhat, Sigma) to the inner density
  void annealed_check_terms(const LaplaceApproximation &laplace, const std::function<Parameters(const arma::colvec&)> &at,
                            LaplaceCheck &check) const;
  struct PatternEntries
  {
    std::vector<std::vector<arma::uword>> colours;
    std::vector<arma::uword> rows, columns;
    arma::colvec sigma;
    bool by_colours = false;
  };
  PatternEntries pattern_entries(const LaplaceApproximation &laplace, arma::uword n) const;
  static arma::colvec covariance_column(const LaplaceApproximation &laplace, arma::uword b, arma::uword n);
  const arma::mat& constraint_matrix(arma::uword n, const std::string &who) const;
  arma::mat constraint_rows_for(const std::string &spec, arma::uword n, const std::string &who) const;
public:
  void set_hessian_kind(const std::string &kind_in) { this->hessian_kind = kind_in; }
  // (T, C585) the simplified marginals' truncation (0: exact), and the number
  // of third-derivative passes the last call made for them
  void set_simplified_cutoff(double cutoff_in) const { this->simplified_cutoff = cutoff_in; }
  size_t get_simplified_passes() const { return this->simplified_passes; }
  void set_constraint(const std::string &constraint_in) { this->constraint = constraint_in; this->constraint_rows.reset(); }
protected:
};

class LaplaceLikelihoodEstimatorOutput : public LikelihoodEstimatorOutput
{
public:
  LaplaceLikelihoodEstimatorOutput();
  LaplaceLikelihoodEstimatorOutput(LaplaceLikelihoodEstimator* estimator_in);
  virtual ~LaplaceLikelihoodEstimatorOutput();
  LaplaceLikelihoodEstimatorOutput(const LaplaceLikelihoodEstimatorOutput &another);
  void operator=(const LaplaceLikelihoodEstimatorOutput &another);
  LikelihoodEstimatorOutput* duplicate() const;

  void simulate();
  void simulate(const Parameters &parameters);
  void evaluate_smcfixed_part(const Parameters &parameters);
  void evaluate_smcadaptive_part_given_smcfixed(const Parameters &parameters);
  void subsample_simulate(const Parameters &parameters);
  void subsample_evaluate_smcfixed_part(const Parameters &parameters);
  void subsample_evaluate_smcadaptive_part_given_smcfixed(const Parameters &parameters);
  LikelihoodEstimator* get_likelihood_estimator() const;
  arma::mat get_gradient_of_log(const std::string &variable, const Parameters &x);
  arma::mat subsample_get_gradient_of_log(const std::string &variable, const Parameters &x);
  bool carries_over() const { return true; }
  void carry_over_from(const LikelihoodEstimatorOutput &previous, const Parameters &previous_parameters,
                       const Parameters &new_parameters, const std::vector<std::string>* changed = NULL);
  void forget_you_were_already_written_to_file();
  void close_ofstreams();
  void write_to_file(const std::string &directory_name, const std::string &index = "");

  // the mode of x and the Gaussian's covariance at the last evaluation
  const arma::mat& get_mode() const { return this->mode; }
  const arma::mat& get_covariance() const { return this->covariance; }
  // (C559) the marginal variances (by selected inversion above the dense limit)
  const arma::colvec& get_variances() const { return this->variances; }
  // (C561) a draw of x from N(xhat, Sigma) at the last evaluation, in x's
  // shape: from the dense covariance (by its eigenvalues when conditioned on
  // an exact constraint), or above 3000 elements from the sparse factor
  arma::mat draw(RandomNumberGenerator &rng) const;
  // (I4 (b)) per element (0-based) asked for: the simplified Laplace marginal's
  // mean shift and skewness at x
  arma::mat simplified_terms(const Parameters &x, const arma::uvec &elements);
  // (I4 (c)) the importance check at x (check.draws and check.rng given)
  void check(const Parameters &x, LaplaceCheck &check);

protected:
  friend LaplaceLikelihoodEstimator; // (C565) draw_missing
  double current(const Parameters &parameters);
  void make_copy(const LaplaceLikelihoodEstimatorOutput &another);
  LaplaceLikelihoodEstimator* estimator = NULL;
  arma::mat start;      // where the search starts (the current point's mode, when carried over)
  arma::mat mode;
  arma::mat covariance;
  arma::colvec variances;
  std::shared_ptr<const LaplaceApproximation> large; // (C561) above the dense limit only
  bool made = false;
  double value = 0.0;
  double log_likelihood_smcfixed_part = 0.0;
};

}

#endif
