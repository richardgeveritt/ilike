#ifndef SCORINGRULEDENSITYESTIMATOR_H
#define SCORINGRULEDENSITYESTIMATOR_H

#include <RcppArmadillo.h>
#include <functional>
using namespace Rcpp;

#include "density_estimator.h"
#include "scored_rows.h"

namespace ilike
{

// (GB1, dev/algorithms/generalised-bayes.md GB-1, GB-8) A scoring rule (or a
// discrepancy) between the simulations x_1:m of a model at theta and the
// observations y_1:n, used by DensityLikelihoodEstimator in place of a
// density: its "log density at the data" is -rate * loss, so the factor is
// exp(-w * loss), a generalised (Gibbs) posterior's factor. The observations
// are the rows of the data variables (columns joined across variables); each
// simulation is one observation (its variables flattened, as many elements as
// an observation's row).
//   energy_score: loss = sum_i [2/m sum_j |x_j - y_i|^beta
//                               - 1/(m(m-1)) sum_{j != k} |x_j - x_k|^beta]
//   kernel_score: loss = sum_i [1/(m(m-1)) sum_{j != k} k(x_j, x_k)
//                               - 2/m sum_j k(x_j, y_i)]
//   mmd:          loss = n * MMD^2(x_1:m, y_1:n) (U- or V-statistic), which is
//                 the kernel score's plus a constant (for the U-statistic), so
//                 rate = 1 means the same in both
// with the Gaussian kernel k(a, b) = exp(-|a - b|^2 / (2 bandwidth^2)). The
// energy and kernel scores' estimates (and the U-statistic MMD^2) are
// unbiased for the score; exp(-rate * estimate) is not unbiased for
// exp(-rate * score), so pseudo-marginal methods target an approximation that
// improves as m grows (as for synthetic likelihood).
enum class ScoringRuleKind { energy = 0, kernel = 1, mmd = 2 };

// (GB3) a reparameterised simulator's Jacobian: d x / d variable (rows the
// observation's elements, columns the variable's elements) at the noise u,
// for x = h(theta, u); generated from the user's templated h by forward-mode
// automatic differentiation
// (now in simulation_jacobian.h, shared with the other estimators)

class ScoringRuleDensityEstimator : public DensityEstimator
{

public:

  ScoringRuleDensityEstimator();
  ScoringRuleDensityEstimator(const std::vector<std::string> &variables_in,
                              ScoringRuleKind kind_in,
                              double beta_in,
                              double bandwidth_in,
                              bool v_statistic_in,
                              double rate_in);
  virtual ~ScoringRuleDensityEstimator();

  ScoringRuleDensityEstimator(const ScoringRuleDensityEstimator &another);
  void operator=(const ScoringRuleDensityEstimator &another);
  DensityEstimator* duplicate() const;

  DensityEstimatorOutput* initialise();

  // the bandwidth by the median heuristic (when none was given) and the MMD's
  // observation term, from the observations
  void prepare(const Parameters &data);

  // the observations as rows (n x d)
  arma::mat observation_rows(const Parameters &data) const;
  // the loss times the rate, for simulations x (m x d) and observations y (n x d)
  // (GB11) with observation weights c (one per row of y; empty: all 1), the
  // loss sum_i c_i S(x, y_i): the observation terms weighted, the
  // simulations' pairwise term counted sum_i c_i times (data tempering: c is
  // 1 for the rows taken in, r for the next, 0 for the rest)
  double rated_loss(const arma::mat &x, const arma::mat &y, const arma::colvec &c = arma::colvec()) const;
  // (GB11) the observation weights at k rows taken in and the share r of the
  // next, in the tempering order (the rows' own, or a permutation)
  arma::colvec observation_weights(arma::uword n, long k, double r) const;
  void set_tempering_order(const std::vector<size_t> &order_in) { this->tempering_order = order_in; }
  // (GB2b) the loss (without the rate) of weighted simulations: the
  // simulations x_a with weights v_a (summing to 1) stand for the mixture
  // sum_a v_a delta_{x_a}, and the pairwise terms are the weighted
  // U-statistic sum_{a != b} v_a v_b f(x_a, x_b) / (1 - sum_a v_a^2) (the
  // V-statistic, for mmd with statistic = v, includes a = b); empty weights:
  // equal weights, as loss_of
  double loss_of(const arma::mat &x, const arma::colvec &weights, const arma::mat &y) const;
  double get_rate() const { return this->rate; }

  // (GB3) the gradient of -rate * loss with respect to variable, for
  // simulations x (m x d) made from the noise rows (m x q) at parameters, by
  // the chain rule through the generator's Jacobian
  bool has_gradient() const { return this->has_generator_jacobian(); }
  // (GB-19 S3) data: the data, for a generator given it (covariates)
  arma::mat gradient_of_log(const std::string &variable, const Parameters &parameters,
                            const arma::mat &x, const arma::mat &noise, const arma::mat &y,
                            const arma::colvec &c = arma::colvec(), arma::mat* whole = NULL,
                            const arma::colvec &c_whole = arma::colvec()) const;
  // d loss / d x_a for each simulation a (m x d), equal weights
  arma::mat loss_gradient_in_simulations(const arma::mat &x, const arma::mat &y, const arma::colvec &c = arma::colvec()) const;
  // (GB-19 S3) the same for the rule as it is used: row by row (prequential,
  // or with covariates) each row's simulations against its observation, the
  // gradients put back in the simulations' columns; otherwise as above
  arma::mat simulation_gradient(const arma::mat &x, const arma::mat &y, const arma::colvec &c = arma::colvec()) const;

  // (GB4) prequential: each simulation is a forecast of every row from
  // `from` (numbered from 1) to the last, stacked as rows (flattened, column
  // by column); the loss is the sum over rows t of the score of row t's
  // forecasts at row t, of which the first k count fully and row k + 1 with
  // the share r (data tempering); k beyond the terms: all of them
  void set_prequential(size_t from_in) { this->prequential_from = from_in; }
  // (GB-19 S3) with covariates: each simulation is a whole data set at the
  // observed covariates, scored row by row as a prequential rule from row 1;
  // the rows are exchangeable, so data tempering may take them in a random order
  // (GB-19 S3; GB4-M: from the given first row scored, 1 by default)
  void set_covariate_rows() { if (this->prequential_from == 0) this->prequential_from = 1; this->covariate_rows = true; }
  size_t get_prequential_from() const { return this->prequential_from; }
  // (generalised-bayes.md RL1) sbi(…, rows = r): a prequential rule scores
  // only the rows listed in the data variable r (term j is the j-th listed)
  void set_rows_variable(const std::string &rows_variable_in) { this->rows_variable = rows_variable_in; }
  // (GB4-M) where row t's forecasts are in a simulation scored row by row:
  // element (t, c) at offset + t + c * stride, with stride the simulation's
  // rows (a whole data set at the data has every row; a simulation drawn row
  // by row has the rows scored only) and offset its rows before the first
  // scored; checked and returned here
  arma::uword row_stride(const arma::mat &x, const arma::mat &y) const;
  bool has_covariate_rows() const { return this->covariate_rows; }
  bool has_tempering_order() const { return !this->tempering_order.empty(); }
  // (GB5) pro(…): the simulations are `copies` blocks of equal size, one per
  // copy (in order), and the pairwise term is the mixture's, estimated
  // without bias: within-copy pairs averaged over M(M - 1), between-copy
  // pairs over M^2, each weighted 1/copies^2 (one copy: the usual U-statistic)
  void set_copies(size_t copies_in) { this->copies = (copies_in > 0) ? copies_in : 1; }
  // (GB10) the copied variables, for the gradient: simulation a, of copy
  // j, has its Jacobian at copy j's parameters, and adds to row j
  void set_copy_variables(const std::vector<std::string> &variables_in) { this->copy_variables = variables_in; }
  bool is_prequential() const { return this->prequential_from > 0; }
  size_t number_of_terms(const Parameters &data) const { return this->observation_rows(data).n_rows; }
  // (generalised-bayes.md GB-16) an MMD's value over its first k observations
  // with all the data's observation term, minus that with the first k's own:
  // -rate k (term(all) - term(first k)); 0 for the other rules
  double observation_term_shift(const Parameters &data, arma::uword k) const;
  double prequential_rated_loss(const arma::mat &x, const arma::mat &y, size_t k, double r) const;
  // (GB4) term t's rated loss alone (t from 0)
  double prequential_term(const arma::mat &x, const arma::mat &y, arma::uword t) const;

  // the pairwise term's mean, 1/(m(m-1)) sum_{j != k} f(x_j, x_k), or its
  // stratified form over copies (GB5)
  double pair_mean(const arma::mat &x, const std::function<double(const arma::rowvec &, const arma::rowvec &)> &f) const;

  ScoringRuleKind get_kind() const { return this->kind; }
  double get_bandwidth() const { return this->bandwidth; }

protected:

  void make_copy(const ScoringRuleDensityEstimator &another);

  ScoringRuleKind kind;
  double beta;
  double bandwidth;          // <= 0: not yet set (median heuristic in prepare)
  bool v_statistic;
  double rate;
  double observation_term;   // (mmd) the y-y average, fixed by the data
  bool prepared;
  size_t prequential_from = 0;                     // (GB4) 0: not prequential
  bool covariate_rows = false;                     // (GB-19 S3)
  std::string rows_variable;                       // (RL1) empty: rows from prequential_from on
  size_t copies = 1;                               // (GB5)
  std::vector<std::string> copy_variables;         // (GB10)
  std::vector<size_t> tempering_order;             // (GB11) empty: the rows' order

};

}

#endif
