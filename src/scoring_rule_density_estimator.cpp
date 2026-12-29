#include <algorithm>
#include "hooks.h"
#include "pro_factors.h"
#include <algorithm>
#include <cmath>

#include "scoring_rule_density_estimator.h"
#include "scoring_rule_density_estimator_output.h"

namespace ilike
{

ScoringRuleDensityEstimator::ScoringRuleDensityEstimator()
:DensityEstimator()
{
  this->kind = ScoringRuleKind::energy;
  this->beta = 1.0;
  this->bandwidth = -1.0;
  this->v_statistic = false;
  this->rate = 1.0;
  this->observation_term = 0.0;
  this->prepared = false;
}

ScoringRuleDensityEstimator::ScoringRuleDensityEstimator(const std::vector<std::string> &variables_in,
                                                         ScoringRuleKind kind_in,
                                                         double beta_in,
                                                         double bandwidth_in,
                                                         bool v_statistic_in,
                                                         double rate_in)
:DensityEstimator(variables_in)
{
  this->kind = kind_in;
  this->beta = beta_in;
  this->bandwidth = bandwidth_in;
  this->v_statistic = v_statistic_in;
  this->rate = rate_in;
  this->observation_term = 0.0;
  this->prepared = false;
}

ScoringRuleDensityEstimator::~ScoringRuleDensityEstimator()
{
}

ScoringRuleDensityEstimator::ScoringRuleDensityEstimator(const ScoringRuleDensityEstimator &another)
:DensityEstimator(another)
{
  this->make_copy(another);
}

void ScoringRuleDensityEstimator::operator=(const ScoringRuleDensityEstimator &another)
{
  if (this == &another)
    return;
  DensityEstimator::operator=(another);
  this->make_copy(another);
}

DensityEstimator* ScoringRuleDensityEstimator::duplicate() const
{
  return new ScoringRuleDensityEstimator(*this);
}

void ScoringRuleDensityEstimator::make_copy(const ScoringRuleDensityEstimator &another)
{
  this->kind = another.kind;
  this->beta = another.beta;
  this->bandwidth = another.bandwidth;
  this->v_statistic = another.v_statistic;
  this->rate = another.rate;
  this->observation_term = another.observation_term;
  this->prepared = another.prepared;
  this->copy_variables = another.copy_variables;
  this->tempering_order = another.tempering_order;
  this->prequential_from = another.prequential_from;
  this->covariate_rows = another.covariate_rows;
  this->rows_variable = another.rows_variable;
  this->copies = another.copies;
}

DensityEstimatorOutput* ScoringRuleDensityEstimator::initialise()
{
  return new ScoringRuleDensityEstimatorOutput(this);
}

arma::mat ScoringRuleDensityEstimator::observation_rows(const Parameters &data) const
{
  arma::mat rows;
  for (size_t v = 0; v < this->variables.size(); ++v)
  {
    const arma::mat &values = data[this->variables[v]];
    if (v == 0)
      rows = values;
    else
    {
      if (values.n_rows != rows.n_rows)
        ilike::stop("a scoring rule's data variables are the columns of the observations, so they have the same number of rows: " +
                   this->variables[0] + " has " + std::to_string(rows.n_rows) + ", " + this->variables[v] + " has " +
                   std::to_string(values.n_rows) + ".");
      rows = arma::join_rows(rows, values);
    }
  }
  // (RL1) prequential, rows = r: the rows listed
  if ((this->prequential_from > 0) && !this->rows_variable.empty())
  {
    const std::vector<arma::uword> listed = scored_rows(data, this->rows_variable, this->prequential_from, rows.n_rows, this->variables[0]);
    arma::uvec indices(listed.size());
    for (arma::uword j = 0; j < listed.size(); ++j)
      indices(j) = listed[j] - 1;
    return arma::mat(rows.rows(indices));
  }
  // (GB4) prequential: the rows forecast, from `from`
  if (this->prequential_from > 0)
  {
    if (this->prequential_from > rows.n_rows)
      ilike::stop("a prequential scoring rule: from = " + std::to_string(this->prequential_from) + " is beyond the data's " +
                 std::to_string(rows.n_rows) + " rows.");
    rows = rows.rows(this->prequential_from - 1, rows.n_rows - 1);
  }
  return rows;
}

// the Gaussian kernel, from a squared distance
static inline double gaussian_kernel(double squared_distance, double bandwidth)
{
  return std::exp(-0.5*squared_distance/(bandwidth*bandwidth));
}

void ScoringRuleDensityEstimator::prepare(const Parameters &data)
{
  if (this->kind == ScoringRuleKind::energy)
  {
    this->prepared = true;
    return;
  }
  arma::mat y = this->observation_rows(data);
  const arma::uword n = y.n_rows;
  if (this->bandwidth <= 0.0)
  {
    // the median heuristic (Gretton et al. 2012): the median distance between
    // two observations (among the first 1000, for a fixed cost)
    const arma::uword used = std::min<arma::uword>(n, 1000);
    if (used < 2)
      ilike::stop("a kernel score or mmd with one observation: give the kernel's bandwidth (bandwidth = …), since the median distance between observations needs two.");
    std::vector<double> distances;
    distances.reserve(used*(used - 1)/2);
    for (arma::uword i = 0; i < used; ++i)
      for (arma::uword j = i + 1; j < used; ++j)
        distances.push_back(arma::norm(y.row(i) - y.row(j), 2));
    // (the usual median: the mean of the two middle values when their number is even)
    const size_t half = distances.size()/2;
    std::nth_element(distances.begin(), distances.begin() + half, distances.end());
    double median = distances[half];
    if (distances.size() % 2 == 0)
      median = 0.5*(median + *std::max_element(distances.begin(), distances.begin() + half));
    if (!(median > 0.0))
      ilike::stop("a kernel score or mmd: the median distance between observations is 0, so the bandwidth cannot be set from it: give it (bandwidth = …).");
    this->bandwidth = median;
  }
  if (this->kind == ScoringRuleKind::mmd)
  {
    double total = 0.0;
    for (arma::uword i = 0; i < n; ++i)
      for (arma::uword j = i + 1; j < n; ++j)
        total += 2.0*gaussian_kernel(arma::accu(arma::square(y.row(i) - y.row(j))), this->bandwidth);
    if (this->v_statistic)
      this->observation_term = (total + double(n))/(double(n)*double(n));
    else
      this->observation_term = (n > 1) ? total/(double(n)*double(n - 1)) : 0.0;
  }
  this->prepared = true;
}

// (generalised-bayes.md GB-16) continue_SMC: a stored run over the first k
// observations had their own observation term; the run continued has that of
// all the data, so each particle's value at the old rows moves by this
double ScoringRuleDensityEstimator::observation_term_shift(const Parameters &data, arma::uword k) const
{
  if (this->kind != ScoringRuleKind::mmd)
    return 0.0;
  const arma::mat y = this->observation_rows(data);
  if ((k == 0) || (k > y.n_rows))
    return 0.0;
  double total = 0.0;
  for (arma::uword i = 0; i < k; ++i)
    for (arma::uword j = i + 1; j < k; ++j)
      total += 2.0*gaussian_kernel(arma::accu(arma::square(y.row(i) - y.row(j))), this->bandwidth);
  const double old_term = this->v_statistic ? (total + double(k))/(double(k)*double(k))
                                            : ((k > 1) ? total/(double(k)*double(k - 1)) : 0.0);
  return -this->rate*double(k)*(this->observation_term - old_term);
}

double ScoringRuleDensityEstimator::loss_of(const arma::mat &x, const arma::colvec &weights, const arma::mat &y) const
{
  const arma::uword m = x.n_rows;
  const arma::uword n = y.n_rows;
  if (m == 0)
    ilike::stop("a scoring rule needs simulations.");
  if (weights.n_elem == 0)
    return this->loss_of(x, arma::colvec(m, arma::fill::value(1.0/double(m))), y);
  if (weights.n_elem != m)
    ilike::stop("a scoring rule from weighted simulations: one weight per simulation is needed.");
  if (x.n_cols != y.n_cols)
    ilike::stop("a scoring rule: each simulation is one observation, with " + std::to_string(y.n_cols) +
               " element(s) (a row of the data), but the simulator gave " + std::to_string(x.n_cols) + ".");
  if ((this->kind != ScoringRuleKind::energy) && !(this->bandwidth > 0.0))
    ilike::stop("a kernel score or mmd: the bandwidth is not set.");
  arma::colvec v = weights/arma::accu(weights);
  const double self = arma::accu(arma::square(v));
  const bool v_statistic = (this->kind == ScoringRuleKind::mmd) && this->v_statistic;
  if (!v_statistic && !(1.0 - self > 1e-12))
    ilike::stop("a scoring rule needs at least two simulations with weight.");
  auto pair = [&](const arma::rowvec &a, const arma::rowvec &b) {
    return (this->kind == ScoringRuleKind::energy) ? std::pow(arma::norm(a - b, 2), this->beta)
                                                   : gaussian_kernel(arma::accu(arma::square(a - b)), this->bandwidth);
  };
  double xx = 0.0;
  for (arma::uword a = 0; a < m; ++a)
    for (arma::uword b = a + 1; b < m; ++b)
      xx += 2.0*v(a)*v(b)*pair(x.row(a), x.row(b));
  if (v_statistic)
    xx += self; // (k(x, x) = 1)
  else
    xx = xx/(1.0 - self);
  double xy = 0.0;
  for (arma::uword i = 0; i < n; ++i)
    for (arma::uword a = 0; a < m; ++a)
      xy += v(a)*pair(x.row(a), y.row(i));
  if (this->kind == ScoringRuleKind::energy)
    return 2.0*xy - double(n)*xx;
  if (this->kind == ScoringRuleKind::kernel)
    return double(n)*xx - 2.0*xy;
  return double(n)*(xx + this->observation_term - 2.0*xy/double(n));
}

arma::colvec ScoringRuleDensityEstimator::observation_weights(arma::uword n, long k, double r) const
{
  arma::colvec c(n, arma::fill::zeros);
  if (!this->tempering_order.empty() && (this->tempering_order.size() != n))
    ilike::stop("data tempering of a scoring rule: the order has " + std::to_string(this->tempering_order.size()) +
               " observations, the data " + std::to_string(n) + ".");
  for (arma::uword t = 0; t < n; ++t)
  {
    const arma::uword row = this->tempering_order.empty() ? t : arma::uword(this->tempering_order[t]);
    if (long(t) < k)
      c(row) = 1.0;
    else if (long(t) == k)
      c(row) = r;
  }
  return c;
}

double ScoringRuleDensityEstimator::rated_loss(const arma::mat &x, const arma::mat &y, const arma::colvec &c_in) const
{
  const arma::uword m = x.n_rows;
  const arma::uword n = y.n_rows;
  const arma::colvec c = (c_in.n_elem == 0) ? arma::colvec(n, arma::fill::ones) : c_in;
  if (c.n_elem != n)
    ilike::stop("a scoring rule: one weight per observation is needed.");
  const double total_weight = arma::accu(c);
  if (x.n_cols != y.n_cols)
    ilike::stop("a scoring rule: each simulation is one observation, with " + std::to_string(y.n_cols) +
               " element(s) (a row of the data), but the simulator gave " + std::to_string(x.n_cols) +
               ". Simulate one observation per call; the observations are the rows of the data.");
  if ((m < 2) && !(this->kind == ScoringRuleKind::mmd && this->v_statistic))
    ilike::stop("a scoring rule needs at least two simulations (points = m with m >= 2).");
  if ((this->kind != ScoringRuleKind::energy) && !(this->bandwidth > 0.0))
    ilike::stop("a kernel score or mmd: the bandwidth is not set.");

  double loss = 0.0;
  if (this->kind == ScoringRuleKind::energy)
  {
    // the simulations' term: 1/(m(m-1)) sum_{j != k} |x_j - x_k|^beta (the
    // loop inline for one copy; stratified over copies for pro, GB5)
    double xx = 0.0;
    if (this->copies <= 1)
    {
      for (arma::uword j = 0; j < m; ++j)
        for (arma::uword k = j + 1; k < m; ++k)
          xx += 2.0*std::pow(arma::norm(x.row(j) - x.row(k), 2), this->beta);
      xx = xx/(double(m)*double(m - 1));
    }
    else
      xx = this->pair_mean(x, [&](const arma::rowvec &a, const arma::rowvec &b) {
        return std::pow(arma::norm(a - b, 2), this->beta); });
    double xy = 0.0;
    for (arma::uword i = 0; i < n; ++i)
      if (c(i) != 0.0)
        for (arma::uword j = 0; j < m; ++j)
          xy += c(i)*std::pow(arma::norm(x.row(j) - y.row(i), 2), this->beta);
    loss = 2.0*xy/double(m) - total_weight*xx;
  }
  else
  {
    double xx = 0.0;
    for (arma::uword j = 0; j < m; ++j)
      for (arma::uword k = j + 1; k < m; ++k)
        xx += 2.0*gaussian_kernel(arma::accu(arma::square(x.row(j) - x.row(k))), this->bandwidth);
    double xy = 0.0;
    for (arma::uword i = 0; i < n; ++i)
      if (c(i) != 0.0)
        for (arma::uword j = 0; j < m; ++j)
          xy += c(i)*gaussian_kernel(arma::accu(arma::square(x.row(j) - y.row(i))), this->bandwidth);
    // (GB5) the U-statistic's pairwise mean, stratified over copies
    const double xx_mean = (this->copies > 1)
      ? this->pair_mean(x, [&](const arma::rowvec &a, const arma::rowvec &b) {
          return gaussian_kernel(arma::accu(arma::square(a - b)), this->bandwidth); })
      : xx/(double(m)*double(m - 1));
    if (this->kind == ScoringRuleKind::kernel)
    {
      loss = total_weight*xx_mean - 2.0*xy/double(m);
    }
    else
    {
      // n * MMD^2 (with weights, (GB11): the observations' term stays that
      // of all the data, a constant in the parameters)
      double simulation_term = this->v_statistic ? (xx + double(m))/(double(m)*double(m))
                                                 : xx_mean;
      loss = total_weight*(simulation_term + this->observation_term) - 2.0*xy/double(m);
    }
  }
  return this->rate*loss;
}

arma::mat ScoringRuleDensityEstimator::loss_gradient_in_simulations(const arma::mat &x, const arma::mat &y, const arma::colvec &c_in) const
{
  const arma::uword m = x.n_rows;
  const arma::uword n = y.n_rows;
  const arma::uword d = x.n_cols;
  // (GB11) observation weights; the pairwise terms counted sum_i c_i times
  const arma::colvec obs = (c_in.n_elem == 0) ? arma::colvec(n, arma::fill::ones) : c_in;
  if (obs.n_elem != n)
    ilike::stop("a scoring rule: one weight per observation is needed.");
  const double total_weight = arma::accu(obs);
  if ((m < 2) || (x.n_cols != y.n_cols))
    ilike::stop("the gradient of a scoring rule needs two or more simulations of one observation each.");
  arma::mat g(m, d, arma::fill::zeros);
  // (GB10) the weight of the ordered pair (a, k) in pair_mean: 1/(m(m - 1)),
  // or with copies (pro) the stratified one, 1/(M(M - 1) c^2) within a copy
  // and 1/(M^2 c^2) between copies (M simulations at each of c copies)
  const arma::uword c = this->copies;
  if ((c > 1) && ((m % c != 0) || (m/c < 2)))
    ilike::stop("pro(…): a scoring rule needs at least two simulations at each copy.");
  const arma::uword each = (c > 1) ? m/c : m;
  auto pair_coefficient = [&](arma::uword a, arma::uword k) -> double {
    if (c <= 1)
      return 1.0/(double(m)*double(m - 1));
    return ((a/each == k/each) ? 1.0/(double(each)*double(each - 1)) : 1.0/(double(each)*double(each)))/(double(c)*double(c));
  };
  if (this->kind == ScoringRuleKind::energy)
  {
    // d/da |a - b|^beta = beta |a - b|^(beta - 2) (a - b) (0 where a = b)
    auto pull = [&](const arma::rowvec &a, const arma::rowvec &b) -> arma::rowvec {
      arma::rowvec difference = a - b;
      double r = arma::norm(difference, 2);
      if (!(r > 0.0))
        return arma::rowvec(d, arma::fill::zeros);
      return this->beta*std::pow(r, this->beta - 2.0)*difference;
    };
    for (arma::uword a = 0; a < m; ++a)
    {
      for (arma::uword i = 0; i < n; ++i)
        if (obs(i) != 0.0)
          g.row(a) += (2.0*obs(i)/double(m))*pull(x.row(a), y.row(i));
      for (arma::uword k = 0; k < m; ++k)
        if (k != a)
          g.row(a) -= (2.0*total_weight*pair_coefficient(a, k))*pull(x.row(a), x.row(k));
    }
    return g;
  }
  // d/da k(a, b) = -k(a, b) (a - b) / h^2
  const double h2 = this->bandwidth*this->bandwidth;
  auto kernel_pull = [&](const arma::rowvec &a, const arma::rowvec &b) -> arma::rowvec {
    arma::rowvec difference = a - b;
    return -gaussian_kernel(arma::accu(arma::square(difference)), this->bandwidth)*difference/h2;
  };
  const bool v_form = (this->kind == ScoringRuleKind::mmd) && this->v_statistic;
  for (arma::uword a = 0; a < m; ++a)
  {
    for (arma::uword k = 0; k < m; ++k)
      if (k != a)
        g.row(a) += (v_form ? 2.0*total_weight/(double(m)*double(m)) : 2.0*total_weight*pair_coefficient(a, k))*kernel_pull(x.row(a), x.row(k));
    for (arma::uword i = 0; i < n; ++i)
      if (obs(i) != 0.0)
        g.row(a) -= (2.0*obs(i)/double(m))*kernel_pull(x.row(a), y.row(i));
  }
  return g;
}

arma::mat ScoringRuleDensityEstimator::simulation_gradient(const arma::mat &x, const arma::mat &y, const arma::colvec &c) const
{
  if (!this->is_prequential())
    return this->loss_gradient_in_simulations(x, y, c);
  // (as prequential_term) row t's simulations: element (t, k) of each simulation's rows is at t + k * terms
  const arma::uword terms = y.n_rows;
  const arma::uword d = y.n_cols;
  const arma::uword stride = this->row_stride(x, y), offset = stride - terms;
  if ((c.n_elem != 0) && (c.n_elem != terms))
    ilike::stop("a scoring rule scored row by row: one weight per row is needed.");
  arma::mat g(x.n_rows, x.n_cols, arma::fill::zeros);
  arma::mat rows(x.n_rows, d);
  for (arma::uword t = 0; t < terms; ++t)
  {
    const double share = (c.n_elem == 0) ? 1.0 : c(t);
    if (share == 0.0)
      continue;
    for (arma::uword k = 0; k < d; ++k)
      rows.col(k) = x.col(offset + t + k*stride);
    const arma::mat row_gradient = this->loss_gradient_in_simulations(rows, y.row(t));
    for (arma::uword k = 0; k < d; ++k)
      g.col(offset + t + k*stride) += share*row_gradient.col(k);
  }
  return g;
}

arma::mat ScoringRuleDensityEstimator::gradient_of_log(const std::string &variable, const Parameters &parameters,
                                                      const arma::mat &x, const arma::mat &noise, const arma::mat &y,
                                                      const arma::colvec &c, arma::mat* whole, const arma::colvec &c_whole) const
{
  if (!this->has_generator_jacobian())
    ilike::stop("the gradient of a scoring rule needs its simulator written as a generator with a Jacobian: "
               "sbi(…, generator = cpp::h, noise = cpp::draw_u, …) with h a template (differentiated automatically), or "
               "gradient = J(variable, parameters, u) giving it; otherwise give the move gradient = zeroth_order(…).");
  if (noise.n_rows != x.n_rows)
    ilike::stop("the gradient of a scoring rule: the simulations' noise was not kept.");
  arma::mat g = this->simulation_gradient(x, y, c);
  const arma::mat &value = parameters[variable];
  // (GB10) pro(…): the simulations are the copies' blocks in order
  if (!this->copy_variables.empty())
  {
    // (GB-17) a copied matrix's copy j: the Jacobian at copy j, for its block of simulations only
    std::string matrix_name;
    arma::uword matrix_copy = 0;
    if (pro_matrix_copy(variable, this->copy_variables, parameters, matrix_name, matrix_copy))
    {
      if ((x.n_rows % this->copies != 0) || (matrix_copy >= this->copies))
        ilike::stop("pro(…): the gradient of the scoring rule: the simulations or the copies are not as expected.");
      const arma::uword each = x.n_rows/this->copies;
      const Parameters copy = pro_copy(parameters, this->copy_variables, matrix_copy);
      arma::rowvec total(value.n_elem, arma::fill::zeros);
      for (arma::uword a = matrix_copy*each; a < (matrix_copy + 1)*each; ++a)
      {
        if (this->uses_vjp()) // (GB-21: one reverse sweep)
        {
          total += this->simulation_vjp_at(matrix_name, copy, arma::colvec(noise.row(a).t()), g.row(a));
          continue;
        }
        arma::mat jacobian = this->simulation_jacobian_at(matrix_name, copy, arma::colvec(noise.row(a).t()));
        if ((jacobian.n_rows != x.n_cols) || (jacobian.n_cols != value.n_elem))
          ilike::stop("the gradient of a scoring rule: the generator's Jacobian has the wrong size.");
        total += g.row(a)*jacobian;
      }
      arma::mat gradient = -this->rate*total;
      gradient.reshape(value.n_rows, value.n_cols);
      return gradient;
    }
    if (std::find(this->copy_variables.begin(), this->copy_variables.end(), variable) == this->copy_variables.end())
      return arma::zeros(arma::size(value));
    if ((x.n_rows % this->copies != 0) || (value.n_rows != this->copies))
      ilike::stop("pro(…): the gradient of the scoring rule: the simulations or the copies are not as expected.");
    const arma::uword each = x.n_rows/this->copies;
    arma::mat gradient(arma::size(value), arma::fill::zeros);
    for (arma::uword j = 0; j < this->copies; ++j)
    {
      const Parameters copy = pro_copy(parameters, this->copy_variables, j);
      for (arma::uword a = j*each; a < (j + 1)*each; ++a)
      {
        if (this->uses_vjp()) // (GB-21: one reverse sweep)
        {
          gradient.row(j) += this->simulation_vjp_at(variable, copy, arma::colvec(noise.row(a).t()), g.row(a));
          continue;
        }
        arma::mat jacobian = this->simulation_jacobian_at(variable, copy, arma::colvec(noise.row(a).t()));
        if ((jacobian.n_rows != x.n_cols) || (jacobian.n_cols != value.n_cols))
          ilike::stop("the gradient of a scoring rule: the generator's Jacobian has the wrong size.");
        gradient.row(j) += g.row(a)*jacobian;
      }
    }
    return -this->rate*gradient;
  }
  arma::rowvec total(value.n_elem, arma::fill::zeros);
  // (generalised-bayes.md GB4-R) and the part of the rows wholly in (weights
  // c_whole), through the same Jacobians, for a stored run's record
  const arma::mat g_whole = (whole != NULL) ? this->simulation_gradient(x, y, c_whole) : arma::mat();
  arma::rowvec total_whole(value.n_elem, arma::fill::zeros);
  for (arma::uword a = 0; a < x.n_rows; ++a)
  {
    // (generalised-bayes.md GB-21) by reverse mode: the products themselves,
    // one sweep each (the whole rows' part a second, when it differs)
    if (this->uses_vjp())
    {
      const arma::colvec u = noise.row(a).t();
      const arma::rowvec part = this->simulation_vjp_at(variable, parameters, u, g.row(a));
      if (part.n_elem != value.n_elem)
        ilike::stop("the gradient of a scoring rule: the generator's vector-Jacobian product has the wrong size.");
      total += part;
      if (whole != NULL)
        total_whole += arma::approx_equal(g_whole.row(a), g.row(a), "absdiff", 0.0) ? part
                                                                                    : this->simulation_vjp_at(variable, parameters, u, g_whole.row(a));
      continue;
    }
    arma::mat jacobian = this->simulation_jacobian_at(variable, parameters, arma::colvec(noise.row(a).t()));
    if ((jacobian.n_rows != x.n_cols) || (jacobian.n_cols != value.n_elem))
      ilike::stop("the gradient of a scoring rule: the generator's Jacobian has the wrong size.");
    total += g.row(a)*jacobian;
    if (whole != NULL)
      total_whole += g_whole.row(a)*jacobian;
  }
  if (whole != NULL)
  {
    *whole = -this->rate*total_whole;
    whole->reshape(value.n_rows, value.n_cols);
  }
  arma::mat gradient = -this->rate*total;
  gradient.reshape(value.n_rows, value.n_cols);
  return gradient;
}

double ScoringRuleDensityEstimator::prequential_rated_loss(const arma::mat &x, const arma::mat &y, size_t k, double r) const
{
  const arma::uword terms = y.n_rows;
  const arma::uword d = y.n_cols;
  this->row_stride(x, y); // (checks the simulation's size)
  double total = 0.0;
  for (arma::uword t = 0; (t < terms) && (t <= k); ++t)
  {
    const double share = (t < k) ? 1.0 : r;
    if (share == 0.0)
      continue;
    total += share*this->prequential_term(x, y, t);
  }
  return total;
}

arma::uword ScoringRuleDensityEstimator::row_stride(const arma::mat &x, const arma::mat &y) const
{
  const arma::uword terms = y.n_rows;
  const arma::uword d = y.n_cols;
  // (a whole data set may have the rows before `from` too, which are not scored)
  const arma::uword earlier = (this->covariate_rows && (this->prequential_from > 1)) ? arma::uword(this->prequential_from - 1) : 0;
  if ((d > 0) && (x.n_cols == terms*d))
    return terms;
  if ((d > 0) && (earlier > 0) && (x.n_cols == (terms + earlier)*d))
    return terms + earlier;
  ilike::stop("a scoring rule scored row by row (prequential, or given the data): each simulation has " + std::to_string(x.n_cols) +
             " elements, but the " + std::to_string(terms) + " rows of the data scored have " + std::to_string(terms*d) +
             ((earlier > 0) ? " (or " + std::to_string((terms + earlier)*d) + " with the rows before the first scored)" : std::string()) + ".");
}

double ScoringRuleDensityEstimator::prequential_term(const arma::mat &x, const arma::mat &y, arma::uword t) const
{
  const arma::uword terms = y.n_rows;
  const arma::uword d = y.n_cols;
  // row t's forecasts: element (t, c) of each simulation's rows is at offset + t + c * stride
  const arma::uword stride = this->row_stride(x, y), offset = stride - terms;
  arma::mat forecasts(x.n_rows, d);
  for (arma::uword c = 0; c < d; ++c)
    forecasts.col(c) = x.col(offset + t + c*stride);
  return this->rated_loss(forecasts, y.row(t));
}

double ScoringRuleDensityEstimator::pair_mean(const arma::mat &x, const std::function<double(const arma::rowvec &, const arma::rowvec &)> &f) const
{
  const arma::uword m = x.n_rows;
  if (this->copies <= 1)
  {
    double total = 0.0;
    for (arma::uword j = 0; j < m; ++j)
      for (arma::uword k = j + 1; k < m; ++k)
        total += 2.0*f(x.row(j), x.row(k));
    return total/(double(m)*double(m - 1));
  }
  const arma::uword c = this->copies;
  if ((m % c != 0) || (m/c < 2))
    ilike::stop("pro(…): a scoring rule needs at least two simulations at each copy.");
  const arma::uword each = m/c;
  double within = 0.0, between = 0.0;
  for (arma::uword j = 0; j < m; ++j)
    for (arma::uword k = j + 1; k < m; ++k)
    {
      if (j/each == k/each)
        within += 2.0*f(x.row(j), x.row(k));
      else
        between += 2.0*f(x.row(j), x.row(k));
    }
  return (within/(double(each)*double(each - 1)) + between/(double(each)*double(each)))/(double(c)*double(c));
}

}
