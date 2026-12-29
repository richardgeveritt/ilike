#include <map>
#include "hooks.h"
#include <functional>
#include <cmath>
#include <algorithm>
#include "laplace_likelihood_estimator.h"
#include "smc_mcmc_move.h"
#include "smc_output.h"
#include "metropolis_hastings_mcmc.h"
#include "pcn_proposal_kernel.h"
#include "annealed_likelihood_estimator.h"
#include "exact_likelihood_estimator.h"
#include "vector_factors.h"
#include "particles.h"
#include "move_output.h"
#include "utils.h"
#include "builtin_registry.h"
#include "recipe_value.h"
#include "laplace_approximation.h"
#include "factors.h"
#include "factor_variables.h"
#include "particle.h"
#include "vector_index.h"
#include "vector_factors.h"
#include "vector_factor_variables.h"

void inform_once(const std::string &note); // (recipe_utilities.cpp)

namespace ilike
{

// (B2) "x,u" -> {x, u}
static std::vector<std::string> split_names_by_commas(const std::string &joined)
{
  std::vector<std::string> out;
  std::string current;
  for (char ch : joined + ",")
  {
    if (ch == ',')
    {
      if (!current.empty())
        out.push_back(current);
      current.clear();
    }
    else
      current += ch;
  }
  return out;
}

LaplaceLikelihoodEstimator::LaplaceLikelihoodEstimator()
:LikelihoodEstimator()
{
}

LaplaceLikelihoodEstimator::LaplaceLikelihoodEstimator(RandomNumberGenerator* rng_in, size_t* seed_in, Data* data_in,
                                                       Factors* inner_factors_in, const std::string &variable_in,
                                                       double tolerance_in, size_t max_iterations_in, SimulateIndependentProposalPtr simulate_in,
                                                       bool smcfixed_flag_in, const std::string &sparse_in, int rank_one_factor_in)
:LikelihoodEstimator(rng_in, seed_in, data_in, Parameters(), smcfixed_flag_in),
 variable(variable_in), tolerance(tolerance_in), max_iterations(max_iterations_in), simulate(simulate_in), sparse(sparse_in)
{
  this->names = split_names_by_commas(variable_in);
  this->inner_factors.reset(inner_factors_in);
  std::vector<size_t> all;
  const VectorFactors* vector_factors = dynamic_cast<const VectorFactors*>(inner_factors_in);
  if (vector_factors != NULL)
    for (size_t i = 0; i < vector_factors->number_of_likelihood_estimators(); ++i)
      all.push_back(i);
  this->inner_index.reset(new VectorIndex(all));
  this->rank_one_factor = rank_one_factor_in;
  std::vector<size_t> without;
  for (size_t i : all)
    if (int(i) != rank_one_factor_in)
      without.push_back(i);
  this->sparse_index.reset(new VectorIndex(without));
}

LaplaceLikelihoodEstimator::~LaplaceLikelihoodEstimator()
{
}

void LaplaceLikelihoodEstimator::set_extra_soft_terms(const std::vector<int> &factors_in, const std::vector<std::string> &variables_in)
{
  this->extra_soft_factors = factors_in;
  this->extra_soft_variables = variables_in;
  this->extra_soft_c.assign(factors_in.size(), -1.0);
  // the sparse index without any soft factor
  std::vector<size_t> without;
  for (auto i = this->inner_index->begin(); i != this->inner_index->end(); ++i)
    if ((int(*i) != this->rank_one_factor) && (std::find(factors_in.begin(), factors_in.end(), int(*i)) == factors_in.end()))
      without.push_back(*i);
  this->sparse_index.reset(new VectorIndex(without));
}

LaplaceLikelihoodEstimator::LaplaceLikelihoodEstimator(const LaplaceLikelihoodEstimator &another)
:LikelihoodEstimator(another)
{
  this->make_copy(another);
}

void LaplaceLikelihoodEstimator::operator=(const LaplaceLikelihoodEstimator &another)
{
  if (this == &another)
    return;
  LikelihoodEstimator::operator=(another);
  this->make_copy(another);
}

LikelihoodEstimator* LaplaceLikelihoodEstimator::duplicate() const
{
  return new LaplaceLikelihoodEstimator(*this);
}

void LaplaceLikelihoodEstimator::make_copy(const LaplaceLikelihoodEstimator &another)
{
  this->inner_factors.reset((another.inner_factors != NULL) ? another.inner_factors->duplicate() : NULL);
  this->inner_index.reset((another.inner_index != NULL) ? another.inner_index->duplicate() : NULL);
  this->variable = another.variable;
  this->tolerance = another.tolerance;
  this->max_iterations = another.max_iterations;
  this->simulate = another.simulate;
  this->sparse = another.sparse;
  this->rank_one_factor = another.rank_one_factor;
  this->sparse_index.reset((another.sparse_index != NULL) ? another.sparse_index->duplicate() : NULL);
  this->rank_one_c = another.rank_one_c;
  this->pattern = another.pattern;
  this->colours = another.colours;
  this->pattern_found = another.pattern_found;
  this->hessian_kind = another.hessian_kind;
  this->draws_at_start = another.draws_at_start;
  this->constraint = another.constraint;
  this->constraint_rows = another.constraint_rows;
  this->names = another.names;
  this->constraints = another.constraints;
  this->rank_one_variable = another.rank_one_variable;
  this->extra_soft_factors = another.extra_soft_factors;
  this->extra_soft_variables = another.extra_soft_variables;
  this->extra_soft_c = another.extra_soft_c;
  this->shape_rows = another.shape_rows;
  this->shape_columns = another.shape_columns;
}

// (B2) each variable's shape: from the parameters when they carry it, else
// from a draw of the inner prior given the outer parameters
void LaplaceLikelihoodEstimator::find_shapes(const Parameters &parameters, const std::string &who) const
{
  if (this->shape_rows.size() == this->names.size())
    return;
  std::vector<arma::uword> rows, columns;
  Parameters drawn;
  bool have_draw = false;
  for (const std::string &name : this->names)
  {
    const arma::mat* given = parameters.find_vector(name);
    if (given == NULL)
    {
      if (!have_draw)
      {
        if (this->simulate == NULL)
          ilike::stop(who + ": the size of " + name + " is not known.");
        RandomNumberGenerator generator(*this->rng);
        drawn = this->simulate(generator, parameters);
        have_draw = true;
      }
      given = static_cast<const Parameters&>(drawn).find_vector(name);
      if (given == NULL)
        ilike::stop(who + ": a draw of " + name + " from its distribution has no value.");
    }
    rows.push_back(given->n_rows);
    columns.push_back(given->n_cols);
  }
  this->shape_rows = rows;
  this->shape_columns = columns;
}

arma::uword LaplaceLikelihoodEstimator::offset_of(size_t k) const
{
  arma::uword offset = 0;
  for (size_t j = 0; j < k; ++j)
    offset += this->shape_rows[j]*this->shape_columns[j];
  return offset;
}

void LaplaceLikelihoodEstimator::write_latent(Parameters &parameters, const arma::mat &z) const
{
  if (!this->joint())
  {
    parameters.overwrite_variable(this->variable, z);
    return;
  }
  if (this->shape_rows.size() != this->names.size())
    ilike::stop("integrate [" + this->variable + "] with laplace(…): the shapes of the variables are not known yet.");
  const arma::colvec all = arma::vectorise(z);
  for (size_t k = 0; k < this->names.size(); ++k)
  {
    const arma::uword size = this->shape_rows[k]*this->shape_columns[k], offset = this->offset_of(k);
    parameters.overwrite_variable(this->names[k], arma::reshape(all.subvec(offset, offset + size - 1), this->shape_rows[k], this->shape_columns[k]));
  }
}

void LaplaceLikelihoodEstimator::latent_labels(std::vector<std::string> &variables, std::vector<int> &elements) const
{
  variables.clear();
  elements.clear();
  for (size_t k = 0; k < this->names.size(); ++k)
  {
    const arma::uword size = (k < this->shape_rows.size()) ? this->shape_rows[k]*this->shape_columns[k] : 0;
    for (arma::uword i = 0; i < size; ++i)
    {
      variables.push_back(this->names[k]);
      elements.push_back(int(i) + 1);
    }
  }
}

const arma::mat& LaplaceLikelihoodEstimator::constraint_matrix(arma::uword n, const std::string &who) const
{
  if ((this->constraint_rows.n_cols == n) && (this->constraint_rows.n_rows > 0))
    return this->constraint_rows;
  if (!this->joint())
  {
    this->constraint_rows = this->constraint_rows_for(this->constraint, n, who);
    return this->constraint_rows;
  }
  // (B2) each variable's rows at its place in z
  std::vector<arma::mat> blocks;
  arma::uword total_rows = 0;
  for (size_t k = 0; k < this->names.size(); ++k)
  {
    const std::string spec = (k < this->constraints.size()) ? this->constraints[k] : std::string("none");
    const arma::uword size = this->shape_rows[k]*this->shape_columns[k];
    blocks.push_back((spec == "none") ? arma::mat(0, size) : this->constraint_rows_for(spec, size, who));
    total_rows += blocks.back().n_rows;
  }
  this->constraint_rows = arma::zeros(total_rows, n);
  arma::uword row = 0;
  for (size_t k = 0; k < this->names.size(); ++k)
    if (blocks[k].n_rows > 0)
    {
      const arma::uword offset = this->offset_of(k);
      this->constraint_rows.submat(row, offset, row + blocks[k].n_rows - 1, offset + blocks[k].n_cols - 1) = blocks[k];
      row += blocks[k].n_rows;
    }
  return this->constraint_rows;
}

void LaplaceLikelihoodEstimator::set_direction(Parameters &with, const std::string &prefix, const arma::colvec &z) const
{
  if (!this->joint())
  {
    const arma::mat &shape = with[this->variable];
    with[prefix + this->variable] = arma::reshape(z, shape.n_rows, shape.n_cols);
    return;
  }
  for (size_t k = 0; k < this->names.size(); ++k)
  {
    const arma::uword size = this->shape_rows[k]*this->shape_columns[k], offset = this->offset_of(k);
    with[prefix + this->names[k]] = arma::reshape(z.subvec(offset, offset + size - 1), this->shape_rows[k], this->shape_columns[k]);
  }
}

arma::colvec LaplaceLikelihoodEstimator::third_rows(const VectorFactorVariables* outputs, const Index* rest, const Parameters &with,
                                                    arma::uword n, const std::function<void(const std::exception&)> &refuse) const
{
  arma::colvec q = arma::zeros(n);
  for (auto i = rest->begin(); i != rest->end(); ++i)
  {
    LikelihoodEstimatorOutput* output = outputs->get_output(*i);
    if (output == NULL)
      continue;
    for (size_t r = 0; r < this->names.size(); ++r)
    {
      try
      {
        const arma::colvec part = arma::vectorise(output->get_second_gradient_of_log(this->names[r], "ilike_third:" + this->names[r], with));
        if (!this->joint())
          q = q + part;
        else
        {
          const arma::uword offset = this->offset_of(r);
          q.subvec(offset, offset + part.n_elem - 1) += part;
        }
      }
      catch (std::exception &e)
      {
        refuse(e);
      }
    }
  }
  return q;
}

// (C558) the rows of one constraint on a variable of n elements
arma::mat LaplaceLikelihoodEstimator::constraint_rows_for(const std::string &spec, arma::uword n, const std::string &who) const
{
  if (spec == "sum")
    return arma::ones(1, n);
  // ((C584) scaled_components:E, besag(…, scaled = true): no row for an
  // isolated node, which is N(0, 1))
  const bool scaled = (spec.compare(0, 18, "scaled_components:") == 0);
  const std::string prefix = scaled ? "scaled_components:" : "components:";
  if (spec.compare(0, prefix.size(), prefix) != 0)
    ilike::stop(who + ": unknown constraint " + spec + ".");
  const std::string edges_name = spec.substr(prefix.size());
  const arma::mat* found = (this->data != NULL) ? static_cast<const Data*>(this->data)->find_vector(edges_name) : NULL;
  if (found == NULL)
    ilike::stop(who + ": besag(…, constraint = exact) needs its edges " + edges_name + " in the data.");
  const arma::mat &E = *found;
  if (E.n_cols != 2)
    ilike::stop(who + ": the edges " + edges_name + " of besag are a matrix with two columns.");
  // the connected parts (union-find over the edges, nodes 1-based)
  std::vector<arma::uword> parent(n);
  for (arma::uword i = 0; i < n; ++i)
    parent[i] = i;
  std::function<arma::uword(arma::uword)> root = [&](arma::uword i) {
    while (parent[i] != i)
    {
      parent[i] = parent[parent[i]];
      i = parent[i];
    }
    return i;
  };
  for (arma::uword r = 0; r < E.n_rows; ++r)
  {
    const double a = E(r, 0), b = E(r, 1);
    if ((a < 1.0) || (b < 1.0) || (a > double(n)) || (b > double(n)))
      ilike::stop(who + ": an edge of " + edges_name + " names a node outside 1.." + std::to_string(n) + ".");
    parent[root(arma::uword(a) - 1)] = root(arma::uword(b) - 1);
  }
  std::map<arma::uword, arma::uword> row_of;
  for (arma::uword i = 0; i < n; ++i)
    row_of.insert(std::make_pair(root(i), arma::uword(row_of.size())));
  arma::mat rows_made = arma::zeros(row_of.size(), n);
  for (arma::uword i = 0; i < n; ++i)
    rows_made(row_of[root(i)], i) = 1.0;
  if (scaled)
  {
    std::vector<arma::uword> kept;
    for (arma::uword r = 0; r < rows_made.n_rows; ++r)
      if (arma::accu(rows_made.row(r)) > 1.5)
        kept.push_back(r);
    rows_made = rows_made.rows(arma::uvec(std::vector<arma::uword>(kept)));
  }
  return rows_made;
}

// (C556) the sparsity pattern of the Hessian in x: each column by central
// differences of the exact gradient, at x and at a second point (so that an
// entry zero by chance at one point is kept), then a greedy colouring of the
// columns, no two in a colour sharing a row
void LaplaceLikelihoodEstimator::find_pattern(const HessianVector &hessian_vector, const arma::colvec &x) const
{
  const arma::uword d = x.n_elem;
  // each column's rows (both halves of the symmetric pattern), deduplicated
  // after: the exact columns H e_j, at x and at a second point (so that an
  // entry zero by chance at one point is kept)
  this->pattern.assign(d, std::vector<arma::uword>());
  for (int point = 0; point < 2; ++point)
  {
    arma::colvec at = x;
    if (point == 1)
      for (arma::uword i = 0; i < d; ++i)
        at(i) += 0.37 + 0.11*double(i % 7);
    for (arma::uword j = 0; j < d; ++j)
    {
      arma::colvec unit = arma::zeros(d);
      unit(j) = 1.0;
      const arma::colvec column = hessian_vector(at, unit);
      for (arma::uword i = 0; i < d; ++i)
        if (column(i) != 0.0)
        {
          this->pattern[j].push_back(i);
          this->pattern[i].push_back(j);
        }
    }
  }
  for (arma::uword j = 0; j < d; ++j)
  {
    this->pattern[j].push_back(j);
    std::sort(this->pattern[j].begin(), this->pattern[j].end());
    this->pattern[j].erase(std::unique(this->pattern[j].begin(), this->pattern[j].end()), this->pattern[j].end());
  }
  this->colours.clear();
  std::vector<std::vector<char>> used;
  for (arma::uword j = 0; j < d; ++j)
  {
    size_t c = 0;
    for (; c < this->colours.size(); ++c)
    {
      bool clash = false;
      for (arma::uword i : this->pattern[j])
        if (used[c][i])
        {
          clash = true;
          break;
        }
      if (!clash)
        break;
    }
    if (c == this->colours.size())
    {
      this->colours.push_back(std::vector<arma::uword>());
      used.push_back(std::vector<char>(d, 0));
    }
    this->colours[c].push_back(j);
    for (arma::uword i : this->pattern[j])
      used[c][i] = 1;
  }
  this->pattern_found = true;
}

// the Hessian from one exact product per colour: along the sum of a colour's
// columns, H v gives each of them on its own rows
void LaplaceLikelihoodEstimator::sparse_hessian(const HessianVector &hessian_vector, const arma::colvec &x,
                                                Eigen::SparseMatrix<double> &H) const
{
  if (!this->pattern_found || (this->pattern.size() != x.n_elem))
    this->find_pattern(hessian_vector, x);
  const arma::uword d = x.n_elem;
  std::vector<Eigen::Triplet<double>> triplets;
  for (const std::vector<arma::uword> &colour : this->colours)
  {
    arma::colvec direction = arma::zeros(d);
    for (arma::uword j : colour)
      direction(j) = 1.0;
    const arma::colvec product = hessian_vector(x, direction);
    for (arma::uword j : colour)
      for (arma::uword i : this->pattern[j])
      {
        // (symmetrised: half from column j, half from its mirror)
        triplets.push_back(Eigen::Triplet<double>(int(i), int(j), 0.5*product(i)));
        triplets.push_back(Eigen::Triplet<double>(int(j), int(i), 0.5*product(i)));
      }
  }
  H.resize(d, d);
  H.setFromTriplets(triplets.begin(), triplets.end());
}

LikelihoodEstimatorOutput* LaplaceLikelihoodEstimator::initialise()
{
  return new LaplaceLikelihoodEstimatorOutput(this);
}

LikelihoodEstimatorOutput* LaplaceLikelihoodEstimator::initialise(const Parameters &parameters)
{
  return this->initialise();
}

void LaplaceLikelihoodEstimator::setup()
{
}

void LaplaceLikelihoodEstimator::setup(const Parameters &parameters)
{
}

void LaplaceLikelihoodEstimator::specific_change_data(Data* new_data)
{
}

double LaplaceLikelihoodEstimator::log_approximation(const Parameters &parameters, arma::mat &start, arma::mat &mode,
                                                     arma::mat &covariance, arma::colvec &variances,
                                                     const std::string* gradient_variable, arma::mat* gradient,
                                                     std::shared_ptr<const LaplaceApproximation>* large,
                                                     const arma::uvec* simplified_elements, arma::mat* simplified,
                                                     LaplaceCheck* check) const
{
  if (large != NULL)
    large->reset();
  const bool joint = this->joint();
  std::string listed;
  for (const std::string &name : this->names)
    listed += (listed.empty() ? "" : ", ") + name;
  const std::string who = joint ? ("integrate [" + listed + "] with laplace(…)") : ("integrate " + this->variable + " with laplace(…)");
  // the inner point: the outer parameters with x
  Parameters base = parameters.deep_copy();
  if (joint)
  {
    // (B2) z = (vec x, vec u, …), from the variables' shapes
    this->find_shapes(parameters, who);
    if (start.n_elem == 0)
      start = arma::zeros(this->offset_of(this->names.size()), 1);
  }
  else if (start.n_elem == 0)
  {
    // x's shape: from the value the parameters carry, if any; else the inner
    // factors are set up at the outer parameters and asked for x's size
    const arma::mat* given = static_cast<const Parameters&>(parameters).find_vector(this->variable);
    if (given != NULL)
      start = arma::zeros(arma::size(*given));
    else
    {
      // a draw of x from its distribution given theta, for its shape only:
      // the search starts at zeros
      if (this->simulate == NULL)
        ilike::stop(who + ": the size of " + this->variable + " is not known.");
      RandomNumberGenerator generator(*this->rng);
      Parameters drawn = this->simulate(generator, parameters);
      const arma::mat* value = static_cast<const Parameters&>(drawn).find_vector(this->variable);
      if (value == NULL)
        ilike::stop(who + ": a draw of " + this->variable + " from its distribution has no value.");
      start = arma::zeros(arma::size(*value));
    }
  }
  const arma::uword rows = start.n_rows, columns = start.n_cols;
  auto at = [&](const arma::colvec &x) {
    Parameters point = base;
    if (!joint)
      point[this->variable] = arma::reshape(x, rows, columns);
    else
      for (size_t k = 0; k < this->names.size(); ++k)
      {
        const arma::uword size = this->shape_rows[k]*this->shape_columns[k], offset = this->offset_of(k);
        point[this->names[k]] = arma::reshape(x.subvec(offset, offset + size - 1), this->shape_rows[k], this->shape_columns[k]);
      }
    return point;
  };
  Factors* factors = this->inner_factors.get();
  const Index* index = this->inner_index.get();
  const std::vector<std::string> &names = this->names;
  // the gradients of the variables, stacked as z
  auto stacked = [](const std::vector<arma::mat> &gradients) {
    if (gradients.size() == 1)
      return arma::colvec(arma::vectorise(gradients[0]));
    arma::uword total = 0;
    for (const arma::mat &g : gradients)
      total += g.n_elem;
    arma::colvec out(total);
    arma::uword offset = 0;
    for (const arma::mat &g : gradients)
    {
      if (g.n_elem > 0)
        out.subvec(offset, offset + g.n_elem - 1) = arma::vectorise(g);
      offset += g.n_elem;
    }
    return out;
  };
  LaplaceTarget target;
  target.log = [&](const arma::colvec &x) -> double {
    Parameters point = at(x);
    Particle particle(point, factors, NULL, NULL);
    return particle.evaluate_likelihoods(index);
  };
  target.gradient = [&](const arma::colvec &x) -> arma::colvec {
    Parameters point = at(x);
    Particle particle(point, factors, NULL, NULL);
    std::vector<arma::mat> gradients = particle.factor_variables->direct_get_gradients_of_log_at(index, names, point);
    return stacked(gradients);
  };
  target.hessian = [&](const arma::colvec &x, arma::mat &H) -> bool {
    Parameters point = at(x);
    try
    {
      Particle particle(point, factors, NULL, NULL);
      H = particle.factor_variables->direct_get_hessian_of_log_at(index, names, point);
    }
    catch (std::exception &e)
    {
      // (C557) no automatic differences: refused unless asked for
      if (this->hessian_kind != "differences")
        ilike::stop(who + ": a term reading " + this->variable + " has no second derivatives (" + std::string(e.what()) +
                   "). Write them (density(…, second_gradient = …)), or ask for differences of the gradient with laplace(hessian = differences).");
      return false;
    }
    return true;
  };
  // (C556) the sparse route: above 200 elements by default. A soft
  // sum-to-zero factor is taken out (its Hessian is dense) and handled as
  // the rank-one part -c 1 1': the other factors give the sparse Hessian
  const bool use_sparse = (this->sparse == "true") || ((this->sparse == "auto") && (start.n_elem > 200));
  if (use_sparse)
  {
    const Index* rest = index;
    if (this->rank_one_factor >= 0)
    {
      rest = this->sparse_index.get();
      // c from the factor at a point whose sum is 1: its value there is -c/2
      // ((B2) in the soft term's variable)
      auto soft_c = [&](int factor, const std::string &variable) {
        arma::colvec unit = arma::zeros(start.n_elem);
        unit(this->rank_one_block_start(variable)) = 1.0;
        Parameters point = at(unit);
        Particle particle(point, factors, NULL, NULL);
        VectorIndex only(std::vector<size_t>(1, size_t(factor)));
        return -2.0*particle.evaluate_likelihoods(&only);
      };
      if (this->rank_one_c < 0.0)
        this->rank_one_c = soft_c(this->rank_one_factor, this->rank_one_variable);
      // ((C587) a column per soft term, each on its variable's block)
      target.rank_one = arma::zeros(start.n_elem, 1 + this->extra_soft_factors.size());
      auto fill_column = [&](arma::uword column, const std::string &variable, double c) {
        const arma::uword first = this->rank_one_block_start(variable), size = this->rank_one_block_size(variable, start.n_elem);
        target.rank_one.col(column).subvec(first, first + size - 1).fill(std::sqrt(c));
      };
      fill_column(0, this->rank_one_variable, this->rank_one_c);
      for (size_t k = 0; k < this->extra_soft_factors.size(); ++k)
      {
        if (this->extra_soft_c[k] < 0.0)
          this->extra_soft_c[k] = soft_c(this->extra_soft_factors[k], this->extra_soft_variables[k]);
        fill_column(arma::uword(1 + k), this->extra_soft_variables[k], this->extra_soft_c[k]);
      }
    }
    // H v exactly, over the factors in rest: each factor's generated second
    // derivatives in the directional mode (variable2 "ilike_direction:x"),
    // or its whole block times v (second derivatives written by the user)
    const std::string direction_name = "ilike_direction:" + this->variable;
    // (B2) over several variables: the sum of the block products H_vw d_w
    auto joint_product = [&, rest](const arma::colvec &x, const arma::colvec &v) -> arma::colvec {
      Parameters point = at(x);
      Particle particle(point, factors, NULL, NULL);
      const VectorFactorVariables* outputs = dynamic_cast<const VectorFactorVariables*>(particle.factor_variables.get());
      if (outputs == NULL)
        ilike::stop(who + ": the factors are not a vector of factors.");
      Parameters with_direction = point;
      std::vector<arma::colvec> parts;
      for (size_t w = 0; w < names.size(); ++w)
      {
        const arma::uword size = this->shape_rows[w]*this->shape_columns[w], offset = this->offset_of(w);
        parts.push_back(v.subvec(offset, offset + size - 1));
        with_direction["ilike_direction:" + names[w]] = arma::reshape(parts.back(), this->shape_rows[w], this->shape_columns[w]);
      }
      arma::colvec total = arma::zeros(x.n_elem);
      for (auto i = rest->begin(); i != rest->end(); ++i)
      {
        LikelihoodEstimatorOutput* output = outputs->get_output(*i);
        if (output == NULL)
          continue;
        for (size_t r = 0; r < names.size(); ++r)
        {
          const arma::uword size_r = this->shape_rows[r]*this->shape_columns[r], offset_r = this->offset_of(r);
          for (size_t w = 0; w < names.size(); ++w)
          {
            if (!arma::any(parts[w]))
              continue;
            arma::mat part;
            bool directional = false;
            try
            {
              part = output->get_second_gradient_of_log(names[r], "ilike_direction:" + names[w], with_direction);
              directional = (part.n_rows == size_r) && (part.n_cols == 1);
            }
            catch (std::exception &)
            {
              directional = false;
            }
            if (!directional)
              part = output->get_second_gradient_of_log(names[r], names[w], point)*parts[w];
            total.subvec(offset_r, offset_r + size_r - 1) += arma::vectorise(part);
          }
        }
      }
      return total;
    };
    // (C594) joint_product by value: it is local to this block, and product
    // is called after the block closes (from the fit's sparse_hessian)
    auto product = [&, rest, direction_name, joint_product](const arma::colvec &x, const arma::colvec &v) -> arma::colvec {
      if (joint)
        return joint_product(x, v);
      Parameters point = at(x);
      Particle particle(point, factors, NULL, NULL);
      const VectorFactorVariables* outputs = dynamic_cast<const VectorFactorVariables*>(particle.factor_variables.get());
      if (outputs == NULL)
        ilike::stop(who + ": the factors are not a vector of factors.");
      Parameters with_direction = point;
      with_direction[direction_name] = arma::reshape(v, rows, columns);
      arma::colvec total = arma::zeros(x.n_elem);
      for (auto i = rest->begin(); i != rest->end(); ++i)
      {
        LikelihoodEstimatorOutput* output = outputs->get_output(*i);
        if (output == NULL)
          continue;
        arma::mat part;
        bool directional = false;
        try
        {
          part = output->get_second_gradient_of_log(this->variable, direction_name, with_direction);
          directional = (part.n_rows == x.n_elem) && (part.n_cols == 1);
        }
        catch (std::exception &)
        {
          directional = false;
        }
        if (!directional)
        {
          arma::mat block = output->get_second_gradient_of_log(this->variable, this->variable, point);
          part = block*v;
        }
        total = total + arma::vectorise(part);
      }
      return total;
    };
    if (this->hessian_kind == "differences")
      target.sparse_hessian = [&, rest](const arma::colvec &x, Eigen::SparseMatrix<double> &H) {
        auto differences = [&, rest](const arma::colvec &point_x, const arma::colvec &v) -> arma::colvec {
          const double h = 1e-5*std::max(1.0, arma::abs(point_x).max());
          auto gradient_at = [&, rest](const arma::colvec &y) {
            Parameters point = at(y);
            Particle particle(point, factors, NULL, NULL);
            return stacked(particle.factor_variables->direct_get_gradients_of_log_at(rest, names, point));
          };
          return arma::colvec((gradient_at(point_x + h*v) - gradient_at(point_x - h*v))/(2.0*h));
        };
        this->sparse_hessian(differences, x, H);
      };
    else
      target.sparse_hessian = [&, product](const arma::colvec &x, Eigen::SparseMatrix<double> &H) {
        this->sparse_hessian(product, x, H);
      };
  }
  // (C558) an exact constraint: sum 0, overall or over each connected part
  // ((B2) per variable)
  bool constrained = (this->constraint != "none");
  if (joint)
  {
    constrained = false;
    for (const std::string &c : this->constraints)
      if (c != "none")
        constrained = true;
  }
  if (constrained)
  {
    target.constraint = this->constraint_matrix(start.n_elem, who);
    target.constraint_value = arma::zeros(target.constraint.n_rows);
  }
  // an outer point where the inner model has no density (a scale proposed
  // below 0, say): the factor is 0 there (log -Inf), and the move is rejected
  if (!std::isfinite(target.log(arma::vectorise(start))))
  {
    if (gradient != NULL)
      *gradient = arma::mat(arma::size(parameters[*gradient_variable]), arma::fill::value(arma::datum::nan));
    return -arma::datum::inf;
  }
  std::shared_ptr<LaplaceApproximation> fitted = std::make_shared<LaplaceApproximation>();
  LaplaceApproximation &laplace = *fitted;
  try
  {
    laplace.fit(target, arma::vectorise(start), this->tolerance, this->max_iterations);
  }
  catch (std::exception &e)
  {
    // (C587) the sparse route's P singular without its low-rank part: the
    // dense route (exact) up to the dense limit when the route was chosen
    // automatically; refused otherwise
    if (std::string(e.what()).find("ilike_sparse_singular") == std::string::npos)
      throw;
    if ((this->sparse != "auto") || (start.n_elem > laplace.dense_limit))
      ilike::stop(who + ": the sparse route cannot be used here: without the soft sum-to-zero terms and exact constraints the precision "
                 "is singular (e.g. two intrinsic fields that the data see only through their sum). Use sparse = false (up to " +
                 std::to_string(laplace.dense_limit) + " elements), or make each field's level identified otherwise.");
    target.sparse_hessian = nullptr;
    target.rank_one.reset();
    laplace = LaplaceApproximation();
    laplace.fit(target, arma::vectorise(start), this->tolerance, this->max_iterations);
  }
  if (!laplace.converged)
    inform_once(who + ": the search for the mode stopped before it converged at some parameter values (after " + std::to_string(this->max_iterations) +
                " iterations), so the approximation there is at the point reached, which depends on where the search started. Give more "
                "iterations (max_iterations) or a larger tolerance.");
  if ((large != NULL) && (laplace.covariance.n_elem == 0))
    *large = fitted;
  mode = arma::reshape(laplace.mode, rows, columns);
  covariance = laplace.covariance;
  variances = laplace.variances;
  if (gradient != NULL)
    *gradient = this->gradient_through_mode(laplace, at, *gradient_variable, who);
  if (simplified != NULL)
    *simplified = this->simplified_terms(laplace, at, *simplified_elements, who);
  if (check != NULL)
    this->check_terms(laplace, at, *check);
  return laplace.log_evidence;
}

// (C565) x's first value for a chain started without it: an approximation
// at the starting parameters, and a draw from its Gaussian (C561's draw:
// dense, or the sparse factor, keeping an exact constraint)
double LaplaceLikelihoodEstimator::draw_missing(RandomNumberGenerator &rng, Parameters &parameters, bool weighted)
{
  std::unique_ptr<LikelihoodEstimatorOutput> output(this->initialise(parameters));
  LaplaceLikelihoodEstimatorOutput* laplace = dynamic_cast<LaplaceLikelihoodEstimatorOutput*>(output.get());
  if (laplace == NULL)
    ilike::stop("a first value of " + this->variable + ": the Laplace approximation could not be made.");
  laplace->current(parameters);
  this->write_latent(parameters, laplace->draw(rng));
  return 0.0;
}

// (C560, I4 (b)) the entries (a, b) of the Hessian's pattern, column by column
// in colour order, with Sigma there, on the sparse route (its colours and
// pattern). On the dense route each colour is one column b and the pattern is
// every row, so the lists would hold n^2 entries (about 200 MB at 3000
// elements) that are only Sigma's columns: there they are left empty
// (by_colours false) and the consumers read covariance_column(b) instead.
LaplaceLikelihoodEstimator::PatternEntries LaplaceLikelihoodEstimator::pattern_entries(const LaplaceApproximation &laplace, arma::uword n) const
{
  PatternEntries entries;
  entries.by_colours = laplace.sparse_used && this->pattern_found && (this->pattern.size() == n);
  if (!entries.by_colours)
  {
    for (arma::uword c = 0; c < n; ++c)
      entries.colours.push_back(std::vector<arma::uword>(1, c));
    return entries;
  }
  entries.colours = this->colours;
  for (const std::vector<arma::uword> &colour : entries.colours)
    for (arma::uword b : colour)
      for (arma::uword a : this->pattern[b])
      {
        entries.rows.push_back(a);
        entries.columns.push_back(b);
      }
  entries.sigma = laplace.covariance_entries(entries.rows, entries.columns);
  return entries;
}

// (the dense route's pattern entries) Sigma's column b: from the dense
// covariance, or, above the dense limit without a pattern, Sigma e_b
arma::colvec LaplaceLikelihoodEstimator::covariance_column(const LaplaceApproximation &laplace, arma::uword b, arma::uword n)
{
  if (laplace.covariance.n_elem > 0)
    return laplace.covariance.col(b);
  arma::colvec unit = arma::zeros(n);
  unit(b) = 1.0;
  return laplace.covariance_times(unit);
}

// (I4 (b), dev/algorithms/optimisation.md) the simplified Laplace terms of the
// elements asked for (0-based): with z = x - xhat, the inner log density is
// about -z'P z/2 + T[z, z, z]/6, T its third derivative at the mode. Given
// t = z_i, z = b t + w with b = Sigma e_i / Sigma_ii and w independent of t
// (covariance Sigma - Sigma_ii b b'), so integrating the cubic over w gives
//   log pi(t) = -t^2/(2 Sigma_ii) + gamma1 t + gamma3 t^3/6,
//   gamma3 = T[b, b, b], gamma1 = (b'g - Sigma_ii T[b, b, b])/2,
// g_a = sum_bc Sigma_bc T_abc. g: one pass per colour, seeds d1 = the colour's
// columns and d2 = Sigma's entries on them (no two columns of a colour share a
// row, so row a picks up sum_b' Sigma_bb' T_abb' for its one column b);
// T[b, b, b]: one pass per element with d1 = d2 = b. Returns, per element,
// the mean's shift gamma1 Sigma_ii + gamma3 Sigma_ii^2/2 and the skewness
// gamma3 Sigma_ii^(3/2) (the moments to first order; the variance is Sigma_ii).
arma::mat LaplaceLikelihoodEstimator::simplified_terms(const LaplaceApproximation &laplace,
                                                       const std::function<Parameters(const arma::colvec&)> &at,
                                                       const arma::uvec &elements, const std::string &who) const
{
  const arma::colvec &xhat = laplace.mode;
  const arma::uword n = xhat.n_elem;
  Parameters point = at(xhat);
  Factors* factors = this->inner_factors.get();
  Particle particle(point, factors, NULL, NULL);
  const VectorFactorVariables* outputs = dynamic_cast<const VectorFactorVariables*>(particle.factor_variables.get());
  if (outputs == NULL)
    ilike::stop(who + ": the factors are not a vector of factors.");
  const Index* rest = (this->rank_one_factor >= 0) ? this->sparse_index.get() : this->inner_index.get();
  auto refuse = [&](const std::exception &e) {
    ilike::stop(who + ": the simplified Laplace marginals need third derivatives of every term reading " + this->variable +
               ", which ilike generates for model statements; a term has none (" + std::string(e.what()) + ").");
  };
  // T[., d1, d2] over the factors (the soft sum-to-zero factor adds nothing;
  // (B2) over z, each variable's rows)
  auto pass = [&](const arma::colvec &d1, const arma::colvec &d2) -> arma::colvec {
    Parameters with = point;
    this->set_direction(with, "ilike_direction:", d1);
    this->set_direction(with, "ilike_direction2:", d2);
    return this->third_rows(outputs, rest, with, n, refuse);
  };
  const PatternEntries entries = this->pattern_entries(laplace, n);
  arma::colvec g = arma::zeros(n);
  size_t k = 0;
  for (const std::vector<arma::uword> &colour : entries.colours)
  {
    arma::colvec d1 = arma::zeros(n), d2 = arma::zeros(n);
    for (arma::uword b : colour)
    {
      d1(b) = 1.0;
      if (!entries.by_colours)
      {
        d2 = covariance_column(laplace, b, n);
        continue;
      }
      for (arma::uword m = 0; m < this->pattern[b].size(); ++m, ++k)
        d2(entries.rows[k]) = entries.sigma(k);
    }
    g = g + pass(d1, d2);
  }
  // (T, C585) each element's b, truncated where its correlation with i is
  // below the cutoff (0: kept wherever it is not 0), with its support S_i;
  // elements whose supports no term links (S_j outside N(S_i), the neighbours
  // of S_i in the Hessian's pattern) share one pass: with d the sum of their
  // b's, row a of T[., d, d] for a in S_i is T[a, b_i, b_i] alone (a cross term
  // needs a term reading two supports). Exact at cutoff 0; one pass for an
  // iid field
  const double cutoff = this->simplified_cutoff;
  arma::colvec sigma_diagonal;
  if (laplace.covariance.n_elem > 0)
    sigma_diagonal = laplace.covariance.diag();
  else if (laplace.variances.n_elem == n)
    sigma_diagonal = laplace.variances;
  // each element's neighbours (the Hessian's pattern, the soft factor left
  // out: on the dense route the dense precision's entries)
  std::vector<std::vector<arma::uword>> neighbours(n);
  const bool have_pattern = this->pattern_found && (this->pattern.size() == n) && laplace.sparse_used;
  if (have_pattern)
    neighbours = this->pattern;
  else if (laplace.dense_precision.n_rows == n)
  {
    for (arma::uword a = 0; a < n; ++a)
      for (arma::uword c = 0; c < n; ++c)
        if (laplace.dense_precision(a, c) != 0.0)
          neighbours[a].push_back(c);
  }
  else
    for (arma::uword a = 0; a < n; ++a)
      for (arma::uword c = 0; c < n; ++c)
        neighbours[a].push_back(c); // (unknown: every element linked, so no sharing)
  struct Item { arma::uword row; arma::uword i; double v; arma::colvec b; std::vector<arma::uword> support; };
  std::vector<Item> items;
  arma::mat result(elements.n_elem, 2, arma::fill::zeros);
  for (arma::uword e = 0; e < elements.n_elem; ++e)
  {
    const arma::uword i = elements(e);
    if (i >= n)
      ilike::stop(who + ": element " + std::to_string(i + 1) + " is outside " + this->variable + " (" + std::to_string(n) + " elements).");
    // (C585) Sigma's column: read from the dense covariance when there is one
    // (covariance_times multiplied by the whole matrix, O(n^2) per element),
    // else one solve with the sparse factor
    const arma::colvec column = covariance_column(laplace, i, n);
    const double v = column(i);
    if (!(v > 0.0))
      continue; // (an element fixed by the constraint: no correction)
    Item item{e, i, v, column/v, std::vector<arma::uword>()};
    for (arma::uword j = 0; j < n; ++j)
    {
      bool keep = (column(j) != 0.0);
      if (keep && (cutoff > 0.0) && (j != i) && (sigma_diagonal.n_elem == n) && (sigma_diagonal(j) > 0.0))
        keep = (std::abs(column(j))/std::sqrt(v*sigma_diagonal(j)) >= cutoff);
      if (keep)
        item.support.push_back(j);
      else
        item.b(j) = 0.0;
    }
    items.push_back(item);
  }
  // greedy groups: an item joins the first group none of whose neighbourhoods
  // meets its support; a neighbourhood covering more than half of z is not kept
  // (its item stays alone)
  std::vector<std::vector<size_t>> groups;
  std::vector<std::vector<char>> blocked; // per group, the union of its members' N(S) (empty: closed)
  for (size_t k = 0; k < items.size(); ++k)
  {
    std::vector<char> reach(n, 0);
    size_t reached = 0;
    for (arma::uword a : items[k].support)
      for (arma::uword c : neighbours[a])
        if (!reach[c]) { reach[c] = 1; ++reached; }
    size_t chosen = groups.size();
    for (size_t g2 = 0; (g2 < groups.size()) && (chosen == groups.size()); ++g2)
    {
      if (blocked[g2].empty())
        continue;
      bool clash = false;
      for (arma::uword a : items[k].support)
        if (blocked[g2][a]) { clash = true; break; }
      // (symmetric: S_k must also be outside each member's neighbourhood,
      // which the same test gives, and the members' supports outside N(S_k))
      if (!clash)
        for (size_t member : groups[g2])
        {
          for (arma::uword a : items[member].support)
            if (reach[a]) { clash = true; break; }
          if (clash) break;
        }
      if (!clash)
        chosen = g2;
    }
    if (chosen == groups.size())
    {
      groups.push_back(std::vector<size_t>());
      blocked.push_back((2*reached <= n) ? std::vector<char>(n, 0) : std::vector<char>());
    }
    groups[chosen].push_back(k);
    if (!blocked[chosen].empty())
    {
      if (2*reached > n)
        blocked[chosen].clear();
      else
        for (arma::uword c = 0; c < n; ++c)
          if (reach[c]) blocked[chosen][c] = 1;
    }
  }
  this->simplified_passes = groups.size();
  for (const std::vector<size_t> &group : groups)
  {
    arma::colvec d = arma::zeros(n);
    for (size_t k : group)
      d = d + items[k].b;
    const arma::colvec q = pass(d, d);
    for (size_t k : group)
    {
      const Item &item = items[k];
      double gamma3 = 0.0;
      for (arma::uword a : item.support)
        gamma3 += item.b(a)*q(a);
      const double gamma1 = 0.5*(arma::dot(item.b, g) - item.v*gamma3);
      result(item.row, 0) = gamma1*item.v + 0.5*gamma3*item.v*item.v;
      result(item.row, 1) = gamma3*std::pow(item.v, 1.5);
    }
  }
  return result;
}

// (I4 (c), dev/algorithms/optimisation.md) the importance check: draws from the
// Gaussian N(xhat, Sigma) (C561's draws, keeping an exact constraint), each
// weighted by f(x) - log N(x), f the inner log density, the Gaussian's density
// in the evidence's convention, so that the mean of the weights estimates
// p(y_x | theta) itself and its log is comparable with the Laplace value. Also
// the weighted mean and second moment of each element.
void LaplaceLikelihoodEstimator::check_terms(const LaplaceApproximation &laplace, const std::function<Parameters(const arma::colvec&)> &at,
                                             LaplaceCheck &check) const
{
  if (check.rng == NULL)
    ilike::stop("integrate " + this->variable + " with laplace(…): the check has no random number generator.");
  if (check.annealed)
  {
    this->annealed_check_terms(laplace, at, check);
    return;
  }
  const arma::uword n = laplace.mode.n_elem;
  check.laplace = laplace.log_evidence;
  check.log_weights.set_size(check.draws);
  arma::mat drawn(n, check.draws);
  for (size_t m = 0; m < check.draws; ++m)
  {
    const arma::colvec x = laplace.draw(*check.rng);
    drawn.col(m) = x;
    Parameters point = at(x);
    Particle particle(point, this->inner_factors.get(), NULL, NULL);
    check.log_weights(m) = particle.evaluate_likelihoods(this->inner_index.get()) - laplace.log_gaussian(x);
  }
  check.mean = arma::zeros(n);
  check.second = arma::zeros(n);
  if (check.draws == 0)
    return;
  const double top = check.log_weights.max();
  if (!std::isfinite(top))
    return;
  const arma::colvec w = arma::exp(check.log_weights - top)/arma::accu(arma::exp(check.log_weights - top));
  check.mean = drawn*w;
  check.second = arma::square(drawn)*w;
}

// (A, dev/algorithms/optimisation.md) the annealed check at a design point:
// the existing annealing path from an importance proposal q that is not the
// prior, (inner factors)^beta q^(1 - beta), with q = N(xhat, Sigma), beta from 0
// to 1 by the conditional ESS (cess 0.9), resampling below half the
// particles, and pCN moves about q (reversible for q, so their ratio is
// exp(beta (w(x') - w(x))), w = f - log q, the part of f q misses). Its
// evidence estimates p(y | theta) in log_gaussian's convention (C563's).
// Built on the SMC engine (SMCMCMCMove's annealing constructor), with the
// inner factors duplicated inside AnnealedLikelihoodEstimator.
void LaplaceLikelihoodEstimator::annealed_check_terms(const LaplaceApproximation &laplace,
                                                      const std::function<Parameters(const arma::colvec&)> &at,
                                                      LaplaceCheck &check) const
{
  const arma::uword n = laplace.mode.n_elem;
  check.laplace = laplace.log_evidence;
  if (check.draws < 2)
    ilike::stop("integrate " + this->variable + " with laplace(…): the annealed check needs at least 2 particles.");
  std::shared_ptr<const LaplaceApproximation> source = std::make_shared<LaplaceApproximation>(laplace);
  Parameters point = at(laplace.mode);
  const arma::mat shape = this->joint() ? arma::mat() : point[this->variable];
  Parameters conditioned = point.deep_copy();
  for (const std::string &name : this->names)
    conditioned.erase_variable(name);
  // (B2) a list: the kernels work on the stacked name "x;u" (z), with the
  // variables' shapes
  std::string stacked;
  Parameters shapes;
  for (const std::string &name : this->names)
  {
    stacked += (stacked.empty() ? "" : ";") + name;
    shapes[name] = point[name];
  }
  auto gaussian_kernel = [&]() {
    return this->joint() ? new LaplaceProposalKernel(source, this->names, shapes)
                         : new LaplaceProposalKernel(source, this->variable, shape.n_rows, shape.n_cols);
  };
  const std::string power = "ilike_check_power";
  const VectorFactors* inner = dynamic_cast<const VectorFactors*>(this->inner_factors.get());
  if (inner == NULL)
    ilike::stop("integrate " + this->variable + " with laplace(…): the inner factors are not a vector of factors.");
  // q of the path factor is borrowed by its estimator: kept here, past the SMC
  std::unique_ptr<LaplaceProposalKernel> path_q(gaussian_kernel());
  std::vector<LikelihoodEstimator*> estimators;
  for (size_t i = 0; i < inner->number_of_likelihood_estimators(); ++i)
    estimators.push_back(new AnnealedLikelihoodEstimator(this->rng, this->seed, this->current_data,
                                                         inner->get_likelihood_estimator(i)->duplicate(), annealing_power, power, false));
  estimators.push_back(new AnnealedLikelihoodEstimator(this->rng, this->seed, this->current_data,
                                                       new ExactLikelihoodEstimator(this->rng, this->seed, this->current_data, path_q.get(), true),
                                                       annealing_one_minus_power, power, false));
  PCNProposalKernel* pcn = new PCNProposalKernel();
  pcn->set_laplace(source, this->joint() ? stacked : this->variable, shape.n_rows, shape.n_cols, check.rho);
  // (L1) its step tuned per particle from the population's expected squared
  // jumps (the esjd SMC adaptor, C460, as smc_adapt = esjd(beta = [0.05, 1]),
  // beta = sqrt(1 - rho^2)), which a conditioned run now applies
  if (check.adapt)
  {
    RecipeValue adaptor = RecipeValue::list();
    adaptor.push_back(RecipeValue(std::string("esjd")), "type");
    adaptor.push_back(RecipeValue(this->joint() ? stacked : this->variable), "variables");
    RecipeValue settings = RecipeValue::list();
    settings.push_back(RecipeValue(std::vector<double>{0.05, 1.0}), "beta");
    adaptor.push_back(settings, "parameters");
    pcn->set_smc_adaptor(make_builtin_smc_adaptor(adaptor, pcn, RecipeValue::list()));
  }
  MCMC* mcmc = new MetropolisHastingsMCMC(check.moves, pcn);
  // its own generator and seed counter, from the check's generator
  RandomNumberGenerator local;
  size_t local_seed = size_t(runif(*check.rng)*4294967295.0);
  local.seed(local_seed);
  const size_t N = check.draws;
  // (both criteria are numbers of particles: cess(0.9) is 0.9 N, as the built-in makes it)
  SMCMCMCMove smc(&local, &local_seed, this->current_data, Parameters(), N, 2, 2, mcmc, 0.5*double(N), 0.9*double(N), 100, NULL, power,
                  std::vector<double>{0.0, 1.0}, estimators,
                  gaussian_kernel(),
                  true, true, true, true, false, false, N, "");
  std::unique_ptr<SMCOutput> output(smc.run(conditioned));
  check.log_evidence = output->log_likelihood;
  check.steps = output->get_smc_iteration();
  check.log_weights = arma::colvec(1, arma::fill::value(check.log_evidence));
  // the last generation's weighted moments of x
  Particles &last = output->back();
  arma::colvec w = arma::exp(last.normalised_log_weights - last.normalised_log_weights.max());
  w = w/arma::accu(w);
  check.ess = 1.0/arma::accu(arma::square(w));
  check.mean = arma::zeros(n);
  check.second = arma::zeros(n);
  for (size_t i = 0; i < last.size(); ++i)
  {
    const arma::colvec x = last[i]->back().parameters.get_colvec(this->names);
    check.mean = check.mean + w(i)*x;
    check.second = check.second + w(i)*arma::square(x);
  }
}

// (I4, dev/algorithms/optimisation.md) the gradient of
//   L(theta) = f(xhat, theta) + (d/2) log 2 pi - (1/2) log|H|
// in an outer parameter theta: the envelope theorem leaves df/dtheta_j (the
// gradient in x is 0 at the mode, or along A' on a constraint, while
// dxhat/dtheta lies in A's null space); xhat moves by u_j = Sigma b_j,
// b_j = d^2 f/dx dtheta_j; and -(1/2) d log|H|/dtheta_j = (1/2) tr(Sigma T_j),
// T_j = d (grad_x^2 f)/dtheta_j along (u_j in x, e_j in theta), Sigma the
// (conditioned) covariance. T_j comes from the generated third derivatives,
// one hyper-dual pass per colour of the Hessian's pattern (one per column on
// the dense route), each giving T_j on its colour's columns.
arma::mat LaplaceLikelihoodEstimator::gradient_through_mode(const LaplaceApproximation &laplace,
                                                            const std::function<Parameters(const arma::colvec&)> &at,
                                                            const std::string &theta, const std::string &who) const
{
  const arma::colvec &xhat = laplace.mode;
  const arma::uword n = xhat.n_elem;
  Parameters point = at(xhat);
  const arma::mat theta_value = point[theta];
  const arma::uword p = theta_value.n_elem;
  Factors* factors = this->inner_factors.get();
  Particle particle(point, factors, NULL, NULL);
  const VectorFactorVariables* outputs = dynamic_cast<const VectorFactorVariables*>(particle.factor_variables.get());
  if (outputs == NULL)
    ilike::stop(who + ": the factors are not a vector of factors.");
  // df/dtheta at the mode, over every inner factor
  const std::vector<std::string> names(1, theta);
  arma::colvec result = arma::vectorise(particle.factor_variables->direct_get_gradients_of_log_at(this->inner_index.get(), names, point)[0]);
  // the mixed block b = d^2 f/dx dtheta (n x p), and u = Sigma b
  auto refuse = [&](const std::exception &e) {
    ilike::stop(who + ": the gradient in " + theta + " through the inner mode needs second and third derivatives of every term reading " +
               this->variable + ", which ilike generates for model statements; a term has none (" + std::string(e.what()) +
               "). Use moves that do not need gradients in " + theta + " (or, for INLA() and Laplace(), derivatives by differences).");
  };
  arma::mat mixed(n, p, arma::fill::zeros);
  for (auto i = this->inner_index->begin(); i != this->inner_index->end(); ++i)
  {
    LikelihoodEstimatorOutput* output = outputs->get_output(*i);
    if (output == NULL)
      continue;
    // ((B2) over z: each variable's block of rows)
    for (size_t r = 0; r < this->names.size(); ++r)
      try
      {
        const arma::mat block = output->get_second_gradient_of_log(this->names[r], theta, point);
        const arma::uword offset = this->joint() ? this->offset_of(r) : 0;
        mixed.rows(offset, offset + block.n_rows - 1) += block;
      }
      catch (std::exception &e)
      {
        refuse(e);
      }
  }
  arma::mat moved(n, p);
  for (arma::uword j = 0; j < p; ++j)
    moved.col(j) = laplace.covariance_times(mixed.col(j));
  // the entries of the Hessian visited, colour by colour, and Sigma there
  // (the soft sum-to-zero factor is constant in x's curvature and in theta:
  // it adds nothing to T, and is left out, as from the sparse Hessian)
  const PatternEntries entries = this->pattern_entries(laplace, n);
  const std::vector<std::vector<arma::uword>> &colour_list = entries.colours;
  const std::vector<arma::uword> &entry_rows = entries.rows;
  const arma::colvec &sigma = entries.sigma;
  const bool by_colours = entries.by_colours;
  const Index* rest = (this->rank_one_factor >= 0) ? this->sparse_index.get() : this->inner_index.get();
  for (arma::uword j = 0; j < p; ++j)
  {
    Parameters with = point;
    this->set_direction(with, "ilike_direction2:", moved.col(j));
    arma::mat unit(arma::size(theta_value), arma::fill::zeros);
    unit(j) = 1.0;
    with["ilike_direction2:" + theta] = unit;
    double trace = 0.0;
    size_t k = 0;
    for (const std::vector<arma::uword> &colour : colour_list)
    {
      arma::colvec direction = arma::zeros(n);
      for (arma::uword b : colour)
        direction(b) = 1.0;
      this->set_direction(with, "ilike_direction:", direction);
      const arma::colvec q = this->third_rows(outputs, rest, with, n, refuse);
      for (arma::uword b : colour)
      {
        if (!by_colours)
        {
          trace += arma::dot(covariance_column(laplace, b, n), q);
          continue;
        }
        for (arma::uword m = 0; m < this->pattern[b].size(); ++m, ++k)
          trace += sigma(k)*q(entry_rows[k]);
      }
    }
    result(j) += 0.5*trace;
  }
  return arma::reshape(result, theta_value.n_rows, theta_value.n_cols);
}

// --- the output ----------------------------------------------------------------

LaplaceLikelihoodEstimatorOutput::LaplaceLikelihoodEstimatorOutput()
:LikelihoodEstimatorOutput()
{
}

LaplaceLikelihoodEstimatorOutput::LaplaceLikelihoodEstimatorOutput(LaplaceLikelihoodEstimator* estimator_in)
:LikelihoodEstimatorOutput()
{
  this->estimator = estimator_in;
}

LaplaceLikelihoodEstimatorOutput::~LaplaceLikelihoodEstimatorOutput()
{
}

LaplaceLikelihoodEstimatorOutput::LaplaceLikelihoodEstimatorOutput(const LaplaceLikelihoodEstimatorOutput &another)
:LikelihoodEstimatorOutput(another)
{
  this->make_copy(another);
}

void LaplaceLikelihoodEstimatorOutput::operator=(const LaplaceLikelihoodEstimatorOutput &another)
{
  if (this == &another)
    return;
  LikelihoodEstimatorOutput::operator=(another);
  this->make_copy(another);
}

LikelihoodEstimatorOutput* LaplaceLikelihoodEstimatorOutput::duplicate() const
{
  return new LaplaceLikelihoodEstimatorOutput(*this);
}

void LaplaceLikelihoodEstimatorOutput::make_copy(const LaplaceLikelihoodEstimatorOutput &another)
{
  this->estimator = another.estimator;
  this->start = another.start;
  this->mode = another.mode;
  this->covariance = another.covariance;
  this->variances = another.variances;
  this->large = another.large;
  this->made = another.made;
  this->value = another.value;
  this->log_likelihood_smcfixed_part = another.log_likelihood_smcfixed_part;
}

void LaplaceLikelihoodEstimatorOutput::simulate()
{
  this->made = false;
}

void LaplaceLikelihoodEstimatorOutput::simulate(const Parameters &parameters)
{
  this->made = false;
}

// the warm start: the current point's mode (the value is computed afresh)
void LaplaceLikelihoodEstimatorOutput::carry_over_from(const LikelihoodEstimatorOutput &previous, const Parameters &previous_parameters,
                                                       const Parameters &new_parameters, const std::vector<std::string>* changed)
{
  const LaplaceLikelihoodEstimatorOutput* source = dynamic_cast<const LaplaceLikelihoodEstimatorOutput*>(&previous);
  if ((source != NULL) && (source->mode.n_elem > 0))
    this->start = source->mode;
  this->made = false;
}

double LaplaceLikelihoodEstimatorOutput::current(const Parameters &parameters)
{
  if (this->made)
    return this->value;
  if ((this->start.n_elem == 0) && (this->mode.n_elem > 0))
    this->start = this->mode;
  this->value = this->estimator->log_approximation(parameters, this->start, this->mode, this->covariance, this->variances, NULL, NULL,
                                                   &this->large);
  this->made = true;
  return this->value;
}

void LaplaceLikelihoodEstimatorOutput::evaluate_smcfixed_part(const Parameters &parameters)
{
  if (this->estimator->smcfixed_flag)
    this->log_likelihood_smcfixed_part = this->current(parameters);
}

void LaplaceLikelihoodEstimatorOutput::evaluate_smcadaptive_part_given_smcfixed(const Parameters &parameters)
{
  if (this->estimator->smcfixed_flag)
    this->log_likelihood = this->log_likelihood_smcfixed_part;
  else
    this->log_likelihood = this->current(parameters);
}

void LaplaceLikelihoodEstimatorOutput::subsample_simulate(const Parameters &parameters)
{
  ilike::stop("Subsampling is not available for integrate … with laplace(…).");
}

void LaplaceLikelihoodEstimatorOutput::subsample_evaluate_smcfixed_part(const Parameters &parameters)
{
  ilike::stop("Subsampling is not available for integrate … with laplace(…).");
}

void LaplaceLikelihoodEstimatorOutput::subsample_evaluate_smcadaptive_part_given_smcfixed(const Parameters &parameters)
{
  ilike::stop("Subsampling is not available for integrate … with laplace(…).");
}

LikelihoodEstimator* LaplaceLikelihoodEstimatorOutput::get_likelihood_estimator() const
{
  return this->estimator;
}

arma::mat LaplaceLikelihoodEstimatorOutput::draw(RandomNumberGenerator &rng) const
{
  const std::string who = "integrate " + this->estimator->get_variable() + " with laplace(…)";
  if (this->mode.n_elem == 0)
    ilike::stop(who + ": the Laplace approximation has not been made at the current point.");
  if (this->covariance.n_elem == 0)
  {
    if (this->large == NULL)
      ilike::stop(who + ": no covariance or sparse factor was kept, so the field cannot be drawn.");
    return arma::reshape(this->large->draw(rng), this->mode.n_rows, this->mode.n_cols);
  }
  arma::colvec e(this->mode.n_elem);
  for (arma::uword i = 0; i < e.n_elem; ++i)
    e(i) = rnorm(rng);
  arma::mat L;
  if (!arma::chol(L, this->covariance, "lower"))
  {
    // (C558) conditioned on an exact constraint the covariance is singular:
    // a square root from its eigenvalues (the draw keeps the constraint)
    arma::colvec values;
    arma::mat vectors;
    const arma::mat &S = this->covariance;
    if (!arma::eig_sym(values, vectors, 0.5*(S + S.t())) || (values.min() < -1e-8*std::max(1.0, values.max())))
      ilike::stop(who + ": the Laplace approximation's covariance is not positive semidefinite.");
    values = arma::sqrt(arma::clamp(values, 0.0, arma::datum::inf));
    L = vectors*arma::diagmat(values);
  }
  return arma::reshape(arma::vectorise(this->mode) + L*e, this->mode.n_rows, this->mode.n_cols);
}

// (I4 (b)) the simplified Laplace terms at x, from a fit there (warm-started at
// the last mode); the output's own value and mode are left as they are
arma::mat LaplaceLikelihoodEstimatorOutput::simplified_terms(const Parameters &x, const arma::uvec &elements)
{
  arma::mat start = (this->mode.n_elem > 0) ? this->mode : this->start;
  arma::mat mode, covariance, terms;
  arma::colvec variances;
  this->estimator->log_approximation(x, start, mode, covariance, variances, NULL, NULL, NULL, &elements, &terms);
  return terms;
}

// (I4 (c)) the importance check at x, from a fit there (warm-started at the
// last mode); the output's own value and mode are left as they are
void LaplaceLikelihoodEstimatorOutput::check(const Parameters &x, LaplaceCheck &check)
{
  arma::mat start = (this->mode.n_elem > 0) ? this->mode : this->start;
  arma::mat mode, covariance;
  arma::colvec variances;
  this->estimator->log_approximation(x, start, mode, covariance, variances, NULL, NULL, NULL, NULL, NULL, &check);
}

// (I4) the gradient through the inner mode, from a fit at x (warm-started at
// the last mode); the output's own value and mode are left as they are
arma::mat LaplaceLikelihoodEstimatorOutput::get_gradient_of_log(const std::string &variable, const Parameters &x)
{
  arma::mat start = (this->mode.n_elem > 0) ? this->mode : this->start;
  arma::mat mode, covariance, gradient;
  arma::colvec variances;
  this->estimator->log_approximation(x, start, mode, covariance, variances, &variable, &gradient);
  return gradient;
}

arma::mat LaplaceLikelihoodEstimatorOutput::subsample_get_gradient_of_log(const std::string &variable, const Parameters &x)
{
  return this->get_gradient_of_log(variable, x);
}

void LaplaceLikelihoodEstimatorOutput::forget_you_were_already_written_to_file()
{
}

void LaplaceLikelihoodEstimatorOutput::close_ofstreams()
{
}

void LaplaceLikelihoodEstimatorOutput::write_to_file(const std::string &directory_name, const std::string &index)
{
}

}
