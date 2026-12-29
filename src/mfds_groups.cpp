// MFDS for hierarchical models, in two stages (dev/algorithms/kalman.md MH).
//
// The model: hyperparameters phi, with any prior; parameters theta_k, k = 1,
// ..., K, independent given phi; and data y_k ~ N(G_k(theta_k), R_k), with G
// expensive (one evaluation gives every G_k).
//
// Stage 1. Each theta_k has a wide working prior N(r, S) in place of
// p(theta_k | phi), so that the groups are independent, and one ensemble
// serves them all: each member holds every theta_k, and theta_k is moved by
// MFDS's update (known noise, ensemble adjustment) from y_k alone. Then N
// points for each group are drawn from q_k, a t fitted to its ensemble mixed
// with the working prior, and G is evaluated at them.
//
// Stage 2, with no more evaluations of G. With w_ki = N(y_k; G_k(theta_ki), R_k)
// / q_k(theta_ki),
//   log p(phi) + sum_k log (1/N) sum_i w_ki p(theta_ki | phi)
// is the log target of phi (the average is importance sampling's estimate of
// p(y_k | phi), at fixed points), which the file's moves sample with MCMC();
// theta_k given phi is one of its points, drawn with probability
// proportional to w_ki p(theta_ki | phi).
//
// The noise may depend on phi (an unknown standard deviation): the ensemble
// is then fitted with the noise at a typical phi, q_k mixes that fit with
// itself rescaled to a low and a high noise, and the data's density at the
// points is recomputed from G there at each phi.
//
// The ensemble and the points are on the scale of the model's automatic
// transform (u), on which the working prior is.

#include <map>
#include "hooks.h"
#include <numeric>
#include <set>

#include "recipe_internal.h"
#include "distribution_factor.h"
#include "recipe_from_r.h"
#include "measurement_covariance_estimator.h"
#include "plate_likelihood_estimator.h"
#include "exact_likelihood_estimator.h"

using namespace ilike;

namespace
{

// a term of the prior's log density: a row of a plate's table, or a whole
// built-in prior
struct PriorTerm
{
  size_t source = 0;
  size_t row = 0;
};

struct PriorSource
{
  PlateTermPtr term = NULL;
  PlateRowsGradientsPtr gradients = NULL; // of chosen terms, summed
  arma::mat table;
  std::shared_ptr<DistributionFactor> factor;
  std::vector<std::string> variables; // the factor's
};

struct Group
{
  arma::uvec elements; // of theta, among all the parameters' elements
  arma::uvec data;     // of the stacked data
  std::vector<PriorTerm> terms;
  arma::colvec working_mean, y;
  arma::mat working_covariance, noise;
  // the points: a column each, on the scale u, and their log weights
  arma::mat u;
  arma::colvec log_weights;
  // sum of the terms as a quadratic function of u, when it is one (Gaussian
  // priors, and log-normal ones on the log scale): its values at a few nodes
  // give it at every point
  bool quadratic = false;
  arma::mat nodes;    // columns
  arma::mat to_points; // points by nodes: values at the points from those at the nodes
  std::vector<Parameters> node_parameters;
  arma::colvec shift; // added to the values that the nodes give (the Jacobians)
  arma::mat residuals; // y_k - G_k at the points (columns), when the noise depends on phi
};

struct GroupedFit
{
  Data data;
  std::vector<PriorSource> sources;
  std::vector<PriorTerm> hyper_terms;
  std::vector<std::string> names;       // every parameter variable
  std::vector<arma::uword> offsets;     // its first element
  std::vector<bool> is_theta;           // per variable
  Parameters shapes;                    // a value of each variable, for its shape
  arma::uword size = 0;
  std::unique_ptr<Transform> transform; // NULL: every scale is the model's own
  std::vector<Group> groups;
  std::vector<std::string> phi_names;
  std::vector<arma::uword> phi_offsets; // each variable's first element among phi's
  arma::uword phi_size = 0;
  std::vector<size_t> noise_variables; // those of phi that the noise reads
  bool has_gradient = false;
  std::vector<Parameters> point_parameters; // theta at each point, on the model's scale
  // the noise at given parameters, when it depends on phi (else NULL: the
  // data's density is in the points' weights)
  TransformPtr noise_given = NULL;
  std::vector<std::string> data_variables;
  size_t N = 0;

  double term_value(const PriorTerm &t, const Parameters &parameters) const
  {
    const PriorSource &s = this->sources[t.source];
    return (s.term != NULL) ? s.term(parameters, this->data, s.table, t.row) : s.factor->distribution_evaluate(parameters);
  }

  // all the parameters' elements as one vector, and back
  arma::colvec stack(const Parameters &p) const { return p.get_colvec(this->names); }
  Parameters unstack(const arma::colvec &v) const
  {
    Parameters out;
    for (size_t j = 0; j < this->names.size(); ++j)
    {
      const arma::mat &shape = this->shapes[this->names[j]];
      out[this->names[j]] = arma::reshape(v.subvec(this->offsets[j], this->offsets[j] + shape.n_elem - 1), shape.n_rows, shape.n_cols);
    }
    return out;
  }
  Parameters to_model(const arma::colvec &u) const
  {
    Parameters p = this->unstack(u);
    return (this->transform == NULL) ? p : this->transform->inverse_transform(p);
  }

  // theta's variables only, on the model's scale
  Parameters theta_only(const Parameters &p) const
  {
    Parameters out;
    for (size_t j = 0; j < this->names.size(); ++j)
      if (this->is_theta[j])
        out[this->names[j]] = p[this->names[j]];
    return out;
  }

  static Parameters with_hyperparameters(const Parameters &theta, const Parameters &phi)
  {
    Parameters p = theta;
    p.merge_with_fixed(phi);
    return p;
  }

  // log p(theta_ki | phi) + log w_ki at every point of group k
  // (by_nodes: whether the nodes gave them)
  arma::colvec log_terms(size_t k, const Parameters &phi, const std::vector<Parameters> *joined, bool *by_nodes = NULL) const
  {
    const Group &g = this->groups[k];
    arma::colvec values(this->N);
    if (g.quadratic)
    {
      arma::colvec at_nodes(g.nodes.n_cols);
      for (arma::uword m = 0; m < g.nodes.n_cols; ++m)
      {
        const Parameters p = with_hyperparameters(g.node_parameters[m], phi);
        double value = 0.0;
        for (const PriorTerm &t : g.terms)
          value += this->term_value(t, p);
        at_nodes(m) = value;
      }
      if (at_nodes.is_finite() && (by_nodes != NULL))
        *by_nodes = true;
      if (at_nodes.is_finite())
        return g.to_points*at_nodes + g.shift + g.log_weights;
    }
    for (size_t i = 0; i < this->N; ++i)
    {
      double value = 0.0;
      if (std::isfinite(g.log_weights(i)))
      {
        const Parameters p = (joined != NULL) ? (*joined)[i] : with_hyperparameters(this->point_parameters[i], phi);
        for (const PriorTerm &t : g.terms)
          value += this->term_value(t, p);
      }
      values(i) = std::isnan(value) ? -arma::datum::inf : value;
    }
    return values + g.log_weights;
  }

  // the noise covariance of all the data at phi
  arma::mat noise_at(const Parameters &parameters) const
  {
    const Data noise = this->noise_given(parameters);
    arma::uword size = 0;
    for (const std::string &name : this->data_variables)
      size = size + noise[name].n_rows;
    arma::mat R(size, size, arma::fill::zeros);
    arma::uword offset = 0;
    for (const std::string &name : this->data_variables)
    {
      const arma::mat &block = noise[name];
      R.submat(offset, offset, offset + block.n_rows - 1, offset + block.n_cols - 1) = block;
      offset = offset + block.n_rows;
    }
    return R;
  }

  // The data whose mean reads no group's parameters (a concentration at time
  // 0, say): with an unknown noise they still tell about it.
  arma::uvec other_data;
  arma::colvec other_residuals;

  // their log density given the noise; false if it is not a covariance.
  // derivative: that in each element of R, put in its place (optional)
  bool add_other_data(const arma::mat &R, double &value, arma::mat *derivative = NULL) const
  {
    if (this->other_data.n_elem == 0)
      return true;
    const arma::mat own = arma::symmatu(R.submat(this->other_data, this->other_data));
    arma::mat L;
    if (!own.is_finite() || !arma::chol(L, own, "lower"))
      return false;
    const arma::colvec z = arma::solve(arma::trimatl(L), this->other_residuals);
    value += -0.5*arma::dot(z, z) - arma::accu(arma::log(L.diag())) - 0.5*double(z.n_elem)*std::log(2.0*M_PI);
    if (derivative != NULL)
    {
      const arma::mat inverse = arma::inv_sympd(own);
      const arma::colvec b = inverse*this->other_residuals;
      derivative->submat(this->other_data, this->other_data) = 0.5*(b*b.t() - inverse);
    }
    return true;
  }

  // log N(y_k; G_k, R_k) at the points of group k; false if R_k is not a
  // covariance
  bool add_likelihoods(size_t k, const arma::mat &R, arma::colvec &values) const
  {
    const Group &g = this->groups[k];
    const arma::uword n = g.data.n_elem;
    if (n == 0)
      return true;
    const arma::mat own = R.submat(g.data, g.data);
    const double constant = 0.5*double(n)*std::log(2.0*M_PI);
    if (own.is_diagmat())
    {
      const arma::colvec r = own.diag();
      if (!(r.min() > 0.0) || !r.is_finite())
        return false;
      values += -0.5*(arma::square(g.residuals).t()*(1.0/r)) - 0.5*arma::accu(arma::log(r)) - constant;
      return true;
    }
    arma::mat L;
    if (!own.is_finite() || !arma::chol(L, arma::symmatu(own), "lower"))
      return false;
    const arma::mat whitened = arma::solve(arma::trimatl(L), g.residuals);
    values += -0.5*arma::sum(arma::square(whitened), 0).t() - arma::accu(arma::log(L.diag())) - constant;
    return true;
  }

  // weight times the gradient in phi of the terms' sum, added to g
  void add_gradients(const std::vector<PriorTerm> &terms, const Parameters &p, double weight, arma::colvec &g) const
  {
    for (size_t s = 0; s < this->sources.size(); ++s)
    {
      const PriorSource &source = this->sources[s];
      std::vector<arma::uword> rows;
      for (const PriorTerm &t : terms)
        if (t.source == s)
          rows.push_back(t.row);
      if (rows.empty())
        continue;
      std::vector<arma::mat> gradients(this->phi_names.size());
      if (source.term != NULL)
        source.gradients(this->phi_names, gradients, p, this->data, source.table, arma::uvec(rows));
      else
      {
        const std::vector<std::string> own = source.variables;
        for (size_t j = 0; j < this->phi_names.size(); ++j)
          if (std::find(own.begin(), own.end(), this->phi_names[j]) != own.end())
            gradients[j] = source.factor->distribution_evaluate_gradient(this->phi_names[j], p);
      }
      for (size_t j = 0; j < this->phi_names.size(); ++j)
        for (arma::uword e = 0; e < gradients[j].n_elem; ++e)
          g(this->phi_offsets[j] + e) += weight*gradients[j](e);
    }
  }

  // The gradient of the log target. A group's part, log (1/N) sum_i w_ki
  // p(theta_ki | phi), has the gradient sum_i W_i grad log p(theta_ki | phi),
  // W_i the points' normalised weights at phi. When log p is quadratic in u,
  // so is its gradient in phi, and the points' values are to_points times
  // the nodes', so the sum is over the nodes with weights to_points^T W.
  arma::colvec gradient(const Parameters &input) const
  {
    Parameters phi;
    for (const std::string &name : this->phi_names)
      phi[name] = input[name];
    arma::colvec g(this->phi_size, arma::fill::zeros);
    this->add_gradients(this->hyper_terms, phi, 1.0, g);
    arma::mat R, by_noise; // by_noise: the derivative in each element of R
    if (this->noise_given != NULL)
    {
      R = this->noise_at(with_hyperparameters(this->point_parameters[0], phi));
      by_noise.zeros(R.n_rows, R.n_cols);
      double unused = 0.0;
      if (!this->add_other_data(R, unused, &by_noise))
        return g;
    }
    for (size_t k = 0; k < this->groups.size(); ++k)
    {
      const Group &group = this->groups[k];
      bool by_nodes = false;
      arma::colvec terms = this->log_terms(k, phi, NULL, &by_nodes);
      if ((this->noise_given != NULL) && !this->add_likelihoods(k, R, terms))
        return g;
      const double total = log_sum_exp(terms);
      if (!std::isfinite(total))
        return g;
      const arma::colvec W = arma::exp(terms - total);
      if (by_nodes)
      {
        const arma::colvec at_nodes = group.to_points.t()*W;
        for (arma::uword q = 0; q < group.nodes.n_cols; ++q)
          this->add_gradients(group.terms, with_hyperparameters(group.node_parameters[q], phi), at_nodes(q), g);
      }
      else
        for (size_t i = 0; i < this->N; ++i)
          if (W(i) > 1e-10)
            this->add_gradients(group.terms, with_hyperparameters(this->point_parameters[i], phi), W(i), g);
      if ((this->noise_given != NULL) && (group.data.n_elem > 0))
      {
        // d log N(y_k; G, R_k)/dR_k = (R^-1 e e^T R^-1 - R^-1)/2, averaged
        const arma::mat own = R.submat(group.data, group.data);
        arma::mat part;
        if (own.is_diagmat())
        {
          const arma::colvec r = own.diag();
          part = arma::diagmat(0.5*(arma::square(group.residuals)*W)/arma::square(r) - 0.5/r);
        }
        else
        {
          const arma::mat inverse = arma::inv_sympd(arma::symmatu(own));
          const arma::mat second = (group.residuals.each_row() % W.t())*group.residuals.t();
          part = 0.5*(inverse*second*inverse - inverse);
        }
        by_noise.submat(group.data, group.data) = part;
      }
    }
    // the noise's own derivatives, by central differences of its function
    // (which costs little: the data's mean is not evaluated)
    for (size_t j : this->noise_variables)
      for (arma::uword e = 0; e < this->shapes[this->phi_names[j]].n_elem; ++e)
      {
        const double x = phi[this->phi_names[j]](e), h = 1e-5*((x != 0.0) ? std::fabs(x) : 1.0);
        Parameters up = phi.deep_copy(), down = phi.deep_copy();
        up[this->phi_names[j]](e) = x + h;
        down[this->phi_names[j]](e) = x - h;
        const arma::mat change = this->noise_at(with_hyperparameters(this->point_parameters[0], up)) - this->noise_at(with_hyperparameters(this->point_parameters[0], down));
        g(this->phi_offsets[j] + e) += arma::accu(by_noise % change)/(2.0*h);
      }
    return g;
  }

  double log_target(const Parameters &input) const
  {
    Parameters phi;
    for (size_t j = 0; j < this->names.size(); ++j)
      if (!this->is_theta[j])
        phi[this->names[j]] = input[this->names[j]];
    double value = 0.0;
    for (const PriorTerm &t : this->hyper_terms)
      value += this->term_value(t, phi);
    if (!std::isfinite(value))
      return -arma::datum::inf;
    std::vector<Parameters> joined;
    for (const Group &g : this->groups)
      if (!g.quadratic && joined.empty())
        for (size_t i = 0; i < this->N; ++i)
          joined.push_back(with_hyperparameters(this->point_parameters[i], phi));
    arma::mat R;
    if (this->noise_given != NULL)
      R = this->noise_at(with_hyperparameters(this->point_parameters[0], phi));
    if ((this->noise_given != NULL) && !this->add_other_data(R, value))
      return -arma::datum::inf;
    for (size_t k = 0; k < this->groups.size(); ++k)
    {
      arma::colvec terms = this->log_terms(k, phi, joined.empty() ? NULL : &joined);
      if ((this->noise_given != NULL) && !this->add_likelihoods(k, R, terms))
        return -arma::datum::inf;
      value += log_sum_exp(terms) - std::log(double(this->N));
    }
    return std::isnan(value) ? -arma::datum::inf : value;
  }
};

// The fit that stage 2's density reads: made by do_mfds_groups, and used by
// the MCMC run that MFDS() makes right after it. (Read only during the run,
// so several chains may evaluate it at once.)
std::shared_ptr<const GroupedFit> current_fit;

double grouped_fit_log_target(const Parameters &parameters, const Data &data)
{
  if (current_fit == NULL)
    ilike::stop("MFDS: the stored points of a hierarchical model are not available: run MFDS() again.");
  return current_fit->log_target(parameters);
}

// (a gradient-based move asks for each variable's gradient at the same point,
// so the last point's is kept, in each thread)
arma::mat grouped_fit_gradient(const std::string &variable, const Parameters &parameters, const Data &data)
{
  static thread_local std::shared_ptr<const GroupedFit> last_fit;
  static thread_local arma::colvec last_phi, last_gradient;
  const std::shared_ptr<const GroupedFit> fit = current_fit;
  if (fit == NULL)
    ilike::stop("MFDS: the stored points of a hierarchical model are not available: run MFDS() again.");
  const arma::colvec phi = parameters.get_colvec(fit->phi_names);
  if ((last_fit != fit) || (last_phi.n_elem != phi.n_elem) || !arma::approx_equal(last_phi, phi, "absdiff", 0.0))
  {
    last_gradient = fit->gradient(parameters);
    last_phi = phi;
    last_fit = fit;
  }
  for (size_t j = 0; j < fit->phi_names.size(); ++j)
    if (fit->phi_names[j] == variable)
    {
      const arma::mat &shape = fit->shapes[variable];
      return arma::reshape(last_gradient.subvec(fit->phi_offsets[j], fit->phi_offsets[j] + shape.n_elem - 1), shape.n_rows, shape.n_cols);
    }
  ilike::stop("MFDS: " + variable + " is not a hyperparameter.");
}

// sets of elements joined together
struct Partition
{
  std::vector<size_t> parent;
  explicit Partition(size_t n) : parent(n) { std::iota(this->parent.begin(), this->parent.end(), size_t(0)); }
  size_t find(size_t i) { while (this->parent[i] != i) { this->parent[i] = this->parent[this->parent[i]]; i = this->parent[i]; } return i; }
  void join(size_t i, size_t j) { this->parent[this->find(i)] = this->find(j); }
};

double log_gaussian(const arma::colvec &x, const arma::colvec &mean, const arma::mat &lower)
{
  const arma::colvec z = arma::solve(arma::trimatl(lower), x - mean);
  return -0.5*arma::dot(z, z) - arma::accu(arma::log(lower.diag())) - 0.5*double(x.n_elem)*std::log(2.0*M_PI);
}

double log_t(const arma::colvec &x, const arma::colvec &mean, const arma::mat &lower, double df)
{
  if (!std::isfinite(df))
    return log_gaussian(x, mean, lower);
  const double d = double(x.n_elem);
  const arma::colvec z = arma::solve(arma::trimatl(lower), x - mean);
  return std::lgamma(0.5*(df + d)) - std::lgamma(0.5*df) - 0.5*d*std::log(df*M_PI) - arma::accu(arma::log(lower.diag()))
    - 0.5*(df + d)*std::log1p(arma::dot(z, z)/df);
}

// the monomials of degree at most two in x
arma::rowvec quadratic_terms(const arma::colvec &x)
{
  std::vector<double> v(1, 1.0);
  for (arma::uword i = 0; i < x.n_elem; ++i)
  {
    v.push_back(x(i));
    for (arma::uword j = 0; j <= i; ++j)
      v.push_back(x(i)*x(j));
  }
  return arma::rowvec(v);
}

std::string count(size_t n, const std::string &what)
{
  return std::to_string(n) + " " + what + (n == 1 ? "" : "s");
}

} // namespace

// (MH) stage 1, and what stage 2 needs. working: a named list, each
// variable's mean and sd on its unbounded scale (empty: from draws of the
// file's prior).
// [[Rcpp::export]]
Rcpp::List do_mfds_groups(const Rcpp::List &model_R, const Rcpp::List &parameters_R, size_t number_of_ensemble_members,
                          size_t number_of_iterations, double delta_t, double tolerance, size_t points, double df,
                          double prior_weight, const Rcpp::List &working, const Rcpp::List &start, size_t seed)
{
  current_fit.reset();
  const RecipeValue model = recipe_from_R(model_R), constants = recipe_from_R(parameters_R);
  std::shared_ptr<GroupedFit> fit = std::make_shared<GroupedFit>();
  fit->data = get_data(model);
  const RecipeValue mfds = model["mfds"];
  TransformPtr mean_function = mfds["mean"].function_pointer<TransformPtr>();
  const std::vector<std::string> data_variables = split(mfds["data_variable"].function_pointer<StringPtr>()(), ';');
  fit->data_variables = data_variables;
  const bool unknown_noise = !mfds.contains("noise");
  if (unknown_noise)
    fit->noise_given = mfds["noise_given"].function_pointer<TransformPtr>();
  RandomNumberGenerator rng;
  rng.seed(seed);

  // the parameters: their names and shapes from draws of the prior
  std::unique_ptr<IndependentProposalKernel> prior(get_prior_as_simulate_only_proposal(model, constants));
  if (model.contains("laplace") && model["laplace"].contains("transform"))
    fit->transform.reset(transform_from_recipe(model["laplace"]["transform"]));
  Parameters first, second;
  std::set<std::string> improper;
  // another point near one, on the unbounded scale
  auto moved_from = [&](const Parameters &p, const std::function<double()> &by) {
    Parameters z = ((fit->transform == NULL) ? p : fit->transform->transform(p)).deep_copy();
    for (const std::string &name : z.get_vector_variables())
      for (double &value : z[name])
        value = value + by();
    return (fit->transform == NULL) ? z : fit->transform->inverse_transform(z).deep_copy();
  };
  try
  {
    first = prior->independent_simulate(rng).deep_copy();
    second = prior->independent_simulate(rng).deep_copy();
  }
  catch (std::exception &)
  {
    // (an improper prior: the starting values give the parameters' sizes)
    const Parameters given_values = list_to_parameters(start);
    const std::vector<std::string> given_names = given_values.get_vector_variables();
    for (const std::string &name : model["laplace"]["variables"].as_strings())
    {
      if (std::find(given_names.begin(), given_names.end(), name) == given_names.end())
        ilike::stop("MFDS: the prior cannot be simulated (it is improper), so initial_values has to give a value of every parameter, and has none for " + name +
             " (the values of the groups' parameters only give their sizes).");
      first[name] = given_values[name];
    }
    first = first.deep_copy();
    second = moved_from(first, []() { return 0.1; });
    improper.insert("the hyperparameters");
  }
  fit->names = first.get_vector_variables();
  fit->shapes = first;
  std::map<std::string, size_t> variable_of;
  for (size_t j = 0; j < fit->names.size(); ++j)
  {
    fit->offsets.push_back(fit->size);
    fit->size = fit->size + first[fit->names[j]].n_elem;
    variable_of[fit->names[j]] = j;
    if (arma::approx_equal(first[fit->names[j]], second[fit->names[j]], "absdiff", 0.0))
      improper.insert(fit->names[j]);
  }
  fit->is_theta.assign(fit->names.size(), false);
  if ((fit->transform != NULL) && (fit->stack(fit->transform->transform(first)).n_elem != fit->size))
    ilike::stop("MFDS: a parameter whose unbounded scale has fewer values than the parameter (a simplex or a correlation matrix) is not "
         "available in a hierarchical model.");

  // the prior's terms with what each reads, and what the likelihood reads
  std::vector<std::vector<size_t>> term_reads; // per prior term
  std::vector<PriorTerm> terms;
  std::vector<std::vector<size_t>> likelihood_reads;
  bool likelihood_known = !unknown_noise; // (the statements' reads do not tell the mean's from the noise's)
  const RecipeValue factors = model["factor"];
  auto read_plate = [&](const RecipeValue &plate, arma::mat &table) {
    std::vector<std::string> variables;
    for (size_t k = 0; k < plate["variables"].size(); ++k)
      variables.push_back(plate["variables"][k].as_string());
    const Data structure = plate["structure"].function_pointer<PlateStructurePtr>()(fit->data);
    table = structure["terms"];
    const arma::mat &reads = structure["reads"];
    std::vector<std::vector<size_t>> out(table.n_rows);
    for (arma::uword r = 0; r < reads.n_rows; ++r)
    {
      auto found = variable_of.find(variables[size_t(reads(r, 1))]);
      if (found == variable_of.end())
        continue;
      const size_t j = found->second;
      const arma::mat &shape = first[fit->names[j]];
      if (reads(r, 2) < 0.0)
        for (size_t e = 0; e < shape.n_elem; ++e)
          out[size_t(reads(r, 0))].push_back(fit->offsets[j] + e);
      else
        out[size_t(reads(r, 0))].push_back(fit->offsets[j] + size_t(reads(r, 2)) + size_t(std::max(reads(r, 3), 0.0))*shape.n_rows);
    }
    return out;
  };
  for (size_t i = 0; i < factors.size(); ++i)
  {
    const RecipeValue &factor = factors[i];
    if (factor.contains("prior"))
    {
      PriorSource source;
      source.factor.reset(make_builtin_prior(factor["prior"], constants));
      std::vector<size_t> reads;
      source.variables = split(factor["prior"]["variables"].as_string(), ';');
      for (const std::string &name : source.variables)
        for (size_t e = 0; e < first[name].n_elem; ++e)
          reads.push_back(fit->offsets[variable_of[name]] + e);
      PriorTerm t;
      t.source = fit->sources.size();
      terms.push_back(t);
      term_reads.push_back(reads);
      fit->sources.push_back(source);
    }
    else if (factor.contains("evaluate_log_prior"))
    {
      if (!factor.contains("plate"))
        ilike::stop("MFDS: a hierarchical model needs its prior written as model statements (theta[k] ~ norm(mu, tau)), not as a function.");
      PriorSource source;
      source.term = factor["plate"]["term"].function_pointer<PlateTermPtr>();
      if (factor["plate"].contains("term_gradients"))
        source.gradients = factor["plate"]["term_gradients"].function_pointer<PlateRowsGradientsPtr>();
      const std::vector<std::vector<size_t>> reads = read_plate(factor["plate"], source.table);
      for (size_t r = 0; r < reads.size(); ++r)
      {
        PriorTerm t;
        t.source = fit->sources.size();
        t.row = r;
        terms.push_back(t);
        term_reads.push_back(reads[r]);
      }
      fit->sources.push_back(source);
    }
    else if (factor.contains("plate"))
    {
      arma::mat table;
      for (const std::vector<size_t> &reads : read_plate(factor["plate"], table))
        likelihood_reads.push_back(reads);
    }
    else
      likelihood_known = false;
  }

  // the data, their noise, and the mean at a point
  arma::colvec y;
  std::vector<arma::mat> blocks;
  // (an unknown noise: at the draw of phi whose noise is the median one of
  // 401, or at the starting values given)
  Parameters typical = first;
  if (unknown_noise)
  {
    if (start.size() > 0)
    {
      const Parameters values = list_to_parameters(start);
      typical = first.deep_copy();
      for (const std::string &name : values.get_vector_variables())
        if (variable_of.count(name))
          typical[name] = values[name];
    }
    else if (!improper.empty())
      ilike::stop("MFDS: the prior of " + *improper.begin() + " cannot be simulated (it is improper), so starting values of the hyperparameters are needed: "
           "give initial_values.");
    else
    {
      std::vector<Parameters> candidates;
      std::vector<double> sizes;
      for (size_t m = 0; m < 401; ++m)
      {
        const Parameters p = prior->independent_simulate(rng).deep_copy();
        double value = 0.0, sign;
        if (!arma::log_det(value, sign, fit->noise_at(p)) || !std::isfinite(value) || (sign <= 0.0))
          continue;
        candidates.push_back(p);
        sizes.push_back(value);
      }
      if (candidates.empty())
        ilike::stop("MFDS: no draw of the prior gives a noise covariance that is positive definite.");
      const arma::uvec order = arma::sort_index(arma::colvec(sizes));
      typical = candidates[order(order.n_elem/2)];
    }
  }
  const Data noise = unknown_noise ? fit->noise_given(typical) : mfds["noise"].function_pointer<TransformPtr>()(first);
  for (const std::string &name : data_variables)
  {
    y = arma::join_cols(y, arma::vectorise(fit->data[name]));
    blocks.push_back(noise[name]);
    if ((noise[name].n_rows != fit->data[name].n_elem) || (noise[name].n_cols != fit->data[name].n_elem))
      ilike::stop("MFDS: the noise covariance of " + name + " does not have the size of the data.");
  }
  arma::mat R(y.n_elem, y.n_elem, arma::fill::zeros);
  arma::uword offset = 0;
  for (const arma::mat &block : blocks)
  {
    R.submat(offset, offset, offset + block.n_rows - 1, offset + block.n_cols - 1) = block;
    offset = offset + block.n_rows;
  }
  size_t evaluations = 0;
  auto mean_at = [&](const Parameters &p) {
    ++evaluations;
    const arma::colvec mean = mean_function(p).get_colvec(data_variables);
    if (mean.n_elem != y.n_elem)
      ilike::stop("MFDS: the data's mean has " + std::to_string(mean.n_elem) + " values, and the data " + std::to_string(y.n_elem) + ".");
    return mean;
  };

  // theta: the variables the data's mean reads; the others are phi
  const arma::colvec x1 = fit->stack(first), x2 = fit->stack(second);
  arma::colvec base;
  if (likelihood_known)
  {
    for (const std::vector<size_t> &reads : likelihood_reads)
      for (size_t e : reads)
        for (size_t j = 0; j < fit->names.size(); ++j)
          if ((e >= fit->offsets[j]) && (e < fit->offsets[j] + first[fit->names[j]].n_elem))
            fit->is_theta[j] = true;
  }
  else
  {
    base = mean_at(first);
    for (size_t j = 0; j < fit->names.size(); ++j)
    {
      arma::colvec x = x1;
      const arma::uword n = first[fit->names[j]].n_elem;
      x.subvec(fit->offsets[j], fit->offsets[j] + n - 1) = x2.subvec(fit->offsets[j], fit->offsets[j] + n - 1);
      fit->is_theta[j] = !arma::approx_equal(mean_at(fit->unstack(x)), base, "absdiff", 0.0);
    }
  }
  if (unknown_noise)
    for (size_t j = 0; j < fit->names.size(); ++j)
      if (fit->is_theta[j])
      {
        Parameters moved = first.deep_copy();
        moved[fit->names[j]] = second[fit->names[j]];
        if (!arma::approx_equal(fit->noise_at(moved), fit->noise_at(first), "absdiff", 0.0))
          ilike::stop("MFDS: the noise of the data depends on " + fit->names[j] + ", which the data's mean reads too. In a hierarchical model the noise may depend "
               "on hyperparameters only.");
      }
  std::vector<bool> theta_element(fit->size, false);
  std::vector<std::string> phi_names;
  for (size_t j = 0; j < fit->names.size(); ++j)
  {
    if (!fit->is_theta[j])
      phi_names.push_back(fit->names[j]);
    for (size_t e = 0; e < first[fit->names[j]].n_elem; ++e)
      theta_element[fit->offsets[j] + e] = fit->is_theta[j];
  }
  if (phi_names.empty())
    ilike::stop("MFDS: every parameter is read by the data's mean, so none is left as a hyperparameter. Write the model centred: "
         "theta[k] ~ norm(mu, tau) and a mean that reads theta only, not mu + tau * z[k].");

  // the groups: elements of theta that a term of the prior or of the
  // likelihood reads together
  Partition partition(fit->size);
  auto join_theta = [&](const std::vector<size_t> &reads) {
    bool any = false;
    size_t last = 0;
    for (size_t e : reads)
      if (theta_element[e])
      {
        if (any)
          partition.join(e, last);
        last = e;
        any = true;
      }
    return any;
  };
  for (const std::vector<size_t> &reads : term_reads)
    join_theta(reads);
  for (const std::vector<size_t> &reads : likelihood_reads)
    join_theta(reads);
  std::vector<size_t> group_of(fit->size, 0);
  size_t K = 0;
  auto make_groups = [&]() {
    std::map<size_t, size_t> group_of_root;
    std::vector<std::vector<arma::uword>> elements;
    for (size_t e = 0; e < fit->size; ++e)
      if (theta_element[e])
      {
        const size_t root = partition.find(e);
        if (!group_of_root.count(root))
        {
          group_of_root[root] = elements.size();
          elements.push_back(std::vector<arma::uword>());
        }
        group_of[e] = group_of_root[root];
        elements[group_of[e]].push_back(e);
      }
    K = elements.size();
    fit->groups.assign(K, Group());
    for (size_t k = 0; k < K; ++k)
      fit->groups[k].elements = arma::uvec(elements[k]);
  };
  make_groups();

  // which group each value of the data reads: for each binary digit of the
  // groups' numbers, the groups with that digit moved together, and then the
  // others. A value that reads one group changes in exactly one of the two.
  // If some value reads several groups (parameters that only the data's mean
  // ties together), each group is moved alone, and those read together are
  // joined.
  if (base.n_elem == 0)
    base = mean_at(first);
  auto changed = [&](const std::function<bool(size_t)> &moved) {
    arma::colvec x = x1;
    for (size_t e = 0; e < fit->size; ++e)
      if (theta_element[e] && moved(group_of[e]))
        x(e) = x2(e);
    const arma::colvec value = mean_at(fit->unstack(x));
    std::vector<bool> out(y.n_elem);
    for (arma::uword n = 0; n < y.n_elem; ++n)
      out[n] = value(n) != base(n);
    return out;
  };
  std::vector<size_t> owner(y.n_elem, arma::uword(-1));
  bool several = false;
  {
    std::vector<size_t> code(y.n_elem, 0);
    std::vector<bool> reads(y.n_elem, false);
    if (K == 1)
      reads = changed([](size_t) { return true; });
    for (size_t digit = 0; ((size_t(1) << digit) < K) && !several; ++digit)
    {
      const std::vector<bool> with = changed([digit](size_t k) { return ((k >> digit) & 1) == 1; });
      const std::vector<bool> without = changed([digit](size_t k) { return ((k >> digit) & 1) == 0; });
      for (arma::uword n = 0; n < y.n_elem; ++n)
      {
        several = several || (with[n] && without[n]);
        if (with[n])
          code[n] = code[n] | (size_t(1) << digit);
        reads[n] = reads[n] || with[n] || without[n];
      }
    }
    for (arma::uword n = 0; (n < y.n_elem) && !several; ++n)
      if (reads[n])
      {
        if (code[n] >= K)
          ilike::stop("MFDS: internal: the groups of the data could not be told apart.");
        owner[n] = code[n];
      }
  }
  if (several)
  {
    std::vector<size_t> reader(y.n_elem, arma::uword(-1)); // an element of theta that each value reads
    const size_t before = K;
    for (size_t k = 0; k < before; ++k)
    {
      const std::vector<bool> alone = changed([k](size_t other) { return other == k; });
      const size_t element = fit->groups[k].elements(0);
      for (arma::uword n = 0; n < y.n_elem; ++n)
        if (alone[n])
        {
          if (reader[n] != size_t(arma::uword(-1)))
            partition.join(element, reader[n]);
          reader[n] = element;
        }
    }
    make_groups();
    for (arma::uword n = 0; n < y.n_elem; ++n)
      if (reader[n] != size_t(arma::uword(-1)))
        owner[n] = group_of[reader[n]];
  }
  std::vector<std::vector<arma::uword>> data_of(K);
  for (arma::uword n = 0; n < y.n_elem; ++n)
    if (owner[n] < K)
      data_of[owner[n]].push_back(n);
  if (unknown_noise)
  {
    std::vector<arma::uword> others;
    for (arma::uword n = 0; n < y.n_elem; ++n)
      if (owner[n] >= K)
        others.push_back(n);
    fit->other_data = arma::uvec(others);
    fit->other_residuals = y.elem(fit->other_data) - base.elem(fit->other_data);
  }
  for (arma::uword a = 0; a < y.n_elem; ++a)
    for (arma::uword b = 0; b < a; ++b)
      if ((R(a, b) != 0.0) && (owner[a] != owner[b]))
        ilike::stop("MFDS: the noise of values " + std::to_string(b + 1) + " and " + std::to_string(a + 1) + " of the data is correlated, but they belong to "
             "different groups of parameters, which must be independent given the hyperparameters.");

  // the prior's terms of each group, and those of phi
  for (size_t t = 0; t < terms.size(); ++t)
  {
    bool theta = false;
    for (size_t e : term_reads[t])
      if (theta_element[e] && !theta)
      {
        fit->groups[group_of[e]].terms.push_back(terms[t]);
        theta = true;
      }
    if (!theta)
      fit->hyper_terms.push_back(terms[t]);
  }

  // the working priors, on the unbounded scale
  arma::colvec working_mean(fit->size, arma::fill::zeros);
  arma::mat draws;
  const size_t M = 4000;
  std::vector<bool> given(fit->names.size(), false);
  arma::colvec given_sd(fit->size, arma::fill::zeros);
  const std::vector<std::string> working_names = working.size() ? Rcpp::as<std::vector<std::string>>(working.names()) : std::vector<std::string>();
  for (size_t w = 0; w < working_names.size(); ++w)
  {
    auto found = variable_of.find(working_names[w]);
    if ((found == variable_of.end()) || !fit->is_theta[found->second])
      ilike::stop("MFDS: working_prior has " + working_names[w] + ", which is not a parameter that the data's mean reads.");
    const size_t j = found->second;
    const std::vector<double> values = Rcpp::as<std::vector<double>>(working[w]);
    if ((values.size() != 2) || !(values[1] > 0.0) || !std::isfinite(values[0]) || !std::isfinite(values[1]))
      ilike::stop("MFDS: working_prior gives each parameter c(mean, sd), with sd above 0.");
    given[j] = true;
    for (size_t e = 0; e < first[fit->names[j]].n_elem; ++e)
    {
      working_mean(fit->offsets[j] + e) = values[0];
      given_sd(fit->offsets[j] + e) = values[1];
    }
  }
  bool need_draws = false;
  for (size_t j = 0; j < fit->names.size(); ++j)
    if (fit->is_theta[j] && !given[j])
    {
      need_draws = true;
      if (!improper.empty())
        ilike::stop("MFDS: the prior of " + *improper.begin() + " cannot be simulated (it is improper), so the working prior of " + fit->names[j] +
             " has to be given: working_prior = list(" + fit->names[j] + " = c(mean, sd)), wide enough to cover its posterior (on the log scale for "
             "a positive parameter).");
    }
  if (need_draws)
  {
    draws.set_size(fit->size, M);
    for (size_t m = 0; m < M; ++m)
    {
      const Parameters p = prior->independent_simulate(rng);
      draws.col(m) = fit->stack((fit->transform == NULL) ? p : fit->transform->transform(p));
    }
    // (heavy-tailed hyperpriors: each element held to its central 99%, so
    // that a few draws do not set the scale)
    for (arma::uword e = 0; e < fit->size; ++e)
      if (theta_element[e])
      {
        arma::rowvec row = draws.row(e);
        const arma::rowvec sorted = arma::sort(row);
        draws.row(e) = arma::clamp(row, sorted(M/200), sorted(M - 1 - M/200));
      }
  }
  for (size_t k = 0; k < K; ++k)
  {
    Group &g = fit->groups[k];
    const arma::uword d = g.elements.n_elem;
    g.data = arma::uvec(data_of[k]);
    g.y = y.elem(g.data);
    g.noise = R.submat(g.data, g.data);
    arma::mat factor;
    if ((g.data.n_elem > 0) && !arma::chol(factor, arma::symmatu(g.noise)))
      ilike::stop("MFDS: the noise covariance of a group's data is not positive definite.");
    if (need_draws)
    {
      const arma::mat own = draws.rows(g.elements);
      g.working_covariance = arma::cov(own.t());
      working_mean.elem(g.elements) = arma::mean(own, 1) % arma::conv_to<arma::colvec>::from(given_sd.elem(g.elements) == 0.0) +
        working_mean.elem(g.elements) % arma::conv_to<arma::colvec>::from(given_sd.elem(g.elements) > 0.0);
    }
    else
      g.working_covariance.zeros(d, d);
    for (arma::uword a = 0; a < d; ++a)
      if (given_sd(g.elements(a)) > 0.0)
      {
        g.working_covariance.row(a).zeros();
        g.working_covariance.col(a).zeros();
        g.working_covariance(a, a) = std::pow(given_sd(g.elements(a)), 2);
      }
    g.working_mean = working_mean.elem(g.elements);
    if (!g.working_covariance.is_finite() || !arma::chol(factor, arma::symmatu(g.working_covariance)))
      ilike::stop("MFDS: the working prior of a group of parameters has a singular covariance: give it with working_prior.");
    if (number_of_ensemble_members <= d)
      ilike::stop("MFDS: " + std::to_string(number_of_ensemble_members) + " ensemble members are too few: more than " + std::to_string(d) +
           " are needed, the number of parameter values in a group.");
  }

  // an unknown noise's levels under the prior (its 10% and 90% points), as
  // multiples of the noise of the fit, for each group
  std::vector<std::vector<double>> noise_levels(K);
  if (unknown_noise && improper.empty())
  {
    std::vector<std::vector<double>> sizes(K);
    for (size_t m = 0; m < 400; ++m)
    {
      const arma::mat at = fit->noise_at(prior->independent_simulate(rng));
      for (size_t k = 0; k < K; ++k)
      {
        const Group &g = fit->groups[k];
        double value = 0.0, sign, own = 0.0, own_sign;
        if ((g.data.n_elem > 0) && arma::log_det(value, sign, at.submat(g.data, g.data)) && arma::log_det(own, own_sign, g.noise) && std::isfinite(value) && (sign > 0.0))
          sizes[k].push_back(std::exp((value - own)/double(g.data.n_elem)));
      }
    }
    for (size_t k = 0; k < K; ++k)
      if (sizes[k].size() >= 10)
      {
        std::sort(sizes[k].begin(), sizes[k].end());
        noise_levels[k] = {sizes[k][sizes[k].size()/10], sizes[k][sizes[k].size() - 1 - sizes[k].size()/10]};
      }
  }
  else if (unknown_noise)
    noise_levels.assign(K, std::vector<double>{0.1, 10.0});

  // stage 1: the ensemble (a column for each member; phi is not used, and
  // keeps the first draw's values)
  const size_t J = number_of_ensemble_members;
  const double alpha = 1.0/delta_t;
  const arma::colvec u_first = fit->stack((fit->transform == NULL) ? first : fit->transform->transform(first));
  arma::mat U(fit->size, J);
  auto normals = [&](arma::uword n) { arma::colvec z(n); for (double &v : z) v = rnorm(rng); return z; };
  for (size_t j = 0; j < J; ++j)
  {
    arma::colvec u = u_first;
    for (const Group &g : fit->groups)
      u.elem(g.elements) = g.working_mean + arma::chol(arma::symmatu(g.working_covariance), "lower")*normals(g.elements.n_elem);
    U.col(j) = u;
  }
  std::vector<arma::colvec> means(K);
  std::vector<arma::mat> covariances(K);
  size_t below = 0, iterations = 0;
  double distance = arma::datum::inf;
  for (size_t iteration = 0; iteration < number_of_iterations; ++iteration)
  {
    if (iteration > 0) // the prediction: inflation about each group's mean
      for (size_t k = 0; k < K; ++k)
        for (size_t j = 0; j < J; ++j)
        {
          arma::colvec u = U.col(j);
          u.elem(fit->groups[k].elements) = means[k] + (u.elem(fit->groups[k].elements) - means[k])/std::sqrt(1.0 - delta_t);
          U.col(j) = u;
        }
    arma::mat G(y.n_elem, J);
    for (size_t j = 0; j < J; ++j)
      G.col(j) = mean_at(fit->to_model(U.col(j)));
    if (!G.is_finite())
      ilike::stop("MFDS: the data's mean is NaN or infinite at a member of the ensemble. It should be defined wherever the working prior puts mass "
           "(working_prior sets it).");
    double change = 0.0;
    for (size_t k = 0; k < K; ++k)
    {
      const Group &g = fit->groups[k];
      const arma::uword d = g.elements.n_elem, n = g.data.n_elem;
      const arma::mat Z = U.rows(g.elements);
      const arma::colvec mean = arma::mean(Z, 1);
      const arma::mat deviations = (Z.each_col() - mean)/std::sqrt(double(J) - 1.0);
      // the augmented observation [y_k; working mean] of [G_k; theta_k]
      arma::mat states = arma::join_cols(G.rows(g.data), Z);
      const arma::colvec predicted = arma::mean(states, 1);
      states.each_col() -= predicted;
      states = states/std::sqrt(double(J) - 1.0);
      arma::mat noise_scaled(n + d, n + d, arma::fill::zeros);
      if (n > 0)
        noise_scaled.submat(0, 0, n - 1, n - 1) = alpha*g.noise;
      noise_scaled.submat(n, n, n + d - 1, n + d - 1) = alpha*g.working_covariance;
      const arma::mat S = arma::symmatu(states*states.t() + noise_scaled);
      const arma::mat gain = arma::solve(S, states*deviations.t()).t();
      arma::mat P, V, W;
      arma::vec D;
      arma::svd_econ(P, D, V, deviations);
      const arma::uvec used = arma::find(D > D.max()*double(std::max(J, size_t(d)))*arma::datum::eps);
      P = P.cols(used);
      V = V.cols(used);
      const arma::mat D_matrix = arma::diagmat(D.elem(used));
      const arma::mat A = adjustment_matrix(P, D_matrix, adjustment_inner_matrix(V.t(), states.t(), noise_scaled));
      const arma::colvec new_mean = mean + gain*(arma::join_cols(g.y, g.working_mean) - predicted);
      const arma::mat moved = A*(Z.each_col() - mean);
      const arma::mat covariance = moved*moved.t()/(double(J) - 1.0);
      if (iteration > 0)
      {
        arma::mat L;
        double own = arma::datum::inf;
        if (arma::chol(L, arma::symmatu(covariances[k]), "lower"))
        {
          const arma::colvec z = arma::solve(arma::trimatl(L), new_mean - means[k]);
          const arma::mat half = arma::solve(arma::trimatl(L), covariance);
          const arma::mat relative = arma::solve(arma::trimatl(L), half.t()) - arma::eye(d, d);
          own = std::max(arma::norm(z), 0.5*arma::norm(relative, "fro"))/std::sqrt(double(d));
        }
        change = std::isnan(own) ? arma::datum::inf : std::max(change, own);
      }
      means[k] = new_mean;
      covariances[k] = covariance;
      U.rows(g.elements) = moved.each_col() + new_mean;
    }
    iterations = iteration + 1;
    distance = (iteration > 0) ? change/delta_t : arma::datum::inf;
    below = (distance < tolerance) ? below + 1 : 0;
    if ((tolerance > 0.0) && (below >= 2))
      break;
    if ((iteration % 10) == 0)
      ilike::check_user_interrupt();
  }

  // the points, their densities q_k and the data's mean at them
  fit->N = points;
  const size_t N = points;
  arma::mat all(fit->size, N);
  all.each_col() = u_first;
  for (size_t k = 0; k < K; ++k)
  {
    Group &g = fit->groups[k];
    const arma::uword d = g.elements.n_elem;
    const arma::mat W = arma::chol(arma::symmatu(g.working_covariance), "lower");
    // the parts of q_k: the fit; for an unknown noise, with it rescaled to
    // each of the noises' levels c: the linear model behind the fit has
    // C^-1 = S^-1 + I and C^-1 m = S^-1 r + b (S, r the working prior's), and
    // c times the noise gives S^-1 + I/c and S^-1 r + b/c
    std::vector<arma::colvec> centres(1, means[k]);
    std::vector<arma::mat> factors_of(1);
    if (!arma::chol(factors_of[0], arma::symmatu(covariances[k]), "lower"))
      ilike::stop("MFDS: the ensemble of a group of parameters has collapsed: use more members.");
    if (unknown_noise && (g.data.n_elem > 0))
    {
      const arma::mat precision = arma::inv_sympd(arma::symmatu(covariances[k])), prior_precision = arma::inv_sympd(arma::symmatu(g.working_covariance));
      const arma::mat information = precision - prior_precision;
      const arma::colvec from_prior = prior_precision*g.working_mean, from_data = precision*means[k] - from_prior;
      for (double c : noise_levels[k])
      {
        arma::mat covariance, factor;
        if (arma::inv_sympd(covariance, arma::symmatu(prior_precision + information/c)) && arma::chol(factor, arma::symmatu(covariance), "lower"))
        {
          centres.push_back(covariance*(from_prior + from_data/c));
          factors_of.push_back(factor);
        }
      }
    }
    const size_t parts = centres.size();
    g.u.set_size(d, N);
    g.log_weights.set_size(N);
    for (size_t i = 0; i < N; ++i)
    {
      const bool from_working = runif(rng) < prior_weight;
      const size_t part = (parts == 1) ? 0 : std::min(parts - 1, size_t(runif(rng)*double(parts)));
      arma::colvec z = normals(d);
      if (!from_working && std::isfinite(df))
        z = z/std::sqrt(rgamma(rng, 0.5*df, 0.5*df));
      const arma::colvec u = from_working ? arma::colvec(g.working_mean + W*z) : arma::colvec(centres[part] + factors_of[part]*z);
      arma::colvec logs(parts + 1);
      for (size_t c = 0; c < parts; ++c)
        logs(c) = std::log1p(-prior_weight) - std::log(double(parts)) + log_t(u, centres[c], factors_of[c], df);
      logs(parts) = (prior_weight > 0.0) ? std::log(prior_weight) + log_gaussian(u, g.working_mean, W) : -arma::datum::inf;
      g.log_weights(i) = -log_sum_exp(logs);
      g.u.col(i) = u;
      arma::colvec column = all.col(i);
      column.elem(g.elements) = u;
      all.col(i) = column;
    }
  }
  for (size_t i = 0; i < N; ++i)
  {
    const Parameters p = fit->to_model(all.col(i));
    const arma::colvec mean = mean_at(p);
    fit->point_parameters.push_back(fit->theta_only(p));
    for (Group &g : fit->groups)
    {
      double value = 0.0;
      if ((g.data.n_elem > 0) && unknown_noise)
      {
        if (i == 0)
          g.residuals.set_size(g.data.n_elem, N);
        g.residuals.col(i) = g.y - mean.elem(g.data);
        if (!g.residuals.col(i).is_finite())
        {
          g.residuals.col(i).zeros();
          value = -arma::datum::inf;
        }
      }
      else if (g.data.n_elem > 0)
        value = log_gaussian(g.y, mean.elem(g.data), arma::chol(arma::symmatu(g.noise), "lower"));
      if (fit->transform != NULL)
      {
        // log |dtheta/du| of this group: the others at the first draw's values
        // (which adds a constant)
        arma::colvec u = u_first;
        u.elem(g.elements) = g.u.col(i);
        value += fit->transform->log_abs_inverse_jacobian_determinant(fit->unstack(u));
      }
      g.log_weights(i) = std::isfinite(value) ? g.log_weights(i) + value : -arma::datum::inf;
    }
    if ((i % 100) == 0)
      ilike::check_user_interrupt();
  }

  // the prior's terms as a quadratic function of u, checked at several values
  // of phi and u
  for (size_t k = 0; k < K; ++k)
  {
    Group &g = fit->groups[k];
    const arma::uword d = g.elements.n_elem;
    if (d > 8)
      continue;
    const arma::mat W = arma::chol(arma::symmatu(g.working_covariance), "lower");
    const arma::uword Q = (d + 1)*(d + 2)/2;
    std::vector<arma::colvec> scaled(1, arma::colvec(d, arma::fill::zeros));
    for (arma::uword a = 0; a < d; ++a)
    {
      arma::colvec e(d, arma::fill::zeros);
      e(a) = 1.0;
      scaled.push_back(e);
      scaled.push_back(-e);
      for (arma::uword b = 0; b < a; ++b)
      {
        arma::colvec both = e;
        both(b) = 1.0;
        scaled.push_back(both);
      }
    }
    arma::mat design(Q, Q), features(N, Q);
    g.nodes.set_size(d, Q);
    for (arma::uword q = 0; q < Q; ++q)
    {
      design.row(q) = quadratic_terms(scaled[q]);
      g.nodes.col(q) = g.working_mean + W*scaled[q];
    }
    const arma::mat S = arma::solve(arma::trimatl(W), g.u.each_col() - g.working_mean);
    for (size_t i = 0; i < N; ++i)
      features.row(i) = quadratic_terms(S.col(i));
    g.to_points = features*arma::inv(design);
    for (arma::uword q = 0; q < Q; ++q)
    {
      arma::colvec u = u_first;
      u.elem(g.elements) = g.nodes.col(q);
      g.node_parameters.push_back(fit->theta_only(fit->to_model(u)));
    }
    // (the points' Jacobian is in their weights; the nodes' is added so that
    // a log-normal prior is quadratic, and taken from the points again)
    auto jacobian = [&](const arma::colvec &own) {
      if (fit->transform == NULL)
        return 0.0;
      arma::colvec u = u_first;
      u.elem(g.elements) = own;
      return fit->transform->log_abs_inverse_jacobian_determinant(fit->unstack(u));
    };
    arma::colvec node_jacobian(Q), point_jacobian(N);
    for (arma::uword q = 0; q < Q; ++q)
      node_jacobian(q) = jacobian(g.nodes.col(q));
    for (size_t i = 0; i < N; ++i)
      point_jacobian(i) = jacobian(g.u.col(i));
    g.shift = g.to_points*node_jacobian - point_jacobian;
    const arma::colvec weights = g.log_weights;
    bool holds = g.shift.is_finite();
    for (size_t trial = 0; (trial < 6) && holds; ++trial)
    {
      const Parameters draw = improper.empty() ? prior->independent_simulate(rng) : moved_from(first, [&]() { return 0.5*rnorm(rng); });
      Parameters phi;
      for (const std::string &name : phi_names)
        phi[name] = draw[name];
      g.log_weights.zeros();
      g.quadratic = false;
      const arma::colvec direct = fit->log_terms(k, phi, NULL);
      g.quadratic = true;
      const arma::colvec quick = fit->log_terms(k, phi, NULL);
      for (size_t i = 0; (i < N) && holds; ++i)
        holds = std::fabs(direct(i) - quick(i)) <= 1e-7*(1.0 + std::fabs(direct(i)));
    }
    g.quadratic = holds;
    g.log_weights = weights;
  }

  // for the gradient in phi
  fit->phi_names = phi_names;
  for (const std::string &name : phi_names)
  {
    fit->phi_offsets.push_back(fit->phi_size);
    fit->phi_size = fit->phi_size + first[name].n_elem;
  }
  fit->has_gradient = true;
  for (const PriorSource &source : fit->sources)
    fit->has_gradient = fit->has_gradient && ((source.term == NULL) || (source.gradients != NULL));
  if (unknown_noise)
    for (size_t j = 0; j < phi_names.size(); ++j)
    {
      Parameters moved = first.deep_copy();
      moved[phi_names[j]] = second[phi_names[j]];
      if (!arma::approx_equal(fit->noise_at(moved), fit->noise_at(first), "absdiff", 0.0))
        fit->noise_variables.push_back(j);
    }

  // for R: the groups and the points
  Rcpp::List theta;
  for (size_t j = 0; j < fit->names.size(); ++j)
    if (fit->is_theta[j])
    {
      arma::mat values(N, first[fit->names[j]].n_elem);
      for (size_t i = 0; i < N; ++i)
        values.row(i) = arma::vectorise(fit->point_parameters[i][fit->names[j]]).t();
      theta[fit->names[j]] = Rcpp::wrap(values);
    }
  std::vector<double> sizes, quadratic;
  for (const Group &g : fit->groups)
  {
    sizes.push_back(double(g.elements.n_elem));
    quadratic.push_back(g.quadratic ? 1.0 : 0.0);
  }
  std::vector<double> element_group;
  for (size_t j = 0; j < fit->names.size(); ++j)
    if (fit->is_theta[j])
      for (size_t e = 0; e < first[fit->names[j]].n_elem; ++e)
        element_group.push_back(double(group_of[fit->offsets[j] + e] + 1));
  current_fit = fit;
  return Rcpp::List::create(Rcpp::Named("hyperparameters") = phi_names, Rcpp::Named("groups") = double(K), Rcpp::Named("group_sizes") = sizes,
                            Rcpp::Named("quadratic") = quadratic, Rcpp::Named("element_group") = element_group,
                            Rcpp::Named("iterations") = double(iterations), Rcpp::Named("settled") = (tolerance > 0.0) && (below >= 2),
                            Rcpp::Named("distance") = distance, Rcpp::Named("evaluations") = double(evaluations), Rcpp::Named("points") = theta,
                            Rcpp::Named("improper") = std::vector<std::string>(improper.begin(), improper.end()));
}

// (MH) stage 2's log target, as a likelihood function of a recipe
// [[Rcpp::export]]
SEXP do_mfds_groups_target()
{
  return Rcpp::XPtr<EvaluateLogLikelihoodPtr>(new EvaluateLogLikelihoodPtr(&grouped_fit_log_target));
}

// (MH) and its gradient, for moves that use one (NULL when a prior's term
// has none)
// [[Rcpp::export]]
SEXP do_mfds_groups_target_gradient()
{
  if ((current_fit == NULL) || !current_fit->has_gradient)
    return R_NilValue;
  return Rcpp::XPtr<EvaluateGradientLogLikelihoodPtr>(new EvaluateGradientLogLikelihoodPtr(&grouped_fit_gradient));
}

// (MH) the gradient at one value of the hyperparameters, for the tests
// [[Rcpp::export]]
arma::colvec do_mfds_groups_gradient_at(const Rcpp::List &phi)
{
  if (current_fit == NULL)
    ilike::stop("MFDS: the stored points are not available.");
  return current_fit->gradient(list_to_parameters(phi));
}

// (MH) stage 2's log target at rows of values of the hyperparameters (in the
// order of `names`, each variable's elements by column)
// [[Rcpp::export]]
arma::colvec do_mfds_groups_log_target(const std::vector<std::string> &names, const arma::mat &phi)
{
  if (current_fit == NULL)
    ilike::stop("MFDS: the stored points are not available.");
  arma::colvec out(phi.n_rows);
  for (arma::uword r = 0; r < phi.n_rows; ++r)
  {
    Parameters p;
    arma::uword offset = 0;
    for (const std::string &name : names)
    {
      const arma::mat &shape = current_fit->shapes[name];
      p[name] = arma::reshape(phi.row(r).subvec(offset, offset + shape.n_elem - 1).t(), shape.n_rows, shape.n_cols);
      offset = offset + shape.n_elem;
    }
    out(r) = current_fit->log_target(p);
  }
  return out;
}

// (MH) n starting points for the hyperparameters: draws of the prior, chosen
// by their weights under the target
// [[Rcpp::export]]
Rcpp::List do_mfds_groups_start(const Rcpp::List &model_R, const Rcpp::List &parameters_R, size_t n, size_t seed)
{
  if (current_fit == NULL)
    ilike::stop("MFDS: the stored points are not available.");
  const RecipeValue model = recipe_from_R(model_R), constants = recipe_from_R(parameters_R);
  std::unique_ptr<IndependentProposalKernel> prior(get_prior_as_simulate_only_proposal(model, constants));
  RandomNumberGenerator rng;
  rng.seed(seed);
  const size_t M = 1000;
  std::vector<Parameters> draws;
  arma::colvec weights(M);
  for (size_t m = 0; m < M; ++m)
  {
    draws.push_back(prior->independent_simulate(rng).deep_copy());
    double value = current_fit->log_target(draws[m]);
    double own = 0.0;
    for (const PriorTerm &t : current_fit->hyper_terms)
      own += current_fit->term_value(t, draws[m]);
    weights(m) = std::isfinite(value) ? value - own : -arma::datum::inf;
  }
  if (!std::isfinite(weights.max()))
    ilike::stop("MFDS: no draw of the hyperparameters' prior has a finite density: give starting values with initial_values.");
  const arma::colvec probabilities = arma::exp(weights - log_sum_exp(weights));
  Rcpp::List out(n);
  for (size_t c = 0; c < n; ++c)
  {
    const double target = runif(rng);
    double total = 0.0;
    size_t chosen = M - 1;
    for (size_t m = 0; m < M; ++m)
      if ((total += probabilities(m)) >= target)
      {
        chosen = m;
        break;
      }
    Rcpp::List point;
    for (size_t j = 0; j < current_fit->names.size(); ++j)
      if (!current_fit->is_theta[j])
      {
        const arma::mat &value = draws[chosen][current_fit->names[j]];
        if (value.n_cols == 1)
          point[current_fit->names[j]] = std::vector<double>(value.begin(), value.end());
        else
          point[current_fit->names[j]] = Rcpp::wrap(value);
      }
    out[c] = point;
  }
  return out;
}

// (MH) theta given the hyperparameters at each row of phi, drawn from the
// stored points; and each group's effective sample size there, averaged
// [[Rcpp::export]]
Rcpp::List do_mfds_groups_theta(const std::vector<std::string> &names, const arma::mat &phi, size_t seed)
{
  if (current_fit == NULL)
    ilike::stop("MFDS: the stored points are not available.");
  const GroupedFit &fit = *current_fit;
  RandomNumberGenerator rng;
  rng.seed(seed);
  std::vector<arma::uword> columns(fit.size, 0);
  arma::uword theta_size = 0;
  for (size_t j = 0; j < fit.names.size(); ++j)
    if (fit.is_theta[j])
      for (size_t e = 0; e < fit.shapes[fit.names[j]].n_elem; ++e)
        columns[fit.offsets[j] + e] = theta_size++;
  arma::mat out(phi.n_rows, theta_size);
  arma::colvec ess(fit.groups.size(), arma::fill::zeros);
  std::vector<arma::colvec> stacked;
  for (size_t i = 0; i < fit.N; ++i)
  {
    arma::colvec v(fit.size, arma::fill::zeros);
    for (size_t j = 0; j < fit.names.size(); ++j)
      if (fit.is_theta[j])
        v.subvec(fit.offsets[j], fit.offsets[j] + fit.shapes[fit.names[j]].n_elem - 1) = arma::vectorise(fit.point_parameters[i][fit.names[j]]);
    stacked.push_back(v);
  }
  for (arma::uword r = 0; r < phi.n_rows; ++r)
  {
    Parameters p;
    arma::uword offset = 0;
    for (const std::string &name : names)
    {
      const arma::mat &shape = fit.shapes[name];
      p[name] = arma::reshape(phi.row(r).subvec(offset, offset + shape.n_elem - 1).t(), shape.n_rows, shape.n_cols);
      offset = offset + shape.n_elem;
    }
    arma::mat R;
    if (fit.noise_given != NULL)
      R = fit.noise_at(GroupedFit::with_hyperparameters(fit.point_parameters[0], p));
    for (size_t k = 0; k < fit.groups.size(); ++k)
    {
      arma::colvec logs = fit.log_terms(k, p, NULL);
      if (fit.noise_given != NULL)
        fit.add_likelihoods(k, R, logs);
      const arma::colvec probabilities = arma::exp(logs - log_sum_exp(logs));
      ess(k) += 1.0/arma::accu(arma::square(probabilities))/double(phi.n_rows);
      const double target = runif(rng);
      double total = 0.0;
      size_t chosen = fit.N - 1;
      for (size_t i = 0; i < fit.N; ++i)
        if ((total += probabilities(i)) >= target)
        {
          chosen = i;
          break;
        }
      for (arma::uword e : fit.groups[k].elements)
        out(r, columns[e]) = stacked[chosen](e);
    }
    if ((r % 500) == 0)
      ilike::check_user_interrupt();
  }
  return Rcpp::List::create(Rcpp::Named("theta") = out, Rcpp::Named("ess") = std::vector<double>(ess.begin(), ess.end()));
}
