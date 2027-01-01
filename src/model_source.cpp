// See model_source.h.

#include "model_source.h"
#include "ilike_language.h"
#include <algorithm>
#include <array>
#include <cctype>
#include <cmath>
#include <cstdio>
#include <unordered_map>

namespace ilike
{

namespace
{

// The roles of functions that the lowering writes itself, or that it has checked: one
// form each, which is not checked again.
const std::unordered_map<std::string, std::array<const char*, 2>> &fixed_roles()
{
  static const std::unordered_map<std::string, std::array<const char*, 2>> roles = {
    // a scoring rule's generator: the simulator generated around it, and its Jacobian
    {"generator_simulate", {"Data", "RandomNumberGenerator &rng, const Parameters &parameters"}},
    {"generator_jacobian", {"arma::mat", "const std::string &variable, const Parameters &parameters, const arma::colvec &u"}},
    // the summaries' Jacobian at a simulation (rows the summaries, columns the simulation's elements)
    {"summary_jacobian", {"arma::mat", "const Data &data"}},
    // with covariates: the simulator given the data, and the generator's Jacobian given it
    {"simulate_given_data", {"Data", "RandomNumberGenerator &rng, const Parameters &parameters, const Data &data"}},
    {"generator_jacobian_given_data", {"arma::mat", "const std::string &variable, const Parameters &parameters, const arma::colvec &u, const Data &data"}},
    // a generator drawing one row at a time: row t's Jacobian at its noise
    {"forecast_jacobian", {"arma::mat", "const std::string &variable, const Parameters &parameters, const arma::colvec &u, const Data &data, int t"}},
    // reverse mode: a generator's vector-Jacobian product, adjoint' (d x / d variable)
    {"generator_vjp", {"arma::mat", "const std::string &variable, const Parameters &parameters, const arma::colvec &u, const arma::colvec &adjoint"}},
    {"generator_vjp_given_data", {"arma::mat", "const std::string &variable, const Parameters &parameters, const arma::colvec &u, const Data &data, const arma::colvec &adjoint"}},
    {"forecast_vjp", {"arma::mat", "const std::string &variable, const Parameters &parameters, const arma::colvec &u, const Data &data, int t, const arma::colvec &adjoint"}},
    // a prequential scoring rule's one-step-ahead forecast of row t
    {"forecast_simulate", {"Data", "RandomNumberGenerator &rng, const Parameters &parameters, const Data &data, int t"}},
    // the functions of x ~ sde(...): A or Sigma, the nonlinear drift, its flow and inverse, the flow's log-Jacobian
    {"sde_matrix", {"arma::mat", "const Parameters &parameters"}},
    // the matrix of transition probabilities of transition x = categorical(matrix = P)
    {"categorical_transition_matrix", {"arma::mat", "const Parameters &parameters"}},
    // a transition written as statements: its second derivatives in two parameters
    {"transition_hessian", {"arma::mat", "const std::string &variable1, const std::string &variable2, const Parameters &proposed_parameters, const Parameters &parameters"}},
    // the second derivatives of a matrix of transition probabilities, with an adjoint held fixed
    {"categorical_matrix_hvp", {"arma::mat", "const std::string &variable1, const std::string &variable2, const arma::mat &adjoint, const Parameters &parameters"}},
    {"sde_drift", {"arma::colvec", "const arma::colvec &x, const Parameters &parameters"}},
    {"sde_jacobian", {"arma::mat", "const arma::colvec &x, const Parameters &parameters"}},
    {"sde_flow", {"arma::colvec", "const arma::colvec &x, double h, const Parameters &parameters"}},
    {"sde_log_jacobian", {"double", "const arma::colvec &x, double h, const Parameters &parameters"}},
    {"mfds_simulate", {"Data", "RandomNumberGenerator &rng, const Parameters &parameters"}},
    {"mfds_prior", {"Data", ""}},
    {"mfds_mean", {"Data", "const Parameters &parameters"}},
    {"mfds_transform", {"Parameters", "const Parameters &parameters"}},
    {"plate_structure", {"Data", "const Data &data"}},
    {"plate_term", {"double", "const Parameters &parameters, const Data &data, const arma::mat &terms, size_t term"}},
    // a grouped plate (C391): an item's label and statistics, a group's value
    {"plate_item", {"void", "const Parameters &parameters, const Data &data, const arma::mat &items, size_t item, double *label, double *statistics"}},
    {"plate_group", {"double", "const Parameters &parameters, const Data &data, const arma::mat &terms, size_t term, const double *statistics"}},
    {"plate_gradients", {"void", "const std::vector<std::string> &variables, std::vector<arma::mat> &gradients, const Parameters &parameters, const Data &data"}},
    // the gradients of chosen terms of a plate (minibatches)
    {"plate_terms", {"void", "const Parameters &parameters, const Data &data, const arma::mat &terms, const uint32_t* which, size_t first, size_t n, double* values"}},
    {"plate_rows_gradients", {"void", "const std::vector<std::string> &variables, std::vector<arma::mat> &gradients, const Parameters &parameters, const Data &data, const arma::mat &terms, const arma::uvec &rows"}},
    {"plate_value_gradients", {"double", "const std::vector<std::string> &variables, std::vector<arma::mat> &gradients, const Parameters &parameters, const Data &data"}},
    // a plate's second derivatives, generated from its terms
    {"plate_hessian", {"arma::mat", "const std::string &variable1, const std::string &variable2, const Parameters &parameters, const Data &data"}},
    // the simulators of unnormalised distributions (dev/plan.md 3.20, S3)
    {"unnormalised_sweep", {"void", "RandomNumberGenerator &rng, Parameters &parameters, const Data &data"}},
    {"unnormalised_exact", {"Parameters", "RandomNumberGenerator &rng, const Parameters &parameters, const Data &data"}},
    {"unnormalised_potential", {"double", "const arma::mat &field, const Parameters &parameters, const Data &data"}},
    // a move written as an involution (dev/plan.md 3.22 E2)
    {"involution_auxiliary", {"Parameters", "RandomNumberGenerator &rng, const Parameters &parameters, const Data &data"}},
    {"involution_log_auxiliary", {"double", "const Parameters &parameters, const Data &data"}},
    {"involution_map", {"Parameters", "const Parameters &parameters, const Data &data"}},
    {"involution_log_jacobian", {"double", "const Parameters &parameters, const Data &data"}},
    // rj(..., route = r, routes = cpp::f) in sequence = models(...): the number of the jump's routes at the larger model's state
    {"involution_routes", {"double", "const Parameters &parameters, const Data &data"}},
    // zig_zag/bps(..., bound = user(cpp::f)): a bound on the total event rate on [0, t_max] from the parameters at the start of a segment and the velocity
    {"pdmp_bound", {"double", "const Parameters &parameters, const arma::colvec &velocity, double t_max, const Data &data"}},
    // the same returning a matrix: affine (a, b) and/or per-coordinate bounds
    {"pdmp_bounds", {"arma::mat", "const Parameters &parameters, const arma::colvec &velocity, double t_max, const Data &data"}},
    // metric = hierarchical(..., features = [expression, ...]): a feature's value for element i and its gradient in the variables it reads
    {"metric_feature", {"double", "const Parameters &parameters, int i, const std::vector<std::string> &variables, std::vector<arma::mat> &gradients"}},
    // gibbs_with_gradients / discrete_langevin on a categorical: its one-hot gradient, one row per element, one column per category
    {"onehot_gradient", {"arma::mat", "const Parameters &parameters, const Data &data, arma::uword K"}},
    // a transform's limits that are not numbers, for each element, and the gradient passed back through them
    {"transform_limits", {"void", "const Parameters &parameters, arma::mat &lower, arma::mat &upper"}},
    {"transform_limits_gradient", {"void", "const std::vector<std::string> &variables, std::vector<arma::mat> &gradients, const Parameters &parameters, const arma::mat &d_lower, const arma::mat &d_upper"}},
    {"robbins_monro_h", {"Parameters", "RandomNumberGenerator &rng, const Parameters &parameters"}},
    // factor f = bernoulli_factory(flip = cpp::f, ...): one flip of the factor's coin at the parameters (true: heads)
    {"bernoulli_factory_flip", {"bool", "RandomNumberGenerator &rng, const Parameters &parameters, const Data &data"}},
    // langevin(..., prox = ...): a prox map, prox_lambda at y of the factors it covers, lambda one value per element
    {"langevin_prox", {"arma::mat", "const std::string &variable, const arma::mat &y, const arma::mat &lambda, const Parameters &parameters, const Data &data"}},
    // pdmp_bound and pdmp_bounds given the control variate's centre (adapt = control_variate(...)): its parameters and the full gradient there
    {"pdmp_bound_centred", {"double", "const Parameters &parameters, const arma::colvec &velocity, double t_max, const Data &data, const Parameters &centre"}},
    {"pdmp_bounds_centred", {"arma::mat", "const Parameters &parameters, const arma::colvec &velocity, double t_max, const Data &data, const Parameters &centre"}},
    // rj(..., gradient = ...): the map's vector-Jacobian product and the log densities' gradients (C322)
    {"involution_vjp", {"arma::mat", "const std::string &variable, const Parameters &gradients, const Parameters &parameters, const Data &data"}},
    {"involution_gradient", {"arma::mat", "const std::string &variable, const Parameters &parameters, const Data &data"}},
    // Gaussian transitions and data models whose functions are templates: their vector-Jacobian products (C375)
    {"gaussian_matrix_vjp", {"arma::mat", "const std::string &variable, const arma::mat &adjoint, const Parameters &parameters"}},
    {"gaussian_function_vjp", {"arma::mat", "const std::string &variable, const Parameters &adjoints, const Parameters &parameters"}},
    // the prior of a variable integrated out, given the outer parameters (dev/plan.md 3.21, step (b))
    {"simulate_prior_given", {"Parameters", "RandomNumberGenerator &rng, const Parameters &ilike_given"}},
    // a latent's own log density given the other parameters, element by element (dev/algorithms/conditional-smc.md B4a)
    {"latent_log_own", {"arma::mat", "const Parameters &parameters"}},
    // a birth-death move's new entries, and their log density (dev/plan.md 3.22 U6)
    {"birth_simulate", {"Parameters", "RandomNumberGenerator &rng, const Parameters &parameters"}},
    {"birth_log", {"double", "const Parameters &ilike_values, const Parameters &parameters"}},
    {"birth_gradient", {"arma::mat", "const std::string &variable, const Parameters &parameters"}},
    // an ABC kernel factor's points' summaries, and the kernel from them (dev/plan.md 3.21 (c5))
    {"abc_summary", {"void", "const Parameters &parameters, const Data &data, double *values"}},
    {"abc_from_summary", {"double", "const double *values, const Parameters &parameters, const Data &data"}}
  };
  return roles;
}

// The roles of functions that the model's author writes, whose signatures are checked.
//
// Which form of a role a function has is told by the names of its arguments, among
// parameters, proposed_parameters, proposal_parameters (the constants) and data. forms:
//   One                 one form
//   MayReadParameters   1 without arguments, 2 given the parameters
//   MayReadConstants    1 as written here, 2 given the constants as well, 3 the data, 4 both
// refused: the names that the role cannot have, in the order in which they are refused: p
// parameters, q proposed_parameters, c proposal_parameters, d data. The message says "in this
// function", or for a capital letter, in what place says. At a "!" a function is refused that
// has no parameters, at a "?" one that has, with what place says.
enum class Forms { One, MayReadParameters, MayReadConstants };
struct Role
{
  const char *result;
  const char *arguments;
  const char *refused;
  const char *place = "";
  Forms forms = Forms::One;
};

const std::unordered_map<std::string, Role> &checked_roles()
{
  const char *const parameters = "const Parameters &parameters";
  const char *const mixed = "no parameters used, should this have been specified as simulate_imh_proposal?";
  const char *const adaptation = "const Parameters &proposal_parameters,const Parameters &parameters,const Parameters &proposed_parameters,const Parameters &new_parameters,double acceptance_probability";
  static const std::unordered_map<std::string, Role> roles = {
    {"data", {"Data", "", "PQCD", "a data function"}},
    // priors and likelihoods
    {"evaluate_log_prior", {"double", parameters, "Dqc", "a prior"}},
    {"evaluate_gradient_log_prior", {"arma::mat", "const std::string &variable,const Parameters &parameters", "dqc"}},
    {"evaluate_second_gradient_log_prior", {"arma::mat", "const std::string &variable1,const std::string &variable2,const Parameters &parameters", "dqc"}},
    {"simulate_prior", {"Parameters", "RandomNumberGenerator &rng", "Dqc", "a prior"}},
    {"evaluate_log_likelihood", {"double", "const Parameters &parameters,const Data &data", "qc"}},
    {"evaluate_gradient_log_likelihood", {"arma::mat", "const std::string &variable,const Parameters &parameters,const Data &data", "qc"}},
    {"evaluate_second_gradient_log_likelihood", {"arma::mat", "const std::string &variable1,const std::string &variable2,const Parameters &parameters,const Data &data", "qc"}},
    {"evaluate_log_potential_function", {"double", "const Parameters &parameters,const Data &data", "qc"}},
    {"simulate_data_model", {"Data", "RandomNumberGenerator &rng,const Parameters &parameters", "Dqc", "a data_model"}},
    {"summary_statistics", {"Data", "const Data &data", "pqc"}},
    // proposals
    {"evaluate_log_is_proposal", {"double", "const Parameters &proposed_parameters", "", "", Forms::MayReadConstants}},
    {"simulate_is_proposal", {"Parameters", "RandomNumberGenerator &rng", "qp", "", Forms::MayReadConstants}},
    {"evaluate_log_imh_proposal", {"double", "const Parameters &proposed_parameters", "p", "", Forms::MayReadConstants}},
    {"simulate_imh_proposal", {"Parameters", "RandomNumberGenerator &rng", "q?", "parameters used, should this have been specified as simulate_mh_proposal?", Forms::MayReadConstants}},
    {"evaluate_log_mh_proposal", {"double", "const Parameters &proposed_parameters,const Parameters &parameters", "", "", Forms::MayReadConstants}},
    {"simulate_mh_proposal", {"Parameters", "RandomNumberGenerator &rng,const Parameters &parameters", "q!", mixed, Forms::MayReadConstants}},
    {"simulate_unadjusted_proposal", {"Parameters", "RandomNumberGenerator &rng,const Parameters &parameters", "q!", mixed, Forms::MayReadConstants}},
    {"simulate_m_proposal", {"Parameters", "RandomNumberGenerator &rng,const Parameters &parameters", "q!", "no parameters used, invalid proposal type?", Forms::MayReadConstants}},
    {"m_transform", {"Parameters", parameters, "dqc"}},
    {"m_inverse_transform", {"Parameters", parameters, "dqc"}},
    {"m_transform_jacobian_matrix", {"arma::mat", parameters, "dqc"}},
    {"mh_transform", {"Parameters", parameters, "dqc"}},
    {"mh_inverse_transform", {"Parameters", parameters, "dqc"}},
    {"mh_transform_jacobian_matrix", {"arma::mat", parameters, "dqc"}},
    {"unadjusted_transform", {"Parameters", parameters, "dqc"}},
    {"unadjusted_inverse_transform", {"Parameters", parameters, "dqc"}},
    {"unadjusted_transform_jacobian_matrix", {"arma::mat", parameters, "dqc"}},
    {"imh_transform", {"Parameters", parameters, "dqc"}},
    {"imh_inverse_transform", {"Parameters", parameters, "dqc"}},
    {"imh_transform_jacobian_matrix", {"arma::mat", parameters, "dqc"}},
    {"mcmc_weights", {"NumericVector", "", "PDqc", "a mcmc_weights function"}},
    // (the factors that a move, or its cut, uses)
    {"m_factor_index", {"NumericVector", "", "PDqc", "a factor_index function"}},
    {"mh_factor_index", {"NumericVector", "", "PDqc", "a factor_index function"}},
    {"imh_factor_index", {"NumericVector", "", "PDqc", "a factor_index function"}},
    {"unadjusted_factor_index", {"NumericVector", "", "PDqc", "a factor_index function"}},
    {"m_cut_factor_index", {"NumericVector", "", "PDqc", "a factor_index function"}},
    {"mh_cut_factor_index", {"NumericVector", "", "PDqc", "a factor_index function"}},
    {"imh_cut_factor_index", {"NumericVector", "", "PDqc", "a factor_index function"}},
    {"unadjusted_cut_factor_index", {"NumericVector", "", "PDqc", "a factor_index function"}},
    {"adapt_m_proposal", {"Parameters", adaptation, ""}},
    {"adapt_mh_proposal", {"Parameters", adaptation, ""}},
    // state-space models
    {"simulate_transition_model", {"Parameters", "RandomNumberGenerator &rng,const Parameters &parameters", "qcd"}},
    {"evaluate_log_transition_model", {"double", "const Parameters &proposed_parameters,const Parameters &parameters", "cd"}},
    {"evaluate_gradient_log_transition_model", {"arma::mat", "const std::string &variable,const Parameters &proposed_parameters,const Parameters &parameters", "cd"}},
    {"simulate_transition_proposal", {"Parameters", "RandomNumberGenerator &rng,const Parameters &parameters,const Data &data", "qc"}},
    {"evaluate_log_transition_proposal", {"double", "const Parameters &proposed_parameters,const Parameters &parameters,const Data &data", "c"}},
    {"linear_gaussian_transition_matrix", {"arma::mat", "", "qcd", "", Forms::MayReadParameters}},
    {"linear_gaussian_transition_covariance", {"arma::mat", "", "qcd", "", Forms::MayReadParameters}},
    {"linear_gaussian_transition_variable", {"std::string", "", "dqcp"}},
    {"nonlinear_gaussian_transition_function", {"Parameters", parameters, "qcd"}},
    {"nonlinear_gaussian_transition_covariance", {"arma::mat", "", "qcd", "", Forms::MayReadParameters}},
    {"nonlinear_gaussian_transition_variable", {"std::string", "", "dqcp"}},
    {"linear_gaussian_data_matrix", {"arma::mat", "", "dqc", "", Forms::MayReadParameters}},
    {"linear_gaussian_data_covariance", {"arma::mat", "", "dqc", "", Forms::MayReadParameters}},
    {"linear_gaussian_data_variable", {"std::string", "", "dqcp"}},
    {"linear_gaussian_data_state_variable", {"std::string", "", "dqcp"}},
    {"nonlinear_gaussian_data_function", {"Data", parameters, "dqc"}},
    {"nonlinear_gaussian_data_covariance", {"arma::mat", "", "dqc", "", Forms::MayReadParameters}},
    {"nonlinear_gaussian_data_variable", {"std::string", "", "dqcp"}},
    {"data_variable", {"std::string", "", "dqcp"}},
    {"enk_transform", {"Parameters", parameters, "dqc"}},
    {"enk_inverse_transform", {"Parameters", parameters, "dqc"}},
    {"enk_likelihood_index", {"NumericVector", "", "PDqc", "a enk_likelihood_index function"}}
  };
  return roles;
}

bool is_space(char c) { return std::isspace((unsigned char)c) != 0; }
bool starts_name(char c) { return (std::isalpha((unsigned char)c) != 0) || (c == '_'); }
bool in_name(char c) { return (std::isalnum((unsigned char)c) != 0) || (c == '_'); }

std::string trimmed(const std::string &text)
{
  size_t first = 0, last = text.size();
  while ((first < last) && is_space(text[first])) ++first;
  while ((last > first) && is_space(text[last - 1])) --last;
  return text.substr(first, last - first);
}

// the arguments between commas, trimmed (none for an empty text)
std::vector<std::string> between_commas(const std::string &text)
{
  std::vector<std::string> parts;
  size_t start = 0;
  while (start < text.size())
  {
    const size_t comma = std::min(text.find(',', start), text.size());
    parts.push_back(trimmed(text.substr(start, comma - start)));
    start = comma + 1;
  }
  return parts;
}

// Which of the four names that tell the forms apart are arguments, taken by reference
struct ArgumentsNamed
{
  bool parameters = false;
  bool proposed_parameters = false;
  bool proposal_parameters = false;
  bool data = false;
};

ArgumentsNamed arguments_named(const std::string &signature)
{
  ArgumentsNamed named;
  const size_t open = signature.find('('), close = signature.find(')');
  if ((open == std::string::npos) || (close == std::string::npos) || (close < open))
    return named;
  for (const std::string &argument : between_commas(signature.substr(open + 1, close - open - 1)))
  {
    const size_t reference = argument.rfind('&');
    if (reference == std::string::npos)
      continue;
    const std::string name = trimmed(argument.substr(reference + 1));
    named.parameters = named.parameters || (name == "parameters");
    named.proposed_parameters = named.proposed_parameters || (name == "proposed_parameters");
    named.proposal_parameters = named.proposal_parameters || (name == "proposal_parameters");
    named.data = named.data || (name == "data");
  }
  return named;
}

// The arguments of a signature, without its comments; false if its parentheses do not match
bool argument_list(const std::string &signature, std::vector<std::string> &arguments)
{
  std::string code;
  for (size_t i = 0; i < signature.size(); )
  {
    if (signature.compare(i, 2, "/*") == 0)
    {
      const size_t end = signature.find("*/", i + 2);
      if (end != std::string::npos)
      {
        i = end + 2;
        continue;
      }
    }
    if (signature.compare(i, 2, "//") == 0)
    {
      i = std::min(signature.find('\n', i), signature.size());
      continue;
    }
    code += signature[i++];
  }
  const size_t open = code.find('(');
  if (open == std::string::npos)
    return false;
  int depth = 0;
  for (size_t i = open; i < code.size(); ++i)
  {
    if (code[i] == '(') ++depth;
    if ((code[i] == ')') && (--depth == 0))
    {
      const std::string inside = trimmed(code.substr(open + 1, i - open - 1));
      arguments = (inside == "void") ? std::vector<std::string>() : between_commas(inside);
      return true;
    }
  }
  return false;
}

// An argument's type: its name and the spaces taken out. (Data is another name of
// Parameters, and by itself is read as it; after const they are told apart, so that the
// two in the wrong order are refused.)
std::string type_of_argument(const std::string &declaration)
{
  std::string type = trimmed(declaration);
  size_t start = type.size();
  while ((start > 0) && in_name(type[start - 1])) --start;
  while ((start < type.size()) && !starts_name(type[start])) ++start;
  type.erase(start);
  std::string compact;
  for (char c : type)
    if (!is_space(c)) compact += c;
  for (size_t at = compact.find("Data"); at != std::string::npos; at = compact.find("Data", at + 1))
    if (((at == 0) || !in_name(compact[at - 1])) && ((at + 4 == compact.size()) || !in_name(compact[at + 4])))
      compact.replace(at, 4, "Parameters");
  return compact;
}

std::string listed(const std::vector<std::string> &arguments)
{
  if (arguments.empty())
    return "no arguments";
  std::string text = arguments[0];
  for (size_t i = 1; i < arguments.size(); ++i)
    text += ", " + arguments[i];
  return text;
}

// The names between quotes, as in parameters["name"], each once
std::vector<std::string> names_between_quotes(const std::string &code)
{
  std::vector<std::string> names;
  std::set<std::string> seen;
  for (size_t i = code.find('"'); i != std::string::npos; i = code.find('"', i))
  {
    size_t end = i + 1;
    if ((end < code.size()) && std::isalpha((unsigned char)code[end]))
      while ((end < code.size()) && (in_name(code[end]) || (code[end] == '.'))) ++end;
    if ((end > i + 1) && (end < code.size()) && (code[end] == '"'))
    {
      const std::string name = code.substr(i + 1, end - i - 1);
      if (seen.insert(name).second)
        names.push_back(name);
      i = end + 1;
    }
    else
      ++i;
  }
  return names;
}

void find_functions(const RecipeValue &value, RecipeValue &functions)
{
  if (!value.is_list())
    return;
  if ((value.size() == 2) && value.contains("ilike_function") && value.contains("role"))
  {
    functions.push_back(RecipeValue(std::vector<std::string>{value["ilike_function"].as_string(), value["role"].as_string()}));
    return;
  }
  for (size_t i = 0; i < value.size(); ++i)
    find_functions(value[i], functions);
}

// A number as C++ reads it, back to the same double
std::string number_text(double value)
{
  if (std::isnan(value)) return "arma::datum::nan";
  if (std::isinf(value)) return (value > 0.0) ? "arma::datum::inf" : "-arma::datum::inf";
  char text[40];
  std::snprintf(text, sizeof(text), "%.17g", value);
  return text;
}

// A constant used in model statements, with its value
void write_constant(std::string &code, const std::string &name, const RecipeValue &value)
{
  const arma::mat matrix = value.as_matrix();
  code += "static arma::mat ilike_constant_" + name + "_make()\n{\n  arma::mat value(" + std::to_string(matrix.n_rows) + ", " + std::to_string(matrix.n_cols) + ");\n";
  for (arma::uword i = 0; i < matrix.n_elem; ++i)
    code += "  value(" + std::to_string(i) + ") = " + number_text(matrix[i]) + ";\n";
  code += "  return value;\n}\nstatic const arma::mat ilike_constant_" + name + " = ilike_constant_" + name + "_make();\n\n";
}

// What the model is told before a run
const char *const constants_setter = "  ilike_table->setters.constants = [](const Parameters &values) { Parameters::run_constants() = values; };\n";
const char *const file_setter = "  ilike_table->setters.file = [](const std::string &name) { ilike_model_file() = name; };\n";
const char *const ode_setters =
  "  ilike_table->setters.ode_solver = [](int method, double tolerance, double absolute_tolerance, double max_steps, int steps)\n"
  "  {\n"
  "    ilike::OdeSolver &solver = ilike_model_ode_solver();\n"
  "    solver.method = (method == 1) ? ilike::OdeSolver::rk45 : ((method == 2) ? ilike::OdeSolver::rk4 : ilike::OdeSolver::implicit);\n"
  "    solver.tolerance = tolerance;\n"
  "    solver.absolute_tolerance = absolute_tolerance;\n"
  "    solver.max_steps = max_steps;\n"
  "    solver.steps = steps;\n"
  "    ilike_model_ode_generation() += 1.0;\n"
  "  };\n"
  "  ilike_table->setters.ode_counts = [](double *counts, bool reset)\n"
  "  {\n"
  "    ilike::OdeCounts &c = ilike_model_ode_counts();\n"
  "    counts[0] = (double)c.solved;\n"
  "    counts[1] = (double)c.too_many_steps;\n"
  "    counts[2] = (double)c.not_finite;\n"
  "    if (reset) c.solved = c.too_many_steps = c.not_finite = 0;\n"
  "  };\n";

}

std::string handed_over_as(const std::string &function, const std::string &role)
{
  return function + "_" + role;
}

FunctionForm function_form(const std::string &role, const std::string &signature)
{
  const auto found = checked_roles().find(role);
  if (found == checked_roles().end())
    ilike::stop("block is of unknown type. Did you specify an ilike function? If so, include \"ilike::\" before the function name.");
  const Role &rule = found->second;
  const ArgumentsNamed named = arguments_named(signature);

  for (const char *c = rule.refused; *c != '\0'; ++c)
  {
    if (((*c == '!') && !named.parameters) || ((*c == '?') && named.parameters))
      ilike::stop(rule.place);
    const char letter = (char)std::tolower((unsigned char)*c);
    const std::string where = (letter == *c) ? "this function" : rule.place;
    auto refuse = [&](const char *what) { ilike::stop("using variables from " + std::string(what) + " not possible in " + where + "."); };
    if ((letter == 'p') && named.parameters) refuse("parameters");
    if ((letter == 'q') && named.proposed_parameters) refuse("proposed parameters");
    if ((letter == 'c') && named.proposal_parameters) refuse("proposal parameters");
    if ((letter == 'd') && named.data) refuse("data");
  }

  FunctionForm form;
  form.result = rule.result;
  form.arguments = rule.arguments;
  if (rule.forms == Forms::MayReadParameters)
  {
    form.type = named.parameters ? 2 : 1;
    if (named.parameters)
      form.arguments = "const Parameters &parameters";
  }
  else if (rule.forms == Forms::MayReadConstants)
  {
    form.type = 1 + (named.proposal_parameters ? 1 : 0) + (named.data ? 2 : 0);
    if (named.proposal_parameters)
      form.arguments += ",const Parameters &proposal_parameters";
    if (named.data)
      form.arguments += ",const Data &data";
  }

  // (otherwise the generated code would fail to compile, with a message of the compiler's)
  std::vector<std::string> given;
  if (!argument_list(signature, given))
    return form;
  const std::vector<std::string> wanted = between_commas(form.arguments);
  bool same = given.size() == wanted.size();
  for (size_t i = 0; same && (i < given.size()); ++i)
    same = type_of_argument(given[i]) == type_of_argument(wanted[i]);
  if (!same)
    ilike::stop("it has arguments (" + listed(given) + "), but a " + role + " function must have arguments (" + listed(wanted) +
                "). For blocks with several forms, the form is chosen from the argument names (parameters, proposed_parameters, proposal_parameters, data).");
  return form;
}

void add_functions_used(RecipeValue &lowered)
{
  RecipeValue functions = RecipeValue::list();
  find_functions(lowered["recipe"], functions);
  if (lowered.contains("algorithms"))
    find_functions(lowered["algorithms"], functions);
  lowered.set("functions", functions);
  lowered.set("mentioned", RecipeValue(names_between_quotes(lowered["user_code"].as_string())));
}

RecipeValue model_source(const RecipeValue &lowered, const RecipeValue &constants)
{
  const std::string user_code = lowered["user_code"].as_string(), generated_code = lowered["generated_code"].as_string();

  // the constants used in model statements, which are known when compiling
  std::string constant_code;
  if (lowered.contains("model_constants"))
    for (const std::string &name : lowered["model_constants"].as_strings())
    {
      if (!constants.is_list() || !constants.contains(name) || constants[name].is_null())
        ilike::stop("The constant " + name + " is used in the model statements, so its value is needed when compiling: "
                    "give it a default in the constants section or pass it to compile(constants = list(...)).");
      const RecipeValue &value = constants[name];
      if (!value.is_real() && (value.kind() != RecipeValue::Kind::Integer))
        ilike::stop("The constant " + name + " used in the model statements is not numeric.");
      write_constant(constant_code, name, value);
    }

  // the functions as the model hands them over, each once in each role
  const std::string all_code = user_code + "\n" + generated_code;
  std::string adapters, handed;
  std::set<std::string> adapted;
  RecipeValue types = RecipeValue::list();
  const RecipeValue &functions = lowered["functions"];
  for (size_t i = 0; i < functions.size(); ++i)
  {
    const std::string &function = functions[i].strings()[0], &role = functions[i].strings()[1], name = handed_over_as(function, role);
    if (types.contains(name))
      continue;
    const std::string signature = find_cpp_function_signature(all_code, function);
    if (signature.empty())
      ilike::stop("The C++ function " + function + " is not defined.");
    FunctionForm form;
    const auto fixed = fixed_roles().find(role);
    if (fixed != fixed_roles().end())
    {
      form.result = fixed->second[0];
      form.arguments = fixed->second[1];
    }
    else
    {
      try
      {
        form = function_form(role, signature);
      }
      catch (const std::exception &e)
      {
        ilike::stop("cpp::" + function + " (used as " + role + "): " + e.what());
      }
    }
    types.push_back(RecipeValue(double(form.type)), name);

    // (numbers are handed over as std::vector<double>, whichever vector the author returns.
    // And a user's function may have any name: each is named from the global scope, and
    // nothing in this function has a name that it could have)
    std::string handed_function = function;
    if (form.result == "NumericVector")
    {
      handed_function = "ilike_numbers_of_" + function;
      if (adapted.insert(function).second)
        adapters += "static std::vector<double> " + handed_function + "() { return ilike::as_numbers(::" + function + "()); }\n";
      form.result = "std::vector<double>";
    }
    handed += "  { " + form.result + " (*ilike_function)(" + form.arguments + ") = &::" + handed_function + "; ilike_table->add(ilike_table->into, \"" + name +
              "\", reinterpret_cast<ilike::ModelFunction>(ilike_function)); }\n";
  }

  // The constants that the author's C++ reads, as parameters["name"]: any mention of a name
  // between quotes counts (one too many does no harm), declared or not, so that a value can
  // be given for what it reads; and those that a variable of an importing file replaces,
  // for their own values where the parameters do not have it.
  std::vector<std::string> told = lowered["mentioned"].as_strings();
  if (lowered.contains("outer_constants") && !lowered["outer_constants"].is_null())
    for (const std::string &name : lowered["outer_constants"].as_strings())
      if (std::find(told.begin(), told.end(), name) == told.end())
        told.push_back(name);

  std::string text = "#include <ilike.h>\n";
  for (const std::string &header : lowered["headers"].as_strings())
    text += "#include <" + header + ">\n";
  text += "using namespace ilike;\n\n" + user_code + "\n\n" + constant_code + generated_code + "\n\n" + adapters +
          "// (what ilike looks up when it has loaded the model)\n"
          "extern \"C\" void ilike_model_register(ilike::ModelStamp *ilike_stamp, ilike::ModelTable *ilike_table)\n"
          "{\n"
          "  *ilike_stamp = ilike::model_stamp();\n"
          "  if (ilike_table == NULL) return;\n"
          "  ilike::model_host() = ilike_table->host;\n" + handed;
  if (!told.empty()) text += constants_setter;
  if (lowered["names_its_file"].as_bool()) text += file_setter;
  if (lowered["solves_odes"].as_bool()) text += ode_setters;
  text += "}\n";

  RecipeValue source = RecipeValue::list();
  source.push_back(text, "text");
  source.push_back(types, "types");
  source.push_back(RecipeValue(told), "constants");
  return source;
}

}
