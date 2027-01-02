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

void find_functions(const RecipeValue &value, RecipeValue &functions, RecipeValue &foreign)
{
  if (!value.is_list())
    return;
  if (value.contains("ilike_foreign") || value.contains("ilike_finite_difference"))
  {
    foreign.push_back(value);
    return;
  }
  if ((value.size() == 2) && value.contains("ilike_function") && value.contains("role"))
  {
    functions.push_back(RecipeValue(std::vector<std::string>{value["ilike_function"].as_string(), value["role"].as_string()}));
    return;
  }
  for (size_t i = 0; i < value.size(); ++i)
    find_functions(value[i], functions, foreign);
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

// --- functions in other languages -------------------------------------------------

// Roles that only such functions have, or that C++ functions have in another way: a scoring
// rule's simulator or generator, which has its noise u as an argument; the noise itself, drawn
// from a seed; and Jacobians.
struct ForeignRole
{
  const char *result;
  const char *arguments;
  const char *also_given; // names that the C++ function makes
  const char *what;       // what gives the data variables, in messages ("" for another result)
};
const std::unordered_map<std::string, ForeignRole> &foreign_roles()
{
  static const std::unordered_map<std::string, ForeignRole> roles = {
    {"simulate_given_data", {"Data", "RandomNumberGenerator &rng, const Parameters &parameters, const Data &data", "", "simulator"}},
    {"forecast_simulate", {"Data", "RandomNumberGenerator &rng, const Parameters &parameters, const Data &data, int t", "", "forecast"}},
    {"generator_simulate", {"Data", "RandomNumberGenerator &rng, const Parameters &parameters", "u", "generator"}},
    {"generator_simulate_given_data", {"Data", "RandomNumberGenerator &rng, const Parameters &parameters, const Data &data", "u", "generator"}},
    {"forecast_generator_simulate", {"Data", "RandomNumberGenerator &rng, const Parameters &parameters, const Data &data, int t", "u", "generator"}},
    {"generator_jacobian", {"arma::mat", "const std::string &variable, const Parameters &parameters, const arma::colvec &u", "", ""}},
    {"generator_jacobian_given_data", {"arma::mat", "const std::string &variable, const Parameters &parameters, const arma::colvec &u, const Data &data", "", ""}},
    {"forecast_jacobian", {"arma::mat", "const std::string &variable, const Parameters &parameters, const arma::colvec &u, const Data &data, int t", "", ""}},
    {"summary_jacobian", {"arma::mat", "const Data &data", "", ""}},
    {"generator_noise", {"arma::colvec", "RandomNumberGenerator &rng", "seed", ""}},
    {"generator_noise_given_data", {"arma::colvec", "RandomNumberGenerator &rng, const Data &data", "seed", ""}},
    {"forecast_noise", {"arma::colvec", "RandomNumberGenerator &rng, const Data &data, int t", "seed", ""}}
  };
  return roles;
}

// an argument's name, the last word of its declaration
std::string name_of_argument(const std::string &declaration)
{
  size_t start = declaration.size();
  while ((start > 0) && in_name(declaration[start - 1])) --start;
  return declaration.substr(start);
}

// written once in a model that has any
const char *const foreign_helpers =
  "// --- functions in other languages: what calls back the program that loaded the model\n"
  "static void ilike_foreign_call(int function, const ilike::ForeignArgument *arguments, int number_of_arguments, Parameters &results)\n"
  "{\n"
  "  if (ilike::model_host().foreign == NULL)\n"
  "    ilike::stop_in_header(\"this model has functions in other languages, which this program cannot call.\");\n"
  "  ilike::model_host().foreign(ilike::model_host().context, function, arguments, number_of_arguments, results);\n"
  "}\n"
  "static const arma::mat &ilike_foreign_value(int function, const ilike::ForeignArgument *arguments, int number_of_arguments, Parameters &results)\n"
  "{\n"
  "  ilike_foreign_call(function, arguments, number_of_arguments, results);\n"
  "  return static_cast<const Parameters &>(results)[\"\"];\n"
  "}\n"
  "static double ilike_foreign_number(int function, const ilike::ForeignArgument *arguments, int number_of_arguments)\n"
  "{\n"
  "  Parameters results;\n"
  "  const arma::mat &value = ilike_foreign_value(function, arguments, number_of_arguments, results);\n"
  "  if (value.n_elem == 0)\n"
  "    ilike::stop_in_header(\"a function in another language returned nothing where a number is needed.\");\n"
  "  return value[0];\n"
  "}\n";

std::string in_quotes(const std::string &text)
{
  std::string out = "\"";
  for (char c : text)
    out += ((c == '"') || (c == '\\')) ? std::string("\\") + c : std::string(1, c);
  return out + "\"";
}

// The C++ functions that stand for the functions in other languages, and how they are handed over
struct ForeignCode
{
  std::string code;
  std::string handed;
  RecipeValue functions = RecipeValue::list();
};

void hand_over(std::string &handed, const std::string &result, const std::string &arguments, const std::string &function, const std::string &name)
{
  handed += "  { " + result + " (*ilike_function)(" + arguments + ") = &::" + function + "; ilike_table->add(ilike_table->into, \"" + name +
            "\", reinterpret_cast<ilike::ModelFunction>(ilike_function)); }\n";
}

// the name of the C++ function, by which it is also handed over
std::string foreign_name(const RecipeValue &placeholder)
{
  if (placeholder.contains("cpp_name")) // (one that the generated code calls)
    return placeholder["cpp_name"].as_string();
  return "ilike_foreign_" + std::to_string(placeholder["number"].as_int());
}

void write_foreign_function(const RecipeValue &placeholder, ForeignCode &foreign, RecipeValue &types)
{
  const std::string name = foreign_name(placeholder);
  if (types.contains(name))
    return;
  const std::string role = placeholder["role"].as_string(), expression = placeholder["expression"].as_string(), output = placeholder["output"].as_string();
  const std::vector<std::string> reads = placeholder["arguments"].as_strings();
  auto refuse = [&](const std::string &what) { ilike::stop("The call " + expression + " (used as " + role + "): " + what); };

  // the objects it reads: of parameters$theta, parameters
  std::vector<std::string> objects;
  for (const std::string &read : reads)
    objects.push_back(read.substr(0, read.find('$')));
  FunctionForm form;
  std::string made, what;
  const auto own = foreign_roles().find(role);
  if (own != foreign_roles().end())
  {
    form.result = own->second.result;
    form.arguments = own->second.arguments;
    made = own->second.also_given;
    what = own->second.what;
  }
  else
  {
    if (!checked_roles().count(role) || (role == "evaluate_gradient_log_transition_model"))
      refuse("this function must be written in C++ (cpp::f).");
    try
    {
      form = function_form(role, objects);
    }
    catch (const std::exception &e)
    {
      refuse(e.what());
    }
  }

  // what the call passes, each with its kind (ForeignArgument)
  std::vector<std::string> given;
  for (const std::string &argument : between_commas(form.arguments))
    if (name_of_argument(argument) != "rng")
      given.push_back(name_of_argument(argument));
  if (!made.empty())
    given.push_back(made);
  std::string passed;
  for (size_t i = 0; i < reads.size(); ++i)
  {
    if (std::find(given.begin(), given.end(), objects[i]) == given.end())
      refuse("it uses " + objects[i] + ", which a function in this place is not given (it is given " + (given.empty() ? "nothing" : listed(given)) + ").");
    std::string kind = "p", value = "&" + objects[i];
    if (reads[i] != objects[i])
    {
      kind = "m";
      value = "&" + objects[i] + "[" + in_quotes(reads[i].substr(objects[i].size() + 1)) + "]";
    }
    else if (objects[i].compare(0, 8, "variable") == 0) kind = "s";
    else if (objects[i] == "u") kind = "v";
    else if ((objects[i] == "t") || (objects[i] == "seed")) kind = "i";
    passed += std::string(i ? ", " : "") + "{" + in_quotes(reads[i]) + ", '" + kind + "', " + value + "}";
  }

  const std::string number = std::to_string(foreign.functions.size()), count = std::to_string(reads.size());
  const std::string call = "(" + number + ", " + (reads.empty() ? "NULL" : "arguments") + ", " + count;
  std::string body, wanted, result = form.result;
  if (role == "generator_noise" || role == "generator_noise_given_data" || role == "forecast_noise")
    body += "  // (from the run's stream, a whole number below 2^31, as R's set.seed and numpy take)\n"
            "  const int seed = int(rng() % 2147483647ULL);\n";
  if (made == "u")
  {
    // (the noise given: for a simulation made again, for its gradient; or standard normals drawn elsewhere)
    body += "  arma::colvec u;\n"
            "  const arma::mat *replayed = parameters.find_vector(\"ilike_given_noise\");\n"
            "  if (replayed != NULL)\n    u = arma::vectorise(*replayed);\n  else\n  {\n";
    const double dimension = placeholder["noise_dimension"].as_double();
    if (dimension > 0.0)
      body += "    const arma::mat *normals = parameters.find_vector(\"ilike_standard_normals\");\n"
              "    if (normals != NULL)\n      u = arma::vectorise(*normals);\n    else\n      u = arma::colvec(rnorm(rng, " + std::to_string(size_t(dimension)) +
              (placeholder.contains("noise_rows") ? "*data[" + in_quotes(placeholder["noise_rows"].as_string()) + "].n_rows" : std::string()) + "));\n";
    else
      body += "    u = ::" + placeholder["noise_function"].as_string() + "(rng" +
              ((role == "forecast_generator_simulate") ? ", data, t" : ((role == "generator_simulate_given_data") ? ", data" : "")) + ");\n";
    body += "  }\n";
  }
  if (!reads.empty())
    body += "  const ilike::ForeignArgument arguments[] = {" + passed + "};\n";

  std::vector<std::string> names;
  if (!what.empty())
  {
    // the data variables, several separated by ";": one vector for one, or all by name
    wanted = "variables";
    for (size_t start = 0; start <= output.size(); )
    {
      const size_t end = std::min(output.find(';', start), output.size());
      names.push_back(output.substr(start, end - start));
      start = end + 1;
    }
    std::string list;
    for (const std::string &v : names)
      list += (list.empty() ? "" : ", ") + in_quotes(v);
    body += "  Parameters results;\n  ilike_foreign_call" + call + ", results);\n  Data output;\n"
            "  const arma::mat *alone = results.find_vector(\"\");\n"
            "  for (const char *name : {" + list + "})\n  {\n"
            "    const arma::mat *values = (alone != NULL) ? alone : results.find_vector(name);\n" +
            ((names.size() > 1) ? "    if (alone != NULL)\n      ilike::stop_in_header(\"a " + what + " of several data variables returns them by name (a named list, or a dict in Python).\");\n" : std::string()) +
            "    if (values == NULL)\n      ilike::stop_in_header(\"the " + what + " gave no values for the data variable \" + std::string(name) + \".\");\n"
            "    output[name] = *values;\n  }\n" + ((made == "u") ? "  output[\"ilike_noise\"] = u;\n" : "") + "  return output;\n";
  }
  else if (form.result == "double")
  {
    wanted = "numbers";
    body += "  return ilike_foreign_number" + call + ");\n";
  }
  else if (form.result == "arma::mat")
  {
    wanted = "matrix";
    body += "  Parameters results;\n  return ilike_foreign_value" + call + ", results);\n";
  }
  else if ((form.result == "NumericVector") || (form.result == "arma::colvec"))
  {
    wanted = "numbers";
    if (form.result == "NumericVector")
      result = "std::vector<double>";
    body += "  Parameters results;\n  return " + std::string((form.result == "NumericVector") ? "ilike::as_numbers" : "arma::vectorise") + "(ilike_foreign_value" + call + ", results));\n";
  }
  else if (((form.result == "Data") || (form.result == "Parameters")) && output.empty())
  {
    wanted = "named";
    body += "  Parameters results;\n  ilike_foreign_call" + call + ", results);\n  return results;\n";
  }
  else if ((form.result == "Data") || (form.result == "Parameters"))
  {
    wanted = "matrix";
    body += "  Parameters results, output;\n  output[" + in_quotes(output) + "] = ilike_foreign_value" + call + ", results);\n  return output;\n";
  }
  else
    refuse("this function must be written in C++ (cpp::f).");

  // (the expression on lines of its own: see model_source.h)
  const std::string language = placeholder["ilike_foreign"].as_string();
  std::string comment = "// " + language + ": ";
  for (char c : expression)
    comment += (c == '\n') ? std::string("\n//   ") : std::string(1, (c == '\\') ? '/' : c);
  foreign.code += comment + "\n" + result + " " + name + "(" + form.arguments + ")\n{\n" + body + "}\n";
  hand_over(foreign.handed, result, form.arguments, name, name);
  types.push_back(RecipeValue(double(form.type)), name);

  RecipeValue function = RecipeValue::list();
  function.push_back(RecipeValue(language), "language");
  function.push_back(RecipeValue(expression), "expression");
  function.push_back(RecipeValue(reads), "arguments");
  function.push_back(RecipeValue(wanted), "wanted");
  function.push_back(RecipeValue(names), "names");
  foreign.functions.push_back(function);
}

// the gradient of such a log density by finite differences (gradient = autodiff), which
// takes the differences of the C++ function that stands for it
void write_foreign_gradient(const RecipeValue &placeholder, ForeignCode &foreign, RecipeValue &types)
{
  const RecipeValue &log = placeholder["log"];
  write_foreign_function(log, foreign, types);
  const std::string name = foreign_function_name(placeholder);
  if (types.contains(name))
    return;
  const bool prior = placeholder["ilike_finite_difference"].as_string() == "prior";
  const std::string arguments = std::string("const std::string &variable,const Parameters &parameters") + (prior ? "" : ",const Data &data");
  foreign.code += "arma::mat " + name + "(" + arguments + ")\n{\n  return ilike_finite_difference_gradient([&](const Parameters &p) { return " + foreign_name(log) +
                  "(p" + (prior ? "" : ", data") + "); }, variable, parameters);\n}\n";
  hand_over(foreign.handed, "arma::mat", arguments, name, name);
  types.push_back(RecipeValue(0.0), name);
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

std::string foreign_function_name(const RecipeValue &placeholder)
{
  return placeholder.contains("ilike_finite_difference") ? foreign_name(placeholder["log"]) + "_gradient" : foreign_name(placeholder);
}

std::string handed_over_as(const std::string &function, const std::string &role)
{
  return function + "_" + role;
}

namespace
{

FunctionForm form_of(const std::string &role, const ArgumentsNamed &named)
{
  const auto found = checked_roles().find(role);
  if (found == checked_roles().end())
    ilike::stop("block is of unknown type. Did you specify an ilike function? If so, include \"ilike::\" before the function name.");
  const Role &rule = found->second;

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
  return form;
}

}

FunctionForm function_form(const std::string &role, const std::vector<std::string> &names)
{
  ArgumentsNamed named;
  for (const std::string &name : names)
  {
    named.parameters = named.parameters || (name == "parameters");
    named.proposed_parameters = named.proposed_parameters || (name == "proposed_parameters");
    named.proposal_parameters = named.proposal_parameters || (name == "proposal_parameters");
    named.data = named.data || (name == "data");
  }
  return form_of(role, named);
}

FunctionForm function_form(const std::string &role, const std::string &signature)
{
  const FunctionForm form = form_of(role, arguments_named(signature));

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
  RecipeValue functions = RecipeValue::list(), foreign = RecipeValue::list();
  find_functions(lowered["recipe"], functions, foreign);
  if (lowered.contains("algorithms"))
    find_functions(lowered["algorithms"], functions, foreign);
  lowered.set("functions", functions);
  lowered.set("foreign", foreign);
  lowered.set("mentioned", RecipeValue(names_between_quotes(lowered["user_code"].as_string())));
}

RecipeValue model_source(const RecipeValue &lowered, const RecipeValue &constants)
{
  const std::string user_code = lowered["user_code"].as_string(), generated_code = lowered["generated_code"].as_string();

  RecipeValue types = RecipeValue::list();
  ForeignCode foreign;
  if (lowered.contains("foreign") && (lowered["foreign"].size() > 0))
  {
    foreign.code = foreign_helpers;
    for (size_t i = 0; i < lowered["foreign"].size(); ++i)
      if (lowered["foreign"][i].contains("ilike_finite_difference"))
        write_foreign_gradient(lowered["foreign"][i], foreign, types);
      else
        write_foreign_function(lowered["foreign"][i], foreign, types);
  }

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
    hand_over(handed, form.result, form.arguments, handed_function, name);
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
  text += "using namespace ilike;\n\n" + user_code + "\n\n" + constant_code + generated_code + "\n\n" + foreign.code + adapters +
          "// (what ilike looks up when it has loaded the model)\n"
          "extern \"C\" void ilike_model_register(ilike::ModelStamp *ilike_stamp, ilike::ModelTable *ilike_table)\n"
          "{\n"
          "  *ilike_stamp = ilike::model_stamp();\n"
          "  if (ilike_table == NULL) return;\n"
          "  ilike::model_host() = ilike_table->host;\n" + handed + foreign.handed;
  if (!told.empty()) text += constants_setter;
  if (lowered["names_its_file"].as_bool()) text += file_setter;
  if (lowered["solves_odes"].as_bool()) text += ode_setters;
  text += "}\n";

  RecipeValue source = RecipeValue::list();
  source.push_back(text, "text");
  source.push_back(types, "types");
  source.push_back(RecipeValue(told), "constants");
  source.push_back(foreign.functions, "foreign");
  return source;
}

}
