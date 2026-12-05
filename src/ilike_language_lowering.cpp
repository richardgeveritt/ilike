// Lowering the ilike language (dev/ilike-language.md; dev/plan.md 3.14, I3b):
// from the syntax trees of the files of a recipe to the recipe the engine
// reads — the same tree the old parser makes — with each user function
// marked by a placeholder {ilike_function, role} for the binding to compile
// and replace by the compiled function (role: the old block name, which fixes
// the function's signature). Small functions that the old format had users
// write (the name of a data variable, a list of factor numbers, literal data)
// are generated here as C++ code.

#include <functional>
#include <algorithm>
#include <RcppArmadillo.h>

#include <cctype>
#include <cmath>
#include <array>
#include <deque>
#include <map>
#include <set>
#include <sstream>

#include "ilike_language.h"
#include "builtin_registry.h"

namespace ilike
{

namespace
{

std::string number_text(double value)
{
  if (std::isinf(value))
    return value > 0 ? "std::numeric_limits<double>::infinity()" : "-std::numeric_limits<double>::infinity()";
  std::ostringstream out;
  out.precision(17);
  out << value;
  return out.str();
}

std::string quoted(const std::string &text)
{
  std::string output = "\"";
  for (char c : text)
  {
    if (c == '"' || c == '\\')
      output.push_back('\\');
    output.push_back(c);
  }
  return output + "\"";
}

bool role_exists(const std::string &name, BuiltinRole role)
{
  for (const Builtin &entry : builtin_registry())
  {
    std::string a = entry.name, b = name;
    if (a.size() != b.size())
      continue;
    bool same = true;
    for (size_t i = 0; i < a.size(); ++i)
      if (std::tolower((unsigned char)a[i]) != std::tolower((unsigned char)b[i]))
        same = false;
    if (same && entry.has_role(role))
      return true;
  }
  return false;
}

class Lowering
{

public:

  explicit Lowering(const RecipeValue &trees_in) : trees(trees_in)
  {
    this->recipe = RecipeValue::list();
    this->data = RecipeValue::list();
    this->algorithms = RecipeValue::list();
    this->constants = RecipeValue::list();
  }

  // values given for constants when compiling (compile(model_parameter_list)),
  // for what must be known then (the elements of moves on elements)
  void set_constant_values(const RecipeValue &values) { this->constant_values = values; }

  RecipeValue run()
  {
    // the C++ code first, so that references to it can be checked
    for (size_t t = 0; t < this->trees.size(); ++t)
    {
      const RecipeValue &sections = this->trees[t]["sections"];
      for (size_t s = 0; s < sections.size(); ++s)
      {
        const RecipeValue &section = sections[s];
        std::string kind = section["section"].as_string();
        if (kind == "cpp")
          this->user_code += section["code"].as_string() + "\n";
      }
    }

    // the imports, so that the model may refer to them wherever they are
    for (size_t t = 0; t < this->trees.size(); ++t)
    {
      this->file = this->trees[t]["file"].as_string();
      const RecipeValue &sections = this->trees[t]["sections"];
      for (size_t s = 0; s < sections.size(); ++s)
        if (sections[s]["section"].as_string() == "import")
        {
          std::string alias = sections[s]["alias"].as_string();
          std::string path = sections[s]["path"].as_string();
          if (this->modules.count(alias) || (this->foreign_languages.count(alias) && alias != "r" && alias != "py" && alias != "jl"))
            this->error(sections[s], "\"" + alias + "\" is imported more than once.");
          std::string extension = path.substr(path.find_last_of('.') == std::string::npos ? path.size() : path.find_last_of('.') + 1);
          std::string language = (extension == "R" || extension == "r") ? "r" : (extension == "py") ? "py" : (extension == "jl") ? "jl" : "";
          if (!language.empty())
          {
            // a file of functions in another language, used as alias::f
            this->foreign_languages[alias] = language;
            RecipeValue file_entry = RecipeValue::list();
            file_entry.push_back(RecipeValue(language), "language");
            file_entry.push_back(RecipeValue(path), "path");
            file_entry.push_back(RecipeValue(this->file), "importer");
            this->foreign_files.push_back(file_entry);
          }
          else
            this->modules[alias] = std::make_pair(path, this->file);
        }
    }

    // "." in names: only in expressions in R (now that the imports' languages are known)
    for (size_t t = 0; t < this->trees.size(); ++t)
    {
      this->file = this->trees[t]["file"].as_string();
      this->check_dotted_names(this->trees[t]["sections"]);
    }

    // the model (factors and their names) before the algorithms, which
    // refer to factors by name
    // (constants and data first: calls to other languages need to know which
    // names are data and constants; then the model; then the algorithms)
    for (int pass = 0; pass < 3; ++pass)
    {
      // (AS2a) reparameterise statements rewritten, now that the constants
      // and data are known and before the model is lowered
      if (pass == 1)
      {
        this->rewrite_reparameterisations();
        // (R2c) integrate u with is(…, as = P): P's statements
        this->rewrite_points_variables();
      }
      for (size_t t = 0; t < this->trees.size(); ++t)
      {
        this->file = this->trees[t]["file"].as_string();
        const RecipeValue &sections = this->trees[t]["sections"];
        for (size_t s = 0; s < sections.size(); ++s)
        {
          const RecipeValue &section = sections[s];
          std::string kind = section["section"].as_string();
          if (pass == 0)
          {
            if (kind == "data")
              this->data_section(section);
            else if (kind == "constants")
              this->constants_section(section);
          }
          else if (pass == 1)
          {
            if (kind == "model")
            {
              if (!this->generation_decided)
                this->decide_generation();
              this->model_section(section);
            }
            else if (kind == "r" || kind == "py" || kind == "jl")
            {
              RecipeValue code_entry = RecipeValue::list();
              code_entry.push_back(RecipeValue(kind), "language");
              code_entry.push_back(section["code"], "code");
              this->foreign_code.push_back(code_entry);
            }
            else if (kind == "import")
              continue; // (read first)
            else if (kind == "parameters")
              this->parameters_section(section);
          }
          else if ((kind == "algorithm") && this->active_subspace_request.is_null())
            // (AS2a: the first lowering of = active_subspace(…) is the model in
            // theta, for the estimate; its moves name the new variables)
            this->algorithm_section(section);
        }
      }
      if (pass == 1)
      {
        this->finish_model_statements();
        this->finish_mfds();
        this->check_declarations();
      }
    }
    this->finish_data();

    if (this->data.size() > 0)
      this->recipe.push_back(this->data, "data");
    if (!this->factor_entries.empty())
    {
      RecipeValue factors = RecipeValue::list();
      for (const RecipeValue &factor : this->factor_entries)
        factors.push_back(factor);
      this->recipe.push_back(factors, "factor");
    }
    this->order_transitions();
    if (this->transitions.size() > 0)
      this->recipe.push_back(this->transitions, "transition_model");
    if (this->model_methods.size() > 0)
      this->recipe.push_back(this->model_methods, "method");
    if (this->mfds_entry.size() > 0)
      this->recipe.push_back(this->mfds_entry, "mfds");
    if (this->unnormalised_engines.size() > 0)
      this->recipe.push_back(this->unnormalised_engines, "unnormalised_engines");
    if (this->unnormalised_entries.size() > 0)
      this->recipe.push_back(this->unnormalised_entries, "unnormalised");
    {
      // (the parameters of normalising constants not known or estimated: IS
      // and SMC over them are refused; also those of distributions written in
      // C++ or as blocks, dev/plan.md 3.22 U4)
      std::vector<std::string> names;
      for (const auto &kv : this->normaliser_parameters)
        names.push_back(kv.first);
      if (!names.empty())
        this->recipe.push_back(RecipeValue(names), "unnormalised_parameters");
    }
    {
      // (dev/plan.md 3.22 U6, C314) the variables whose loops run to a model
      // indicator, padded to its largest value, with their indicators: the
      // results mark their entries after the indicator's value as missing
      std::vector<std::string> padded, indicators;
      for (const ModelStatement &st : this->model_statements)
      {
        if ((st.op != "~") || st.observed || (std::find(padded.begin(), padded.end(), st.variable) != padded.end()))
          continue;
        for (const ModelLoop &loop : st.loops)
          if ((kind_of(loop.to) == "name") && loop.to["namespace"].as_string().empty() &&
              (this->dimension_maximum(loop.to["name"].as_string()) > 0))
          {
            padded.push_back(st.variable);
            indicators.push_back(loop.to["name"].as_string());
            break;
          }
      }
      if (!padded.empty())
      {
        this->recipe.push_back(RecipeValue(padded), "padded_variables");
        this->recipe.push_back(RecipeValue(indicators), "padded_indicators");
      }
    }

    // (AS2a) the reparameterisation, for theta in the results
    if (!this->reparameterisation_info.is_null())
      this->recipe.push_back(this->reparameterisation_info, "reparameterisation");
    RecipeValue output = RecipeValue::list();
    output.push_back(this->recipe, "recipe");
    if (!this->active_subspace_request.is_null())
      output.push_back(this->active_subspace_request, "active_subspace_request");
    output.push_back(this->algorithms, "algorithms");
    output.push_back(this->constants, "constants");
    output.push_back(RecipeValue(this->declared_constants), "declared_constants");
    {
      // (IF1 (d), (e)) for the checks at run time: the declared parameters
      // (sizes as numbers, or names of constants given at run time) and the
      // constants' types
      RecipeValue types = RecipeValue::list();
      for (const auto &item : this->constant_types)
        types.push_back(RecipeValue(item.second), item.first);
      output.push_back(types, "constant_types");
      output.push_back(this->declarations_value(), "declarations");
    }
    output.push_back(RecipeValue(this->user_code), "user_code");
    std::string all_generated = this->generated_code;
    if (!this->model_code.empty())
      all_generated += this->model_header + this->model_code + this->deferred_node_code + this->deferred_function_code;
    all_generated += this->mfds_code;
    output.push_back(RecipeValue(all_generated), "generated_code");
    output.push_back(RecipeValue(std::vector<std::string>(this->model_constants_used.begin(), this->model_constants_used.end())),
                     "model_constants");
    output.push_back(RecipeValue(std::vector<std::string>(this->element_constants_used.begin(), this->element_constants_used.end())),
                     "element_constants");
    output.push_back(this->foreign_code, "foreign_code");
    output.push_back(this->foreign_files, "foreign_files");
    output.push_back(RecipeValue(this->uses_foreign), "uses_foreign");
    output.push_back(RecipeValue(this->element_file), "element_file");
    output.push_back(RecipeValue(this->notes), "notes");
    return output;
  }

private:

  RecipeValue trees;
  std::string file;
  std::string element_file; // the file named in the generated code's messages
  RecipeValue recipe;
  std::vector<RecipeValue> factor_entries;
  RecipeValue data;
  RecipeValue algorithms;
  RecipeValue constants;
  std::vector<std::string> declared_constants;
  // (IF1) the declarations of the parameters section: name, type, sizes,
  // constraints (checked against the model statements, and at run time)
  struct Declaration
  {
    std::string name, type;
    RecipeValue sizes, constraints, node;
  };
  std::vector<Declaration> declarations;
  std::map<std::string, std::string> constant_types; // (IF1 (e)) a constant's declared type
  std::map<std::string, Declaration> data_declarations; // (IF1 (d)) data declared with a type
  bool user_written_factors = false; // (a prior or factor written as a function: its variables are not known)
  std::vector<RecipeValue> declared_targets; // (the model section's top-level x ~ … statements)
  std::set<std::string> integrated_names;
  std::string user_code;
  std::string generated_code;
  std::map<std::string, size_t> factor_numbers;   // name -> 1, 2, ...
  std::set<std::string> defined_names;
  std::vector<std::pair<std::string, RecipeValue>> literal_data;
  RecipeValue transitions = RecipeValue::list();   // transition_model
  // (dev/algorithms/state-space.md ST1) each transition statement, kept until
  // the model section is read: its variable, the state variables whose new
  // value it reads (given = [...]), what a linear_gaussian matrix multiplies
  // (state = [...]), its declared reads, its recipe entry; checked and put in
  // an order respecting given by order_transitions()
  struct TransitionStatement
  {
    std::string variable;
    std::vector<std::string> given, state, reads;
    RecipeValue node, given_node, state_node, reads_node, entry;
    bool user_written = false; // (density(…): its draw may hold other variables)
  };
  std::vector<TransitionStatement> transition_statements;
  std::vector<std::pair<std::string, RecipeValue>> builtin_priors; // (ST1) v ~ dist(…) outside loops: variable, statement
  RecipeValue model_methods = RecipeValue::list(); // method entries of the model (ssm)
  std::map<std::string, std::pair<std::string, std::string>> modules; // alias -> (path, importing file)
  // functions in other languages (I5): namespace -> language, the code
  // sections and imported files to load, the names known to be data or
  // constants (for the translation of calls into R expressions)
  std::map<std::string, std::string> foreign_languages = {{"r", "r"}, {"py", "py"}, {"jl", "jl"}};
  RecipeValue foreign_code = RecipeValue::list();
  RecipeValue foreign_files = RecipeValue::list();
  std::set<std::string> data_names;
  std::set<std::string> constant_names;
  bool uses_foreign = false;

  // model statements (I4a)
  struct ModelLoop { std::string index; RecipeValue from; RecipeValue to; };
  struct ModelStatement
  {
    std::string op;            // "~" or "<-"
    std::string variable;      // the target's name
    RecipeValue indices;       // the target's index expressions (a list; empty for none)
    RecipeValue value;         // the distribution call, or the expression
    std::vector<ModelLoop> loops;
    RecipeValue node;          // for messages
    bool observed = false;     // the target is data
    // (T1 stage a, C390) integrate u with conjugate: the variable u whose
    // closed form holds this term (the statement stays, for the sizes and
    // supports of its variables, but gives no density of its own)
    std::string conjugate;
  };
  std::vector<ModelStatement> model_statements;
  // (T1 stage a, C390) integrate u with conjugate: the variable, the statement
  // (for messages), and its family (dirichlet or norm), found when the model
  // statements are finished
  struct ConjugateIntegration
  {
    std::string variable;
    RecipeValue node;
    std::string family;
    // (T1 stage d) family pitman_yor: not an integration but z ~
    // dirichlet_process / pitman_yor's own density as a grouped plate (z
    // stays a parameter)
    bool partition() const { return family == "pitman_yor"; }
    // (T1 stage e) a normal–inverse-gamma pair: the variance's integration
    // has family "nig" and the mean as its partner; the mean's has family
    // "nig_mean" (no closed form of its own: its slot is removed)
    std::string partner;
    // integrate [mu, v] with conjugate: the other variables of the list
    std::vector<std::string> listed_with;
    bool nig_mean() const { return family == "nig_mean"; }
  };
  std::vector<ConjugateIntegration> conjugate_integrations;
  // (T1 stage d) the items of a partition prior: z[i] for i in 1..n, as a
  // statement in a loop (stable addresses)
  std::deque<ModelStatement> partition_items;
  std::set<std::string> conjugate_emptied; // (the data variables whose terms all went into a closed form)
  // (Route B, dev/algorithms/conditional-smc.md) a state-space model written
  // as model statements over a vector x — x[1] ~ μ; for (t in 2:T) x[t] ~
  // f(· | x[t − 1]); measurements for (t in 1:T) y[t] ~ g(· | x[t]) — for
  // conditional_smc(x, …): its statements, rewritten for the inner model
  // (x read as the state; each with a loop over the one time the filter is at)
  struct PathModel
  {
    std::string x;
    size_t T = 0;
    std::vector<std::string> names;  // (C404: the path variables, in the move's order)
    std::vector<ModelStatement> initials, transitions; // (one per variable, in the order they are drawn)
    std::vector<ModelStatement> measurements;
    std::set<std::string> reads; // (the parameters its statements read, x aside)
    double particles = 0.0;      // (conditional_smc's: the filter drawing a first path)
    std::string tables;          // (C401: the C++ tables of measurements at mapped times)
    bool block_differences = false; // (C403: conditional_smc(x, …, gradient = autodiff(finite_difference)))
    std::set<std::string> rows;     // (C405: the variables whose state is a row x[t, ], a vector)
    std::vector<ModelStatement> lagged; // (C406: measurements reading the previous state x[t - 1], a factor of their own)
    std::set<std::string> lagged_states; // (C406: the variables they read at t - 1)
  };
  std::vector<PathModel> path_models;
  // (C404) while a path model's statements are rewritten: its variables, and
  // those the statement being rewritten reads at its own time (the order of draws)
  std::set<std::string> path_vars;
  std::set<std::string> path_depends;
  std::set<std::string> path_rows; // (C405: those whose state is a row x[t, ])
  std::set<std::string> path_lagged; // (C406: while a measurement is rewritten, the variables it reads at t - 1)
  std::set<std::string> path_emptied; // (the factors, data variables or model_prior, left with no statement)
  // (C260) a state-space model's state variables (transition x = …), and
  // whether the file has time = ssm(…)
  std::set<std::string> state_names;
  bool state_space = false;
  bool generate = false;
  bool generation_decided = false;
  std::map<std::string, size_t> model_factor_position; // "model_prior" or a data variable -> factor entry
  // (dev/plan.md 3.21, step (b)) integrate u with is(…): the variable, the
  // method's call, the statement (for messages); its factor is named u
  struct Integration
  {
    std::string variable;
    RecipeValue method;
    RecipeValue node;
  };
  std::vector<Integration> integrations;
  std::set<std::string> integrated_variables;
  bool lowering_inner_algorithm = false; // (the moves of integrate u with smc(…))
  bool lowering_exchange = false;        // (dev/plan.md 3.22 U1: exchange(…) may change a normaliser's parameters)
  // (dev/plan.md 3.22 U3b) in the algorithm being lowered: the parameters
  // exchange moves change whose normaliser is estimated (sav), and those other
  // moves change (the two may not be mixed)
  std::set<std::string> exchange_estimated_parameters, estimated_parameters_moved_otherwise;
  RecipeValue constant_values;
  std::set<std::string> model_constants_used;
  std::set<std::string> element_constants_used; // (in moves on elements: values taken when compiling)
  // MFDS (dev/plan.md 3.16): the likelihood factors it can simulate, those
  // it cannot (with the reason), and the priors that are not Gaussian
  struct MfdsPart { std::string kind; RecipeValue call; std::string name; }; // kind: linear, nonlinear, sbi
  std::vector<MfdsPart> mfds_parts;
  std::vector<std::string> mfds_reasons;
  std::vector<std::string> mfds_prior_reasons;
  std::vector<std::string> mfds_log_variables; // simple lnorm/mvlnorm priors
  bool mfds_sbi_needs_direct = false;           // an sbi factor in another language, or with summaries
  RecipeValue mfds_entry = RecipeValue::list();
  std::string mfds_code;                         // emitted after the model's code
  // plates (I4b): the parameters numbered for the plates' lists of reads, and
  // the parameters each generated factor reads (by factor number)
  std::map<std::string, size_t> plate_variable_ids;
  std::vector<std::string> plate_variable_names;
  std::map<size_t, std::set<std::string>> generated_factor_reads;
  std::string model_header;            // static literal data
  std::string model_code;              // helpers and declarations
  std::string deferred_node_code;      // deterministic nodes
  std::string deferred_function_code;  // the factors' functions
  // (C376) the matrices of Gaussian models written as expressions, with the
  // parameters each read when lowered (checked again once the model is known)
  std::vector<std::pair<RecipeValue, std::set<std::string>>> gaussian_expressions;
  // (C380) the means of nonlinear_gaussian written as expressions (which read the state)
  std::vector<std::pair<RecipeValue, std::set<std::string>>> gaussian_mean_expressions;
  bool data_function = false;
  size_t generated_count = 0;
  // gradient = autodiff (dev/plan.md 3.10): the factors whose gradients are
  // finite differences, and the notes compile() prints
  // unnormalised distributions (dev/plan.md 3.20, S3): the statements, and
  // the parameters their normalisers depend on (parameter -> the variable
  // whose distribution it is a parameter of)
  struct UnnormalisedStatement
  {
    std::string variable, kind, factor;
    std::vector<std::string> normaliser;
    // (dev/plan.md 3.22 U1) its generated functions, for the exchange move,
    // and whether its normaliser is estimated (normaliser = sav(…))
    std::string sweep, exact, potential;
    std::string reverse_sweep;   // (the sites in reverse order: with sweep, a reversible kernel, for annealed exchange)
    bool estimated = false;
    // (dev/plan.md 3.22 U3b) replicates = R: x is R independent fields (R x n)
    double replicates = 1.0;
    // (dev/plan.md 3.22 U4) the sweeps a draw by sweeps makes by default, and
    // d log gamma/d beta (for gradient = estimate and ABC/SL summaries)
    double default_sweeps = 100.0;
    std::string statistic;
    // (dev/plan.md 3.22 U1b) gradient = estimate(…): the factor x_log_normaliser
    bool gradient_estimated = false;
  };
  std::vector<UnnormalisedStatement> unnormalised;
  // (dev/plan.md 3.22 U4) distributions written as a block: x ~ unnormalised(…) { … },
  // whose inner models (unnormalised_engines) the general engine runs
  std::vector<std::string> block_variables;
  // (dev/plan.md 3.22 U4 step 2b) blocks whose base measure is given by domain
  // declarations (x[i] in {0, 1}): the domain, the declarations, and the terms
  // that read one element, which make the base measure the independence model
  struct DeclaredBlock
  {
    std::string x;
    std::vector<double> domain;
    std::vector<ModelStatement> declarations;
    std::vector<ModelStatement> unary;
    size_t factor_position = 0;
  };
  std::vector<DeclaredBlock> declared_blocks;
  std::map<std::string, std::set<std::string>> generated_reads_pending;
  RecipeValue unnormalised_engines = RecipeValue::list();
  std::map<std::string, std::string> normaliser_parameters;
  RecipeValue unnormalised_entries = RecipeValue::list();
  std::vector<std::string> finite_difference_gradients;
  bool transition_unseeded_emitted = false; // (C375)
  bool finite_difference_helper_emitted = false;
  std::map<std::string, std::string> template_log_wrappers; // "f prior"/"f likelihood" -> double instance

  std::vector<std::string> notes;

  // --- messages ------------------------------------------------------------------

  [[noreturn]] void error(const RecipeValue &node, const std::string &message) const
  {
    std::string where = this->file;
    if (node.is_list() && node.contains("line"))
      where = where + ":" + std::to_string(node["line"].as_int()) + ":" + std::to_string(node["column"].as_int());
    Rcpp::stop(where + ": " + message);
  }

  // --- expressions ---------------------------------------------------------------

  // loops are model statements: the parser reads them anywhere, the other sections refuse them here
  void refuse_loop(const RecipeValue &statement, const std::string &section) const
  {
    if (statement.contains("keyword") && statement["keyword"].as_string() == "for")
      this->error(statement, "loops (for) are only allowed in the model section, not in " + section + ".");
    std::string op = statement.contains("operator") ? statement["operator"].as_string() : "";
    if (op == "+=" || op == "<-")
      this->error(statement, "\"" + op + "\" is only allowed in the model section, not in " + section + ".");
  }

  static std::string kind_of(const RecipeValue &expression)
  {
    return expression.is_list() && expression.contains("expression") ? expression["expression"].as_string() : "";
  }

  bool is_function_reference(const RecipeValue &expression) const
  {
    return kind_of(expression) == "name" && !expression["namespace"].as_string().empty() &&
           expression["namespace"].as_string() != "ilike";
  }

  // the name of a C++ function referred to as cpp::f (checked to be defined)
  std::string cpp_function(const RecipeValue &expression, const std::string &what)
  {
    if (kind_of(expression) != "name" || expression["namespace"].as_string().empty())
      this->error(expression, what + " must be a function, written cpp::name.");
    std::string name_space = expression["namespace"].as_string();
    if (name_space != "cpp")
      this->error(expression, "unknown namespace \"" + name_space + "\" (functions are written cpp::name).");
    std::string name = expression["name"].as_string();
    if (find_cpp_function_signature(this->user_code, name).empty())
      this->error(expression, "cpp::" + name + " is not defined in a cpp section.");
    return name;
  }

  RecipeValue placeholder(const std::string &function, const std::string &role) const
  {
    RecipeValue output = RecipeValue::list();
    output.push_back(RecipeValue(function), "ilike_function");
    output.push_back(RecipeValue(role), "role");
    return output;
  }

  // --- functions in other languages (I5) ------------------------------------------

  // the call (or name) an expression is built on, through $ and [ ]: the
  // r::f(…) of r::f(…)$y[1]
  static const RecipeValue &foreign_base(const RecipeValue &expression)
  {
    const RecipeValue *current = &expression;
    while (kind_of(*current) == "member" || kind_of(*current) == "index")
      current = &(*current)["target"];
    return *current;
  }

  // TRUE for r::f, py::f, jl::f, alias::f (of an imported file), a call to
  // one, or $ / [ ] applied to such a call (r::read.csv("y.csv")$y)
  bool is_foreign(const RecipeValue &expression) const
  {
    const RecipeValue &base = foreign_base(expression);
    std::string kind = kind_of(base);
    if (kind != "name" && kind != "call")
      return false;
    if (kind == "name" && &base != &expression)
      return false; // (r::f$y: $ needs a call)
    std::string name_space = base["namespace"].as_string();
    return !name_space.empty() && name_space != "cpp" && name_space != "ilike" && this->foreign_languages.count(name_space);
  }

  // names may contain "." only in expressions in R (r::read.csv, or a call
  // through an alias of an imported .R file), as R allows; elsewhere (C++,
  // Python, Julia, ilike's own names) it is an error
  void check_dotted_names(const RecipeValue &node) const
  {
    if (!node.is_list())
      return;
    const RecipeValue &base = foreign_base(node);
    std::string kind = kind_of(base);
    if ((kind == "call" || kind == "name") && !base["namespace"].as_string().empty())
    {
      auto found = this->foreign_languages.find(base["namespace"].as_string());
      if (found != this->foreign_languages.end() && found->second == "r")
        return;
    }
    static const std::vector<std::string> fields = {"name", "function", "index", "alias", "keyword"};
    // (R2a) s.active and s.inactive: a block of an algorithm's subspace (the
    // lowering checks that s is one)
    auto subspace_block = [](const std::string &text) {
      size_t dot = text.find('.');
      if ((dot == std::string::npos) || (dot == 0) || (text.find('.', dot + 1) != std::string::npos))
        return false;
      const std::string block = text.substr(dot + 1);
      return (block == "active") || (block == "inactive");
    };
    if ((kind_of(node) == "name") && node["namespace"].as_string().empty() && subspace_block(node["name"].as_string()))
      return;
    for (const std::string &field : fields)
      if (node.contains(field) && node[field].is_string() && node[field].as_string().find('.') != std::string::npos)
        this->error(node, "\"" + node[field].as_string() + "\": names cannot contain \".\" (except in calls to R, e.g. r::read.csv).");
    std::vector<std::string> keys = node.names();
    for (size_t k = 0; k < node.size(); ++k)
    {
      if (k < keys.size() && keys[k].find('.') != std::string::npos)
        this->error(node, "\"" + keys[k] + "\": names cannot contain \".\" (except in calls to R, e.g. r::read.csv).");
      this->check_dotted_names(node[k]);
    }
  }

  // a function: cpp::f, or a function (or call) in another language
  bool is_function_value(const RecipeValue &expression) const
  {
    return this->is_function_reference(expression) || this->is_foreign(expression);
  }

  // the arguments with which a function in another language is called when
  // it is given without them (r::f): the simplest form of each role, as in
  // the old format's R expressions
  static std::string default_arguments(const std::string &role)
  {
    static const std::map<std::string, std::string> table = {
      {"data", ""}, {"evaluate_log_prior", "parameters"}, {"simulate_prior", ""},
      {"evaluate_gradient_log_prior", "variable, parameters"},
      {"evaluate_second_gradient_log_prior", "variable1, variable2, parameters"},
      {"evaluate_log_likelihood", "parameters, data"},
      {"evaluate_gradient_log_likelihood", "variable, parameters, data"},
      {"evaluate_second_gradient_log_likelihood", "variable1, variable2, parameters, data"},
      {"simulate_data_model", "parameters"}, {"summary_statistics", "data"},
      {"simulate_m_proposal", "parameters"}, {"simulate_mh_proposal", "parameters"},
      {"simulate_unadjusted_proposal", "parameters"},
      {"evaluate_log_mh_proposal", "proposed_parameters, parameters"},
      {"simulate_imh_proposal", ""}, {"evaluate_log_imh_proposal", "proposed_parameters"},
      {"simulate_is_proposal", ""}, {"evaluate_log_is_proposal", "proposed_parameters"},
      {"simulate_transition_model", "parameters"},
      {"evaluate_log_transition_model", "proposed_parameters, parameters"},
      {"simulate_transition_proposal", "parameters, data"},
      {"evaluate_log_transition_proposal", "proposed_parameters, parameters, data"},
      {"nonlinear_gaussian_data_function", "parameters"}, {"nonlinear_gaussian_transition_function", "parameters"},
      {"linear_gaussian_data_matrix", "parameters"}, {"linear_gaussian_data_covariance", "parameters"},
      {"linear_gaussian_transition_matrix", "parameters"}, {"linear_gaussian_transition_covariance", "parameters"},
      {"nonlinear_gaussian_data_covariance", "parameters"}, {"nonlinear_gaussian_transition_covariance", "parameters"},
      {"mcmc_weights", ""}};
    auto found = table.find(role);
    return found == table.end() ? std::string("") : found->second;
  }

  static std::string r_number(double value)
  {
    if (std::isnan(value)) return "NaN";
    if (std::isinf(value)) return value > 0 ? "Inf" : "-Inf";
    std::ostringstream out;
    out.precision(17);
    out << value;
    return out.str();
  }

  // an expression as R code, for the R binding (which runs Python and Julia
  // functions through R): a bare name is a parameter (parameters$name),
  // unless it is a data variable (data$name), a constant, or one of the
  // objects a role passes (parameters, data, proposed_parameters,
  // proposal_parameters, variable, variable1, variable2); calls inside are
  // calls in that language
  std::string r_text(const RecipeValue &expression) const
  {
    static const std::set<std::string> special = {"parameters", "data", "proposed_parameters", "proposal_parameters",
                                                  "variable", "variable1", "variable2"};
    std::string kind = kind_of(expression);
    if (kind == "number")
    {
      if (expression.contains("integer"))
        return r_number(expression["value"].as_double()) + "L";
      return r_number(expression["value"].as_double());
    }
    if (kind == "string")
      return quoted(expression["value"].as_string());
    if (kind == "logical")
      return expression["value"].as_bool() ? "TRUE" : "FALSE";
    if (kind == "name")
    {
      std::string name = expression["name"].as_string();
      if (!expression["namespace"].as_string().empty())
        return name;
      if (special.count(name) || this->constant_names.count(name))
        return name;
      if (this->data_names.count(name))
        return "data$" + name;
      return "parameters$" + name;
    }
    if (kind == "member")
    {
      // parameters$theta, data$y: the objects of the role (the binding reads
      // these as its arguments); otherwise a member of a value in R, written
      // [["y"]] so that the binding does not take y for a variable
      const RecipeValue &target = expression["target"];
      if (kind_of(target) == "name" && target["namespace"].as_string().empty() &&
          special.count(target["name"].as_string()))
        return this->r_text(target) + "$" + expression["name"].as_string();
      return this->r_text(target) + "[[" + quoted(expression["name"].as_string()) + "]]";
    }
    if (kind == "call")
    {
      const RecipeValue &arguments = expression["arguments"];
      std::vector<std::string> keys = arguments.names();
      std::string text = expression["function"].as_string() + "(";
      for (size_t k = 0; k < arguments.size(); ++k)
        text += (k ? ", " : "") + ((k < keys.size() && !keys[k].empty()) ? keys[k] + " = " : std::string("")) +
                this->r_text(arguments[k]);
      return text + ")";
    }
    if (kind == "vector")
    {
      const RecipeValue &elements = expression["elements"];
      std::string text = "c(";
      for (size_t k = 0; k < elements.size(); ++k)
        text += (k ? ", " : "") + this->r_text(elements[k]);
      return text + ")";
    }
    if (kind == "index")
    {
      const RecipeValue &indices = expression["indices"];
      std::string text = this->r_text(expression["target"]) + "[";
      for (size_t k = 0; k < indices.size(); ++k)
        text += (k ? ", " : "") + this->r_text(indices[k]);
      return text + "]";
    }
    if (kind == "binary")
      return "(" + this->r_text(expression["left"]) + " " + expression["operator"].as_string() + " " +
             this->r_text(expression["right"]) + ")";
    if (kind == "unary")
      return "(-" + this->r_text(expression["operand"]) + ")";
    this->error(expression, "this cannot be passed to a function in another language.");
  }

  // a function in another language used in a role: {ilike_foreign: language,
  // expression (R code calling it), role, output (the variable a data
  // function gives, or "")}; the R binding generates its C++ wrapper
  RecipeValue foreign_placeholder(const RecipeValue &expression, const std::string &role, const std::string &output)
  {
    if (role.compare(0, 6, "adapt_") == 0 || role.find("factor_index") != std::string::npos)
      this->error(expression, "this function must be written in C++ (cpp::f).");
    std::string language = this->foreign_languages.at(foreign_base(expression)["namespace"].as_string());
    std::string text;
    if (kind_of(expression) == "name")
      text = expression["name"].as_string() + "(" + default_arguments(role) + ")";
    else
      text = this->r_text(expression);
    this->uses_foreign = true;
    RecipeValue output_value = RecipeValue::list();
    output_value.push_back(RecipeValue(language), "ilike_foreign");
    output_value.push_back(RecipeValue(text), "expression");
    output_value.push_back(RecipeValue(role), "role");
    output_value.push_back(RecipeValue(output), "output");
    return output_value;
  }

  // the placeholder of a function used in a role: C++ or another language
  RecipeValue function_placeholder(const RecipeValue &expression, const std::string &role, const std::string &what)
  {
    if (this->is_foreign(expression))
      return this->foreign_placeholder(expression, role, "");
    return this->placeholder(this->cpp_function(expression, what), role);
  }

  // the name of a built-in call (ilike:: accepted as a synonym)
  std::string builtin_name(const RecipeValue &call) const
  {
    std::string name_space = call["namespace"].as_string();
    if (!name_space.empty() && name_space != "ilike")
      this->error(call, name_space + "::" + call["function"].as_string() + " is not a built-in (built-ins are written without a prefix, or with ilike::).");
    return call["function"].as_string();
  }

  // a constant numeric expression, folded; false if it is not one
  bool numeric(const RecipeValue &expression, arma::mat &value) const
  {
    std::string kind = kind_of(expression);
    if (kind == "number")
    {
      value = arma::mat(1, 1, arma::fill::value(expression["value"].as_double()));
      return true;
    }
    if (kind == "unary")
    {
      if (!this->numeric(expression["operand"], value))
        return false;
      value = -value;
      return true;
    }
    if (kind == "binary")
    {
      std::string op = expression["operator"].as_string();
      arma::mat left, right;
      if (!this->numeric(expression["left"], left) || !this->numeric(expression["right"], right))
        return false;
      if (op == ":")
      {
        if (left.n_elem != 1 || right.n_elem != 1)
          return false;
        double a = left(0), b = right(0);
        std::vector<double> values;
        if (a <= b)
          for (double x = a; x <= b + 1e-10; x += 1.0) values.push_back(x);
        else
          for (double x = a; x >= b - 1e-10; x -= 1.0) values.push_back(x);
        value = arma::mat(values.data(), values.size(), 1);
        return true;
      }
      if (op == "%*%")
      {
        // (C407) R's matrix product, the vector rules as ilike_model_promote's
        bool ta = false, tb = false;
        if (left.n_cols != right.n_rows)
        {
          if ((left.n_cols == 1) && (left.n_rows == right.n_rows))
            ta = true;
          else if ((right.n_cols == 1) && (left.n_cols == 1))
            tb = true;
          else
            this->error(expression, "the two sides of %*% do not conform (" + std::to_string(left.n_rows) + " x " +
                        std::to_string(left.n_cols) + " and " + std::to_string(right.n_rows) + " x " + std::to_string(right.n_cols) + ").");
        }
        value = arma::mat((ta ? arma::mat(left.t()) : left)*(tb ? arma::mat(right.t()) : right));
        return true;
      }
      bool scalar_left = (left.n_elem == 1), scalar_right = (right.n_elem == 1);
      if (!scalar_left && !scalar_right && arma::size(left) != arma::size(right))
        this->error(expression, "the sizes of the two sides of \"" + op + "\" differ.");
      auto apply = [&](double a, double b) {
        if (op == "+") return a + b;
        if (op == "-") return a - b;
        if (op == "*") return a * b;
        if (op == "/") return a / b;
        return std::pow(a, b);
      };
      arma::mat shape = scalar_left ? right : left;
      value = arma::mat(arma::size(shape));
      for (arma::uword i = 0; i < value.n_elem; ++i)
        value(i) = apply(scalar_left ? left(0) : left(i), scalar_right ? right(0) : right(i));
      return true;
    }
    if (kind == "vector")
    {
      const RecipeValue &elements = expression["elements"];
      std::vector<arma::mat> items;
      for (size_t i = 0; i < elements.size(); ++i)
      {
        arma::mat item;
        if (!this->numeric(elements[i], item))
          return false;
        items.push_back(item);
      }
      if (items.empty())
      {
        value = arma::mat(0, 1);
        return true;
      }
      bool all_scalars = true, all_rows = true;
      for (const arma::mat &item : items)
      {
        if (item.n_elem != 1) all_scalars = false;
        if (!(item.n_cols == 1 && item.n_rows == items[0].n_rows && kind_of(elements[0]) == "vector")) all_rows = false;
      }
      if (all_scalars)
      {
        value = arma::mat(items.size(), 1);
        for (size_t i = 0; i < items.size(); ++i) value(i) = items[i](0);
        return true;
      }
      if (all_rows)
      {
        // [[a, b], [c, d]]: a matrix given by rows
        value = arma::mat(items.size(), items[0].n_rows);
        for (size_t i = 0; i < items.size(); ++i) value.row(i) = items[i].t();
        return true;
      }
      this->error(expression, "a vector of numbers, or a matrix given as rows of equal length, is needed.");
    }
    if (kind == "call" && call_is_helper(expression))
      return this->helper(expression, value);
    return false;
  }

  static bool call_is_helper(const RecipeValue &call)
  {
    std::string f = call["function"].as_string();
    return call["namespace"].as_string().empty() && (f == "seq" || f == "rep" || f == "diag" || f == "t" || f == "solve");
  }

  // seq(from, to, length = n | by = b), rep(x, n), diag(n) or diag(v)
  bool helper(const RecipeValue &call, arma::mat &value) const
  {
    std::string f = call["function"].as_string();
    const RecipeValue &arguments = call["arguments"];
    std::vector<std::string> keys = arguments.names();
    std::map<std::string, arma::mat> named;
    std::vector<arma::mat> positional;
    for (size_t i = 0; i < arguments.size(); ++i)
    {
      arma::mat v;
      if (!this->numeric(arguments[i], v))
        return false;
      if (i < keys.size() && !keys[i].empty()) named[keys[i]] = v; else positional.push_back(v);
    }
    if (f == "seq")
    {
      if (positional.size() < 2)
        this->error(call, "seq(from, to, length = n) or seq(from, to, by = b).");
      double from = positional[0](0), to = positional[1](0);
      std::vector<double> values;
      if (named.count("length") || named.count("length.out"))
      {
        double n = named.count("length") ? named["length"](0) : named["length.out"](0);
        if (n < 1 || n != std::floor(n))
          this->error(call, "seq: length must be a positive whole number.");
        for (double k = 0; k < n; ++k)
          values.push_back(n == 1 ? from : from + (to - from) * k / (n - 1));
      }
      else
      {
        double by = named.count("by") ? named["by"](0) : (positional.size() > 2 ? positional[2](0) : (to >= from ? 1.0 : -1.0));
        if (by == 0 || (to - from) * by < 0)
          this->error(call, "seq: the step does not lead from \"from\" to \"to\".");
        for (double x = from; (by > 0) ? x <= to + 1e-10 * std::fabs(by) : x >= to - 1e-10 * std::fabs(by); x += by)
          values.push_back(x);
      }
      value = arma::mat(values.data(), values.size(), 1);
      return true;
    }
    if (f == "rep")
    {
      if (positional.size() != 2 || positional[1].n_elem != 1)
        this->error(call, "rep(x, n).");
      value = arma::repmat(arma::vectorise(positional[0]), size_t(positional[1](0)), 1);
      return true;
    }
    // (M5a) t(A), R's transpose: a vector (a column) becomes a row
    if (f == "t")
    {
      if ((positional.size() != 1) || !named.empty())
        this->error(call, "t(A) takes one argument.");
      value = arma::mat(positional[0].t());
      return true;
    }
    // (M5b) solve(A, b), the solution of A x = b, and solve(A), the inverse
    if (f == "solve")
    {
      if (positional.empty() || (positional.size() > 2) || !named.empty())
        this->error(call, "solve(A, b) or solve(A).");
      const arma::mat &a = positional[0];
      if (a.n_rows != a.n_cols)
        this->error(call, "solve: A is " + std::to_string(a.n_rows) + " x " + std::to_string(a.n_cols) + ", not square.");
      if ((positional.size() == 2) && (positional[1].n_rows != a.n_rows))
        this->error(call, "solve: b has " + std::to_string(positional[1].n_rows) + " row(s), A " + std::to_string(a.n_rows) + ".");
      const arma::mat b = (positional.size() == 2) ? positional[1] : arma::mat(arma::eye(a.n_rows, a.n_rows));
      if ((arma::rcond(a) < 1e-14) || !arma::solve(value, a, b, arma::solve_opts::no_approx))
        this->error(call, "solve: A is singular.");
      return true;
    }
    // diag
    if (positional.size() != 1)
      this->error(call, "diag(n) or diag(v).");
    if (positional[0].n_elem == 1)
      value = arma::eye(size_t(positional[0](0)), size_t(positional[0](0)));
    else
      value = arma::diagmat(arma::vectorise(positional[0]));
    return true;
  }

  // the value of an argument: a number, vector or matrix (folded), a
  // logical, a string, or a name (of a constant or a variable)
  RecipeValue value_of(const RecipeValue &expression)
  {
    std::string kind = kind_of(expression);
    if (kind == "string")
      return RecipeValue(expression["value"].as_string());
    if (kind == "logical")
      return RecipeValue::logicals(std::vector<int>(1, expression["value"].as_bool() ? 1 : 0));
    if (kind == "name")
    {
      if (this->is_function_reference(expression))
        this->error(expression, "a function (" + expression["namespace"].as_string() + "::" +
                    expression["name"].as_string() + ") cannot be used here.");
      return RecipeValue(expression["name"].as_string());
    }
    arma::mat value;
    if (this->numeric(expression, value))
    {
      if (value.n_elem == 1 && kind != "vector")
        return RecipeValue(value(0));
      if (value.n_cols == 1 && !(kind == "vector" && kind_of(expression["elements"][0]) == "vector") &&
          !(kind == "call" && expression["function"].as_string() == "diag"))
        return RecipeValue(arma::conv_to<std::vector<double>>::from(arma::vectorise(value)));
      return RecipeValue(value);
    }
    if (kind == "binary" || kind == "unary")
      this->error(expression, "arithmetic is only available on numbers for now (not on constants or variables).");
    if (kind == "call")
      this->error(expression, "a call to " + expression["function"].as_string() + " cannot be used as a value here.");
    this->error(expression, "a value is needed here.");
  }

  // a list of variables [a, b, c] as the first argument of a move's built-in
  // proposal: the engine's stacked name "a;b;c" (C203, C205), the column
  // vector of their elements in that order
  std::string stacked_variable(const RecipeValue &list, const std::string &type)
  {
    const RecipeValue &elements = list["elements"];
    if (elements.size() == 0)
      this->error(list, type + ": the list of variables is empty.");
    std::string stacked;
    std::set<std::string> seen;
    for (size_t k = 0; k < elements.size(); ++k)
    {
      if (kind_of(elements[k]) != "name" || this->is_function_reference(elements[k]))
        this->error(elements[k], type + ": each element of the list is the name of a variable.");
      std::string name = elements[k]["name"].as_string();
      if (!seen.insert(name).second)
        this->error(elements[k], type + ": " + name + " appears twice in the list of variables.");
      stacked = stacked + (stacked.empty() ? "" : ";") + name;
    }
    return stacked;
  }

  // a built-in call as the old recipe's node {type, variables, parameters}:
  // the variable is the given one, or the first positional argument (or the
  // argument "variable"); with_variable = false for settings without one
  RecipeValue builtin_node(const RecipeValue &call, bool with_variable, const std::string &variable = "",
                           bool lists = false)
  {
    if (kind_of(call) != "call")
      this->error(call, "a built-in call is needed here (e.g. norm_rw(theta, 1)).");
    std::string type = this->builtin_name(call);
    const RecipeValue &arguments = call["arguments"];
    std::vector<std::string> keys = arguments.names();
    std::string the_variable = variable;
    bool variable_taken = !variable.empty() || !with_variable;
    RecipeValue parameters = RecipeValue::list();
    for (size_t i = 0; i < arguments.size(); ++i)
    {
      std::string key = (i < keys.size()) ? keys[i] : "";
      if (with_variable && variable.empty() && (key == "variable" || (key.empty() && !variable_taken)))
      {
        if (kind_of(arguments[i]) == "vector")
        {
          // several variables moved as one block (C203): the stacked name
          if (!lists)
            this->error(arguments[i], type + ": a list of variables can be moved together by the proposal of a move "
                        "(e.g. metropolis(mvnorm_rw([a, b], cov))), not here.");
          the_variable = this->stacked_variable(arguments[i], type);
          variable_taken = true;
          continue;
        }
        if (kind_of(arguments[i]) != "name" || this->is_function_reference(arguments[i]))
          this->error(arguments[i], type + ": the first argument is the name of a variable.");
        the_variable = arguments[i]["name"].as_string();
        variable_taken = true;
        continue;
      }
      parameters.push_back(this->value_of(arguments[i]), key);
    }
    if (with_variable && the_variable.empty())
      this->error(call, type + ": the variable is missing.");
    RecipeValue node = RecipeValue::list();
    node.push_back(RecipeValue(type), "type");
    if (with_variable)
      node.push_back(RecipeValue(the_variable), "variables");
    node.push_back(parameters, "parameters");
    return node;
  }

  // keyword arguments of a call by name, positional ones in order
  struct Arguments
  {
    std::vector<RecipeValue> positional;
    std::map<std::string, RecipeValue> named;
    bool has(const std::string &name) const { return named.count(name) > 0; }
  };

  Arguments split_arguments(const RecipeValue &call) const
  {
    Arguments output;
    const RecipeValue &arguments = call["arguments"];
    std::vector<std::string> keys = arguments.names();
    for (size_t i = 0; i < arguments.size(); ++i)
    {
      std::string key = (i < keys.size()) ? keys[i] : "";
      if (key.empty())
        output.positional.push_back(arguments[i]);
      else
        output.named[key] = arguments[i];
    }
    return output;
  }

  void allow_only(const RecipeValue &call, const Arguments &arguments, const std::set<std::string> &allowed,
                  size_t positional_allowed) const
  {
    for (const auto &kv : arguments.named)
      if (!allowed.count(kv.first))
      {
        std::string list;
        for (const std::string &a : allowed) list = list + (list.empty() ? "" : ", ") + a;
        this->error(kv.second, call["function"].as_string() + ": no argument called " + kv.first +
                    " (it takes " + list + ").");
      }
    if (arguments.positional.size() > positional_allowed)
      this->error(call, call["function"].as_string() + ": too many arguments without names.");
  }

  // --- generated functions ---------------------------------------------------------

  std::string generate_string_function(const std::string &value)
  {
    std::string name = "ilike_generated_string_" + std::to_string(++this->generated_count);
    this->generated_code += "std::string " + name + "()\n{\n  return " + quoted(value) + ";\n}\n\n";
    return name;
  }

  // [names] (or numbers) of factors as their numbers 1, 2, ...
  RecipeValue factor_numbers_of(const RecipeValue &expression)
  {
    arma::mat numbers;
    if (this->numeric(expression, numbers))
      return RecipeValue(arma::conv_to<std::vector<double>>::from(arma::vectorise(numbers)));
    std::vector<double> output;
    std::vector<RecipeValue> items;
    if (kind_of(expression) == "vector")
      for (size_t i = 0; i < expression["elements"].size(); ++i) items.push_back(expression["elements"][i]);
    else
      items.push_back(expression);
    for (const RecipeValue &item : items)
    {
      if (kind_of(item) != "name")
        this->error(item, "a list of factor names is needed (e.g. [lik, theta]).");
      auto found = this->factor_numbers.find(item["name"].as_string());
      if (found == this->factor_numbers.end())
        this->error(item, "no factor called " + item["name"].as_string() + ".");
      output.push_back(double(found->second));
    }
    return RecipeValue(output);
  }

  std::string generate_factor_index_numbers(const std::vector<size_t> &numbers)
  {
    std::string list;
    for (size_t n : numbers)
      list = list + (list.empty() ? "" : ", ") + std::to_string(n);
    std::string name = "ilike_generated_factor_index_" + std::to_string(++this->generated_count);
    this->generated_code += "NumericVector " + name + "()\n{\n  return NumericVector::create(" + list + ");\n}\n\n";
    return name;
  }

  // the factors a move on `variables` (a built-in proposal's, separated by ;
  // or ,) must evaluate: empty when that is every factor (or not known)
  std::vector<size_t> automatic_factor_index(const std::string &variables)
  {
    std::vector<size_t> numbers;
    if (variables.empty() || this->generated_factor_reads.empty())
      return numbers;
    std::set<std::string> moved;
    std::string current;
    for (char c : variables + ";")
    {
      if (c == ';' || c == ',')
      {
        if (!current.empty()) moved.insert(current);
        current.clear();
      }
      else if (c != ' ')
        current += c;
    }
    size_t total = this->factor_entries.size();
    for (size_t n = 1; n <= total; ++n)
    {
      auto found = this->generated_factor_reads.find(n);
      bool include = (found == this->generated_factor_reads.end());
      if (!include)
        for (const std::string &v : moved)
          if (found->second.count(v))
            include = true;
      if (include)
        numbers.push_back(n);
    }
    if (numbers.size() == total)
      numbers.clear();
    return numbers;
  }

  std::string generate_factor_index(const RecipeValue &names_expression)
  {
    std::vector<std::string> names;
    if (kind_of(names_expression) == "name")
      names.push_back(names_expression["name"].as_string());
    else if (kind_of(names_expression) == "vector")
    {
      const RecipeValue &elements = names_expression["elements"];
      for (size_t i = 0; i < elements.size(); ++i)
      {
        if (kind_of(elements[i]) != "name")
          this->error(elements[i], "a list of factor names is needed (e.g. [lik, theta]).");
        names.push_back(elements[i]["name"].as_string());
      }
    }
    else
      this->error(names_expression, "a list of factor names is needed (e.g. [lik, theta]).");
    std::string numbers;
    for (const std::string &n : names)
    {
      auto found = this->factor_numbers.find(n);
      if (found == this->factor_numbers.end())
      {
        std::string list;
        for (const auto &kv : this->factor_numbers) list = list + (list.empty() ? "" : ", ") + kv.first;
        this->error(names_expression, "no factor called " + n + " (factors: " + (list.empty() ? "none" : list) + ").");
      }
      numbers = numbers + (numbers.empty() ? "" : ", ") + std::to_string(found->second);
    }
    std::string name = "ilike_generated_factor_index_" + std::to_string(++this->generated_count);
    this->generated_code += "NumericVector " + name + "()\n{\n  return NumericVector::create(" + numbers + ");\n}\n\n";
    return name;
  }

  // --- sections --------------------------------------------------------------------

  void define(const RecipeValue &statement, const std::string &name)
  {
    if (this->defined_names.count(name))
      this->error(statement, "\"" + name + "\" is defined more than once.");
    this->defined_names.insert(name);
  }

  void add_factor(const RecipeValue &statement, const std::string &name, const RecipeValue &factor)
  {
    this->define(statement, name);
    this->factor_entries.push_back(factor);
    this->factor_numbers[name] = this->factor_entries.size();
  }

  void constants_section(const RecipeValue &section)
  {
    // ("constant": a constant of unstated type, as convert_ilike_file() writes
    // the old format's p1, p2, ...)
    static const std::set<std::string> types = {"real", "int", "integer", "logical", "string", "vector", "matrix", "constant"};
    const RecipeValue &statements = section["statements"];
    for (size_t i = 0; i < statements.size(); ++i)
    {
      const RecipeValue &statement = statements[i];
      this->refuse_loop(statement, "constants");
      std::string keyword = statement["keyword"].as_string();
      if (keyword.empty() && statement["operator"].as_string() != "=")
        this->error(statement, "a constant is declared as \"type name\" or \"type name = default\" (types: real, int, logical, string, vector, matrix, constant).");
      if (!keyword.empty() && !types.count(keyword))
        this->error(statement, "unknown type \"" + keyword + "\" (types: real, int, logical, string, vector, matrix).");
      if (kind_of(statement["target"]) != "name")
        this->error(statement, "a constant's name is needed.");
      std::string name = statement["target"]["name"].as_string();
      this->define(statement, name);
      this->declared_constants.push_back(name);
      this->constant_names.insert(name);
      this->constant_types[name] = (keyword == "integer") ? std::string("int") : (keyword.empty() ? std::string("constant") : keyword);
      if (statement["operator"].as_string() == "=")
        this->constants.push_back(this->value_of(statement["value"]), name);
    }
  }

  // (IF1, owner 2026-12-03) the parameters section holds declarations only,
  // "type name", with optional sizes and constraints: real<lower = 0> sigma,
  // vector[2] beta, matrix[n, k] B, int k, any tree. Anything else was ignored
  // without a word; it is now refused.
  void parameters_section(const RecipeValue &section)
  {
    static const std::set<std::string> types = {"real", "int", "integer", "vector", "matrix", "any"};
    const RecipeValue &statements = section["statements"];
    for (size_t i = 0; i < statements.size(); ++i)
    {
      const RecipeValue &statement = statements[i];
      this->refuse_loop(statement, "parameters");
      const std::string keyword = statement.contains("keyword") ? statement["keyword"].as_string() : std::string();
      if (!keyword.empty() && statement["operator"].as_string().empty() && !types.count(keyword))
        this->error(statement, "unknown type \"" + keyword + "\" for a parameter (types: real, int, vector, matrix, any).");
      if (keyword.empty() || !statement["operator"].as_string().empty())
        this->error(statement, "the parameters section holds declarations only, \"type name\" (types: real, int, vector, matrix, any; "
                    "e.g. real<lower = 0> sigma, vector[2] beta): statements such as distributions belong in the model section.");
      if (kind_of(statement["target"]) != "name")
        this->error(statement, "a parameter is declared as \"type name\", its sizes after the type (vector[2] beta, matrix[n, k] B).");
      Declaration d;
      d.name = statement["target"]["name"].as_string();
      d.type = (keyword == "integer") ? std::string("int") : keyword;
      d.sizes = statement["type_arguments"];
      d.constraints = statement["constraints"];
      d.node = statement;
      for (const Declaration &other : this->declarations)
        if (other.name == d.name)
          this->error(statement, d.name + " is declared twice.");
      if (this->data_names.count(d.name) || this->constant_names.count(d.name))
        this->error(statement, d.name + " is data or a constant, so it cannot be declared a parameter.");
      std::vector<std::string> keys = d.constraints.is_list() ? d.constraints.names() : std::vector<std::string>();
      for (const std::string &k : keys)
        if ((k != "lower") && (k != "upper"))
          this->error(statement, "the constraints of a parameter are lower = a and upper = b.");
      if ((d.type == "any") && !keys.empty())
        this->error(statement, "an any variable has no constraints.");
      size_t expected = (d.type == "vector") ? 1 : ((d.type == "matrix") ? 2 : 0);
      if (d.sizes.is_list() && (d.sizes.size() > 0) && (d.sizes.size() != expected))
        this->error(statement, d.type + (expected == 0 ? std::string(" takes no sizes") : (" takes " + std::to_string(expected) + " size(s)")) + ".");
      this->declarations.push_back(d);
    }
  }

  // (IF1 (d)) a declared size: a whole number known when compiling (value), or
  // the name of a constant given at run time (constant, value -1)
  bool declared_size(const RecipeValue &size, double &value, std::string &constant)
  {
    constant.clear();
    if (this->compile_time_number(size, value))
      return (value >= 0.0) && (value == std::floor(value));
    value = -1.0;
    if ((kind_of(size) == "name") && (!size.contains("namespace") || size["namespace"].as_string().empty()) &&
        this->constant_names.count(size["name"].as_string()))
    {
      constant = size["name"].as_string();
      return true;
    }
    return false;
  }

  // a declaration's sizes, checked: rows and cols (-1 where not stated or not
  // known when compiling; a vector's length is in rows)
  void declared_extent(const Declaration &d, double &rows, double &cols, bool &known)
  {
    rows = -1.0;
    cols = -1.0;
    known = true;
    if (!d.sizes.is_list())
      return;
    for (size_t k = 0; k < d.sizes.size(); ++k)
    {
      double value;
      std::string constant;
      if (!this->declared_size(d.sizes[k], value, constant))
        this->error(d.node, d.name + ": a size is a whole number or the name of a constant (vector[n] beta).");
      if (value < 0.0)
        known = false;
      (k == 0 ? rows : cols) = value;
    }
  }

  RecipeValue declarations_value()
  {
    const double inf = std::numeric_limits<double>::infinity();
    RecipeValue all = RecipeValue::list();
    for (const Declaration &d : this->declarations)
    {
      RecipeValue item = RecipeValue::list();
      item.push_back(RecipeValue(d.type), "type");
      RecipeValue sizes = RecipeValue::list();
      if (d.sizes.is_list())
        for (size_t k = 0; k < d.sizes.size(); ++k)
        {
          double value;
          std::string constant;
          this->declared_size(d.sizes[k], value, constant);
          sizes.push_back(constant.empty() ? RecipeValue(value) : RecipeValue(constant));
        }
      item.push_back(sizes, "sizes");
      double lower = -inf, upper = inf;
      if (d.constraints.is_list() && d.constraints.contains("lower"))
        this->compile_time_number(d.constraints["lower"], lower);
      if (d.constraints.is_list() && d.constraints.contains("upper"))
        this->compile_time_number(d.constraints["upper"], upper);
      item.push_back(RecipeValue(lower), "lower");
      item.push_back(RecipeValue(upper), "upper");
      all.push_back(item, d.name);
    }
    return all;
  }

  // (IF1 (d)) the check of a drawn point against the declarations, in the
  // generated prior (the sizes known when compiling)
  std::string declared_checks_code(const std::set<std::string> &variables)
  {
    std::string code;
    for (const Declaration &d : this->declarations)
    {
      if ((d.type == "any") || !variables.count(d.name))
        continue;
      double rows, cols;
      bool known;
      this->declared_extent(d, rows, cols, known);
      if (!known)
        continue;
      const double inf = std::numeric_limits<double>::infinity();
      double lower = -inf, upper = inf;
      if (d.constraints.is_list() && d.constraints.contains("lower"))
        this->compile_time_number(d.constraints["lower"], lower);
      if (d.constraints.is_list() && d.constraints.contains("upper"))
        this->compile_time_number(d.constraints["upper"], upper);
      auto num = [](double x) { return std::isinf(x) ? std::string(x > 0 ? "ilike_model_inf" : "-ilike_model_inf") : number_text(x); };
      code += "ilike_model_check_declared(parameters, " + quoted(d.name) + ", " + quoted(d.type) + ", " + num(rows) + ", " + num(cols) + ", " +
              num(lower) + ", " + num(upper) + ");\n";
    }
    return code;
  }

  // (IF1) the support of a distribution, where known when compiling
  bool support_of(const RecipeValue &call, double &lower, double &upper)
  {
    const double inf = std::numeric_limits<double>::infinity();
    if (kind_of(call) != "call")
      return false;
    const std::string f = call["function"].as_string();
    const RecipeValue &arguments = call["arguments"];
    static const std::set<std::string> real_line = {"norm", "t", "cauchy", "logis", "laplace", "mvnorm", "mvt"};
    static const std::set<std::string> positive = {"gamma", "lnorm", "exp", "invgamma", "halfnorm", "halfcauchy", "halft", "chisq", "weibull",
                                                   "pois", "negbinom", "geom", "binom"};
    if (real_line.count(f)) { lower = -inf; upper = inf; return true; }
    if (positive.count(f)) { lower = 0.0; upper = inf; return true; }
    if ((f == "beta") || (f == "bern") || (f == "dirichlet")) { lower = 0.0; upper = 1.0; return true; }
    if (f == "categorical") { lower = 1.0; upper = inf; return true; }
    if ((f == "unif") && (arguments.size() == 2))
      return this->compile_time_number(arguments[0], lower) && this->compile_time_number(arguments[1], upper);
    if ((f == "tnorm") && (arguments.size() == 4))
      return this->compile_time_number(arguments[2], lower) && this->compile_time_number(arguments[3], upper);
    return false;
  }

  static std::string bound_text(double x)
  {
    if (std::isinf(x)) return (x > 0) ? "Inf" : "-Inf";
    std::ostringstream text;
    text << x;
    return text.str();
  }

  // (IF1-Q1 (a), IF1-Q2 (a)) the declarations against the model statements:
  // a declared parameter is a variable of the model (unless a prior or factor
  // written as a function may hold it); its constraints contain the support of
  // its distribution. Declarations are optional, per variable.
  void check_declarations()
  {
    const double inf = std::numeric_limits<double>::infinity();
    for (const Declaration &d : this->declarations)
    {
      if (d.type == "any")
        continue;
      {
        double rows, cols;
        bool known;
        this->declared_extent(d, rows, cols, known); // (the sizes are checked here)
      }
      bool in_model = this->integrated_names.count(d.name) > 0;
      for (const ModelStatement &st : this->model_statements)
        if ((st.variable == d.name) && !st.observed)
          in_model = true;
      auto target_name = [](const RecipeValue &t) {
        return (kind_of(t) == "index") ? t["target"]["name"].as_string() : ((kind_of(t) == "name") ? t["name"].as_string() : std::string()); };
      for (const RecipeValue &st : this->declared_targets)
        if (target_name(st["target"]) == d.name)
          in_model = true;
      if (!in_model && !this->user_written_factors)
        this->error(d.node, d.name + " is declared but has no distribution in the model section.");
      double lower = -inf, upper = inf;
      if (d.constraints.is_list() && d.constraints.contains("lower") && !this->compile_time_number(d.constraints["lower"], lower))
        this->error(d.node, d.name + ": the lower bound must be a number or a constant known when compiling.");
      if (d.constraints.is_list() && d.constraints.contains("upper") && !this->compile_time_number(d.constraints["upper"], upper))
        this->error(d.node, d.name + ": the upper bound must be a number or a constant known when compiling.");
      if (!(lower < upper))
        this->error(d.node, d.name + ": the lower bound is not below the upper bound.");
      if (std::isinf(lower) && std::isinf(upper))
        continue;
      std::vector<std::pair<RecipeValue, RecipeValue>> distributions; // (statement, call)
      for (const ModelStatement &st : this->model_statements)
        if ((st.variable == d.name) && !st.observed && (st.op == "~"))
          distributions.push_back(std::make_pair(st.node, st.value));
      for (const RecipeValue &st : this->declared_targets)
        if ((target_name(st["target"]) == d.name) && !this->data_names.count(d.name))
          distributions.push_back(std::make_pair(st, st["value"]));
      for (const auto &item : distributions)
      {
        double a = 0.0, b = 0.0;
        if (!this->support_of(item.second, a, b))
          continue;
        if ((a < lower) || (b > upper))
          this->error(item.first, d.name + " is declared on [" + bound_text(lower) + ", " + bound_text(upper) + "], but its distribution " +
                      item.second["function"].as_string() + "(…) gives values on [" + bound_text(a) + ", " + bound_text(b) +
                      "]: give it a distribution on the declared range (e.g. halfnorm, gamma, or tnorm(m, s, a, b)), or change the "
                      "declaration (a declaration checks the model; it does not change it).");
      }
    }
  }

  void data_section(const RecipeValue &section)
  {
    const RecipeValue &statements = section["statements"];
    for (size_t i = 0; i < statements.size(); ++i)
    {
      const RecipeValue &statement = statements[i];
      this->refuse_loop(statement, "data");
      {
        // (IF1 (d)) a datum declared with a type, checked against literal data
        const std::string keyword = statement.contains("keyword") ? statement["keyword"].as_string() : std::string();
        if (((keyword == "real") || (keyword == "int") || (keyword == "integer") || (keyword == "vector") || (keyword == "matrix")) &&
            (kind_of(statement["target"]) == "name"))
        {
          Declaration d;
          d.name = statement["target"]["name"].as_string();
          d.type = (keyword == "integer") ? std::string("int") : keyword;
          d.sizes = statement["type_arguments"];
          d.node = statement;
          size_t expected = (d.type == "vector") ? 1 : ((d.type == "matrix") ? 2 : 0);
          if (d.sizes.is_list() && (d.sizes.size() > 0) && (d.sizes.size() != expected))
            this->error(statement, d.type + (expected == 0 ? std::string(" takes no sizes") : (" takes " + std::to_string(expected) + " size(s)")) + ".");
          this->data_declarations[d.name] = d;
        }
      }
      if (statement["operator"].as_string().empty())
      {
        // a declaration: the name is a data variable (for calls to other languages)
        if (kind_of(statement["target"]) == "name")
          this->data_names.insert(statement["target"]["name"].as_string());
        continue;
      }
      if (kind_of(statement["target"]) != "name")
        this->error(statement, "a data variable's name is needed.");
      std::string name = statement["target"]["name"].as_string();
      const RecipeValue &value = statement["value"];
      if (this->is_function_value(value))
      {
        // data = cpp::f / r::f(…) (all the data), or y = r::f(…) (one variable)
        bool foreign = this->is_foreign(value);
        if (name != "data" && !foreign)
          this->error(statement, "a C++ function giving the data is written \"data = cpp::f\" (it returns all the data).");
        if (this->data_function)
          this->error(statement, "only one function may give the data.");
        this->data_function = true;
        if (name != "data")
          this->data_names.insert(name);
        RecipeValue entry = RecipeValue::list();
        entry.push_back(foreign ? this->foreign_placeholder(value, "data", name == "data" ? "" : name)
                                : this->function_placeholder(value, "data", "the data"), "data");
        this->data.push_back(entry);
        continue;
      }
      this->data_names.insert(name);
      this->define(statement, name);
      arma::mat numbers;
      if (!this->numeric(value, numbers))
        this->error(value, "data are given by a function (data = cpp::f) or as numbers.");
      this->literal_data.push_back(std::make_pair(name, RecipeValue(numbers)));
    }
  }

  void finish_data()
  {
    // (IF1 (d)) literal data against their declared kinds and sizes
    for (const auto &item : this->literal_data)
    {
      auto found = this->data_declarations.find(item.first);
      if (found == this->data_declarations.end())
        continue;
      const Declaration &d = found->second;
      arma::mat value = item.second.as_matrix();
      double rows, cols;
      bool known;
      this->declared_extent(d, rows, cols, known);
      std::string size = std::to_string(value.n_rows) + " x " + std::to_string(value.n_cols);
      if (((d.type == "real") || (d.type == "int")) && (value.n_elem != 1))
        this->error(d.node, d.name + " is declared " + d.type + ", but its data have " + size + " values.");
      if ((d.type == "int") && arma::any(arma::vectorise(value) != arma::floor(arma::vectorise(value))))
        this->error(d.node, d.name + " is declared int, but its data are not whole numbers.");
      if ((d.type == "vector") && (value.n_rows != 1) && (value.n_cols != 1))
        this->error(d.node, d.name + " is declared a vector, but its data are a " + size + " matrix.");
      if ((d.type == "vector") && (rows >= 0.0) && (double(value.n_elem) != rows))
        this->error(d.node, d.name + " is declared vector[" + bound_text(rows) + "], but its data have " + std::to_string(value.n_elem) + " values.");
      if ((d.type == "matrix") && (((rows >= 0.0) && (double(value.n_rows) != rows)) || ((cols >= 0.0) && (double(value.n_cols) != cols))))
        this->error(d.node, d.name + " is declared matrix[" + (rows >= 0.0 ? bound_text(rows) : std::string("")) + ", " +
                    (cols >= 0.0 ? bound_text(cols) : std::string("")) + "], but its data are " + size + ".");
    }
    if (this->literal_data.empty())
      return;
    if (this->data_function)
      Rcpp::stop(this->file + ": the data are given either by a function (data = cpp::f) or as values, not both.");
    std::string name = "ilike_generated_data_" + std::to_string(++this->generated_count);
    std::string code = "Data " + name + "()\n{\n  Data data;\n";
    for (const auto &item : this->literal_data)
    {
      arma::mat value = item.second.as_matrix();
      code += "  {\n    arma::mat value(" + std::to_string(value.n_rows) + ", " + std::to_string(value.n_cols) + ");\n";
      for (arma::uword i = 0; i < value.n_elem; ++i)
        code += "    value(" + std::to_string(i) + ") = " + number_text(value(i)) + ";\n";
      code += "    data[" + quoted(item.first) + "] = value;\n  }\n";
    }
    code += "  return data;\n}\n\n";
    this->generated_code += code;
    RecipeValue entry = RecipeValue::list();
    entry.push_back(this->placeholder(name, "data"), "data");
    this->data.push_back(entry);
  }

  // the functions of a user-written factor: a bare function (the log
  // density), or density(log = …, simulate = …, gradient = …, second_gradient = …)
  // gradient = autodiff, autodiff(finite_difference) or autodiff(forward)
  // (dev/plan.md 3.10, S-5): the backend asked for ("auto" for the first), or
  // "" if the value is not autodiff
  std::string autodiff_backend(const RecipeValue &value) const
  {
    std::string kind = kind_of(value);
    if ((kind == "name") && value["namespace"].as_string().empty() && (value["name"].as_string() == "autodiff"))
      return "auto";
    if ((kind != "call") || !value["namespace"].as_string().empty() || (value["function"].as_string() != "autodiff"))
      return "";
    const RecipeValue &arguments = value["arguments"];
    std::vector<std::string> keys = arguments.names();
    if ((arguments.size() == 1) && (keys.empty() || keys[0].empty()) && (kind_of(arguments[0]) == "name") &&
        arguments[0]["namespace"].as_string().empty())
    {
      std::string backend = arguments[0]["name"].as_string();
      if ((backend == "finite_difference") || (backend == "forward") || (backend == "reverse"))
        return backend;
    }
    this->error(value, "autodiff takes no argument (compile() chooses how), or one of finite_difference, forward, reverse.");
    return ""; // (not reached)
  }

  // (C403) gradient = autodiff(finite_difference) on ssm(inner, path = x, …)
  // or on Route B's conditional_smc(x, …): the blocks of the complete-data
  // density with no exact gradient are differenced, by the user's choice
  // (the owner, 2026-12-03: never by default). Only that backend applies: the
  // blocks lacking a gradient are the ones no other method reaches.
  void check_block_differences(const RecipeValue &value, const std::string &who) const
  {
    const bool is_autodiff = (kind_of(value) == "name" || kind_of(value) == "call") && value["namespace"].as_string().empty() &&
                             ((kind_of(value) == "name") ? value["name"].as_string() : value["function"].as_string()) == "autodiff";
    if (!is_autodiff || (this->autodiff_backend(value) != "finite_difference"))
      this->error(value, who + ": gradient = autodiff(finite_difference) differences the parts of the complete-data density "
                  "that have no exact gradient (the only setting; parts with an exact gradient keep it).");
  }

  // central differences of a log density, emitted once into the generated
  // code: each element of the variable moved by h = ε^(1/3) max(1, |x|)
  // (the h balancing the truncation error, O(h²), against the rounding
  // error, O(ε/h)); the parameters are copied deeply, since a copy of
  // Parameters shares the variables' memory
  void emit_finite_difference_helper()
  {
    if (this->finite_difference_helper_emitted)
      return;
    this->finite_difference_helper_emitted = true;
    this->generated_code +=
      "template <class F>\n"
      "static arma::mat ilike_finite_difference_gradient(F f, const std::string &variable, const Parameters &parameters)\n"
      "{\n"
      "  Parameters moved = parameters.deep_copy();\n"
      "  arma::mat &x = moved[variable];\n"
      "  arma::mat gradient(x.n_rows, x.n_cols);\n"
      "  const double scale = std::cbrt(std::numeric_limits<double>::epsilon());\n"
      "  for (arma::uword k = 0; k < x.n_elem; ++k)\n"
      "  {\n"
      "    double value = x(k);\n"
      "    double h = scale * std::max(1.0, std::abs(value));\n"
      "    double up = value + h, down = value - h;\n"
      "    x(k) = up;\n"
      "    double f_up = f(moved);\n"
      "    x(k) = down;\n"
      "    double f_down = f(moved);\n"
      "    x(k) = value;\n"
      "    gradient(k) = (f_up - f_down) / (up - down); // (up - down: the step actually taken)\n"
      "  }\n"
      "  return gradient;\n"
      "}\n\n";
  }

  // the gradient function generated for gradient = autodiff (dev/plan.md
  // 3.10 stage 1): for now, central differences of the log density, always
  // in C++: of the user's function, or, for a log density in another
  // language, of the C++ wrapper the R binding generates for it (placeholder
  // {ilike_finite_difference, log: the log's placeholder, role}); either way
  // an ordinary gradient function, so the engine sees no difference
  // a log density written in C++ as a template on the number type,
  // template <class T> T f(const ParametersT<T> &parameters[, const Data &data])
  // (dev/plan.md 3.10 stage 2; ilike_autodiff.h)
  bool is_template_log(const RecipeValue &log)
  {
    if (this->is_foreign(log) || !this->is_function_reference(log))
      return false;
    std::string f = this->cpp_function(log, "log");
    return find_cpp_function_signature(this->user_code, f).find("ParametersT") != std::string::npos;
  }

  // the double instance of a templated log density, as the ordinary function
  // the log density's role takes; ParametersT<double> is a view on the
  // Parameters, so it costs what the function written with Parameters costs
  std::string template_log_wrapper(const RecipeValue &log, bool prior)
  {
    std::string f = this->cpp_function(log, "log");
    std::string key = f + (prior ? " prior" : " likelihood");
    auto found = this->template_log_wrappers.find(key);
    if (found != this->template_log_wrappers.end())
      return found->second;
    bool takes_data = find_cpp_function_signature(this->user_code, f).find("Data") != std::string::npos;
    std::string w = "ilike_generated_log_" + std::to_string(++this->generated_count);
    this->generated_code += "double " + w + "(const Parameters &parameters" + (prior ? "" : ", const Data &data") +
                            ")\n{\n  return ::" + f + "<double>(ParametersT<double>(parameters)" +
                            (takes_data ? ", data" : "") + ");\n}\n\n";
    this->template_log_wrappers[key] = w;
    return w;
  }

  // the placeholder of a log density: the function, or a templated
  // function's double instance
  RecipeValue log_placeholder(const RecipeValue &log, bool prior, const std::string &what)
  {
    std::string role = std::string("evaluate_log_") + (prior ? "prior" : "likelihood");
    if (this->is_template_log(log))
      return this->placeholder(this->template_log_wrapper(log, prior), role);
    return this->function_placeholder(log, role, what);
  }

  RecipeValue generated_gradient(const RecipeValue &where, const std::string &backend, Arguments &arguments, bool prior,
                                 const std::string &name)
  {
    std::string suffix = prior ? "prior" : "likelihood";
    if (!arguments.has("log"))
      this->error(where, "gradient = autodiff differentiates the log density, so the log density is needed too: "
                         "density(log = …, gradient = autodiff).");
    const RecipeValue &log = arguments.named["log"];
    bool template_log = this->is_template_log(log);
    if (((backend == "forward") || (backend == "reverse")) && !template_log)
      this->error(where, "autodiff(" + backend + ") needs the log density written in C++ as a template on the number type: "
                         "template <class T> T f(const ParametersT<T> &parameters, const Data &data) (see ilike_autodiff.h).");
    if (template_log && (backend != "finite_difference"))
    {
      // exact: forward mode (one Dual evaluation per element) or reverse mode
      // (one Var evaluation recorded on a tape, then one sweep back, whatever
      // the number of elements, but each operation costs more); by default
      // forward for fewer than 10 elements, reverse otherwise (C239: the two
      // took the same time at 10 elements on a logistic regression, forward
      // 3 times faster at 2, reverse 3.5 times faster at 50)
      std::string f = this->cpp_function(log, "log");
      bool takes_data = find_cpp_function_signature(this->user_code, f).find("Data") != std::string::npos;
      auto call = [&](const std::string &number) {
        return std::string(number == "Dual" ? "forward_gradient" : "reverse_gradient") + "([&](const ParametersT<" + number +
               "> &p) { return ::" + f + "<" + number + ">(p" + (takes_data ? ", data" : "") + "); }, variable, parameters)";
      };
      std::string body;
      if (backend == "forward")
        body = "  return " + call("Dual") + ";\n";
      else if (backend == "reverse")
        body = "  return " + call("Var") + ";\n";
      else
        body = "  if (parameters[variable].n_elem < 10)\n    return " + call("Dual") + ";\n  return " + call("Var") + ";\n";
      std::string g = "ilike_generated_gradient_" + std::to_string(++this->generated_count);
      this->generated_code += "arma::mat " + g + "(const std::string &variable, const Parameters &parameters" +
                              (prior ? "" : ", const Data &data") + ")\n{\n" + body + "}\n\n";
      return this->placeholder(g, "evaluate_gradient_log_" + suffix);
    }
    this->finite_difference_gradients.push_back(name);
    this->notes.push_back(std::string("The gradient of the ") + (prior ? "prior " : "factor ") + name +
                          " is computed by finite differences of its log density, so it is approximate: "
                          "metropolis_hastings moves using it stay exact, unadjusted moves refuse it" +
                          std::string(template_log || this->is_foreign(log) ? "." :
                                      " (a log density written in C++ as a template on the number type gets an exact gradient)."));
    this->emit_finite_difference_helper();
    if (this->is_foreign(log))
    {
      RecipeValue output = RecipeValue::list();
      output.push_back(RecipeValue(prior ? "prior" : "likelihood"), "ilike_finite_difference");
      output.push_back(this->foreign_placeholder(log, "evaluate_log_" + suffix, ""), "log");
      output.push_back(RecipeValue("evaluate_gradient_log_" + suffix), "role");
      return output;
    }
    // (a templated log density is differenced through its double instance)
    std::string f = template_log ? this->template_log_wrapper(log, prior) : this->cpp_function(log, "log");
    bool takes_data = template_log ? !prior : (find_cpp_function_signature(this->user_code, f).find("Data") != std::string::npos);
    std::string g = "ilike_generated_gradient_" + std::to_string(++this->generated_count);
    // (::f: the generated function's arguments must not hide the user's function)
    this->generated_code += "arma::mat " + g + "(const std::string &variable, const Parameters &parameters" +
                            (prior ? "" : ", const Data &data") + ")\n{\n" +
                            "  return ilike_finite_difference_gradient([&](const Parameters &p) { return (double)::" + f +
                            "(p" + (takes_data ? ", data" : "") + "); }, variable, parameters);\n}\n\n";
    return this->placeholder(g, "evaluate_gradient_log_" + suffix);
  }

  // (dev/algorithms/active-subspaces.md AS2d) a likelihood written in C++ in
  // a reparameterised model reads theta, which is a node there (A a + B i),
  // visible only to statements: its log density and gradient are called
  // through generated wrappers that add theta to the parameters, the
  // gradient by the chain rule (d/da = Aᵀ d/dtheta, d/di = Bᵀ d/dtheta)
  std::string reparameterised_theta_function()
  {
    const std::string name = "ilike_reparameterised_theta";
    if (this->reparameterised_theta_made)
      return name;
    const RecipeValue &info = this->reparameterisation_info;
    arma::mat A = info["A"].as_matrix(), B = info["B"].as_matrix();
    auto matrix_code = [](const std::string &symbol, const arma::mat &m) {
      std::string code = "static arma::mat " + symbol + "_make()\n{\n  arma::mat value(" + std::to_string(m.n_rows) + ", " +
                         std::to_string(m.n_cols) + ");\n";
      for (arma::uword k = 0; k < m.n_elem; ++k)
        code += "  value(" + std::to_string(k) + ") = " + r_number(m(k)) + ";\n";
      return code + "  return value;\n}\nstatic const arma::mat " + symbol + " = " + symbol + "_make();\n\n";
    };
    const std::string a = info["active"].as_string(), i = info["inactive"].as_string();
    this->deferred_function_code += matrix_code("ilike_reparameterised_A", A) + matrix_code("ilike_reparameterised_B", B) +
      "arma::mat " + name + "(const Parameters &parameters)\n{\n"
      "  return ilike_reparameterised_A * arma::vectorise(parameters[\"" + a + "\"]) + ilike_reparameterised_B * arma::vectorise(parameters[\"" + i + "\"]);\n}\n\n";
    this->reparameterised_theta_made = true;
    return name;
  }
  bool reparameterised_theta_made = false;

  RecipeValue reparameterised_factor(const RecipeValue &value, const RecipeValue &factor, const std::string &name)
  {
    const RecipeValue &info = this->reparameterisation_info;
    const std::string theta = info["variable"].as_string(), a = info["active"].as_string(), i = info["inactive"].as_string();
    const std::string why = "factor " + name + " in a model with reparameterise " + theta + ": ";
    // (AS5) it reads theta, so a and i: integrate a or i takes it in
    this->reparameterised_factor_names.push_back(name);
    RecipeValue out = RecipeValue::list();
    std::vector<std::string> keys = factor.names();
    for (size_t k = 0; k < factor.size(); ++k)
    {
      const std::string key = keys[k];
      const RecipeValue &entry = factor[k];
      if ((key != "evaluate_log_likelihood") && (key != "evaluate_gradient_log_likelihood"))
      {
        if (key == "evaluate_second_gradient_log_likelihood")
          this->error(value, why + "a second gradient is not available through the reparameterisation yet.");
        out.push_back(entry, key);
        continue;
      }
      if (!entry.is_list() || !entry.contains("ilike_function") || !entry.contains("role"))
        this->error(value, why + "its functions are called with " + theta + " added, which is available for C++ functions "
                           "(cpp::f), not for functions in other languages.");
      const std::string f = entry["ilike_function"].as_string();
      const std::string signature = find_cpp_function_signature(this->user_code, f);
      if (signature.empty() || (signature.find("ParametersT") != std::string::npos))
        this->error(value, why + (key == "evaluate_log_likelihood" ? "its log density" : "its gradient") +
                           " is called with " + theta + " added, which is available for a C++ function cpp::f (not a template on "
                           "the number type, nor gradient = autodiff): write the gradient as a C++ function, cpp::g.");
      const bool with_data = (signature.find("Data") != std::string::npos);
      const std::string thetaf = this->reparameterised_theta_function();
      const std::string wrapper = "ilike_reparameterised_" + f;
      if (!this->reparameterised_wrappers.count(wrapper))
      {
        std::string code;
        if (key == "evaluate_log_likelihood")
          code = "double " + wrapper + "(const Parameters &parameters, const Data &data)\n{\n"
                 "  Parameters with_theta = parameters;\n"
                 "  with_theta[\"" + theta + "\"] = " + thetaf + "(parameters);\n"
                 "  return " + f + "(with_theta" + (with_data ? ", data" : "") + ");\n}\n\n";
        else
          code = "arma::mat " + wrapper + "(const std::string &variable, const Parameters &parameters, const Data &data)\n{\n"
                 "  if (is_stacked_name(variable))\n  {\n"
                 "    std::vector<arma::mat> parts;\n"
                 "    arma::uword rows = 0;\n"
                 "    for (const std::string &v : split_stacked_name(variable))\n"
                 "    {\n      parts.push_back(arma::vectorise(" + wrapper + "(v, parameters, data)));\n      rows += parts.back().n_elem;\n    }\n"
                 "    arma::mat stacked(rows, 1);\n    arma::uword at = 0;\n"
                 "    for (const arma::mat &part : parts)\n    {\n      stacked.rows(at, at + part.n_elem - 1) = part;\n      at += part.n_elem;\n    }\n"
                 "    return stacked;\n  }\n"
                 "  Parameters with_theta = parameters;\n"
                 "  with_theta[\"" + theta + "\"] = " + thetaf + "(parameters);\n"
                 "  if (variable == \"" + a + "\")\n"
                 "    return ilike_reparameterised_A.t() * arma::vectorise(" + f + "(std::string(\"" + theta + "\"), with_theta" + (with_data ? ", data" : "") + "));\n"
                 "  if (variable == \"" + i + "\")\n"
                 "    return ilike_reparameterised_B.t() * arma::vectorise(" + f + "(std::string(\"" + theta + "\"), with_theta" + (with_data ? ", data" : "") + "));\n"
                 "  return " + f + "(variable, with_theta" + (with_data ? ", data" : "") + ");\n}\n\n";
        this->deferred_function_code += code;
        this->reparameterised_wrappers.insert(wrapper);
      }
      out.push_back(this->placeholder(wrapper, entry["role"].as_string()), key);
    }
    return out;
  }
  std::set<std::string> reparameterised_wrappers;
  std::vector<std::string> reparameterised_factor_names;   // (AS5) the likelihoods written as functions that read theta
  std::vector<std::string> function_likelihood_names;      // (AS5) every likelihood written as a function

  RecipeValue density_functions(const RecipeValue &value, bool prior, const std::string &name)
  {
    if (!prior)
      this->function_likelihood_names.push_back(name);
    // (AS2d) a likelihood in a reparameterised model: its functions see theta
    if (!prior && !this->reparameterisation_info.is_null())
      return this->reparameterised_factor(value, this->density_functions_as_written(value, prior, name), name);
    return this->density_functions_as_written(value, prior, name);
  }

  RecipeValue density_functions_as_written(const RecipeValue &value, bool prior, const std::string &name)
  {
    RecipeValue factor = RecipeValue::list();
    std::string suffix = prior ? "prior" : "likelihood";
    if (this->is_function_value(value))
    {
      factor.push_back(this->log_placeholder(value, prior, "the log density"), "evaluate_log_" + suffix);
      return factor;
    }
    if (kind_of(value) != "call" || value["function"].as_string() != "density")
      this->error(value, std::string("a ") + (prior ? "prior" : "factor") +
                  " is a function (cpp::f) or density(log = cpp::f, …).");
    Arguments arguments = this->split_arguments(value);
    std::set<std::string> allowed = {"log", "gradient", "second_gradient"};
    if (prior)
      allowed.insert("simulate");
    else
      allowed.insert("maximum"); // (dev/plan.md 3.21)
    this->allow_only(value, arguments, allowed, 0);
    if (arguments.has("log"))
      factor.push_back(this->log_placeholder(arguments.named["log"], prior, "log"), "evaluate_log_" + suffix);
    if (arguments.has("simulate"))
      factor.push_back(this->function_placeholder(arguments.named["simulate"], "simulate_prior", "simulate"),
                       "simulate_prior");
    // maximum = cpp::f: the log likelihood's largest value over the state, at
    // the data (a function with the log likelihood's arguments), so that a
    // particle filter can stop early (dev/plan.md 3.21)
    if (arguments.has("maximum"))
      factor.push_back(this->function_placeholder(arguments.named["maximum"], "evaluate_log_likelihood", "maximum"),
                       "maximum_log_likelihood");
    if (arguments.has("gradient"))
    {
      std::string backend = this->autodiff_backend(arguments.named["gradient"]);
      if (backend.empty())
        factor.push_back(this->function_placeholder(arguments.named["gradient"], "evaluate_gradient_log_" + suffix, "gradient"), "evaluate_gradient_log_" + suffix);
      else
        factor.push_back(this->generated_gradient(arguments.named["gradient"], backend, arguments, prior, name),
                         "evaluate_gradient_log_" + suffix);
    }
    if (arguments.has("second_gradient") && !this->autodiff_backend(arguments.named["second_gradient"]).empty())
      this->error(arguments.named["second_gradient"], "second_gradient = autodiff is not written yet.");
    if (arguments.has("second_gradient"))
      factor.push_back(this->function_placeholder(arguments.named["second_gradient"], "evaluate_second_gradient_log_" + suffix, "second_gradient"), "evaluate_second_gradient_log_" + suffix);
    if (factor.size() == 0)
      this->error(value, "density(…) needs at least one function.");
    return factor;
  }

  // --- reparameterise theta = A %*% a + B %*% i, or = active_subspace(…) ----
  // (dev/algorithms/active-subspaces.md AS2a) A rewrite of the parsed model
  // statements before they are lowered: theta's Gaussian prior is replaced by
  // the priors of the active variables a and inactive variables i,
  //   a ~ N(Aᵀμ, AᵀΣA),  i | a ~ N(Bᵀμ + K(a − Aᵀμ), BᵀΣB − K AᵀΣB),  K = BᵀΣA (AᵀΣA)⁻¹,
  // and theta becomes the deterministic node A a + B i. Since [A, B] is
  // orthonormal, p(a, i) = p(Aa + Bi) (no Jacobian), and the likelihood, read
  // at theta, is unchanged. Everything after (moves, integrate i,
  // conditional_smc(a), gradients through %*%) is the existing machinery.
  // With = active_subspace(…), A and B are found by compile() from the model
  // as written: a first lowering without the statement (the model in theta)
  // records the request; compile() estimates the subspace and lowers again
  // with A and B given (ilike_active_subspace_A, _B).
  RecipeValue reparameterisation_info;     // (for the results: theta from a and i)
  RecipeValue active_subspace_request;     // (the first lowering of = active_subspace(…))

  // a matrix known when compiling: numbers, helpers, a constant or literal
  // data by its name, or arithmetic on scalar constants
  bool compile_time_matrix(const RecipeValue &expression, arma::mat &value) const
  {
    if (this->numeric(expression, value))
      return true;
    if ((kind_of(expression) == "name") && expression["namespace"].as_string().empty())
    {
      const std::string name = expression["name"].as_string();
      for (const auto &item : this->literal_data)
        if (item.first == name)
        {
          value = item.second.as_matrix();
          return true;
        }
      if (this->constant_names.count(name))
      {
        const RecipeValue *given = NULL;
        if (this->constant_values.is_list() && this->constant_values.contains(name))
          given = &this->constant_values[name];
        else if (this->constants.contains(name))
          given = &this->constants[name];
        if ((given != NULL) && given->is_numeric())
        {
          value = given->as_matrix();
          return true;
        }
      }
      return false;
    }
    std::map<std::string, double> scalars;
    for (const std::string &constant : this->constant_names)
    {
      double number;
      if (this->constant_number(constant, number))
        scalars[constant] = number;
    }
    return this->numeric(substitute(expression, scalars), value);
  }

  static std::string matrix_text(const arma::mat &m)
  {
    std::string text = "[";
    for (arma::uword r = 0; r < m.n_rows; ++r)
    {
      if (r > 0) text += ", ";
      text += "[";
      for (arma::uword c = 0; c < m.n_cols; ++c)
        text += (c > 0 ? ", " : "") + r_number(m(r, c));
      text += "]";
    }
    return text + "]";
  }

  static std::string vector_text(const arma::mat &v)
  {
    std::string text = "[";
    for (arma::uword k = 0; k < v.n_elem; ++k)
      text += (k > 0 ? ", " : "") + r_number(v(k));
    return text + "]";
  }

  // theta's prior: theta ~ mvnorm(m, S), or for (j in 1:d) theta[j] ~ norm(m, s)
  // with m and s numbers or c[j] for a vector c known when compiling; its
  // mean and covariance, and where it is
  // (R2a) in quiet mode a prior that is not a Gaussian known when compiling
  // makes gaussian_prior_of return false instead of stopping
  bool gaussian_prior_quiet = false;
  struct GaussianPriorNotFound {};
  void gaussian_prior_fail(const RecipeValue &node, const std::string &message) const
  {
    if (this->gaussian_prior_quiet)
      throw GaussianPriorNotFound();
    this->error(node, message);
  }
  bool gaussian_prior_of(const RecipeValue &statement, const std::string &theta, arma::colvec &mu, arma::mat &sigma)
  {
    try
    {
      return this->gaussian_prior_of_or_fail(statement, theta, mu, sigma);
    }
    catch (const GaussianPriorNotFound &)
    {
      return false;
    }
  }
  bool gaussian_prior_of_or_fail(const RecipeValue &statement, const std::string &theta, arma::colvec &mu, arma::mat &sigma)
  {
    const std::string keyword = statement["keyword"].as_string();
    const std::string why = "reparameterise " + theta + ": " + theta + "'s prior is a Gaussian with arguments known when compiling: " +
                            theta + " ~ mvnorm(m, S), or for (j in 1:d) " + theta + "[j] ~ norm(m, s) (m, s numbers or c[j] for a vector c).";
    if (keyword.empty() && statement.contains("operator") && (statement["operator"].as_string() == "~") &&
        (kind_of(statement["target"]) == "name") && (statement["target"]["name"].as_string() == theta))
    {
      const RecipeValue &value = statement["value"];
      if ((kind_of(value) != "call") || (value["function"].as_string() != "mvnorm") || (value["arguments"].size() != 2))
        this->gaussian_prior_fail(statement, why);
      arma::mat m, s;
      if (!this->compile_time_matrix(value["arguments"][0], m) || !this->compile_time_matrix(value["arguments"][1], s))
        this->gaussian_prior_fail(statement, why);
      if ((s.n_rows != s.n_cols) || (m.n_elem != s.n_rows))
        this->gaussian_prior_fail(statement, "reparameterise " + theta + ": the mean and covariance of " + theta + "'s prior do not conform.");
      mu = arma::vectorise(m);
      sigma = s;
      return true;
    }
    if ((keyword == "for") && (statement["body"].size() == 1))
    {
      const RecipeValue &inner = statement["body"][0];
      if (!inner["keyword"].as_string().empty() || !inner.contains("operator") || (inner["operator"].as_string() != "~") ||
          (kind_of(inner["target"]) != "index") || (kind_of(inner["target"]["target"]) != "name") ||
          (inner["target"]["target"]["name"].as_string() != theta))
        return false;
      const std::string j = statement["index"].as_string();
      const RecipeValue &indices = inner["target"]["indices"];
      if ((indices.size() != 1) || (kind_of(indices[0]) != "name") || (indices[0]["name"].as_string() != j))
        this->gaussian_prior_fail(inner, why);
      arma::mat range;
      if (!this->compile_time_matrix(statement["range"], range) || (range.n_elem == 0))
        this->gaussian_prior_fail(statement, why);
      const size_t d = range.n_elem;
      for (size_t k = 0; k < d; ++k)
        if (range(k) != double(k + 1))
          this->gaussian_prior_fail(statement, "reparameterise " + theta + ": the loop of " + theta + "'s prior runs over 1:d.");
      const RecipeValue &value = inner["value"];
      if ((kind_of(value) != "call") || (value["function"].as_string() != "norm") || (value["arguments"].size() != 2))
        this->gaussian_prior_fail(inner, why);
      auto argument = [&](const RecipeValue &e, arma::colvec &out) {
        arma::mat number;
        if (this->compile_time_matrix(e, number) && (number.n_elem == 1))
        {
          out = arma::colvec(d, arma::fill::value(number(0)));
          return;
        }
        if ((kind_of(e) == "index") && (kind_of(e["target"]) == "name") && (e["indices"].size() == 1) &&
            (kind_of(e["indices"][0]) == "name") && (e["indices"][0]["name"].as_string() == j) &&
            this->compile_time_matrix(e["target"], number) && (number.n_elem == d))
        {
          out = arma::vectorise(number);
          return;
        }
        this->gaussian_prior_fail(e, why);
      };
      arma::colvec sd;
      argument(value["arguments"][0], mu);
      argument(value["arguments"][1], sd);
      if (!(sd.min() > 0.0))
        this->gaussian_prior_fail(inner, "reparameterise " + theta + ": the standard deviations of " + theta + "'s prior are positive.");
      sigma = arma::diagmat(arma::square(sd));
      return true;
    }
    return false;
  }

  // does a statement (or a loop's body) target name?
  static bool targets(const RecipeValue &statement, const std::string &name)
  {
    if (statement["keyword"].as_string() == "for")
    {
      for (size_t k = 0; k < statement["body"].size(); ++k)
        if (targets(statement["body"][k], name))
          return true;
      return false;
    }
    if (!statement.contains("target"))
      return false;
    RecipeValue target = statement["target"];
    while (kind_of(target) == "index")
      target = target["target"];
    return (kind_of(target) == "name") && (target["name"].as_string() == name);
  }

  RecipeValue reparameterised_statements(const RecipeValue &statements)
  {
    size_t where = statements.size();
    for (size_t k = 0; k < statements.size(); ++k)
      if (statements[k]["keyword"].as_string() == "reparameterise")
      {
        if (where < statements.size())
          this->error(statements[k], "only one reparameterise statement, for now.");
        where = k;
      }
    if (where == statements.size())
      return statements;
    const RecipeValue &statement = statements[where];
    if ((kind_of(statement["target"]) != "name") || !statement.contains("operator") || (statement["operator"].as_string() != "="))
      this->error(statement, "reparameterise theta = active_subspace(active = a, inactive = i, …), or reparameterise theta = A %*% a + B %*% i.");
    const std::string theta = statement["target"]["name"].as_string();
    const RecipeValue &value = statement["value"];
    std::string a, i;
    arma::mat A, B;
    bool requested = false;
    if ((kind_of(value) == "call") && (value["function"].as_string() == "active_subspace") && value["namespace"].as_string().empty())
    {
      Arguments arguments = this->split_arguments(value);
      this->allow_only(value, arguments, {"active", "inactive", "k", "draws", "seed"}, 0);
      for (const char *name : {"active", "inactive"})
        if (!arguments.has(name) || (kind_of(arguments.named[name]) != "name"))
          this->error(value, std::string("active_subspace(…): ") + name + " = the name of the new " + name + " variables.");
      a = arguments.named["active"]["name"].as_string();
      i = arguments.named["inactive"]["name"].as_string();
      const bool given = this->constant_values.is_list() && this->constant_values.contains("ilike_active_subspace_A") &&
                         this->constant_values.contains("ilike_active_subspace_B");
      if (given)
      {
        A = this->constant_values["ilike_active_subspace_A"].as_matrix();
        B = this->constant_values["ilike_active_subspace_B"].as_matrix();
      }
      else
      {
        // the first lowering: the model in theta, and the request
        RecipeValue request = RecipeValue::list();
        request.push_back(RecipeValue(theta), "variable");
        request.push_back(RecipeValue(a), "active");
        request.push_back(RecipeValue(i), "inactive");
        double k = 0.9, draws = 1000.0, seed = 1.0; // (a fixed seed by default: compiling twice gives the same recipe)
        auto setting = [&](const char *name, double &out, bool whole) {
          if (!arguments.has(name))
            return;
          arma::mat number;
          if (!this->compile_time_matrix(arguments.named[name], number) || (number.n_elem != 1) || !(number(0) > 0.0) ||
              (whole && (number(0) != std::floor(number(0)))))
            this->error(arguments.named[name], std::string("active_subspace(…): ") + name +
                        (whole ? " is a whole number." : " is a whole number (the dimension) or a number in (0, 1) (a fraction of the trace)."));
          out = number(0);
        };
        setting("k", k, false);
        setting("draws", draws, true);
        setting("seed", seed, true);
        if ((k >= 1.0) && (k != std::floor(k)))
          this->error(arguments.named["k"], "active_subspace(…): k is a whole number (the dimension) or a number in (0, 1) (a fraction of the trace).");
        request.push_back(RecipeValue(k), "k");
        request.push_back(RecipeValue(draws), "draws");
        request.push_back(RecipeValue(seed), "seed");
        this->active_subspace_request = request;
        requested = true;
      }
    }
    else
    {
      // A %*% a + B %*% i, A and B known when compiling
      const std::string form = "reparameterise " + theta + " = A %*% a + B %*% i (A and B matrices known when compiling, a and i new names), "
                               "or = active_subspace(active = a, inactive = i, …).";
      if ((kind_of(value) != "binary") || (value["operator"].as_string() != "+"))
        this->error(value, form);
      std::vector<std::string> constant_matrices;
      auto product = [&](const RecipeValue &e, arma::mat &matrix, std::string &variable) {
        if ((kind_of(e) != "binary") || (e["operator"].as_string() != "%*%") || (kind_of(e["right"]) != "name") ||
            !this->compile_time_matrix(e["left"], matrix))
          this->error(e, form);
        variable = e["right"]["name"].as_string();
        if (kind_of(e["left"]) == "name")
          constant_matrices.push_back(e["left"]["name"].as_string());
      };
      product(value["left"], A, a);
      product(value["right"], B, i);
      // (they are fixed now: a run given other values refuses them, C195)
      for (const std::string &name : constant_matrices)
        if (this->constant_names.count(name))
          this->model_constants_used.insert(name);
    }

    for (const std::string &name : {a, i})
    {
      if ((name == theta) || (a == i))
        this->error(statement, "reparameterise " + theta + ": the active and inactive variables have new names, different from " + theta + " and from each other.");
      if (this->constant_names.count(name) || this->data_names.count(name))
        this->error(statement, "reparameterise " + theta + ": " + name + " is a constant or data; the active and inactive variables have new names.");
      // (integrate i with …, sample paths and the like name i without defining it)
      for (size_t k = 0; k < statements.size(); ++k)
        if ((statements[k]["keyword"].as_string() != "integrate") && targets(statements[k], name))
          this->error(statements[k], "reparameterise " + theta + ": " + name + " is the name of a new variable, so the model does not define it.");
    }

    // theta's prior
    size_t prior_at = statements.size();
    arma::colvec mu;
    arma::mat sigma;
    for (size_t k = 0; k < statements.size(); ++k)
    {
      if ((k == where) || !targets(statements[k], theta))
        continue;
      if ((prior_at < statements.size()) || !this->gaussian_prior_of(statements[k], theta, mu, sigma))
        this->error(statements[k], "reparameterise " + theta + ": " + theta + " has one statement, its Gaussian prior (" + theta +
                    " ~ mvnorm(m, S), or for (j in 1:d) " + theta + "[j] ~ norm(m, s)).");
      prior_at = k;
    }
    if (prior_at == statements.size())
      this->error(statement, "reparameterise " + theta + ": " + theta + " has no prior in the model statements (" + theta + " ~ mvnorm(m, S), or "
                  "for (j in 1:d) " + theta + "[j] ~ norm(m, s)).");

    if (requested)
    {
      // the model in theta, as written (the statement left out, and those
      // integrating a or i out, which do not exist yet)
      RecipeValue out = RecipeValue::list();
      for (size_t k = 0; k < statements.size(); ++k)
        if ((k != where) && !((statements[k]["keyword"].as_string() == "integrate") &&
                              (targets(statements[k], a) || targets(statements[k], i))))
          out.push_back(statements[k]);
      return out;
    }

    const size_t d = mu.n_elem;
    if ((A.n_rows != d) || (B.n_rows != d) || (A.n_cols + B.n_cols != d) || (A.n_cols == 0))
      this->error(statement, "reparameterise " + theta + ": A and B have " + std::to_string(d) + " rows (the length of " + theta +
                  ") and " + std::to_string(d) + " columns between them, with at least one column in A (now " + std::to_string(A.n_rows) +
                  " x " + std::to_string(A.n_cols) + " and " + std::to_string(B.n_rows) + " x " + std::to_string(B.n_cols) + ").");
    if (B.n_cols == 0)
      this->error(statement, "reparameterise " + theta + ": B has no columns, so there are no inactive variables (leave the model in " + theta + ").");
    arma::mat basis = arma::join_rows(A, B);
    if (arma::abs(basis.t() * basis - arma::eye(d, d)).max() > 1e-8)
      this->error(statement, "reparameterise " + theta + ": the columns of A and B together are not orthonormal.");

    // the priors of a and i | a
    arma::colvec mu_a = A.t() * mu;
    arma::mat s_a = A.t() * sigma * A;
    s_a = 0.5 * (s_a + s_a.t());
    arma::mat cross = B.t() * sigma * A;               // Cov(i, a)
    arma::mat gain = cross * arma::inv_sympd(s_a);     // K
    arma::colvec mean_i = B.t() * mu - gain * mu_a;    // c_i
    arma::mat s_i = B.t() * sigma * B - gain * cross.t();
    s_i = 0.5 * (s_i + s_i.t());
    const bool independent = (arma::abs(cross).max() <= 1e-12 * std::max(1.0, arma::abs(sigma).max()));
    std::string text = "ilike 1.0\nmodel {\n";
    text += "  " + a + " ~ mvnorm(" + vector_text(mu_a) + ", " + matrix_text(s_a) + ")\n";
    if (independent)
      text += "  " + i + " ~ mvnorm(" + vector_text(B.t() * mu) + ", " + matrix_text(s_i) + ")\n";
    else
    {
      const std::string mean = i + "_mean_given_" + a;
      text += "  " + mean + " <- " + vector_text(mean_i) + " + " + matrix_text(gain) + " %*% " + a + "\n";
      text += "  " + i + " ~ mvnorm(" + mean + ", " + matrix_text(s_i) + ")\n";
    }
    text += "  " + theta + " <- " + matrix_text(A) + " %*% " + a + " + " + matrix_text(B) + " %*% " + i + "\n}\n";
    RecipeValue tree = parse_ilike_language(text, this->file + " (reparameterise " + theta + ")");
    const RecipeValue &generated = tree["sections"][0]["statements"];

    RecipeValue out = RecipeValue::list();
    for (size_t k = 0; k < statements.size(); ++k)
    {
      if (k == where)
        continue;
      if (k == prior_at)
      {
        for (size_t g = 0; g < generated.size(); ++g)
          out.push_back(generated[g]);
        continue;
      }
      out.push_back(statements[k]);
    }
    RecipeValue info = RecipeValue::list();
    info.push_back(RecipeValue(theta), "variable");
    info.push_back(RecipeValue(a), "active");
    info.push_back(RecipeValue(i), "inactive");
    info.push_back(RecipeValue(A), "A");
    info.push_back(RecipeValue(B), "B");
    this->reparameterisation_info = info;
    return out;
  }

  // the rewrite above, in every model section, before the model is lowered
  // (dev/algorithms/active-subspaces.md R2c, route P) integrate u with
  // is(points = N, as = P): the N points become the model variable P, one row
  // per point, each drawn from u's own statements: for each of u's prior
  // statements a loop over P's rows is added (u ~ dist(…) becomes
  // for (n in 1:N) P[n, ] ~ dist(…), or P[n, 1] for a scalar u; for (j in R)
  // u[j] ~ dist(…) becomes for (n in 1:N) for (j in R) P[n, j] ~ dist(…)).
  // The integrated factor then evaluates its points from P's rows (not drawn).
  void rewrite_points_variables()
  {
    RecipeValue rewritten = RecipeValue::list();
    std::vector<std::string> tree_names = this->trees.names();
    for (size_t t = 0; t < this->trees.size(); ++t)
    {
      this->file = this->trees[t]["file"].as_string();
      RecipeValue tree = this->trees[t];
      const RecipeValue &sections = tree["sections"];
      std::vector<std::string> section_names = sections.names();
      RecipeValue new_sections = RecipeValue::list();
      bool changed = false;
      for (size_t c = 0; c < sections.size(); ++c)
      {
        RecipeValue section = sections[c];
        if (section["section"].as_string() == "model")
        {
          const RecipeValue &statements = section["statements"];
          RecipeValue out = RecipeValue::list();
          for (size_t k = 0; k < statements.size(); ++k)
          {
            out.push_back(statements[k]);
            const RecipeValue &st = statements[k];
            if ((st["keyword"].as_string() != "integrate") || (kind_of(st["value"]) != "call") ||
                (st["value"]["function"].as_string() != "is"))
              continue;
            Arguments arguments = this->split_arguments(st["value"]);
            if (!arguments.has("as"))
              continue;
            const std::string u = st["target"]["name"].as_string();
            const std::string who = "integrate " + u + " with is(…, as = …)";
            const RecipeValue &as = arguments.named["as"];
            if ((kind_of(as) != "name") || !as["namespace"].as_string().empty())
              this->error(as, who + ": as names the new variable that holds the points, one row per point (as = " + u + "_points).");
            const std::string P = as["name"].as_string();
            arma::mat n_points;
            if (!arguments.has("points") || !this->compile_time_matrix(arguments.named["points"], n_points) || (n_points.n_elem != 1) ||
                (n_points[0] < 1.0) || (n_points[0] != std::floor(n_points[0])))
              this->error(st, who + ": points = N (a whole number) is needed, known when compiling.");
            const std::string N = std::to_string(size_t(n_points[0]));
            std::string text = "ilike 1.0\nmodel {\n";
            size_t found = 0;
            static const std::set<std::string> rows = {"mvnorm", "mvt", "dirichlet", "multinom"};
            for (size_t j = 0; j < statements.size(); ++j)
            {
              const RecipeValue &s2 = statements[j];
              if ((j == k) || !targets(s2, u))
                continue;
              const std::string keyword = s2["keyword"].as_string();
              if (keyword.empty() && s2.contains("operator") && (s2["operator"].as_string() == "~") &&
                  (kind_of(s2["target"]) == "name") && (kind_of(s2["value"]) == "call"))
              {
                const std::string f = s2["value"]["function"].as_string();
                text += "  for (ilike_point in 1:" + N + ") " + P + (rows.count(f) ? "[ilike_point, ]" : "[ilike_point, 1]") +
                        " ~ " + this->ilike_text(s2["value"]) + "\n";
                ++found;
                continue;
              }
              if ((keyword == "for") && (s2["body"].size() == 1))
              {
                const RecipeValue &inner = s2["body"][0];
                if (inner["keyword"].as_string().empty() && inner.contains("operator") && (inner["operator"].as_string() == "~") &&
                    (kind_of(inner["target"]) == "index") && (kind_of(inner["target"]["target"]) == "name") &&
                    (inner["target"]["indices"].size() == 1) && (kind_of(inner["target"]["indices"][0]) == "name") &&
                    (inner["target"]["indices"][0]["name"].as_string() == s2["index"].as_string()))
                {
                  const std::string jj = s2["index"].as_string();
                  text += "  for (ilike_point in 1:" + N + ") for (" + jj + " in " + this->ilike_text(s2["range"]) + ") " + P +
                          "[ilike_point, " + jj + "] ~ " + this->ilike_text(inner["value"]) + "\n";
                  ++found;
                  continue;
                }
              }
              this->error(s2, who + ": " + u + "'s prior is written u ~ dist(…) or for (j in 1:d) u[j] ~ dist(…), so that each row of " + P +
                              " can be drawn from it.");
            }
            if (found == 0)
              this->error(st, who + ": " + u + " has no prior statements to draw the points from.");
            text += "}\n";
            RecipeValue generated = parse_ilike_language(text, this->file + " (integrate " + u + ", as = " + P + ")");
            const RecipeValue &new_statements = generated["sections"][0]["statements"];
            for (size_t g = 0; g < new_statements.size(); ++g)
              out.push_back(new_statements[g]);
            changed = true;
          }
          section.set("statements", out);
        }
        new_sections.push_back(section, (c < section_names.size()) ? section_names[c] : "");
      }
      if (changed)
        tree.set("sections", new_sections);
      rewritten.push_back(tree, (t < tree_names.size()) ? tree_names[t] : "");
    }
    this->trees = rewritten;
  }

  void rewrite_reparameterisations()
  {
    RecipeValue rewritten = RecipeValue::list();
    std::vector<std::string> tree_names = this->trees.names();
    for (size_t t = 0; t < this->trees.size(); ++t)
    {
      this->file = this->trees[t]["file"].as_string();
      RecipeValue tree = this->trees[t];
      const RecipeValue &sections = tree["sections"];
      std::vector<std::string> section_names = sections.names();
      RecipeValue new_sections = RecipeValue::list();
      for (size_t s = 0; s < sections.size(); ++s)
      {
        RecipeValue section = sections[s];
        if (section["section"].as_string() == "model")
          section.set("statements", this->reparameterised_statements(section["statements"]));
        new_sections.push_back(section, (s < section_names.size()) ? section_names[s] : "");
      }
      tree.set("sections", new_sections);
      rewritten.push_back(tree, (t < tree_names.size()) ? tree_names[t] : "");
    }
    this->trees = rewritten;
  }

  void model_section(const RecipeValue &section)
  {
    const RecipeValue &statements = section["statements"];
    for (size_t i = 0; i < statements.size(); ++i)
    {
      const RecipeValue &statement = statements[i];
      std::string keyword = statement["keyword"].as_string();
      std::string op = statement.contains("operator") ? statement["operator"].as_string() : "";
      // (IF1) what the declarations are checked against
      if ((keyword == "prior" || keyword == "factor") && (op == "="))
        this->user_written_factors = true;
      if (op == "~" && keyword.empty())
        this->declared_targets.push_back(statement);
      if ((keyword == "integrate") && (kind_of(statement["target"]) == "name"))
        this->integrated_names.insert(statement["target"]["name"].as_string());
      if ((keyword == "integrate") && (kind_of(statement["target"]) == "vector"))
        for (size_t k = 0; k < statement["target"]["elements"].size(); ++k)
          if (kind_of(statement["target"]["elements"][k]) == "name")
            this->integrated_names.insert(statement["target"]["elements"][k]["name"].as_string());
      if (keyword == "for" || op == "<-" || op == "+=" || (op == "~" && keyword.empty() && this->generate))
      {
        // a model statement compiled to generated C++ (I4a)
        this->collect_model_statement(statement, std::vector<ModelLoop>());
        continue;
      }
      const RecipeValue &target = statement["target"];
      if ((keyword == "integrate") && (kind_of(target) == "vector"))
      {
        // (T1 stage e) integrate [mu, v] with conjugate: variables integrated
        // together (a normal mean and its inverse-gamma variance)
        const RecipeValue &value = statement["value"];
        const RecipeValue &elements = target["elements"];
        if ((op != "with") || !(((kind_of(value) == "name") && (value["name"].as_string() == "conjugate")) ||
                                ((kind_of(value) == "call") && (value["function"].as_string() == "conjugate") && (value["arguments"].size() == 0))) ||
            !value["namespace"].as_string().empty())
          this->error(statement, "integrate [u, v, …] with conjugate: a list of variables is integrated together in closed form only.");
        std::vector<std::string> names;
        for (size_t k = 0; k < elements.size(); ++k)
        {
          if ((kind_of(elements[k]) != "name") || !elements[k]["namespace"].as_string().empty())
            this->error(statement, "integrate [u, v, …] with conjugate: the list holds the names of the variables.");
          names.push_back(elements[k]["name"].as_string());
        }
        if (names.size() < 2)
          this->error(statement, "integrate [u, v, …] with conjugate: the list names two or more variables (integrate u with conjugate for one).");
        for (const std::string &name : names)
        {
          for (const ConjugateIntegration &c : this->conjugate_integrations)
            if (c.variable == name)
              this->error(statement, name + " is integrated out twice.");
          if (std::count(names.begin(), names.end(), name) > 1)
            this->error(statement, name + " is integrated out twice.");
        }
        for (const std::string &name : names)
        {
          this->add_factor(statement, name, RecipeValue::list());
          ConjugateIntegration c{name, statement, ""};
          for (const std::string &other : names)
            if (other != name)
              c.listed_with.push_back(other);
          this->conjugate_integrations.push_back(c);
        }
        continue;
      }
      if (kind_of(target) == "index")
        this->error(statement, "an indexed target is a model statement (y[i] ~ …) inside a loop.");
      std::string name = target["name"].as_string();
      const RecipeValue &value = statement["value"];

      if (keyword == "integrate")
      {
        // integrate u with is(points = N) (dev/plan.md 3.21, step (b)): the
        // factor of the data that depend on u, estimated by an importance
        // sampler over u for each value of the other parameters; the factor
        // is named after u and sits here (finish_model_statements fills it)
        // (T1 stage a, C390) integrate u with conjugate: u's closed form
        if ((op == "with") && ((kind_of(value) == "name") || (kind_of(value) == "call")) && value["namespace"].as_string().empty() &&
            (((kind_of(value) == "name") && (value["name"].as_string() == "conjugate")) ||
             ((kind_of(value) == "call") && (value["function"].as_string() == "conjugate"))))
        {
          if ((kind_of(value) == "call") && (value["arguments"].size() > 0))
            this->error(value, "integrate " + name + " with conjugate takes no settings.");
          for (const ConjugateIntegration &c : this->conjugate_integrations)
            if (c.variable == name)
              this->error(statement, name + " is integrated out twice.");
          this->add_factor(statement, name, RecipeValue::list());
          this->conjugate_integrations.push_back({name, statement, ""});
          continue;
        }
        static const std::set<std::string> methods = {"is", "abc", "smc", "rare_event_abc"};
        if (op != "with" || kind_of(value) != "call" || !value["namespace"].as_string().empty() ||
            !methods.count(value["function"].as_string()))
          this->error(statement, "integrate " + name + " with is(points = N) (or abc(…)), or with smc(particles = N, "
                      "move = …, sequence = …) (or rare_event_abc(…)): a variable integrated out by importance "
                      "sampling or by SMC; or integrate " + name + " with conjugate: in closed form.");
        if (!this->integrations.empty())
          this->error(statement, "only one variable can be integrated out, for now (it may be a vector or matrix).");
        this->add_factor(statement, name, RecipeValue::list());
        this->integrations.push_back({name, value, statement});
        this->integrated_variables.insert(name);
        this->mfds_reasons.push_back(name + " is integrated out by an inner algorithm");
        continue;
      }

      if (op == "~" && keyword.empty())
      {
        // a built-in prior: theta ~ norm(0, 1)
        if (kind_of(value) != "call" || !role_exists(this->builtin_name(value), BuiltinRole::Prior))
          this->error(value, "after \"~\" a built-in distribution is needed (e.g. theta ~ norm(0, 1)).");
        RecipeValue factor = RecipeValue::list();
        factor.push_back(this->builtin_node(value, true, name), "prior");
        this->add_factor(statement, name, factor);
        this->builtin_priors.push_back(std::make_pair(name, statement)); // (ST1)
        std::string family = this->builtin_name(value);
        if (family == "lnorm" || family == "mvlnorm")
          this->mfds_log_variables.push_back(name);
        continue;
      }
      if (op != "=")
        this->error(statement, "a model statement is \"variable ~ distribution(…)\", \"prior name = …\" or \"factor name = …\".");

      if (keyword.empty() && name == "time")
      {
        // the time index of a state-space model: time = ssm(…)
        this->mfds_reasons.push_back("the model is a state-space model");
        this->state_space = true;
        if (kind_of(value) != "call" || this->builtin_name(value) != "ssm")
          this->error(value, "time = ssm(index = …, first_index = …, …): the time index of a state-space model.");
        RecipeValue item = RecipeValue::list();
        item.push_back(this->builtin_node(value, false), "ssm");
        this->model_methods.push_back(item);
        continue;
      }
      if (keyword == "prior")
      {
        this->add_factor(statement, name, this->density_functions(value, true, name));
        this->mfds_prior_reasons.push_back("the prior " + name + " is written as a function");
        continue;
      }
      if (keyword == "transition")
      {
        this->mfds_reasons.push_back("the model is a state-space model");
        this->define(statement, "transition " + name);
        this->state_names.insert(name);
        this->transition_statements.push_back(this->transition_model(name, value));
        continue;
      }
      if (keyword == "factor")
      {
        std::string function = (kind_of(value) == "call" && (value["namespace"].as_string().empty() ||
                                                            value["namespace"].as_string() == "ilike"))
                               ? value["function"].as_string() : "";
        if (function == "sbi")
        {
          this->add_factor(statement, name, this->sbi_factor(value));
          Arguments sbi_arguments = this->split_arguments(value);
          if (!this->is_function_reference(sbi_arguments.named["simulate"]) ||
              sbi_arguments.named["simulate"]["namespace"].as_string() != "cpp" || sbi_arguments.has("summaries"))
            this->mfds_sbi_needs_direct = true;
          this->mfds_parts.push_back({"sbi", value, name});
        }
        else if (function == "linear_gaussian")
        {
          this->add_factor(statement, name, this->gaussian_data_model(value, true));
          this->mfds_parts.push_back({"linear", value, name});
        }
        else if (function == "nonlinear_gaussian")
        {
          this->add_factor(statement, name, this->gaussian_data_model(value, false));
          this->mfds_parts.push_back({"nonlinear", value, name});
        }
        else if (!function.empty() && role_exists(function, BuiltinRole::AlgorithmicLikelihood))
        {
          this->add_factor(statement, name, this->algorithmic_likelihood(value));
          this->mfds_reasons.push_back("the factor " + name + " is estimated by a filter");
        }
        else if (!function.empty() && function != "density")
        {
          if (role_exists(function, BuiltinRole::LinearGaussianDataModel))
          {
            RecipeValue factor = RecipeValue::list();
            factor.push_back(this->builtin_node(value, true), "linear_gaussian_data_model");
            this->add_factor(statement, name, factor);
            this->mfds_reasons.push_back("the factor " + name + " (linear_gaussian_data_model) can be simulated "
                                         "when written linear_gaussian(…)");
          }
          else
            this->error(value, "unknown kind of factor " + function + " (factors: cpp::f, density(…), sbi(…), "
                        "linear_gaussian(…), nonlinear_gaussian(…), pf(…), kf(…), enkf(…)).");
        }
        else
        {
          this->add_factor(statement, name, this->density_functions(value, false, name));
          this->mfds_reasons.push_back("the factor " + name + " is a log density written as a function");
        }
        continue;
      }
      this->error(statement, "unknown model statement \"" + keyword + "\" (model statements: variable ~ distribution(…), "
                  "prior name = …, factor name = …, transition variable = …, time = ssm(…)).");
    }
  }

  // --- model statements (I4a) ------------------------------------------------------

  // Whether the model statements need generated code: any loop, deterministic
  // node, indexed target, observed target, or a "~" whose arguments are not
  // all constant (otherwise "theta ~ norm(0, 1)" stays the registry's prior,
  // as before)
  void decide_generation()
  {
    this->generation_decided = true;
    for (size_t t = 0; t < this->trees.size(); ++t)
    {
      const RecipeValue &sections = this->trees[t]["sections"];
      for (size_t s = 0; s < sections.size(); ++s)
      {
        if (sections[s]["section"].as_string() != "model")
          continue;
        const RecipeValue &statements = sections[s]["statements"];
        for (size_t i = 0; i < statements.size(); ++i)
        {
          const RecipeValue &st = statements[i];
          std::string keyword = st["keyword"].as_string();
          std::string op = st.contains("operator") ? st["operator"].as_string() : "";
          if (keyword == "for" || op == "<-" || op == "+=" || keyword == "integrate")
            this->generate = true;
          if (op == "~" && keyword.empty())
          {
            const RecipeValue &target = st["target"], &value = st["value"];
            if (kind_of(target) == "index" || this->data_names.count(target["name"].as_string()))
              this->generate = true;
            else if (kind_of(value) == "call")
            {
              if (!role_exists(value["function"].as_string(), BuiltinRole::Prior))
                this->generate = true;
              const RecipeValue &arguments = value["arguments"];
              for (size_t k = 0; k < arguments.size(); ++k)
              {
                arma::mat number;
                bool constant = this->numeric(arguments[k], number) ||
                                (kind_of(arguments[k]) == "name" && this->constant_names.count(arguments[k]["name"].as_string()));
                if (!constant)
                  this->generate = true;
              }
            }
          }
        }
      }
    }
  }

  // an expression as ilike text (for statements the lowering writes itself)
  std::string ilike_text(const RecipeValue &expression) const
  {
    std::string kind = kind_of(expression);
    if (kind == "number")
      return number_text(expression["value"].as_double());
    if (kind == "name")
      return (expression["namespace"].as_string().empty() ? std::string("") : expression["namespace"].as_string() + "::") +
             expression["name"].as_string();
    if (kind == "index")
    {
      const RecipeValue &indices = expression["indices"];
      std::string text = this->ilike_text(expression["target"]) + "[";
      for (size_t k = 0; k < indices.size(); ++k)
        text += (k ? ", " : "") + this->ilike_text(indices[k]);
      return text + "]";
    }
    if (kind == "unary")
      return "(" + expression["operator"].as_string() + this->ilike_text(expression["operand"]) + ")";
    if (kind == "vector")
    {
      const RecipeValue &elements = expression["elements"];
      std::string text = "[";
      for (size_t k = 0; k < elements.size(); ++k)
        text += (k ? ", " : "") + this->ilike_text(elements[k]);
      return text + "]";
    }
    if (kind == "binary")
      return "(" + this->ilike_text(expression["left"]) + " " + expression["operator"].as_string() + " " +
             this->ilike_text(expression["right"]) + ")";
    if (kind == "call")
    {
      const RecipeValue &arguments = expression["arguments"];
      std::vector<std::string> keys = arguments.names();
      std::string text = this->ilike_text_name(expression) + "(";
      for (size_t k = 0; k < arguments.size(); ++k)
        text += (k ? ", " : "") + ((k < keys.size() && !keys[k].empty()) ? keys[k] + " = " : std::string("")) +
                this->ilike_text(arguments[k]);
      return text + ")";
    }
    this->error(expression, "this argument cannot be used here (a number, a name, an element or an arithmetic expression).");
    return ""; // (not reached)
  }
  std::string ilike_text_name(const RecipeValue &call) const
  {
    return (call["namespace"].as_string().empty() ? std::string("") : call["namespace"].as_string() + "::") +
           call["function"].as_string();
  }

  static bool is_unnormalised_builtin(const RecipeValue &value)
  {
    if (kind_of(value) != "call")
      return false;
    std::string name_space = value["namespace"].as_string();
    std::string f = value["function"].as_string();
    return (name_space.empty() || (name_space == "ilike")) && ((f == "ising") || (f == "potts") || (f == "unnormalised"));
  }

  // x ~ ising(beta, nb, nn) and x ~ potts(beta, q, nb, nn) (dev/plan.md
  // 3.20, S3): written as their base measure (x[i] ~ bern(0.5), or
  // categorical with equal probabilities) and their potential, a factor of
  // terms named x_potential, so that moves on the states recompute only the
  // neighbouring terms, the prior's simulation draws the base measure, and
  // annealing the potential starts from it. The normaliser Z(beta) is not
  // part of either: the parameters it depends on are recorded, and the moves
  // and algorithms that would need Z are refused. Also generated: the
  // simulators of x given beta (heat-bath sweeps; coupling from the past for
  // ising).
  // x ~ unnormalised(log = cpp::potential, given = [beta, …],
  //                  simulate = exact(cpp::draw) | sweeps(cpp::sweep, m),
  //                  reverse = cpp::reverse_sweep, statistic = cpp::statistic,
  //                  base = distribution, n = sites, replicates = R,
  //                  normaliser = sav(…), gradient = estimate(…))
  // (dev/plan.md 3.22 U4, the C++ form): an unnormalised distribution given by
  // its functions, with the signatures of the generated ones (potential:
  // double f(const arma::mat &field, const Parameters &parameters, const Data &data),
  // log gamma up to Z, read at the `given` parameters; sweep and reverse:
  // void f(RandomNumberGenerator &rng, Parameters &parameters, const Data &data),
  // one sweep of the field in parameters[x] in place, filling it from scratch
  // when its size is wrong; draw: Parameters f(RandomNumberGenerator &rng,
  // const Parameters &parameters, const Data &data), an exact draw of x;
  // statistic: as potential, d log gamma/d beta). The statement adds the
  // factor x_potential (log gamma(x | given), summed over replicates); a
  // latent x also needs its base measure, base = (per element; log is then
  // relative to it) with n sites. Every method of the built-in fields
  // applies, each refusing if a function it needs is missing.
  void expand_user_unnormalised(const RecipeValue &statement, const std::vector<ModelLoop> &loops)
  {
    const RecipeValue &value = statement["value"];
    if (!loops.empty())
      this->error(statement, "unnormalised(…) is the distribution of a whole variable: write it outside loops.");
    if (kind_of(statement["target"]) != "name")
      this->error(statement, "unnormalised(…)'s target is a whole variable (x ~ unnormalised(…), without an index).");
    const std::string x = statement["target"]["name"].as_string();
    Arguments arguments = this->split_arguments(value);
    const bool has_block = statement.contains("body") && (statement["body"].size() > 0);
    if (has_block && !arguments.has("log"))
      return this->expand_block_unnormalised(statement);
    this->allow_only(value, arguments, {"log", "given", "simulate", "reverse", "statistic", "base", "n", "replicates",
                                        "normaliser", "gradient", "likelihood"}, 0);
    if (!arguments.has("log"))
      this->error(value, "unnormalised(…): log = cpp::potential, the log density up to its normalising constant, is needed.");
    if (arguments.has("likelihood"))
      this->error(arguments.named["likelihood"], "unnormalised(…, likelihood = …): ABC and synthetic likelihood with a distribution written in C++ "
                                                  "are not written yet (the sbi simulator does not see the data).");
    auto function = [&](const char *key) {
      return arguments.has(key) ? this->cpp_function(arguments.named[key], std::string(key)) : std::string();
    };
    UnnormalisedStatement record;
    record.variable = x;
    record.kind = "unnormalised";
    record.factor = x + "_potential";
    record.potential = function("log");
    record.reverse_sweep = function("reverse");
    record.statistic = function("statistic");
    if (arguments.has("simulate"))
    {
      const RecipeValue &simulate = arguments.named["simulate"];
      Arguments inner = (kind_of(simulate) == "call") ? this->split_arguments(simulate) : Arguments();
      std::string f = (kind_of(simulate) == "call") ? simulate["function"].as_string() : "";
      arma::mat number;
      if ((f == "exact") && (inner.positional.size() == 1))
        record.exact = this->cpp_function(inner.positional[0], "exact(…)");
      else if ((f == "sweeps") && (inner.positional.size() >= 1) && (inner.positional.size() <= 2))
      {
        record.sweep = this->cpp_function(inner.positional[0], "sweeps(…)");
        if (inner.positional.size() == 2)
        {
          if (!this->numeric(inner.positional[1], number) || (number.n_elem != 1) || (number(0) < 1.0))
            this->error(inner.positional[1], "sweeps(cpp::sweep, m): m is a number of sweeps of at least 1.");
          record.default_sweeps = std::floor(number(0));
        }
      }
      else
        this->error(simulate, "unnormalised(…): simulate = exact(cpp::draw) or sweeps(cpp::sweep, m).");
    }
    // the parameters of the normalising constant
    std::vector<RecipeValue> given_items;
    if (arguments.has("given"))
    {
      const RecipeValue &given = arguments.named["given"];
      if (kind_of(given) == "vector")
        for (size_t k = 0; k < given["elements"].size(); ++k)
          given_items.push_back(given["elements"][k]);
      else
        given_items.push_back(given);
    }
    for (const RecipeValue &item : given_items)
    {
      if ((kind_of(item) != "name") || this->data_names.count(item["name"].as_string()) || this->constant_names.count(item["name"].as_string()))
        this->error(item, "unnormalised(…): given lists the parameters the normalising constant depends on (names of parameters).");
      record.normaliser.push_back(item["name"].as_string());
    }
    bool observed = this->data_names.count(x) > 0;
    double replicates = 1.0;
    arma::mat number;
    if (arguments.has("replicates"))
    {
      if (!this->numeric(arguments.named["replicates"], number) || (number.n_elem != 1) || (number(0) < 1.0) || (number(0) != std::floor(number(0))))
        this->error(arguments.named["replicates"], "unnormalised(…): replicates is a whole number of at least 1, known when compiling.");
      replicates = number(0);
    }
    record.replicates = replicates;
    record.estimated = arguments.has("normaliser");
    // the base measure of a latent x
    if (has_block)
    {
      // (dev/plan.md 3.22 U4) the base measure written as statements: x ~
      // unnormalised(log = …, …) { for (i in 1:n) x[i] ~ … }
      if (arguments.has("base") || arguments.has("n"))
        this->error(value, "unnormalised(log = …, …) { … }: the block gives " + x + "'s base measure, so base = … and n = … are not needed.");
      if (observed)
        this->error(statement, "unnormalised(log = …, …) { … }: " + x + " is data, so it needs no base measure (log is its log density up to the normalising constant).");
      if (replicates > 1.0)
        this->error(arguments.named["replicates"], "unnormalised(log = …, …) { … } with replicates: give the base measure with base = … and n = … for now.");
      const RecipeValue &body = statement["body"];
      for (size_t k = 0; k < body.size(); ++k)
      {
        this->check_block_statement(body[k], x, false);
        this->collect_model_statement(body[k], std::vector<ModelLoop>());
      }
    }
    else if (!observed)
    {
      if (!arguments.has("base") || !arguments.has("n"))
        this->error(value, "unnormalised(…): " + x + " is latent (not data), so it needs its base measure, base = (a distribution per element), "
                           "and its number of elements, n = … (log is the log density relative to the base measure).");
      std::string n = this->ilike_text(arguments.named["n"]), base = this->ilike_text(arguments.named["base"]);
      std::string text = (replicates > 1.0)
        ? "ilike 1.0\nmodel {\n  for (ilike_r in 1:" + number_text(replicates) + ") for (ilike_site in 1:" + n + ") " + x + "[ilike_r, ilike_site] ~ " + base + "\n}\n"
        : "ilike 1.0\nmodel {\n  for (ilike_site in 1:" + n + ") " + x + "[ilike_site] ~ " + base + "\n}\n";
      RecipeValue tree = parse_ilike_language(text, this->file + " (the base measure of " + x + ")");
      const RecipeValue &statements = tree["sections"][0]["statements"];
      for (size_t k = 0; k < statements.size(); ++k)
        this->collect_model_statement(statements[k], std::vector<ModelLoop>());
    }
    // the factor: log gamma(x | given), summed over replicates
    std::string wrapper = "ilike_unnormalised_log_" + x;
    std::string source = observed ? "data[" + quoted(x) + "]" : "parameters[" + quoted(x) + "]";
    std::string code = "// log gamma(" + x + " | " + joined(record.normaliser, ", ") + "), the user's potential (dev/plan.md 3.22 U4)\n"
                       "double " + wrapper + "(const Parameters &parameters, const Data &data)\n{\n"
                       "  const arma::mat &x = " + source + ";\n";
    if (replicates > 1.0)
      code += "  double total = 0.0;\n  for (arma::uword r = 0; r < x.n_rows; ++r)\n    total += " + record.potential +
              "(arma::mat(x.row(r).t()), parameters, data);\n  return total;\n}\n\n";
    else
      code += "  return " + record.potential + "(x, parameters, data);\n}\n\n";
    this->deferred_function_code += code;
    RecipeValue factor = RecipeValue::list();
    factor.push_back(this->placeholder(wrapper, "evaluate_log_likelihood"), "evaluate_log_likelihood");
    this->add_factor(statement, record.factor, factor);
    std::set<std::string> reads(record.normaliser.begin(), record.normaliser.end());
    if (!observed)
      reads.insert(x);
    this->generated_factor_reads[this->factor_numbers.at(record.factor)] = reads;
    if (!record.estimated)
      for (const std::string &parameter : record.normaliser)
        this->normaliser_parameters[parameter] = x;
    this->unnormalised.push_back(record);
    // the methods
    if (arguments.has("gradient"))
    {
      if (given_items.size() != 1)
        this->error(arguments.named["gradient"], "gradient = estimate(…): the normalising constant must depend on one parameter (given = [beta]).");
      this->gradient_factor(statement, arguments.named["gradient"], x, "unnormalised", given_items[0], record.sweep, record.exact, record.statistic);
    }
    if (arguments.has("normaliser"))
      this->normaliser_factor(statement, arguments.named["normaliser"], x, "unnormalised", this->unnormalised.back(), record.sweep, record.exact,
                              record.potential);
  }

  // (dev/plan.md 3.22 U4) a statement of the block of x ~ unnormalised(…) { … }:
  // loops down to x[…] ~ distribution (the base measure) or, with terms,
  // log += expression (a term of the log density). Returns the statement
  // with each "log += e" written "factor x_potential += e".
  RecipeValue check_block_statement(const RecipeValue &statement, const std::string &x, bool terms)
  {
    std::string keyword = statement.contains("keyword") ? statement["keyword"].as_string() : std::string();
    if (keyword == "for")
    {
      RecipeValue output = statement;
      RecipeValue body = RecipeValue::list();
      const RecipeValue &inner = statement["body"];
      for (size_t k = 0; k < inner.size(); ++k)
        body.push_back(this->check_block_statement(inner[k], x, terms), "");
      output.set("body", body);
      return output;
    }
    std::string op = statement["operator"].as_string();
    const RecipeValue &target = statement["target"];
    std::string name = (kind_of(target) == "index") ? target["target"]["name"].as_string()
                     : ((kind_of(target) == "name") ? target["name"].as_string() : std::string());
    if ((op == "~") && keyword.empty() && (name == x))
      return statement;
    if (terms && (op == "in") && keyword.empty() && (name == x))
      return statement;
    if (terms && (op == "+=") && keyword.empty() && (kind_of(target) == "name") && (name == "log"))
    {
      RecipeValue output = statement;
      RecipeValue named = target;
      named.set("name", RecipeValue(x + "_potential"));
      output.set("target", named);
      output.set("keyword", RecipeValue("factor"));
      return output;
    }
    this->error(statement, terms ? "the block of " + x + " ~ unnormalised(…) { … } holds " + x + "'s base measure (" + x +
                                   "[i] ~ distribution, in loops) and the terms of its log density (log += expression)."
                                 : "the block of " + x + " ~ unnormalised(log = …, …) { … } holds " + x + "'s base measure (" + x +
                                   "[i] ~ distribution, in loops).");
  }

  // the leaves of a block (its statements inside the loops), with their loops
  void block_leaves(const RecipeValue &statement, std::vector<ModelLoop> loops,
                    std::vector<std::pair<RecipeValue, std::vector<ModelLoop>>> &leaves)
  {
    if (statement.contains("keyword") && (statement["keyword"].as_string() == "for"))
    {
      ModelLoop loop;
      loop.index = statement["index"].as_string();
      loop.from = statement["range"]["left"];
      loop.to = statement["range"]["right"];
      loops.push_back(loop);
      const RecipeValue &body = statement["body"];
      for (size_t k = 0; k < body.size(); ++k)
        this->block_leaves(body[k], loops, leaves);
      return;
    }
    leaves.push_back({statement, loops});
  }

  // (dev/plan.md 3.22 U4, step 2) x ~ unnormalised(simulate = sweeps(m), …) { … }:
  // a distribution written as statements, its base measure (x[i] ~ …) and the
  // terms of its log density (log += …), known up to its normalising
  // constant, which depends on the parameters the statements read. The
  // statements become model statements (x's prior or likelihood, and the
  // factor x_potential), and its inner model is run by the general engine.
  void expand_block_unnormalised(const RecipeValue &statement)
  {
    const RecipeValue &value = statement["value"];
    const std::string x = statement["target"]["name"].as_string();
    Arguments arguments = this->split_arguments(value);
    this->allow_only(value, arguments, {"simulate", "normaliser"}, 0);
    UnnormalisedStatement record;
    record.variable = x;
    record.kind = "block";
    record.factor = x + "_potential";
    if (arguments.has("simulate"))
    {
      const RecipeValue &simulate = arguments.named["simulate"];
      arma::mat number;
      if ((kind_of(simulate) == "call") && (simulate["function"].as_string() == "sweeps") && (simulate["arguments"].size() == 1) &&
          this->numeric(simulate["arguments"][0], number) && (number.n_elem == 1) && (number(0) >= 1.0))
        record.default_sweeps = std::floor(number(0));
      else
        this->error(simulate, "unnormalised(…) { … }: simulate = sweeps(m), m sweeps of the moves ilike makes for " + x + "'s elements.");
    }
    // the statements: x's base measure and the terms
    const RecipeValue &body = statement["body"];
    std::vector<RecipeValue> rewritten;
    for (size_t k = 0; k < body.size(); ++k)
      rewritten.push_back(this->check_block_statement(body[k], x, true));
    std::vector<std::pair<RecipeValue, std::vector<ModelLoop>>> leaves;
    for (const RecipeValue &st : rewritten)
      this->block_leaves(st, std::vector<ModelLoop>(), leaves);
    for (const auto &leaf : leaves)
      if (leaf.first["operator"].as_string() == "in")
        return this->expand_declared_block(statement, x, record, arguments, rewritten, leaves);
    bool has_base = false, has_term = false;
    std::set<std::string> read;
    for (const auto &leaf : leaves)
    {
      const RecipeValue &st = leaf.first;
      std::set<std::string> found;
      this->read_parameters(st["value"], found);
      if (kind_of(st["target"]) == "index")
        for (size_t i = 0; i < st["target"]["indices"].size(); ++i)
          this->read_parameters(st["target"]["indices"][i], found);
      for (const ModelLoop &loop : leaf.second)
      {
        this->read_parameters(loop.from, found);
        this->read_parameters(loop.to, found);
      }
      for (const ModelLoop &loop : leaf.second)
        found.erase(loop.index);
      found.erase(x);
      if (st["operator"].as_string() == "~")
      {
        has_base = true;
        if (!found.empty())
          this->error(st, "the base measure of " + x + " reads " + *found.begin() + ": in the block form the base measure is fixed, "
                          "and the parameters enter through the terms (log += …), for now.");
      }
      else
        has_term = true;
      read.insert(found.begin(), found.end());
    }
    if (!has_base)
      this->error(statement, x + " ~ unnormalised(…) { … }: the block needs " + x + "'s base measure (e.g. for (i in 1:n) " + x + "[i] ~ bern(0.5)).");
    if (!has_term)
      this->error(statement, x + " ~ unnormalised(…) { … }: the block has no terms (log += …), so " + x + "'s distribution is its base measure: "
                             "write the base measure in the model statements.");
    if (read.empty())
      this->error(statement, x + " ~ unnormalised(…) { … }: the terms read no parameters, so the normalising constant is a constant and cancels: "
                             "write them in the model statements (factor name += …).");
    record.normaliser = std::vector<std::string>(read.begin(), read.end());
    for (const RecipeValue &st : rewritten)
      this->collect_model_statement(st, std::vector<ModelLoop>());
    record.estimated = arguments.has("normaliser");
    if (!record.estimated)
      for (const std::string &parameter : record.normaliser)
        this->normaliser_parameters[parameter] = x;
    this->unnormalised.push_back(record);
    this->block_variables.push_back(x);
    if (arguments.has("normaliser"))
      this->normaliser_factor(statement, arguments.named["normaliser"], x, "block", this->unnormalised.back(), "", "", "");
  }

  // the index expressions (as text) of the elements of x an expression reads,
  // with one of each ("" for the whole of x)
  void element_reads(const RecipeValue &node, const std::string &x, std::map<std::string, RecipeValue> &found) const
  {
    if (!node.is_list())
      return;
    if ((kind_of(node) == "index") && (kind_of(node["target"]) == "name") && (node["target"]["name"].as_string() == x))
    {
      std::string text;
      for (size_t i = 0; i < node["indices"].size(); ++i)
        text += (i > 0 ? ", " : "") + this->ilike_text(node["indices"][i]);
      found[text] = node["indices"];
      return;
    }
    if ((kind_of(node) == "name") && (node["name"].as_string() == x))
    {
      found[""] = RecipeValue::list();
      return;
    }
    for (size_t k = 0; k < node.size(); ++k)
      this->element_reads(node[k], x, found);
  }

  // the expression with each element of x replaced by the number v
  RecipeValue with_element_value(const RecipeValue &node, const std::string &x, double v) const
  {
    if (!node.is_list())
      return node;
    if ((kind_of(node) == "index") && (kind_of(node["target"]) == "name") && (node["target"]["name"].as_string() == x))
    {
      RecipeValue number = RecipeValue::list();
      number.push_back(RecipeValue("number"), "expression");
      number.push_back(RecipeValue(v), "value");
      if (node.contains("line"))
      {
        number.push_back(node["line"], "line");
        number.push_back(node["column"], "column");
      }
      return number;
    }
    RecipeValue output = RecipeValue::list();
    std::vector<std::string> names = node.names();
    for (size_t k = 0; k < node.size(); ++k)
      output.push_back(this->with_element_value(node[k], x, v), (k < names.size()) ? names[k] : std::string());
    return output;
  }

  // a block statement with only its terms that read several elements of x
  // (null if none is left)
  RecipeValue keep_pairwise(const RecipeValue &statement, const std::string &x)
  {
    if (statement.contains("keyword") && (statement["keyword"].as_string() == "for"))
    {
      RecipeValue body = RecipeValue::list();
      const RecipeValue &inner = statement["body"];
      for (size_t k = 0; k < inner.size(); ++k)
      {
        RecipeValue kept = this->keep_pairwise(inner[k], x);
        if (!kept.is_null())
          body.push_back(kept, "");
      }
      if (body.size() == 0)
        return RecipeValue();
      RecipeValue output = statement;
      output.set("body", body);
      return output;
    }
    if (statement["operator"].as_string() != "+=")
      return RecipeValue();
    std::map<std::string, RecipeValue> elements;
    this->element_reads(statement["value"], x, elements);
    return (elements.size() > 1) ? statement : RecipeValue();
  }

  // (dev/plan.md 3.22 U4 step 2b) x ~ unnormalised(…) { for (i in 1:n) x[i] in
  // {0, 1}; log += … }: the elements' domain is declared, and the terms are
  // sorted by the elements of x each reads. A term that reads one element is
  // unary: the unary terms on each element make the base measure the
  // independence model, p(x_i) proportional to exp(the sum of x_i's unary
  // terms) over the domain, normalised by summing over it (exactly: nothing is
  // estimated). The terms that read several elements are the potential, whose
  // normalising constant is left: gamma(x)/Z = p(x) exp(potential(x))/Z', with
  // Z' = Z/prod_i z_i (the z_i computed exactly), which depends on the
  // parameters of all the terms.
  void expand_declared_block(const RecipeValue &statement, const std::string &x, UnnormalisedStatement record,
                             Arguments &arguments, const std::vector<RecipeValue> &rewritten,
                             const std::vector<std::pair<RecipeValue, std::vector<ModelLoop>>> &leaves)
  {
    if (!this->data_names.count(x))
      this->error(statement, x + " ~ unnormalised(…) { " + x + "[i] in … }: domain declarations are for data for now; for a latent " + x +
                             ", give its base measure (" + x + "[i] ~ …) with the terms written as log += ….");
    DeclaredBlock block;
    block.x = x;
    std::set<std::string> read;
    for (const auto &leaf : leaves)
    {
      const RecipeValue &st = leaf.first;
      const std::string op = st["operator"].as_string();
      ModelStatement copy;
      copy.op = op;
      copy.node = st;
      copy.loops = leaf.second;
      copy.value = st["value"];
      copy.indices = (kind_of(st["target"]) == "index") ? st["target"]["indices"] : RecipeValue::list();
      if (op == "~")
        this->error(st, "the block of " + x + " declares the domain of its elements (" + x + "[i] in …), so its base measure is the "
                        "independence model of the terms that read one element: give either domains or a base measure (" + x + "[i] ~ …), not both, for now.");
      if (op == "in")
      {
        arma::mat number;
        std::vector<double> domain;
        const RecipeValue &value = st["value"];
        if (kind_of(value) == "vector")
        {
          for (size_t k = 0; k < value["elements"].size(); ++k)
          {
            if (!this->numeric(value["elements"][k], number) || (number.n_elem != 1))
              this->error(value, x + "[…] in {…}: the values are numbers known when compiling.");
            domain.push_back(number(0));
          }
        }
        else if ((kind_of(value) == "binary") && (value["operator"].as_string() == ":"))
        {
          arma::mat a, b;
          if (!this->numeric(value["left"], a) || !this->numeric(value["right"], b) || (a.n_elem != 1) || (b.n_elem != 1) || (b(0) < a(0)))
            this->error(value, x + "[…] in a:b: a and b are numbers known when compiling, a ≤ b.");
          for (double v = a(0); v <= b(0) + 1e-9; v += 1.0)
            domain.push_back(v);
        }
        else
          this->error(value, x + "[…] in …: a set of values {v1, v2, …} or a range a:b.");
        if (domain.size() < 2)
          this->error(value, x + "[…] in …: the domain has at least two values.");
        if (!block.domain.empty() && (domain != block.domain))
          this->error(value, "the elements of " + x + " have one domain for now.");
        block.domain = domain;
        copy.variable = x;
        block.declarations.push_back(copy);
        continue;
      }
      // a term: the elements of x it reads
      std::map<std::string, RecipeValue> elements;
      this->element_reads(st["value"], x, elements);
      if (elements.empty())
        this->error(st, "this term reads no element of " + x + ", so it is not part of " + x + "'s distribution.");
      if (elements.count(""))
        this->error(st, "this term reads the whole of " + x + "; write its elements, " + x + "[i].");
      std::set<std::string> found;
      this->read_parameters(st["value"], found);
      for (const ModelLoop &loop : leaf.second) { this->read_parameters(loop.from, found); this->read_parameters(loop.to, found); }
      for (const ModelLoop &loop : leaf.second) found.erase(loop.index);
      found.erase(x);
      if (elements.size() == 1)
      {
        copy.variable = x + "_independence";
        copy.observed = true;
        copy.indices = elements.begin()->second;  // (the element it reads)
        block.unary.push_back(copy);
        this->generated_reads_pending[x].insert(found.begin(), found.end());
      }
      else
        read.insert(found.begin(), found.end());
    }
    // the potential: the terms that read several elements, as x_potential
    bool has_pairwise = false;
    for (const RecipeValue &st : rewritten)
    {
      RecipeValue only = this->keep_pairwise(st, x);
      if (!only.is_null())
      {
        this->collect_model_statement(only, std::vector<ModelLoop>());
        has_pairwise = true;
      }
    }
    // the independence model's factor (its code is made with the model code)
    this->add_factor(statement, x + "_independence", RecipeValue::list());
    block.factor_position = this->factor_numbers.at(x + "_independence") - 1;
    this->generated_factor_reads[block.factor_position + 1] = this->generated_reads_pending[x];
    this->declared_blocks.push_back(block);
    // the normalising constant left, Z' = Z/prod_i z_i, is the expectation of
    // exp(potential) under the independence model, so it depends on the
    // parameters of the unary terms as well as the potential's
    if (has_pairwise)
      read.insert(this->generated_reads_pending[x].begin(), this->generated_reads_pending[x].end());
    record.normaliser = std::vector<std::string>(read.begin(), read.end());
    if (!has_pairwise || record.normaliser.empty())
    {
      // no unknown normalising constant: the independence model (times the
      // exponential of terms that read no parameters) is all of it
      if (arguments.has("normaliser"))
        this->error(arguments.named["normaliser"], x + "'s normalising constant depends on no parameter once its terms that read one element "
                                                   "are in its base measure, so normaliser = … is not needed.");
      return;
    }
    record.estimated = arguments.has("normaliser");
    if (!record.estimated)
      for (const std::string &parameter : record.normaliser)
        this->normaliser_parameters[parameter] = x;
    this->unnormalised.push_back(record);
    this->block_variables.push_back(x);
    if (arguments.has("normaliser"))
      this->normaliser_factor(statement, arguments.named["normaliser"], x, "block", this->unnormalised.back(), "", "", "");
  }

  // the code of the independence model of a declared block: its log density
  // (x read from the data, or from the parameters in the inner model) and,
  // for the inner model, a draw given the parameters
  void independence_functions(const DeclaredBlock &block, const std::string &log_name, const std::string &simulate_name, bool from_parameters)
  {
    const std::string &x = block.x;
    const size_t K = block.domain.size();
    // the size of x, from the declarations' loops
    std::string rows = "1", cols = "1";
    for (const ModelStatement &st : block.declarations)
    {
      CodeContext size_context;
      size_context.prior = true;
      for (size_t i = 0; i < st.indices.size() && i < 2; ++i)
      {
        std::string extent;
        const RecipeValue &index = st.indices[i];
        if (kind_of(index) == "name")
          for (const ModelLoop &loop : st.loops)
            if (loop.index == index["name"].as_string())
              extent = "(int)" + this->scalar_code(loop.to, size_context);
        if (extent.empty())
        {
          arma::mat number;
          if (!this->numeric(index, number))
            this->error(st.node, "an index of " + x + " in its domain declarations is a loop index or a number.");
          extent = std::to_string((int)number(0));
        }
        std::string &dimension = (i == 0) ? rows : cols;
        dimension = "std::max(" + dimension + ", " + extent + ")";
      }
    }
    std::string u_body = "const arma::uword ilike_rows = (arma::uword)(" + rows + "), ilike_cols = (arma::uword)(" + cols + ");\n"
                         "arma::mat ilike_U(ilike_rows * ilike_cols, " + std::to_string(K) + ", arma::fill::zeros);\n";
    for (const ModelStatement &st : block.unary)
    {
      // (as the prior's code: data through the generated globals, since the
      // base measure's functions have no data argument)
      CodeContext context;
      context.prior = true;
      for (const ModelLoop &loop : st.loops) context.indices.insert(loop.index);
      Hoist hoist;
      context.hoist = &hoist;
      std::string element;
      if (st.indices.size() == 1)
        element = "(arma::uword)((int)(" + this->scalar_code(st.indices[0], context) + ") - 1)";
      else if (st.indices.size() == 2)
        element = "(arma::uword)(((int)(" + this->scalar_code(st.indices[0], context) + ") - 1) + ilike_rows * ((int)(" +
                  this->scalar_code(st.indices[1], context) + ") - 1))";
      else
        this->error(st.node, "an element of " + x + " has one or two indices.");
      std::string body = "{\nconst arma::uword ilike_e = " + element + ";\nif (ilike_e >= ilike_U.n_rows) throw ilike_model_outside(\"the independence model: an element outside its variable\");\n";
      for (size_t k = 0; k < K; ++k)
      {
        ModelStatement valued = st;
        valued.value = this->with_element_value(st.value, x, block.domain[k]);
        body += "ilike_U(ilike_e, " + std::to_string(k) + ") += " + this->term_code(valued, context) + ";\n";
      }
      body += "}\n";
      CodeContext fresh;
      fresh.prior = true;
      u_body += "{\n" + hoist.declarations + this->loops_code(st, fresh, body, "") + "}\n";
    }
    std::string values = "const double ilike_values[" + std::to_string(K) + "] = {";
    for (size_t k = 0; k < K; ++k)
      values += (k > 0 ? ", " : "") + number_text(block.domain[k]);
    values += "};\n";
    auto indent = [](const std::string &body) {
      std::string out, line;
      std::stringstream lines(body);
      while (std::getline(lines, line)) out += "  " + line + "\n";
      return out;
    };
    std::string source = from_parameters ? "parameters[" + quoted(x) + "]" : "data[" + quoted(x) + "]";
    std::string log_body = u_body + values +
      "const arma::mat &ilike_x = " + source + ";\n"
      "if (ilike_x.n_elem != ilike_U.n_rows) throw ilike_model_outside(\"the independence model: an element outside its variable\");\n"
      "double log_density = 0.0;\n"
      "for (arma::uword e = 0; e < ilike_U.n_rows; ++e)\n{\n"
      "  double m = ilike_U(e, 0);\n  for (arma::uword k = 1; k < ilike_U.n_cols; ++k) m = std::max(m, ilike_U(e, k));\n"
      "  double total = 0.0;\n  for (arma::uword k = 0; k < ilike_U.n_cols; ++k) total += std::exp(ilike_U(e, k) - m);\n"
      "  int found = -1;\n  for (arma::uword k = 0; k < ilike_U.n_cols; ++k) if (ilike_x(e) == ilike_values[k]) found = (int)k;\n"
      "  if (found < 0) return -std::numeric_limits<double>::infinity();\n"
      "  log_density += ilike_U(e, found) - m - std::log(total);\n}\nreturn log_density;\n";
    std::string signature = from_parameters ? "(const Parameters &parameters)" : "(const Parameters &parameters, const Data &data)";
    this->deferred_function_code += "// the independence model of " + x + ": its terms that read one element, normalised over its domain (dev/plan.md 3.22 U4 step 2b)\n"
                                    "double " + log_name + signature + "\n{\n  try\n  {\n" + indent(log_body) +
                                    "  }\n  catch (const ilike_model_outside &)\n  {\n    return -std::numeric_limits<double>::infinity();\n  }\n}\n\n";
    if (simulate_name.empty())
      return;
    std::string simulate_body = "const Parameters &parameters = ilike_given;\n" + u_body + values +
      "arma::mat ilike_draw(ilike_rows, ilike_cols);\n"
      "for (arma::uword e = 0; e < ilike_U.n_rows; ++e)\n{\n"
      "  double m = ilike_U(e, 0);\n  for (arma::uword k = 1; k < ilike_U.n_cols; ++k) m = std::max(m, ilike_U(e, k));\n"
      "  double total = 0.0;\n  for (arma::uword k = 0; k < ilike_U.n_cols; ++k) total += std::exp(ilike_U(e, k) - m);\n"
      "  double u = runif(rng) * total, c = 0.0;\n  arma::uword chosen = ilike_U.n_cols - 1;\n"
      "  for (arma::uword k = 0; k < ilike_U.n_cols; ++k) { c += std::exp(ilike_U(e, k) - m); if (u < c) { chosen = k; break; } }\n"
      "  ilike_draw(e) = ilike_values[chosen];\n}\n"
      "Parameters ilike_output;\nilike_output[" + quoted(x) + "] = ilike_draw;\nreturn ilike_output;\n";
    this->deferred_function_code += "Parameters " + simulate_name + "(RandomNumberGenerator &rng, const Parameters &ilike_given)\n{\n  try\n  {\n" +
                                    indent(simulate_body) + "  }\n  catch (const ilike_model_outside &)\n  {\n    Rcpp::stop(\"the independence model of " + x +
                                    ": an index is outside its variable.\");\n  }\n}\n\n";
  }

  // (dev/plan.md 3.22 U4) the inner model of each block, for the general
  // engine: x as a parameter with its base measure (a prior factor, simulated
  // given the parameters), the terms (a likelihood factor reading x from the
  // parameters), and the moves on x's elements (gibbs on each element in
  // turn: one sweep per iteration). Its algorithm is prepared by the R binding.
  void build_block_engines()
  {
    // (step 2b) the outer factor of each declared block: its independence model
    for (const DeclaredBlock &block : this->declared_blocks)
    {
      const std::string name = "ilike_unnormalised_independence_" + block.x;
      this->independence_functions(block, name, "", false);
      RecipeValue factor = RecipeValue::list();
      factor.push_back(this->placeholder(name, "evaluate_log_likelihood"), "evaluate_log_likelihood");
      this->factor_entries[block.factor_position] = factor;
    }
    for (const std::string &x : this->block_variables)
    {
      const DeclaredBlock *declared = NULL;
      for (const DeclaredBlock &block : this->declared_blocks)
        if (block.x == x)
          declared = &block;
      const UnnormalisedStatement *record = NULL;
      for (const UnnormalisedStatement &r : this->unnormalised)
        if (r.variable == x)
          record = &r;
      const bool observed = this->data_names.count(x) > 0;
      std::vector<ModelStatement> base, terms;
      for (const ModelStatement &st : this->model_statements)
      {
        if ((st.op == "~") && (st.variable == x))
        {
          base.push_back(st);
          base.back().observed = false;
        }
        else if ((st.op == "+=") && (st.variable == record->factor))
          terms.push_back(st);
      }
      // x read from the parameters while the inner code is made
      if (observed)
        this->data_names.erase(x);
      auto indent = [](const std::string &body) {
        std::string out, line;
        std::stringstream lines(body);
        while (std::getline(lines, line)) out += "  " + line + "\n";
        return out;
      };
      const std::string catch_text = "  catch (const ilike_model_outside &)\n  {\n    return -std::numeric_limits<double>::infinity();\n  }\n";
      // the base measure: its log density and a draw
      std::string log_body = "double log_density = 0.0;\n";
      std::string rows = "1", cols = "1";
      if (!declared)
        this->variable_extent(x, rows, cols);
      std::string simulate_body = "Parameters parameters;\nparameters[" + quoted(x) + "] = arma::mat(" + rows + ", " + cols + ", arma::fill::zeros);\n";
      for (const ModelStatement &st : (declared ? std::vector<ModelStatement>() : base))
      {
        if (whole_target(st.value["function"].as_string()))
          this->error(st.node, "the base measure of " + x + " in a block is a distribution per element (" + x + "[i] ~ …).");
        CodeContext loop_context;
        loop_context.prior = true;
        for (const ModelLoop &loop : st.loops) loop_context.indices.insert(loop.index);
        Hoist hoist;
        CodeContext log_context = loop_context;
        log_context.hoist = &hoist;
        std::string target = this->target_code(st, log_context, false);
        CodeContext fresh;
        fresh.prior = true;
        log_body += "{\n" + hoist.declarations + this->loops_code(st, fresh, "log_density += " + this->density_code(st, target, log_context) + ";\n", "") + "}\n";
        std::string assign = this->target_code(st, loop_context, true) + " = " + this->random_code(st, loop_context) + ";\n";
        CodeContext fresh2;
        fresh2.prior = true;
        simulate_body += this->loops_code(st, fresh2, assign, "");
      }
      log_body += "return log_density;\n";
      simulate_body += "return parameters;\n";
      const std::string base_log = "ilike_unnormalised_base_log_" + x;
      const std::string base_simulate = "ilike_unnormalised_base_simulate_" + x;
      if (declared)
        this->independence_functions(*declared, base_log, base_simulate, true);
      else
      {
        this->deferred_function_code += "// the base measure of " + x + " (dev/plan.md 3.22 U4)\ndouble " + base_log + "(const Parameters &parameters)\n{\n  try\n  {\n" +
                                        indent(log_body) + "  }\n" + catch_text + "}\n\n";
        this->deferred_function_code += "Parameters " + base_simulate + "(RandomNumberGenerator &rng, const Parameters &ilike_given)\n{\n" + indent(simulate_body) + "}\n\n";
      }
      // the terms
      std::string term_body = "double log_density = 0.0;\n";
      for (const ModelStatement &st : terms)
      {
        CodeContext context;
        for (const ModelLoop &loop : st.loops) context.indices.insert(loop.index);
        Hoist hoist;
        context.hoist = &hoist;
        std::string statement_body = "log_density += " + this->term_code(st, context) + ";\n";
        CodeContext fresh;
        term_body += "{\n" + hoist.declarations + this->loops_code(st, fresh, statement_body, "") + "}\n";
      }
      term_body += "return log_density;\n";
      const std::string terms_function = "ilike_unnormalised_terms_" + x;
      this->deferred_function_code += "// the terms of the log density of " + x + " (dev/plan.md 3.22 U4)\ndouble " + terms_function +
                                      "(const Parameters &parameters, const Data &data)\n{\n  try\n  {\n" + indent(term_body) + "  }\n" + catch_text + "}\n\n";
      RecipeValue factors = RecipeValue::list();
      RecipeValue base_factor = RecipeValue::list();
      base_factor.push_back(this->placeholder(base_log, "evaluate_log_prior"), "evaluate_log_prior");
      base_factor.push_back(this->placeholder(base_simulate, "simulate_prior_given"), "simulate_prior_given");
      RecipeValue term_factor = RecipeValue::list();
      term_factor.push_back(this->placeholder(terms_function, "evaluate_log_likelihood"), "evaluate_log_likelihood");
      // their plates (as the outer model's factors have): a gibbs update of
      // one element evaluates only the terms that read it, so a sweep costs
      // O(n) rather than O(n^2) (dev/plan.md 3.22 U4, C297)
      {
        std::vector<const ModelStatement*> base_statements, term_statements;
        for (const ModelStatement &st : base) base_statements.push_back(&st);
        for (const ModelStatement &st : terms) term_statements.push_back(&st);
        const std::string base_suffix = "unnormalised_base_" + x, terms_suffix = "unnormalised_terms_" + x;
        const bool base_plate = !declared && this->plate_possible(base_statements), terms_plate = this->plate_possible(term_statements);
        if (base_plate)
          this->generate_plate(base_suffix, base_statements, true);
        if (terms_plate)
          this->generate_plate(terms_suffix, term_statements, false);
        RecipeValue variables = RecipeValue::list();
        for (const std::string &name : this->plate_variable_names)
          variables.push_back(RecipeValue(name));
        if (base_plate)
        {
          RecipeValue entry = this->plate_entry(base_suffix, x + "_base");
          entry.push_back(variables, "variables");
          base_factor.push_back(entry, "plate");
        }
        if (terms_plate)
        {
          RecipeValue entry = this->plate_entry(terms_suffix, x + "_terms");
          entry.push_back(variables, "variables");
          term_factor.push_back(entry, "plate");
        }
      }
      factors.push_back(base_factor, "");
      factors.push_back(term_factor, "");

      // the moves: gibbs on each element of x, in the base measure's loops
      std::string text = "ilike 1.0\nalgorithm ilike_engine {\n";
      size_t number = 0;
      if (declared)
      {
        // gibbs on each declared element, over its domain
        std::string values = "[";
        for (size_t k = 0; k < declared->domain.size(); ++k)
          values += (k > 0 ? ", " : "") + number_text(declared->domain[k]);
        values += "]";
        for (const ModelStatement &st : declared->declarations)
        {
          std::string loops_text;
          for (const ModelLoop &loop : st.loops)
            loops_text += "for (" + loop.index + " in " + this->ilike_text(loop.from) + ":" + this->ilike_text(loop.to) + ") ";
          std::string element = x + "[";
          for (size_t i = 0; i < st.indices.size(); ++i)
            element += (i > 0 ? ", " : "") + this->ilike_text(st.indices[i]);
          element += "]";
          ++number;
          text += "  " + loops_text + "move ilike_sweep_" + std::to_string(number) + " = gibbs(" + element + ", values = " + values + ")\n";
        }
      }
      for (const ModelStatement &st : (declared ? std::vector<ModelStatement>() : base))
      {
        std::string f = st.value["function"].as_string();
        if ((f != "bern") && (f != "binom") && (f != "categorical") && (f != "pois") && (f != "geom") && (f != "negbinom"))
          this->error(st.node, "the general engine moves " + x + "'s elements by gibbs moves, so its base measure is a discrete "
                               "distribution per element (bern, binom, categorical, …) for now.");
        std::string loops_text;
        for (const ModelLoop &loop : st.loops)
          loops_text += "for (" + loop.index + " in " + this->ilike_text(loop.from) + ":" + this->ilike_text(loop.to) + ") ";
        std::string element = x + "[";
        for (size_t i = 0; i < st.indices.size(); ++i)
          element += (i > 0 ? ", " : "") + this->ilike_text(st.indices[i]);
        element += "]";
        ++number;
        text += "  " + loops_text + "move ilike_sweep_" + std::to_string(number) + " = gibbs(" + element + ")\n";
      }
      text += "}\n";
      RecipeValue tree = parse_ilike_language(text, this->file + " (the moves of the general engine of " + x + ")");
      RecipeValue section = tree["sections"][0];
      // (the moves evaluate every inner factor; x is a parameter there)
      std::vector<bool> was_observed;
      for (ModelStatement &st : this->model_statements)
      {
        was_observed.push_back(st.observed);
        if ((st.op == "~") && (st.variable == x))
          st.observed = false;
      }
      std::map<size_t, std::set<std::string>> outer_reads;
      std::swap(outer_reads, this->generated_factor_reads);
      this->lowering_inner_algorithm = true;
      RecipeValue algorithm = this->build_algorithm(section);
      this->lowering_inner_algorithm = false;
      std::swap(outer_reads, this->generated_factor_reads);
      for (size_t k = 0; k < this->model_statements.size(); ++k)
        this->model_statements[k].observed = was_observed[k];
      if (observed)
        this->data_names.insert(x);

      RecipeValue inner = RecipeValue::list();
      inner.push_back(factors, "factor");
      RecipeValue algorithms = RecipeValue::list();
      algorithms.push_back(algorithm, "main");
      inner.push_back(algorithms, "algorithms");
      RecipeValue engine = RecipeValue::list();
      engine.push_back(inner, "inner");
      engine.push_back(RecipeValue(record->normaliser), "normaliser");
      this->unnormalised_engines.push_back(engine, x);
    }
  }

  void expand_unnormalised(const RecipeValue &statement, const std::vector<ModelLoop> &loops)
  {
    const RecipeValue &value = statement["value"];
    std::string kind = value["function"].as_string();
    if (kind == "unnormalised")
      return this->expand_user_unnormalised(statement, loops);
    if (!loops.empty())
      this->error(statement, kind + "(…) is the distribution of a whole field: write it outside loops (x ~ " + kind + "(…)).");
    if (kind_of(statement["target"]) != "name")
      this->error(statement, kind + "(…)'s target is a whole variable (x ~ " + kind + "(…), without an index).");
    const std::string x = statement["target"]["name"].as_string();
    Arguments arguments = this->split_arguments(value);
    std::vector<std::string> order = (kind == "ising") ? std::vector<std::string>{"beta", "nb", "nn"}
                                                       : std::vector<std::string>{"beta", "q", "nb", "nn"};
    std::set<std::string> allowed(order.begin(), order.end());
    allowed.insert("n");
    allowed.insert("normaliser");
    allowed.insert("gradient");
    allowed.insert("replicates");
    allowed.insert("likelihood");
    if (kind == "ising")
      allowed.insert("field");
    this->allow_only(value, arguments, allowed, order.size());
    std::map<std::string, RecipeValue> given;
    for (size_t k = 0; k < arguments.positional.size(); ++k)
      given[order[k]] = arguments.positional[k];
    for (const auto &kv : arguments.named)
      given[kv.first] = kv.second;
    RecipeValue normaliser_method;
    if (given.count("normaliser"))
    {
      normaliser_method = given["normaliser"];
      given.erase("normaliser");
    }
    RecipeValue gradient_method;
    if (given.count("gradient"))
    {
      gradient_method = given["gradient"];
      given.erase("gradient");
    }
    // likelihood = abc(…) | sl(…) (dev/plan.md 3.22 U3b): an observed field's
    // likelihood replaced by simulation-based inference with its own simulator
    RecipeValue likelihood_method;
    if (given.count("likelihood"))
    {
      likelihood_method = given["likelihood"];
      given.erase("likelihood");
      if (!normaliser_method.is_null() || !gradient_method.is_null())
        this->error(likelihood_method, kind + "(…, likelihood = …) replaces the field's likelihood by simulation, so normaliser = … and gradient = … do not apply.");
      if (!this->data_names.count(x))
        this->error(likelihood_method, kind + "(…, likelihood = …): " + x + " is an observed field (a data variable); simulation-based "
                                       "inference with the field's simulator needs the field to be the data.");
    }
    // replicates = R (dev/plan.md 3.22 U3b): x is R x n, R independent fields
    double replicates = 1.0;
    bool replicated = false;
    if (given.count("replicates"))
    {
      arma::mat number;
      if (!this->numeric(given["replicates"], number) || (number.n_elem != 1) || (number(0) < 1.0) || (number(0) != std::floor(number(0))))
        this->error(given["replicates"], kind + "(…): replicates is a whole number of at least 1, known when compiling.");
      replicates = number(0);
      replicated = true;
      given.erase("replicates");
    }
    for (const std::string &name : order)
      if (!given.count(name))
        this->error(value, kind + "(…): the argument " + name + " is missing (" + kind + "(" + joined(order, ", ") + ")).");
    for (const std::string &name : {std::string("nb"), std::string("nn")})
      if ((kind_of(given[name]) != "name") || !this->data_names.count(given[name]["name"].as_string()))
        this->error(given[name], kind + "(…): " + name + " is a data variable (the neighbours' lists, as in sum(k in 1:nn[i], …)).");
    const std::string nb = given["nb"]["name"].as_string(), nn = given["nn"]["name"].as_string();
    // the number of sites: n, or the length of nn given as values
    std::string sites;
    double sites_value = -1.0;
    if (given.count("n"))
      sites = this->ilike_text(given["n"]);
    else
    {
      for (const auto &item : this->literal_data)
        if (item.first == nn)
          sites_value = double(item.second.as_matrix().n_elem);
      if (sites_value < 0.0)
        this->error(value, kind + "(…): the number of sites is the length of " + nn + " when it is given as values in the data section; "
                    "otherwise give it, " + kind + "(…, n = …).");
      sites = number_text(sites_value);
    }
    double q = 2.0;
    if (kind == "potts")
    {
      arma::mat number;
      if (!this->numeric(given["q"], number) || (number.n_elem != 1) || (number(0) < 2.0) || (number(0) != std::floor(number(0))))
        this->error(given["q"], "potts(…): q, the number of colours, is a whole number of at least 2, known when compiling.");
      q = number(0);
    }
    std::string beta = this->ilike_text(given["beta"]);
    std::string factor = x + "_potential";
    // (dev/plan.md 3.22 U4, C302) field = h: an external field, in the spin
    // convention, adding h Σ_i s_i (s = 2x - 1) to the log density; h is a
    // number or an expression (one field for every site), or a vector with one
    // value per site (data given as values with several elements, or a
    // parameter its statements index)
    RecipeValue field;
    bool field_per_site = false;
    std::string field_vector;
    if (given.count("field"))
    {
      field = given["field"];
      given.erase("field");
      if (kind_of(field) == "name")
      {
        const std::string name = field["name"].as_string();
        for (const auto &item : this->literal_data)
          if ((item.first == name) && (item.second.as_matrix().n_elem > 1))
            field_per_site = true;
        for (const ModelStatement &st : this->model_statements)
          if ((st.variable == name) && (st.op == "~") && ((st.indices.size() > 0) || whole_target(st.value["function"].as_string())))
            field_per_site = true;
        if (field_per_site)
          field_vector = name;
      }
      if (!likelihood_method.is_null())
        this->error(likelihood_method, "ising(…, field = …, likelihood = …): simulation-based inference with an external field is not written yet "
                                       "(its summary would need the sum of the spins as well).");
      if (!gradient_method.is_null())
        this->error(gradient_method, "ising(…, field = …, gradient = …): the estimated gradient uses the statistic of beta alone; "
                                     "with an external field it is not written yet.");
    }
    std::string field_text;
    if (!field.is_null())
      field_text = field_per_site ? field_vector + "[ilike_site]" : "(" + this->ilike_text(field) + ")";

    // the statements, written in ilike and parsed (with replicates, x is
    // indexed [replicate, site], and the potential has one term per replicate,
    // the field's whole potential, so that data tempering adds whole replicates)
    auto site = [&](const std::string &index) {
      return replicated ? x + "[ilike_r, " + index + "]" : x + "[" + index + "]";
    };
    std::string base, potential;
    if (kind == "ising")
    {
      base = "bern(0.5)";
      potential = "(2 * " + site("ilike_site") + " - 1) * sum(ilike_k in 1:" + nn + "[ilike_site], 2 * " + site(nb + "[ilike_site, ilike_k]") + " - 1)";
    }
    else
    {
      base = "categorical([";
      for (int c = 0; c < int(q); ++c)
        base += (c ? ", " : "") + number_text(1.0 / q);
      base += "])";
      potential = "sum(ilike_k in 1:" + nn + "[ilike_site], equals(" + site("ilike_site") + ", " + site(nb + "[ilike_site, ilike_k]") + "))";
    }
    std::string text;
    if (!replicated)
      text = "ilike 1.0\nmodel {\n  for (ilike_site in 1:" + sites + ") " + x + "[ilike_site] ~ " + base + "\n" +
             "  for (ilike_site in 1:" + sites + ") factor " + factor + " += (" + beta + ") / 2 * " + potential +
             (field_text.empty() ? std::string() : " + " + field_text + " * (2 * " + site("ilike_site") + " - 1)") + "\n}\n";
    else
      text = "ilike 1.0\nmodel {\n  for (ilike_r in 1:" + number_text(replicates) + ") for (ilike_site in 1:" + sites + ") " + site("ilike_site") +
             " ~ " + base + "\n" +
             "  for (ilike_r in 1:" + number_text(replicates) + ") factor " + factor + " += (" + beta + ") / 2 * sum(ilike_site in 1:" + sites +
             ", " + potential + ")" +
             (field_text.empty() ? std::string() : " + sum(ilike_site in 1:" + sites + ", " + field_text + " * (2 * " + site("ilike_site") + " - 1))") +
             "\n}\n";
    if (likelihood_method.is_null())
    {
      RecipeValue tree = parse_ilike_language(text, this->file + " (" + kind + " of " + x + ")");
      const RecipeValue &statements = tree["sections"][0]["statements"];
      for (size_t k = 0; k < statements.size(); ++k)
        this->collect_model_statement(statements[k], std::vector<ModelLoop>());
    }

    // the parameters the normaliser depends on
    UnnormalisedStatement record;
    record.variable = x;
    record.kind = kind;
    record.factor = factor;
    std::set<std::string> found;
    this->read_parameters(given["beta"], found);
    if (!field.is_null())
      this->read_parameters(field, found);
    if (given.count("n"))
      this->read_parameters(given["n"], found);
    for (const std::string &parameter : found)
    {
      record.normaliser.push_back(parameter);
      if (normaliser_method.is_null() && likelihood_method.is_null())
        this->normaliser_parameters[parameter] = x;
    }
    this->unnormalised.push_back(record);

    // the simulators of x given the rest
    CodeContext context;
    std::string beta_code = this->scalar_code(given["beta"], context);
    std::string sites_code = given.count("n") ? this->scalar_code(given["n"], context) : number_text(sites_value);
    std::string sweep = "ilike_unnormalised_sweep_" + x, exact = "ilike_unnormalised_exact_" + x;
    std::string head =
      "  const arma::mat &nb = data[" + quoted(nb) + "];\n"
      "  const arma::mat &nn = data[" + quoted(nn) + "];\n"
      "  const double beta = " + beta_code + ";\n"
      "  const size_t n = (size_t)std::lround(" + sites_code + ");\n";
    // (C302) the external field at site i, h_i (spin convention)
    std::string field_term;   // (" + h_i" in the heat-bath probabilities)
    if (!field.is_null())
    {
      if (field_per_site)
        head += "  const arma::mat &ilike_field = " + std::string(this->data_names.count(field_vector) ? "data" : "parameters") + "[\"" + field_vector + "\"];\n"
                "  if (ilike_field.n_elem != n)\n    Rcpp::stop(\"ising(…, field = " + field_vector + "): " + field_vector + " has \" + std::to_string(ilike_field.n_elem) + \" values for \" + std::to_string(n) + \" sites.\");\n"
                "  auto ilike_h = [&](size_t i) { return ilike_field(i); };\n";
      else
        head += "  const double ilike_field_value = " + this->scalar_code(field, context) + ";\n"
                "  auto ilike_h = [&](size_t) { return ilike_field_value; };\n";
      field_term = " + ilike_h(i)";
    }
    std::string code = "// " + kind + " field " + x + " (dev/plan.md 3.20, S3): sweeps of single-site heat-bath updates given beta\n"
                       "void " + sweep + "(RandomNumberGenerator &rng, Parameters &parameters, const Data &data)\n{\n" + head +
                       "  arma::mat &x = parameters[" + quoted(x) + "];\n"
                       "  if (x.n_elem != n)\n  {\n    // (a first draw: from the base measure)\n    x = arma::mat(n, 1);\n";
    if (kind == "ising")
      code += "    for (size_t i = 0; i < n; ++i) x(i) = (runif(rng) < 0.5) ? 1.0 : 0.0;\n  }\n"
              "  for (size_t i = 0; i < n; ++i)\n  {\n"
              "    double s = 0.0;\n"
              "    for (size_t k = 0; k < (size_t)nn(i); ++k) s += 2.0 * x((size_t)nb(i, k) - 1) - 1.0;\n"
              "    x(i) = (runif(rng) < 1.0 / (1.0 + std::exp(-2.0 * (beta * s" + field_term + ")))) ? 1.0 : 0.0;\n  }\n}\n\n";
    else
      code += "    for (size_t i = 0; i < n; ++i) x(i) = 1.0 + std::min(std::floor(runif(rng) * (double)" + number_text(q) + "), (double)" +
              number_text(q - 1.0) + ");\n  }\n"
              "  std::vector<double> w(" + number_text(q) + ");\n"
              "  for (size_t i = 0; i < n; ++i)\n  {\n"
              "    std::fill(w.begin(), w.end(), 0.0);\n"
              "    for (size_t k = 0; k < (size_t)nn(i); ++k) w[(size_t)x((size_t)nb(i, k) - 1) - 1] += 1.0;\n"
              "    double top = *std::max_element(w.begin(), w.end()), total = 0.0;\n"
              "    for (double &v : w) { v = std::exp(beta * (v - top)); total += v; }\n"
              "    double u = runif(rng) * total;\n"
              "    size_t c = 0;\n"
              "    while ((c + 1 < w.size()) && (u > w[c])) { u -= w[c]; ++c; }\n"
              "    x(i) = double(c + 1);\n  }\n}\n\n";
    // the same sweep with the sites in reverse order (dev/plan.md 3.22 U3): a
    // sweep then a reverse sweep is a reversible kernel, which annealed
    // exchange needs (a sweep in one order alone is not reversible, and its
    // annealed exchange is not exact: checked by enumeration, C292)
    std::string reverse_sweep = "ilike_unnormalised_reverse_sweep_" + x;
    {
      std::string reversed = code;
      const std::string signature = "void " + sweep + "(";
      size_t at = reversed.find(signature);
      reversed.replace(at, signature.size(), "void " + reverse_sweep + "(");
      const std::string loop = "  for (size_t i = 0; i < n; ++i)\n  {\n";
      size_t where = reversed.find(loop);
      reversed.replace(where, loop.size(), "  for (size_t ilike_j = 0; ilike_j < n; ++ilike_j)\n  {\n    const size_t i = n - 1 - ilike_j;\n");
      size_t comment_end = reversed.find("\n");
      code += "// (in reverse order)" + reversed.substr(comment_end);
    }
    RecipeValue entry = RecipeValue::list();
    entry.push_back(RecipeValue(x), "variable");
    entry.push_back(RecipeValue(kind), "kind");
    entry.push_back(this->placeholder(sweep, "unnormalised_sweep"), "sweep");
    if (kind == "ising")
    {
      // monotone coupling from the past (Propp & Wilson 1996): two chains
      // started from all 0 and all 1 at time -T, run with the same random
      // numbers; heat-bath updates are monotone for beta >= 0, so when they
      // meet at time 0, every chain started at -T would have, and the state
      // is an exact draw. T doubles, reusing the random numbers of the most
      // recent sweeps.
      code += "// ising field " + x + ": an exact draw by monotone coupling from the past\n"
              "Parameters " + exact + "(RandomNumberGenerator &rng, const Parameters &parameters, const Data &data)\n{\n" + head +
              "  // (beta < 0: not monotone, so no draw; a field of NaN, which the\n"
              "  // estimate of the normalising constant takes as density 0)\n"
              "  if (beta < 0.0)\n"
              "    return Parameters(" + quoted(x) + ", arma::mat(n, 1, arma::fill::value(arma::datum::nan)));\n"
              "  std::vector<std::vector<double>> uniforms; // (the most recent sweep first: earlier sweeps are appended)\n"
              "  size_t T = 1;\n"
              "  arma::mat upper(n, 1), lower(n, 1);\n"
              "  while (true)\n  {\n"
              "    while (uniforms.size() < T)\n    {\n"
              "      std::vector<double> u(n);\n"
              "      for (size_t i = 0; i < n; ++i) u[i] = runif(rng);\n"
              "      uniforms.push_back(u);\n    }\n"
              "    upper.fill(1.0);\n    lower.fill(0.0);\n"
              "    for (size_t back = T; back > 0; --back)\n"
              "    {\n"
              "      const std::vector<double> &u = uniforms[back - 1]; // (from time -T to time 0)\n"
              "      for (size_t i = 0; i < n; ++i)\n      {\n"
              "        double su = 0.0, sl = 0.0;\n"
              "        for (size_t k = 0; k < (size_t)nn(i); ++k)\n        {\n"
              "          su += 2.0 * upper((size_t)nb(i, k) - 1) - 1.0;\n"
              "          sl += 2.0 * lower((size_t)nb(i, k) - 1) - 1.0;\n        }\n"
              "        upper(i) = (u[i] < 1.0 / (1.0 + std::exp(-2.0 * (beta * su" + field_term + ")))) ? 1.0 : 0.0;\n"
              "        lower(i) = (u[i] < 1.0 / (1.0 + std::exp(-2.0 * (beta * sl" + field_term + ")))) ? 1.0 : 0.0;\n      }\n"
              "    }\n"
              "    if (arma::approx_equal(upper, lower, \"absdiff\", 0.0))\n"
              "      return Parameters(" + quoted(x) + ", upper);\n"
              "    T = 2 * T;\n"
              "    if (double(T) * double(n) > 1e8)\n"
              "      Rcpp::stop(\"exact simulation of ising(...): coupling from the past did not coalesce: beta is far above the critical value, where exact draws take very long; use simulate = sweeps(m), approximate but in a fixed time.\");\n"
              "  }\n}\n\n";
      entry.push_back(this->placeholder(exact, "unnormalised_exact"), "exact");
    }
    else
    {
      // (dev/plan.md 3.22 U4 step 3) potts: coupling from the past on the
      // Fortuin-Kasteleyn random-cluster representation (Propp & Wilson
      // 1996). With p = 1 - exp(-beta), a configuration w of open edges has
      // weight p^|w| (1 - p)^(|E| - |w|) q^(clusters of w); colouring each
      // cluster uniformly from the q colours gives the potts field. The
      // heat-bath update of an edge opens it with probability p if its ends
      // are connected through the other open edges, and p/(p + q(1 - p))
      // otherwise: for q >= 1 this is monotone in w, so two chains from all
      // edges open and all closed, with the same random numbers, sandwich
      // every chain, and when they meet at time 0 the state is an exact draw.
      code += "// potts field " + x + ": an exact draw by coupling from the past on the random-cluster representation\n"
              "Parameters " + exact + "(RandomNumberGenerator &rng, const Parameters &parameters, const Data &data)\n{\n" + head +
              "  const double q = " + number_text(q) + ";\n"
              "  // (beta < 0: no random-cluster representation, so no draw; a field\n"
              "  // of NaN, which the estimate of the normalising constant takes as density 0)\n"
              "  if (beta < 0.0)\n"
              "    return Parameters(" + quoted(x) + ", arma::mat(n, 1, arma::fill::value(arma::datum::nan)));\n"
              "  // the edges (i < j) and, for each site, its edges\n"
              "  std::vector<size_t> from, to;\n"
              "  std::vector<std::vector<std::pair<size_t, size_t>>> adjacent(n);\n"
              "  for (size_t i = 0; i < n; ++i)\n"
              "    for (size_t k = 0; k < (size_t)nn(i); ++k)\n    {\n"
              "      size_t j = (size_t)nb(i, k) - 1;\n"
              "      if (i < j)\n      {\n"
              "        adjacent[i].push_back(std::make_pair(j, from.size()));\n"
              "        adjacent[j].push_back(std::make_pair(i, from.size()));\n"
              "        from.push_back(i);\n        to.push_back(j);\n      }\n    }\n"
              "  const size_t E = from.size();\n"
              "  const double p = 1.0 - std::exp(-beta);\n"
              "  const double p_apart = p / (p + q * (1.0 - p));\n"
              "  std::vector<size_t> stamp(n, 0), queue;\n"
              "  size_t visit = 0;\n"
              "  // are a and b connected through the open edges other than `skip`?\n"
              "  auto connected = [&](const std::vector<char> &open, size_t a, size_t b, size_t skip) {\n"
              "    ++visit;\n    queue.clear();\n    queue.push_back(a);\n    stamp[a] = visit;\n"
              "    for (size_t h = 0; h < queue.size(); ++h)\n    {\n"
              "      size_t s = queue[h];\n"
              "      if (s == b)\n        return true;\n"
              "      for (const std::pair<size_t, size_t> &edge : adjacent[s])\n"
              "        if ((edge.second != skip) && open[edge.second] && (stamp[edge.first] != visit))\n        {\n"
              "          stamp[edge.first] = visit;\n          queue.push_back(edge.first);\n        }\n    }\n"
              "    return false;\n  };\n"
              "  std::vector<std::vector<double>> uniforms; // (the most recent sweep first: earlier sweeps are appended)\n"
              "  size_t T = 1;\n"
              "  std::vector<char> upper(E), lower(E);\n"
              "  while (true)\n  {\n"
              "    while (uniforms.size() < T)\n    {\n"
              "      std::vector<double> u(E);\n"
              "      for (size_t e = 0; e < E; ++e) u[e] = runif(rng);\n"
              "      uniforms.push_back(u);\n    }\n"
              "    std::fill(upper.begin(), upper.end(), 1);\n    std::fill(lower.begin(), lower.end(), 0);\n"
              "    for (size_t back = T; back > 0; --back)\n    {\n"
              "      const std::vector<double> &u = uniforms[back - 1]; // (from time -T to time 0)\n"
              "      for (size_t e = 0; e < E; ++e)\n      {\n"
              "        upper[e] = (u[e] < (connected(upper, from[e], to[e], e) ? p : p_apart)) ? 1 : 0;\n"
              "        lower[e] = (u[e] < (connected(lower, from[e], to[e], e) ? p : p_apart)) ? 1 : 0;\n      }\n    }\n"
              "    if (upper == lower)\n      break;\n"
              "    T = 2 * T;\n"
              "    if (double(T) * double(E) > 1e8)\n"
              "      Rcpp::stop(\"exact simulation of potts(...): coupling from the past did not coalesce: beta is far above the critical value, where exact draws take very long; use simulate = sweeps(m), approximate but in a fixed time.\");\n"
              "  }\n"
              "  // each cluster of the open edges takes a colour drawn uniformly\n"
              "  arma::mat field(n, 1, arma::fill::zeros);\n"
              "  for (size_t start = 0; start < n; ++start)\n  {\n"
              "    if (field(start) != 0.0)\n      continue;\n"
              "    const double colour = 1.0 + std::min(std::floor(runif(rng) * q), q - 1.0);\n"
              "    queue.clear();\n    queue.push_back(start);\n    field(start) = colour;\n"
              "    for (size_t h = 0; h < queue.size(); ++h)\n"
              "      for (const std::pair<size_t, size_t> &edge : adjacent[queue[h]])\n"
              "        if (upper[edge.second] && (field(edge.first) == 0.0))\n        {\n"
              "          field(edge.first) = colour;\n          queue.push_back(edge.first);\n        }\n  }\n"
              "  return Parameters(" + quoted(x) + ", field);\n}\n\n";
      entry.push_back(this->placeholder(exact, "unnormalised_exact"), "exact");
    }
    std::vector<std::string> normaliser(record.normaliser.begin(), record.normaliser.end());
    entry.push_back(RecipeValue(normaliser), "normaliser");
    this->unnormalised_entries.push_back(entry);

    // log gamma(field | beta) up to a constant (the potential), for the
    // estimates of the normalising constant (dev/plan.md 3.20, S4)
    std::string potential_function = "ilike_unnormalised_potential_" + x;
    code += "double " + potential_function + "(const arma::mat &field, const Parameters &parameters, const Data &data)\n{\n" + head +
            "  double total = 0.0;\n"
            "  for (size_t i = 0; i < n; ++i)\n    for (size_t k = 0; k < (size_t)nn(i); ++k)\n" +
            ((kind == "ising") ? std::string("      total += (2.0 * field(i) - 1.0) * (2.0 * field((size_t)nb(i, k) - 1) - 1.0);\n")
                               : std::string("      total += (field(i) == field((size_t)nb(i, k) - 1)) ? 1.0 : 0.0;\n")) +
            (field.is_null() ? std::string("  return 0.5 * beta * total;\n}\n\n")
                             : std::string("  double ilike_potential = 0.5 * beta * total;\n"
                                           "  for (size_t i = 0; i < n; ++i) ilike_potential += ilike_h(i) * (2.0 * field(i) - 1.0);\n"
                                           "  return ilike_potential;\n}\n\n"));
    // d log gamma(field | beta)/d beta (the potential is beta times this), for
    // the estimated gradient of log 1/Z (dev/plan.md 3.22 U1b)
    std::string statistic_function = "ilike_unnormalised_statistic_" + x;
    code += "double " + statistic_function + "(const arma::mat &field, const Parameters &parameters, const Data &data)\n{\n" +
            "  const arma::mat &nb = data[" + quoted(nb) + "];\n  const arma::mat &nn = data[" + quoted(nn) + "];\n" +
            "  const size_t n = (size_t)std::lround(" + sites_code + ");\n" +
            "  double total = 0.0;\n"
            "  for (size_t i = 0; i < n; ++i)\n    for (size_t k = 0; k < (size_t)nn(i); ++k)\n" +
            ((kind == "ising") ? std::string("      total += (2.0 * field(i) - 1.0) * (2.0 * field((size_t)nb(i, k) - 1) - 1.0);\n")
                               : std::string("      total += (field(i) == field((size_t)nb(i, k) - 1)) ? 1.0 : 0.0;\n")) +
            "  return 0.5 * total;\n}\n\n";
    this->deferred_function_code += code;
    this->unnormalised.back().sweep = sweep;
    this->unnormalised.back().reverse_sweep = reverse_sweep;
    this->unnormalised.back().exact = exact;
    this->unnormalised.back().potential = potential_function;
    this->unnormalised.back().estimated = !normaliser_method.is_null();
    this->unnormalised.back().replicates = replicates;
    // (C308) and in the record given to normaliser_factor: estimate(…) read
    // the replicates from it, which until now held the default (1), so that
    // a replicated built-in field's estimate(…) estimated one 1/Z, not Z^-n
    record.replicates = replicates;

    if (!gradient_method.is_null())
      this->gradient_factor(statement, gradient_method, x, kind, given["beta"], sweep, exact, statistic_function);

    if (!likelihood_method.is_null())
      this->simulation_likelihood_factor(statement, likelihood_method, x, kind, nb, nn, sites_code, replicates, replicated, sweep, exact, statistic_function);

    if (!normaliser_method.is_null())
      this->normaliser_factor(statement, normaliser_method, x, kind, record, sweep, exact, potential_function);
  }

  // the draws of a field for a method (dev/plan.md 3.22 U4): exact if the
  // distribution has an exact draw (unless sweeps are asked for), sweeps
  // otherwise; simulate = exact | sweeps(m) chooses
  struct DrawMethod { bool exact; double sweeps; };
  DrawMethod draw_method(const RecipeValue *simulate, const UnnormalisedStatement &record, const RecipeValue &where)
  {
    DrawMethod d{!record.exact.empty(), record.default_sweeps};
    if (simulate != NULL)
    {
      arma::mat number;
      if ((kind_of(*simulate) == "name") && ((*simulate)["name"].as_string() == "exact"))
      {
        if (record.exact.empty())
          this->error(*simulate, (record.kind == "potts")
                                 ? std::string("simulate = exact: exact simulation is available for ising(…) fields so far; use sweeps(m).")
                                 : "simulate = exact: " + record.variable + "'s distribution has no exact draw (give simulate = exact(cpp::draw) in its statement); use sweeps(m).");
        d.exact = true;
      }
      else if ((kind_of(*simulate) == "call") && ((*simulate)["function"].as_string() == "sweeps") && ((*simulate)["arguments"].size() == 1) &&
               this->numeric((*simulate)["arguments"][0], number) && (number.n_elem == 1) && (number(0) >= 1.0))
      {
        d.exact = false;
        d.sweeps = std::floor(number(0));
      }
      else
        this->error(*simulate, "simulate = exact, or simulate = sweeps(m) (m sweeps, approximate).");
    }
    if (!d.exact && record.sweep.empty() && (record.kind != "block"))
      this->error(where, record.variable + "'s distribution has no sweep for draws by sweeps (give simulate = sweeps(cpp::sweep, m) in its statement).");
    return d;
  }

  // (dev/algorithms/conditional-smc.md B3) a latent path of several state
  // variables: written x or [x, v]; in the recipe the names joined by commas
  // ("x,v"; one name as it is, so that single-variable recipes are unchanged)
  std::vector<std::string> path_names(const RecipeValue &value, const std::string &form)
  {
    std::vector<std::string> names;
    auto add = [&](const RecipeValue &item) {
      if ((kind_of(item) != "name") || !item["namespace"].as_string().empty() || this->data_names.count(item["name"].as_string()) ||
          this->constant_names.count(item["name"].as_string()))
        this->error(item, form);
      for (const std::string &n : names)
        if (n == item["name"].as_string())
          this->error(item, form + " (" + n + " is named twice)");
      names.push_back(item["name"].as_string());
    };
    if (kind_of(value) == "vector")
    {
      const RecipeValue &elements = value["elements"];
      if (elements.size() == 0)
        this->error(value, form);
      for (size_t j = 0; j < elements.size(); ++j)
        add(elements[j]);
    }
    else
      add(value);
    return names;
  }
  static std::string joined_names(const std::vector<std::string> &names)
  {
    std::string out;
    for (const std::string &n : names)
      out += (out.empty() ? "" : ",") + n;
    return out;
  }
  static std::vector<std::string> split_names(const std::string &text)
  {
    std::vector<std::string> names;
    std::string current;
    for (char c : text)
    {
      if (c == ',') { names.push_back(current); current.clear(); }
      else current += c;
    }
    names.push_back(current);
    return names;
  }
  static std::string listed_names(const std::vector<std::string> &names)
  {
    if (names.size() == 1)
      return names[0];
    std::string out;
    for (const std::string &n : names)
      out += (out.empty() ? "" : ", ") + n;
    return "[" + out + "]";
  }
  // the recipe's path (joined) holds exactly these names, in any order
  static bool same_path(const std::string &recipe_path, const std::vector<std::string> &names)
  {
    std::vector<std::string> a = split_names(recipe_path), b = names;
    std::sort(a.begin(), a.end());
    std::sort(b.begin(), b.end());
    return a == b;
  }

  // (dev/algorithms/conditional-smc.md B1) sequence = annealing([0, b1, …, 1]):
  // a path's points in place of bridges = K's equal steps, strictly increasing
  // from 0 to 1, at least one between. With symmetric (an annealed move's path
  // between theta and theta'), the points must be symmetric about 1/2: the path
  // proposed back from theta' passes through position t at the distribution
  // the forward path reaches at 1 - t, and AIS within Metropolis-Hastings is
  // exact only if the two paths pass through the same distributions
  std::vector<double> annealing_schedule(const RecipeValue &value, const std::string &who, bool symmetric)
  {
    const std::string form = who + ": sequence = annealing([0, b1, …, 1]), the path's points, increasing from 0 to 1 with at least one between.";
    if ((kind_of(value) != "call") || (value["function"].as_string() != "annealing") || !value["namespace"].as_string().empty() ||
        (value["arguments"].size() != 1))
      this->error(value, form);
    arma::mat numbers;
    if (!this->numeric(value["arguments"][0], numbers) || (numbers.n_elem < 3))
      this->error(value, form);
    std::vector<double> schedule(numbers.begin(), numbers.end());
    if ((schedule.front() != 0.0) || (schedule.back() != 1.0))
      this->error(value, form + " (the first is 0 and the last 1)");
    for (size_t k = 1; k < schedule.size(); ++k)
      if (!(schedule[k] > schedule[k - 1]))
        this->error(value, form + " (each larger than the one before)");
    if (symmetric)
      for (size_t k = 0; k < schedule.size(); ++k)
        if (std::fabs(schedule[k] + schedule[schedule.size() - 1 - k] - 1.0) > 1e-12)
          this->error(value, who + ": the points of sequence = annealing([…]) must be symmetric about 1/2 (t and 1 - t both "
                             "points, e.g. [0, 0.1, 0.5, 0.9, 1]): the path proposed back from the new value passes through "
                             "the same distributions only then, which the move's acceptance needs.");
    return schedule;
  }

  // resampling = ess(p) (dev/plan.md 3.22 U3c): p, as SMC's criterion
  double ess_threshold(const RecipeValue &value, const std::string &where)
  {
    arma::mat number;
    if ((kind_of(value) != "call") || (value["function"].as_string() != "ess") || (value["arguments"].size() != 1) ||
        !this->numeric(value["arguments"][0], number) || (number.n_elem != 1) || !(number(0) > 0.0) || (number(0) > 1.0))
      this->error(value, where + ": resampling = ess(p), with 0 < p ≤ 1 (resample when the effective sample size falls below p times the number of runs), as for SMC.");
    return number(0);
  }

  // likelihood = abc(points = N, tolerance = e, kernel = uniform | gaussian,
  // tolerance_variable = v, simulate = …) | sl(points = N, simulate = …)
  // (dev/plan.md 3.22 U3b): the observed field's likelihood estimated by ABC or
  // synthetic likelihood (an sbi factor), with the field's generated simulator
  // (R fields with replicates) and its sufficient statistic (summed over
  // replicates) as the summary. sbi simulators and summaries do not see the
  // data, so the neighbour lists are written into the generated code: they
  // must be given as values in the data section.
  void simulation_likelihood_factor(const RecipeValue &statement, const RecipeValue &method, const std::string &x, const std::string &kind,
                                    const std::string &nb, const std::string &nn, const std::string &sites_code, double replicates, bool replicated,
                                    const std::string &sweep, const std::string &exact, const std::string &statistic_function)
  {
    std::string which = (kind_of(method) == "call") ? method["function"].as_string() : "";
    if ((which != "abc") && (which != "sl"))
      this->error(method, "likelihood = abc(points = N, tolerance = e) or sl(points = N): ABC or synthetic likelihood with the field's simulator.");
    Arguments arguments = this->split_arguments(method);
    if (which == "abc")
      this->allow_only(method, arguments, {"points", "tolerance", "kernel", "tolerance_variable", "scale", "simulate"}, 0);
    else
      this->allow_only(method, arguments, {"points", "simulate"}, 0);
    arma::mat number;
    double points = 100.0;
    if (arguments.has("points"))
    {
      if (!this->numeric(arguments.named["points"], number) || (number.n_elem != 1) || (number(0) < 1.0) || (number(0) != std::floor(number(0))))
        this->error(arguments.named["points"], which + "(…): points is a whole number of at least 1.");
      points = number(0);
    }
    // the draws: exact where there is an exact draw, sweeps(m) otherwise
    DrawMethod draws = this->draw_method(arguments.has("simulate") ? &arguments.named["simulate"] : NULL, this->unnormalised.back(), method);
    bool use_exact = draws.exact;
    double sweeps = draws.sweeps;
    if (!use_exact)
      this->notes.push_back("The simulations of " + x + " for " + which + "(…) are made by " + number_text(sweeps) +
                            " heat-bath sweeps, so they are approximate (more sweeps make them closer).");
    // the neighbour lists, written into the code
    auto literal = [&](const std::string &name) {
      for (const auto &item : this->literal_data)
        if (item.first == name)
          return item.second.as_matrix();
      this->error(method, kind + "(…, likelihood = …): " + name + " must be given as values in the data section (its values are written "
                          "into the simulator, which does not see the data).");
      return arma::mat();
    };
    auto matrix_code = [](const arma::mat &m) {
      std::string values;
      for (arma::uword k = 0; k < m.n_elem; ++k)
        values += (k ? ", " : "") + number_text(m(k));
      return "[]() { arma::mat m(std::vector<double>{" + values + "}); m.reshape(" + number_text(double(m.n_rows)) + ", " +
             number_text(double(m.n_cols)) + "); return m; }()";
    };
    arma::mat nb_values = literal(nb), nn_values = literal(nn);
    std::string data_function = "ilike_unnormalised_data_" + x, simulate_function = "ilike_unnormalised_simulate_" + x,
                summary_function = "ilike_unnormalised_summary_" + x;
    std::string code =
      "// the neighbour lists of " + x + ", for its simulator and summary (dev/plan.md 3.22 U3b)\n"
      "static Data " + data_function + "()\n{\n  Data data;\n"
      "  data[" + quoted(nb) + "] = " + matrix_code(nb_values) + ";\n"
      "  data[" + quoted(nn) + "] = " + matrix_code(nn_values) + ";\n  return data;\n}\n\n"
      "// " + number_text(replicates) + " field(s) " + x + " drawn at the parameters, for " + which + "(…)\n"
      "Data " + simulate_function + "(RandomNumberGenerator &rng, const Parameters &parameters)\n{\n"
      "  static const Data data = " + data_function + "();\n"
      "  const size_t n = (size_t)std::lround(" + sites_code + ");\n"
      "  arma::mat out(" + (replicated ? number_text(replicates) + ", n" : std::string("n, 1")) + ");\n"
      "  for (size_t r = 0; r < " + number_text(replicates) + "; ++r)\n  {\n"
      "    arma::mat u;\n";
    if (use_exact)
      code += "    Parameters drawn = " + exact + "(rng, parameters, data);\n    u = drawn[" + quoted(x) + "];\n";
    else
      code += "    Parameters state = parameters.deep_copy();\n"
              "    for (size_t k = 0; k < " + number_text(sweeps) + "; ++k) " + sweep + "(rng, state, data);\n"
              "    u = state[" + quoted(x) + "];\n";
    code += std::string(replicated ? "    out.row(r) = arma::vectorise(u).t();\n" : "    out = arma::vectorise(u);\n") +
      "  }\n  return Data(" + quoted(x) + ", out);\n}\n\n"
      "// the sufficient statistic of " + x + " (summed over replicates)\n"
      "Data " + summary_function + "(const Data &inputs)\n{\n"
      "  static const Data data = " + data_function + "();\n"
      "  const arma::mat &x = inputs[" + quoted(x) + "];\n"
      "  double total = 0.0;\n";
    if (replicated)
      code += "  for (arma::uword r = 0; r < x.n_rows; ++r)\n    total += " + statistic_function + "(arma::mat(x.row(r).t()), Parameters(), data);\n";
    else
      code += "  total = " + statistic_function + "(arma::vectorise(x), Parameters(), data);\n";
    // (under the data variable's own name, which the sbi estimators read)
    code += "  return Data(" + quoted(x) + ", arma::mat(1, 1, arma::fill::value(total)));\n}\n\n";
    this->deferred_function_code += code;
    // the method, as the sbi builtin
    std::string method_text;
    if (which == "sl")
      method_text = "sl(number_of_points = " + number_text(points) + ")";
    else
    {
      if (!arguments.has("tolerance"))
        this->error(method, "abc(…): the tolerance is missing (tolerance = e).");
      std::string kernel = "uniform";
      if (arguments.has("kernel"))
      {
        const RecipeValue &k = arguments.named["kernel"];
        if ((kind_of(k) != "name") || ((k["name"].as_string() != "uniform") && (k["name"].as_string() != "gaussian")))
          this->error(k, "abc(…): kernel is uniform or gaussian.");
        kernel = k["name"].as_string();
      }
      std::string variable = x + "_epsilon";
      if (arguments.has("tolerance_variable"))
      {
        if (kind_of(arguments.named["tolerance_variable"]) != "name")
          this->error(arguments.named["tolerance_variable"], "abc(…): tolerance_variable is a name.");
        variable = arguments.named["tolerance_variable"]["name"].as_string();
      }
      method_text = std::string(kernel == "uniform" ? "euclidean_uniform_abc" : "gaussian_abc") + "(number_of_points = " + number_text(points) +
                    ", tolerance_variable = " + variable + ", tolerance = " + this->ilike_text(arguments.named["tolerance"]) +
                    ", scale = [" + (arguments.has("scale") ? this->ilike_text(arguments.named["scale"]) : std::string("1")) + "])";
    }
    RecipeValue tree = parse_ilike_language("ilike 1.0\nmodel {\n  factor ilike_method = " + method_text + "\n}\n",
                                            this->file + " (" + which + " for " + x + ")");
    RecipeValue method_call = tree["sections"][0]["statements"][0]["value"];
    RecipeValue factor = RecipeValue::list();
    factor.push_back(this->placeholder(simulate_function, "simulate_data_model"), "simulate_data_model");
    factor.push_back(this->builtin_node(method_call, false), "sbi_likelihood");
    factor.push_back(this->placeholder(this->generate_string_function(x), "data_variable"), "data_variable");
    factor.push_back(this->placeholder(summary_function, "summary_statistics"), "summary_statistics");
    this->add_factor(statement, x + "_likelihood", factor);
  }

  // gradient = estimate(points = N, simulate = exact | sweeps(m)) (dev/plan.md
  // 3.22 U1b): the factor x_log_normaliser, whose value is 0 and whose
  // gradient in beta is an estimate of that of log 1/Z(beta), -E_beta[S(u)],
  // from N fields drawn at beta (UnnormalisedGradientEstimator), for
  // gradient-based proposals on beta (noisy Langevin, MALA-exchange)
  void gradient_factor(const RecipeValue &statement, const RecipeValue &method, const std::string &x, const std::string &kind,
                       const RecipeValue &beta, const std::string &sweep, const std::string &exact, const std::string &statistic_function)
  {
    if ((kind_of(method) != "call") || (method["function"].as_string() != "estimate"))
      this->error(method, "gradient = estimate(points = N, simulate = exact | sweeps(m)): the gradient of log 1/Z(beta), estimated from N draws.");
    if ((kind_of(beta) != "name") || this->data_names.count(beta["name"].as_string()) || this->constant_names.count(beta["name"].as_string()))
      this->error(beta, "gradient = estimate(…): beta is a parameter itself (a function of parameters is not written yet).");
    const std::string parameter = beta["name"].as_string();
    Arguments arguments = this->split_arguments(method);
    this->allow_only(method, arguments, {"points", "simulate"}, 1);
    double points = 10.0;
    arma::mat number;
    RecipeValue given_points = !arguments.positional.empty() ? arguments.positional[0]
                             : (arguments.has("points") ? arguments.named["points"] : RecipeValue());
    if (!given_points.is_null())
    {
      if (!this->numeric(given_points, number) || (number.n_elem != 1) || (number(0) < 1.0) || (number(0) != std::floor(number(0))))
        this->error(given_points, "estimate(…): points is a whole number of at least 1.");
      points = number(0);
    }
    if (statistic_function.empty())
      this->error(method, "gradient = estimate(…) needs d log gamma/d " + parameter + " (give statistic = cpp::f in " + x + "'s statement).");
    DrawMethod draws = this->draw_method(arguments.has("simulate") ? &arguments.named["simulate"] : NULL, this->unnormalised.back(), method);
    bool use_exact = draws.exact;
    double sweeps = draws.sweeps;
    RecipeValue settings = RecipeValue::list();
    settings.push_back(RecipeValue(x), "variable");
    settings.push_back(this->placeholder(statistic_function, "unnormalised_potential"), "statistic");
    if (!sweep.empty())
      settings.push_back(this->placeholder(sweep, "unnormalised_sweep"), "sweep");
    if (use_exact)
      settings.push_back(this->placeholder(exact, "unnormalised_exact"), "exact");
    settings.push_back(RecipeValue(sweeps), "sweeps");
    settings.push_back(RecipeValue(points), "points");
    settings.push_back(RecipeValue(parameter), "parameter");
    settings.push_back(RecipeValue(this->unnormalised.back().replicates), "replicates");
    RecipeValue factor = RecipeValue::list();
    factor.push_back(settings, "unnormalised_gradient");
    std::string name = x + "_log_normaliser";
    this->add_factor(statement, name, factor);
    this->generated_factor_reads[this->factor_numbers.at(name)] = std::set<std::string>{parameter};
    this->unnormalised.back().gradient_estimated = true;
  }

  // normaliser = sav(points = M, at = theta_hat, simulate = exact | sweeps(m))
  // (dev/plan.md 3.20, S4): the factor x_normaliser, an estimate of
  // 1/Z(theta) from M draws of the field (UnnormalisedNormaliserEstimator).
  // It reads only the normaliser's parameters, so moves on the field do not
  // evaluate it, and moves on its parameters draw new fields (pseudo-marginal).
  // (dev/plan.md 3.22 U9 R1) normaliser = estimate(smc(particles = P, steps =
  // T, sweeps = m, resampling = ess(p)), debias = none): log Z(theta) estimated
  // at each value of the parameters by SMC from the base measure, and
  // plugged in: the factor's value is -log Zhat(theta), kept with the state as
  // any estimated factor. exp(-log Zhat) is not unbiased for 1/Z, so the
  // posterior is approximate (the noisy plug-in), with a bias that falls as
  // the SMC's estimate improves.
  void estimate_factor(const RecipeValue &statement, const RecipeValue &method, const std::string &x, const std::string &kind,
                       const UnnormalisedStatement &record, const std::string &sweep, const std::string &potential_function)
  {
    if (record.normaliser.empty())
      this->error(method, "the normalising constant of " + x + "'s distribution depends on no parameter, so it cancels: normaliser = … is not needed.");
    Arguments arguments = this->split_arguments(method);
    this->allow_only(method, arguments, {"debias"}, 1);
    if (arguments.positional.size() != 1 || (kind_of(arguments.positional[0]) != "call") ||
        (arguments.positional[0]["function"].as_string() != "smc"))
      this->error(method, "normaliser = estimate(smc(particles = P, steps = T, sweeps = m, resampling = ess(p))): log Z estimated by SMC from " +
                          x + "'s base measure at each value of " + joined(record.normaliser, ", ") + ".");
    // debias = none (the plug-in) or roulette(continue = q, scale = k) (U9 R2)
    double roulette_continue = -1.0, roulette_scale = 1.0;
    double bp_blocks = -1.0, bp_mean = 1.0, bp_lower = 0.0;
    bool bp_correlated = true;
    bool use_taylor = false, taylor_cycling = true, taylor_joint = false;
    double taylor_pilot = 10.0, taylor_level = 0.01, taylor_alpha = 0.0, taylor_continue = -1.0;
    if (arguments.has("debias"))
    {
      const RecipeValue &debias = arguments.named["debias"];
      if ((kind_of(debias) == "call") && (debias["function"].as_string() == "roulette"))
      {
        Arguments roulette = this->split_arguments(debias);
        this->allow_only(debias, roulette, {"continue", "scale"}, 0);
        roulette_continue = 0.5;
        arma::mat number;
        if (roulette.has("continue"))
        {
          if (!this->numeric(roulette.named["continue"], number) || (number.n_elem != 1) || !(number(0) > 0.0) || !(number(0) < 1.0))
            this->error(roulette.named["continue"], "roulette(continue = q): q, the probability of continuing the series, is between 0 and 1.");
          roulette_continue = number(0);
        }
        if (roulette.has("scale"))
        {
          if (!this->numeric(roulette.named["scale"], number) || (number.n_elem != 1) || !(number(0) > 0.0))
            this->error(roulette.named["scale"], "roulette(scale = k): k, the scale of the series relative to the pilot estimate of Z, is positive.");
          roulette_scale = number(0);
        }
      }
      else if ((kind_of(debias) == "call") && (debias["function"].as_string() == "block_poisson"))
      {
        // (U9 R3a) block_poisson(blocks = lambda, mean = m, lower = a, correlated = true)
        Arguments bp = this->split_arguments(debias);
        this->allow_only(debias, bp, {"blocks", "mean", "lower", "correlated"}, 0);
        bp_blocks = 10.0;
        arma::mat number;
        if (bp.has("blocks"))
        {
          if (!this->numeric(bp.named["blocks"], number) || (number.n_elem != 1) || (number(0) < 1.0) || (number(0) != std::floor(number(0))))
            this->error(bp.named["blocks"], "block_poisson(blocks = lambda): lambda, the number of blocks, is a whole number of at least 1.");
          bp_blocks = number(0);
        }
        if (bp.has("mean"))
        {
          if (!this->numeric(bp.named["mean"], number) || (number.n_elem != 1) || !(number(0) > 0.0))
            this->error(bp.named["mean"], "block_poisson(mean = m): m, the mean number of estimates of Z in each block, is positive.");
          bp_mean = number(0);
        }
        bp_lower = -1.0 - bp_mean * bp_blocks;
        if (bp.has("lower"))
        {
          if (!this->numeric(bp.named["lower"], number) || (number.n_elem != 1) || !std::isfinite(number(0)))
            this->error(bp.named["lower"], "block_poisson(lower = a): a, the soft lower bound of -nu Zhat, is a number (by default -1 - mean blocks).");
          bp_lower = number(0);
        }
        if (bp.has("correlated"))
        {
          const RecipeValue &c = bp.named["correlated"];
          if (kind_of(c) != "logical")
            this->error(c, "block_poisson(correlated = true | false): whether a proposal keeps all blocks but one of the current estimate's random numbers.");
          bp_correlated = c["value"].as_bool();
        }
        if (record.replicates > 1.0)
          this->error(debias, "debias = block_poisson(…) with replicates is not available yet.");
      }
      else if ((kind_of(debias) == "call") && (debias["function"].as_string() == "taylor"))
      {
        // (U9 R4) taylor(cycling = true, pilot = n0, level = a, tuning = bootstrap | scale(alpha = a), continue = q, joint = false)
        use_taylor = true;
        Arguments ty = this->split_arguments(debias);
        this->allow_only(debias, ty, {"cycling", "pilot", "level", "tuning", "continue", "joint"}, 0);
        auto logical = [&](const char *name, bool &value) {
          if (!ty.has(name))
            return;
          const RecipeValue &v = ty.named[name];
          if (kind_of(v) != "logical")
            this->error(v, std::string("taylor(") + name + " = true | false).");
          value = v["value"].as_bool();
        };
        logical("cycling", taylor_cycling);
        logical("joint", taylor_joint);
        arma::mat number;
        if (ty.has("pilot"))
        {
          if (!this->numeric(ty.named["pilot"], number) || (number.n_elem != 1) || (number(0) < 2.0) || (number(0) != std::floor(number(0))))
            this->error(ty.named["pilot"], "taylor(pilot = n0): n0, the number of pilot estimates of Z at each value, is a whole number of at least 2.");
          taylor_pilot = number(0);
        }
        if (ty.has("level"))
        {
          if (!this->numeric(ty.named["level"], number) || (number.n_elem != 1) || !(number(0) > 0.0) || !(number(0) < 1.0))
            this->error(ty.named["level"], "taylor(level = a): a, the level of the bootstrap bound for the expansion point, is between 0 and 1.");
          taylor_level = number(0);
        }
        if (ty.has("continue"))
        {
          if (!this->numeric(ty.named["continue"], number) || (number.n_elem != 1) || !(number(0) > 0.0) || !(number(0) < 1.0))
            this->error(ty.named["continue"], "taylor(continue = q): q, the probability of continuing the series, is between 0 and 1.");
          taylor_continue = number(0);
        }
        if (ty.has("tuning"))
        {
          const RecipeValue &t = ty.named["tuning"];
          if ((kind_of(t) == "name") && (t["name"].as_string() == "bootstrap"))
            taylor_alpha = 0.0;
          else if ((kind_of(t) == "call") && (t["function"].as_string() == "scale"))
          {
            Arguments sc = this->split_arguments(t);
            this->allow_only(t, sc, {"alpha"}, 0);
            taylor_alpha = 1.0;
            if (sc.has("alpha"))
            {
              if (!this->numeric(sc.named["alpha"], number) || (number.n_elem != 1) || !(number(0) > 0.0) || !(number(0) < 2.0))
                this->error(sc.named["alpha"], "scale(alpha = a): the expansion point is the pilot mean over a, with a between 0 and 2.");
              taylor_alpha = number(0);
            }
          }
          else
            this->error(t, "taylor(tuning = bootstrap | scale(alpha = a)): Chopin et al.'s bootstrap rule for the expansion point and the truncation "
                           "(the default), or the expansion point at the pilot mean over a.");
        }
        if (taylor_joint && !(record.replicates > 1.0))
          this->error(debias, "taylor(joint = true) estimates Z^-n for n replicates at once: " + x + " has no replicates.");
      }
      else if (!((kind_of(debias) == "name") && (debias["name"].as_string() == "none")))
        this->error(debias, "estimate(…, debias = none | roulette(continue = q, scale = k) | block_poisson(blocks = lambda, mean = m, lower = a, "
                            "correlated = true) | taylor(cycling = true, pilot = n0, …)): the estimate of log Z plugged in (approximate), or an "
                            "unbiased estimate, which may be negative (signed pseudo-marginal MCMC): Lyne et al.'s Russian roulette, the "
                            "block-Poisson estimate, or the randomly truncated Taylor series.");
    }
    if ((kind != "block") && sweep.empty())
      this->error(method, "normaliser = estimate(smc(…)) moves fields by sweeps, and " + x + "'s distribution has none (give simulate = sweeps(cpp::sweep, m)).");
    const RecipeValue &smc = arguments.positional[0];
    Arguments smc_arguments = this->split_arguments(smc);
    this->allow_only(smc, smc_arguments, {"particles", "steps", "sweeps", "resampling", "resampling_scheme"}, 0);
    std::map<std::string, double> values = {{"particles", 200.0}, {"steps", 100.0}, {"sweeps", 1.0}};
    arma::mat number;
    for (auto &kv : values)
      if (smc_arguments.has(kv.first))
      {
        if (!this->numeric(smc_arguments.named[kv.first], number) || (number.n_elem != 1) || (number(0) < 1.0) || (number(0) != std::floor(number(0))))
          this->error(smc_arguments.named[kv.first], "smc(…): " + kv.first + " is a whole number of at least 1.");
        kv.second = number(0);
      }
    double resampling = 1.0;
    if (smc_arguments.has("resampling"))
      resampling = this->ess_threshold(smc_arguments.named["resampling"], "smc(…)");
    if (use_taylor)
      this->notes.push_back("normaliser = estimate(…, debias = taylor(…)): the randomly truncated Taylor-series estimate of 1/Z" +
                            std::string(taylor_joint ? "^n for the replicates jointly" : "") + " of " + x + "'s distribution (" +
                            (taylor_cycling ? "cycling" : "simple") + "), with " + std::to_string(int(taylor_pilot)) + " pilot estimates of Z at each value " +
                            (taylor_alpha > 0.0 ? "giving the expansion point" : "choosing the expansion point and the truncation by Chopin et al.'s bootstrap rule") +
                            ", is unbiased but may be negative, so MCMC targets its absolute value and records each iteration's sign: estimate posterior "
                            "expectations with signed_mean(…). Importance sampling and SMC weight by its absolute value and record the signs too (signed_mean; the evidence they return is that of the model, with its sign as an attribute).");
    else if (bp_blocks > 0.0)
      this->notes.push_back("normaliser = estimate(…, debias = block_poisson(…)): the block-Poisson estimate of exp(-nu Z) of " + x +
                            "'s distribution, with nu an auxiliary variable, is unbiased but may be negative, so MCMC targets its absolute value "
                            "and records each iteration's sign: estimate posterior expectations with signed_mean(…) (the Sign column of "
                            "load_mcmc_output). Importance sampling and SMC weight by its absolute value and record the signs too (signed_mean; the evidence they return is that of the model, with its sign as an attribute).");
    else if (roulette_continue < 0.0)
      this->notes.push_back("normaliser = estimate(…): log Z of " + x + "'s distribution is estimated by SMC at each value of " +
                            joined(record.normaliser, ", ") + " and plugged in, so the posterior is approximate (more particles and steps make it closer).");
    else
      this->notes.push_back("normaliser = estimate(…, debias = roulette(…)): the estimate of 1/Z of " + x + "'s distribution is unbiased but may be "
                            "negative, so MCMC targets its absolute value and records each iteration's sign: estimate posterior expectations with "
                            "signed_mean(…) (the Sign column of load_mcmc_output). Importance sampling and SMC weight by its absolute value and record the signs too (signed_mean; the evidence they return is that of the model, with its sign as an attribute).");
    RecipeValue settings = RecipeValue::list();
    settings.push_back(RecipeValue(x), "variable");
    if (!potential_function.empty())
      settings.push_back(this->placeholder(potential_function, "unnormalised_potential"), "potential");
    if (!sweep.empty())
      settings.push_back(this->placeholder(sweep, "unnormalised_sweep"), "sweep");
    if (kind == "block")
      settings.push_back(RecipeValue(x), "engine");
    settings.push_back(RecipeValue(values["sweeps"]), "sweeps");
    settings.push_back(RecipeValue(1.0), "points");
    settings.push_back(RecipeValue(record.normaliser), "normaliser");
    settings.push_back(RecipeValue(std::vector<double>(record.normaliser.size(), 0.0)), "at");
    if (record.replicates > 1.0)
      settings.push_back(RecipeValue(record.replicates), "replicates");
    RecipeValue plugin = RecipeValue::list();
    for (const auto &kv : values)
      plugin.push_back(RecipeValue(kv.second), kv.first);
    plugin.push_back(RecipeValue(resampling), "resampling");
    if (smc_arguments.has("resampling_scheme")) // (C384)
      plugin.push_back(RecipeValue(this->resampling_scheme_argument(smc_arguments.named["resampling_scheme"], "smc(…)")), "resampling_scheme");
    settings.push_back(plugin, "plugin");
    if (use_taylor)
    {
      RecipeValue ty = RecipeValue::list();
      ty.push_back(RecipeValue(taylor_cycling), "cycling");
      ty.push_back(RecipeValue(taylor_pilot), "pilot");
      ty.push_back(RecipeValue(taylor_level), "level");
      ty.push_back(RecipeValue(taylor_alpha), "alpha");
      ty.push_back(RecipeValue(taylor_continue), "continue");
      ty.push_back(RecipeValue(taylor_joint), "joint");
      settings.push_back(ty, "taylor");
    }
    if (bp_blocks > 0.0)
    {
      RecipeValue bp = RecipeValue::list();
      bp.push_back(RecipeValue(bp_blocks), "blocks");
      bp.push_back(RecipeValue(bp_mean), "mean");
      bp.push_back(RecipeValue(bp_lower), "lower");
      bp.push_back(RecipeValue(bp_correlated), "correlated");
      settings.push_back(bp, "block_poisson");
    }
    if (roulette_continue >= 0.0)
    {
      RecipeValue roulette = RecipeValue::list();
      roulette.push_back(RecipeValue(roulette_continue), "continue");
      roulette.push_back(RecipeValue(roulette_scale), "scale");
      settings.push_back(roulette, "roulette");
    }
    RecipeValue factor = RecipeValue::list();
    factor.push_back(settings, "unnormalised_normaliser");
    std::string name = x + "_normaliser";
    this->add_factor(statement, name, factor);
    this->generated_factor_reads[this->factor_numbers.at(name)] =
      std::set<std::string>(record.normaliser.begin(), record.normaliser.end());
  }

  void normaliser_factor(const RecipeValue &statement, const RecipeValue &method, const std::string &x, const std::string &kind,
                         const UnnormalisedStatement &record, const std::string &sweep, const std::string &exact,
                         const std::string &potential_function)
  {
    if ((kind_of(method) == "call") && (method["function"].as_string() == "estimate"))
      return this->estimate_factor(statement, method, x, kind, record, sweep, potential_function);
    if ((kind_of(method) != "call") || (method["function"].as_string() != "sav"))
      this->error(method, "normaliser = sav(points = M, at = value, simulate = exact | sweeps(m)): the single (M = 1) or "
                          "multiple auxiliary variable method; or normaliser = estimate(smc(…)), log Z estimated at each value.");
    if (record.normaliser.empty())
      this->error(method, "the normalising constant of " + x + "'s distribution depends on no parameter, so it cancels: "
                          "normaliser = … is not needed.");
    Arguments arguments = this->split_arguments(method);
    this->allow_only(method, arguments, {"points", "at", "simulate", "bridges", "bridge_sweeps", "resampling", "resampling_scheme", "normalise", "waste_free"}, 2);
    std::map<std::string, RecipeValue> given;
    std::vector<std::string> order = {"points", "at"};
    for (size_t k = 0; k < arguments.positional.size(); ++k)
      given[order[k]] = arguments.positional[k];
    for (const auto &kv : arguments.named)
      given[kv.first] = kv.second;
    const std::string named_example = [&]() {
      std::string text = "[";
      for (size_t j = 0; j < record.normaliser.size(); ++j)
        text += (j > 0 ? ", " : "") + record.normaliser[j] + " = …";
      return text + "]";
    }();
    if (!given.count("at"))
      this->error(method, "sav(…): at = " + std::string(record.normaliser.size() == 1 ? "value" : named_example) + ", the value of " +
                          joined(record.normaliser, ", ") + " at which the auxiliary distribution of the draws is taken (a value near the "
                          "posterior's, e.g. a pseudo-likelihood estimate), is needed.");
    // theta_hat: a number when the normalising constant depends on one
    // parameter, otherwise one named value per parameter (any parameter
    // vector: the paths move them together, dev/plan.md 3.22 C301)
    arma::mat number;
    std::vector<double> at(record.normaliser.size());
    const RecipeValue &at_node = given["at"];
    if ((record.normaliser.size() == 1) && this->numeric(at_node, number) && (number.n_elem == 1) &&
        !((kind_of(at_node) == "vector") && !at_node["elements"].names().empty() && !at_node["elements"].names()[0].empty()))
      at[0] = number(0);
    else
    {
      std::vector<std::string> names = (kind_of(at_node) == "vector") ? at_node["elements"].names() : std::vector<std::string>();
      bool all_named = (kind_of(at_node) == "vector") && (names.size() == at_node["elements"].size());
      for (const std::string &name : names)
        if (name.empty())
          all_named = false;
      if (!all_named)
        this->error(at_node, "sav(…): at gives the value of each parameter of the normalising constant by name, at = " + named_example +
                             " (numbers known when compiling).");
      std::set<std::string> seen;
      for (size_t k = 0; k < names.size(); ++k)
      {
        auto where = std::find(record.normaliser.begin(), record.normaliser.end(), names[k]);
        if (where == record.normaliser.end())
          this->error(at_node, "sav(…, at = …): " + names[k] + " is not a parameter of the normalising constant of " + x + " (" +
                               joined(record.normaliser, ", ") + ").");
        if (!this->numeric(at_node["elements"][k], number) || (number.n_elem != 1))
          this->error(at_node, "sav(…, at = …): the value of " + names[k] + " is a number known when compiling.");
        at[where - record.normaliser.begin()] = number(0);
        seen.insert(names[k]);
      }
      for (const std::string &name : record.normaliser)
        if (!seen.count(name))
          this->error(at_node, "sav(…, at = …): the value of " + name + " is missing (at = " + named_example + ").");
    }
    double points = 1.0;
    if (given.count("points"))
    {
      if (!this->numeric(given["points"], number) || (number.n_elem != 1) || (number(0) < 1.0) || (number(0) != std::floor(number(0))))
        this->error(given["points"], "sav(…): points is a whole number of at least 1.");
      points = number(0);
    }
    // (dev/plan.md 3.22 U0) bridges = K: the annealed estimate, with
    // bridge_sweeps heat-bath sweeps at each of the K bridges
    double bridges = 0.0, bridge_sweeps = 1.0;
    for (const char *setting : {"bridges", "bridge_sweeps"})
      if (given.count(setting))
      {
        double lowest = (std::string(setting) == "bridges") ? 0.0 : 1.0;
        if (!this->numeric(given[setting], number) || (number.n_elem != 1) || (number(0) < lowest) || (number(0) != std::floor(number(0))))
          this->error(given[setting], std::string("sav(…): ") + setting + " is a whole number of at least " + number_text(lowest) + ".");
        (std::string(setting) == "bridges" ? bridges : bridge_sweeps) = number(0);
      }
    if (given.count("bridge_sweeps") && (bridges == 0.0))
      this->error(given["bridge_sweeps"], "sav(…): bridge_sweeps is the number of sweeps at each bridge, so it goes with bridges = K (K ≥ 1).");
    // the draws: exact when the distribution has an exact draw (coupling from
    // the past for ising); sweeps(m) otherwise (approximate: the estimate is
    // then biased, by an amount that falls as m grows)
    DrawMethod draws = this->draw_method(given.count("simulate") ? &given["simulate"] : NULL, this->unnormalised.back(), method);
    bool use_exact = draws.exact;
    double sweeps = draws.sweeps;
    if (!use_exact)
      this->notes.push_back("The draws of " + x + " for its normalising constant are made by " + number_text(sweeps) +
                            (kind == "block" ? " sweeps of gibbs moves" : " heat-bath sweeps") +
                            ", so they are approximate, and so is the posterior of " + joined(record.normaliser, ", ") +
                            " (more sweeps make it closer).");
    RecipeValue settings = RecipeValue::list();
    settings.push_back(RecipeValue(x), "variable");
    if (!potential_function.empty())
      settings.push_back(this->placeholder(potential_function, "unnormalised_potential"), "potential");
    if (kind == "block")
    {
      // (dev/plan.md 3.22 U4) the general engine: the package's SMC on x's
      // inner model, for the draws, the paths and normalise
      settings.push_back(RecipeValue(x), "engine");
      if (given.count("waste_free"))
      {
        if (!this->numeric(given["waste_free"], number) || (number.n_elem != 1) || (number(0) < 1.0) || (number(0) != std::floor(number(0))))
          this->error(given["waste_free"], "sav(…): waste_free is a whole number of chains of at least 1.");
        settings.push_back(RecipeValue(number(0)), "waste_free");
      }
    }
    else if (given.count("waste_free"))
      this->error(given["waste_free"], "sav(…, waste_free = …) is for the general engine (a distribution written as a block, "
                                       "x ~ unnormalised(…) { … }); the fast engine has no waste-free SMC.");
    if (!sweep.empty())
      settings.push_back(this->placeholder(sweep, "unnormalised_sweep"), "sweep");
    else if ((kind != "block") && ((bridges > 0.0) || given.count("normalise")))
      this->error(method, "sav(…, bridges = …) and normalise = … move fields by sweeps, and " + x + "'s distribution has none (give simulate = sweeps(cpp::sweep, m)).");
    if (use_exact)
      settings.push_back(this->placeholder(exact, "unnormalised_exact"), "exact");
    settings.push_back(RecipeValue(sweeps), "sweeps");
    settings.push_back(RecipeValue(points), "points");
    settings.push_back(RecipeValue(record.normaliser), "normaliser");
    settings.push_back(RecipeValue(at), "at");
    if (this->unnormalised.back().replicates > 1.0)
      settings.push_back(RecipeValue(this->unnormalised.back().replicates), "replicates");
    if (bridges > 0.0)
    {
      settings.push_back(RecipeValue(bridges), "bridges");
      settings.push_back(RecipeValue(bridge_sweeps), "bridge_sweeps");
    }
    // (dev/efficiency.md W0; owner 2026-11-29) waste_free = M: waste-free SMC
    // resamples at every step, so the annealed runs are moved together and
    // resampled at every bridge (resampling given is refused), M chains of
    // points/M runs
    if (given.count("waste_free") && (kind == "block"))
    {
      const double chains = this->numeric(given["waste_free"], number) ? number(0) : 0.0;
      if (given.count("resampling"))
        this->error(given["resampling"], "sav(…, waste_free = M): waste-free SMC resamples at every step, so leave resampling out.");
      if ((bridges == 0.0) || (points < 2.0) || (chains >= points) || (std::fmod(points, chains) != 0.0))
        this->error(given["waste_free"], "sav(…, waste_free = M): the annealed runs are M waste-free chains of points/M runs each, so it needs "
                                         "bridges = K (K ≥ 1) and points = N with M dividing N and less than it.");
      settings.push_back(RecipeValue(1.0), "resampling");
    }
    // (dev/plan.md 3.22 U3c) resampling = ess(p), as for SMC: the annealed
    // runs moved together, resampled when their ESS falls below p M
    if (given.count("resampling"))
    {
      if ((bridges == 0.0) || (points < 2.0))
        this->error(given["resampling"], "sav(…, resampling = ess(p)) resamples the annealed runs between bridges, so it needs bridges = K (K ≥ 1) and points = M (M ≥ 2).");
      settings.push_back(RecipeValue(this->ess_threshold(given["resampling"], "sav(…)")), "resampling");
    }
    // (C384) the scheme of the runs' resampling (with resampling = ess(p), or
    // waste_free = M, which resamples at every step)
    if (given.count("resampling_scheme"))
    {
      if (!given.count("resampling") && !given.count("waste_free"))
        this->error(given["resampling_scheme"], "sav(…, resampling_scheme = …) is the scheme of the annealed runs' resampling, so it needs "
                    "resampling = ess(p) (or waste_free = M).");
      settings.push_back(RecipeValue(this->resampling_scheme_argument(given["resampling_scheme"], "sav(…)")), "resampling_scheme");
    }
    // (dev/plan.md 3.22 U3b) normalise = smc(particles = P, steps = T, sweeps = m):
    // log Z(at) estimated before the run and removed, so that evidence is reported
    if (given.count("normalise"))
    {
      const RecipeValue &normalise = given["normalise"];
      if ((kind_of(normalise) != "call") || (normalise["function"].as_string() != "smc"))
        this->error(normalise, "sav(…, normalise = smc(particles = P, steps = T, sweeps = m)): log Z(at), estimated by SMC from the field's base measure.");
      Arguments smc_arguments = this->split_arguments(normalise);
      this->allow_only(normalise, smc_arguments, {"particles", "steps", "sweeps", "resampling", "resampling_scheme"}, 0);
      std::map<std::string, double> values = {{"particles", 200.0}, {"steps", 100.0}, {"sweeps", 1.0}};
      double resampling = 1.0;
      if (smc_arguments.has("resampling"))
        resampling = this->ess_threshold(smc_arguments.named["resampling"], "smc(…)");
      for (auto &kv : values)
        if (smc_arguments.has(kv.first))
        {
          if (!this->numeric(smc_arguments.named[kv.first], number) || (number.n_elem != 1) || (number(0) < 1.0) || (number(0) != std::floor(number(0))))
            this->error(smc_arguments.named[kv.first], "smc(…): " + kv.first + " is a whole number of at least 1.");
          kv.second = number(0);
        }
      // (dev/efficiency.md W0) waste_free = M applies to this SMC too
      if (given.count("waste_free") && (kind == "block"))
      {
        arma::mat chains_value;
        const double chains = this->numeric(given["waste_free"], chains_value) ? chains_value(0) : 0.0;
        if (smc_arguments.has("resampling"))
          this->error(smc_arguments.named["resampling"], "sav(…, waste_free = M, normalise = smc(…)): waste-free SMC resamples at every step, so leave resampling out.");
        if ((chains >= values["particles"]) || (std::fmod(values["particles"], chains) != 0.0))
          this->error(normalise, "sav(…, waste_free = M, normalise = smc(particles = P, …)): M must divide P and be less than it.");
      }
      RecipeValue entry = RecipeValue::list();
      for (const auto &kv : values)
        entry.push_back(RecipeValue(kv.second), kv.first);
      entry.push_back(RecipeValue(resampling), "resampling");
      if (smc_arguments.has("resampling_scheme")) // (C384)
        entry.push_back(RecipeValue(this->resampling_scheme_argument(smc_arguments.named["resampling_scheme"], "smc(…)")), "resampling_scheme");
      settings.push_back(entry, "normalise");
    }
    RecipeValue factor = RecipeValue::list();
    factor.push_back(settings, "unnormalised_normaliser");
    std::string name = x + "_normaliser";
    this->add_factor(statement, name, factor);
    this->generated_factor_reads[this->factor_numbers.at(name)] =
      std::set<std::string>(record.normaliser.begin(), record.normaliser.end());
  }

  // (C401, step 3 item 2a) length(y), nrow(y) and ncol(y) of literal data or
  // a constant, folded to numbers when the statements are collected, so that
  // loop bounds (for (t in 2:length(y))) and expressions read them as numbers
  // known when compiling. Data given by a function have no size until run
  // time, so they are refused.
  RecipeValue fold_sizes(const RecipeValue &e) const
  {
    if (!e.is_list())
      return e;
    if ((kind_of(e) == "call") && e["namespace"].as_string().empty())
    {
      const std::string f = e["function"].as_string();
      if ((f == "length") || (f == "nrow") || (f == "ncol"))
      {
        const RecipeValue &arguments = e["arguments"];
        if ((arguments.size() != 1) || (kind_of(arguments[0]) != "name") || !arguments[0]["namespace"].as_string().empty())
          this->error(e, f + "(…) takes the name of data given as values, or of a constant (e.g. " + f + "(y)).");
        const std::string name = arguments[0]["name"].as_string();
        bool found = false;
        arma::mat value;
        for (const auto &item : this->literal_data)
          if (item.first == name)
          {
            value = item.second.as_matrix();
            found = true;
          }
        if (!found && this->constant_names.count(name))
        {
          const RecipeValue *given = NULL;
          if (this->constant_values.is_list() && this->constant_values.contains(name))
            given = &this->constant_values[name];
          else if (this->constants.contains(name))
            given = &this->constants[name];
          if ((given != NULL) && given->is_numeric())
          {
            value = given->as_matrix();
            found = true;
          }
        }
        if (!found)
        {
          if (this->data_names.count(name))
            this->error(e, f + "(" + name + "): " + name + " is data given by a function, whose size is not known when compiling "
                        "(give the size as a constant, or the data as values).");
          this->error(e, f + "(" + name + "): " + name + " is not data given as values or a constant with a value, so its size is "
                      "not known when compiling.");
        }
        const double n = (f == "length") ? (double)value.n_elem : ((f == "nrow") ? (double)value.n_rows : (double)value.n_cols);
        return number_element(n, e);
      }
    }
    RecipeValue copy = RecipeValue::list();
    std::vector<std::string> names = e.names();
    for (size_t k = 0; k < e.size(); ++k)
      copy.push_back(this->fold_sizes(e[k]), (k < names.size()) ? names[k] : std::string());
    return copy;
  }

  void collect_model_statement(const RecipeValue &statement, std::vector<ModelLoop> loops)
  {
    this->collect_folded_statement(this->fold_sizes(statement), loops);
  }

  void collect_folded_statement(const RecipeValue &statement, std::vector<ModelLoop> loops)
  {
    std::string keyword = statement["keyword"].as_string();
    if ((keyword.empty()) && statement.contains("operator") && (statement["operator"].as_string() == "~") &&
        is_unnormalised_builtin(statement["value"]))
    {
      this->expand_unnormalised(statement, loops);
      return;
    }
    if (keyword == "for")
    {
      const RecipeValue &range = statement["range"];
      if (kind_of(range) != "binary" || range["operator"].as_string() != ":")
        this->error(statement, "a loop's range is from:to (e.g. for (i in 1:n)).");
      ModelLoop loop;
      loop.index = statement["index"].as_string();
      for (const ModelLoop &l : loops)
        if (l.index == loop.index)
          this->error(statement, "the index " + loop.index + " is already used by an enclosing loop.");
      loop.from = range["left"];
      loop.to = range["right"];
      loops.push_back(loop);
      const RecipeValue &body = statement["body"];
      for (size_t k = 0; k < body.size(); ++k)
        this->collect_folded_statement(body[k], loops);
      return;
    }
    std::string op = statement["operator"].as_string();
    if (op == "+=")
    {
      // a term of a named factor, not tied to a variable: factor name += expression
      if (keyword != "factor")
        this->error(statement, "\"+=\" adds a term to a named factor: factor name += expression.");
      if (kind_of(statement["target"]) != "name")
        this->error(statement, "a factor's name has no index (factor name += expression; the loop gives the terms).");
      ModelStatement st;
      st.op = op;
      st.node = statement;
      st.loops = loops;
      st.variable = statement["target"]["name"].as_string();
      st.indices = RecipeValue::list();
      st.value = statement["value"];
      st.observed = true; // (a likelihood factor: not part of the prior, and no target to read)
      if (this->data_names.count(st.variable) || this->constant_names.count(st.variable))
        this->error(statement, st.variable + " is " + (this->data_names.count(st.variable) ? "data" : "a constant") +
                    ", so it cannot name a factor of terms (choose another name).");
      if (!this->model_factor_position.count(st.variable))
      {
        this->define(statement, st.variable);
        this->factor_entries.push_back(RecipeValue::list());
        this->factor_numbers[st.variable] = this->factor_entries.size();
        this->model_factor_position[st.variable] = this->factor_entries.size() - 1;
      }
      this->model_statements.push_back(st);
      return;
    }
    if (!keyword.empty() || (op != "~" && op != "<-"))
      this->error(statement, "inside a loop, a statement is \"y[i] ~ distribution(…)\", \"mu[i] <- expression\" "
                  "or \"factor name += expression\".");
    ModelStatement st;
    st.op = op;
    st.node = statement;
    st.loops = loops;
    const RecipeValue &target = statement["target"];
    if (kind_of(target) == "index")
    {
      st.variable = target["target"]["name"].as_string();
      st.indices = target["indices"];
    }
    else
    {
      st.variable = target["name"].as_string();
      st.indices = RecipeValue::list();
    }
    st.value = statement["value"];
    st.observed = this->data_names.count(st.variable) > 0;
    if (this->constant_names.count(st.variable))
      this->error(statement, st.variable + " is a constant, so it cannot be the target of a model statement.");
    if (op == "<-" && st.observed)
      this->error(statement, st.variable + " is data, so it cannot be a deterministic node.");
    if (op == "~")
    {
      if (kind_of(st.value) != "call")
        this->error(st.value, "after \"~\" a distribution is needed (e.g. norm(mu, sigma)).");
      // the factor this statement belongs to, at its first statement's place
      std::string factor_name = st.observed ? st.variable : std::string("model_prior");
      if (!this->model_factor_position.count(factor_name))
      {
        // (named after its data variable, or model_prior: not a new name
        // for the duplicate check, but distinct from the other factors)
        if (this->factor_numbers.count(factor_name))
          this->error(statement, "there is already a factor called " + factor_name + ".");
        this->factor_entries.push_back(RecipeValue::list());
        this->factor_numbers[factor_name] = this->factor_entries.size();
        this->model_factor_position[factor_name] = this->factor_entries.size() - 1;
      }
    }
    this->model_statements.push_back(st);
  }

  // --- generating C++ for the statements

  // the lookups by name of one statement's code, made before its loops
  struct Hoist
  {
    std::map<std::string, std::string> names; // expression -> local name
    std::string declarations;
  };
  size_t hoist_count = 0;

  struct CodeContext
  {
    bool prior = false;                 // in the prior's functions (no runtime data)
    std::set<std::string> indices;      // loop indices in scope
    std::string data = "data";          // how the runtime data are reached ("data" or "(*data)")
    bool node = false;                  // in a deterministic node's function (data is a pointer, nullptr in the prior)
    Hoist *hoist = nullptr;             // when set, lookups by name are made once, before the statement's loops (hoisted)
  };


  bool is_deterministic(const std::string &name) const
  {
    for (const ModelStatement &st : this->model_statements)
      if (st.op == "<-" && st.variable == name)
        return true;
    return false;
  }

  // a deterministic node computed by a C++ function, x <- cpp::f(a, b, …)
  // (dev/plan.md 3.21 (2)): a whole matrix
  bool is_cpp_node(const std::string &name) const
  {
    if (!this->is_deterministic(name))
      return false;
    const RecipeValue &value = this->deterministic_statement(name).value;
    return (kind_of(value) == "call") && (value["namespace"].as_string() == "cpp");
  }
  std::string cpp_node_call(const std::string &name, const CodeContext &context) const
  {
    std::string data = context.prior ? std::string("nullptr") : (context.node ? std::string("data") : std::string("&data"));
    return "ilike_model_node_matrix_" + name + "(parameters, " + data + ")";
  }

  // (M5c) a node whose value is a matrix expression: written with %*%, t(),
  // solve(), a column or rows of expressions [..], a row x[e, ], or another
  // matrix node, in element-wise arithmetic or alone
  bool matrix_form(const RecipeValue &e, int depth = 0) const
  {
    if (!e.is_list() || (depth > 50))
      return false;
    const std::string kind = kind_of(e);
    if ((kind == "binary") && (e["operator"].as_string() == "%*%"))
      return true;
    if (this->is_matrix_call(e) || (kind == "vector") || is_row(e))
      return true;
    if ((kind == "name") && e["namespace"].as_string().empty())
      return this->is_whole_node(e["name"].as_string(), depth + 1);
    if (kind == "binary")
    {
      const std::string op = e["operator"].as_string();
      if ((op == "+") || (op == "-") || (op == "*") || (op == "/"))
        return this->matrix_form(e["left"], depth + 1) || this->matrix_form(e["right"], depth + 1);
      return false;
    }
    if (kind == "unary")
      return this->matrix_form(e["operand"], depth + 1);
    return false;
  }
  // (M5c) a whole matrix node, M <- e (no index, no loop, e a matrix form)
  bool is_whole_node(const std::string &name, int depth = 0) const
  {
    if (!this->is_deterministic(name) || this->is_cpp_node(name))
      return false;
    const ModelStatement &st = this->deterministic_statement(name);
    return (st.indices.size() == 0) && st.loops.empty() && this->matrix_form(st.value, depth);
  }
  // (M5c) a row node, for (i in …) m[i, ] <- e
  bool is_row_node(const std::string &name) const
  {
    if (!this->is_deterministic(name) || this->is_cpp_node(name))
      return false;
    const ModelStatement &st = this->deterministic_statement(name);
    return row_target(st) && (kind_of(st.indices[0]) == "name");
  }
  std::string node_data(const CodeContext &context) const
  {
    return context.prior ? std::string("nullptr") : (context.node ? std::string("data") : std::string("&data"));
  }
  std::string row_node_call(const std::string &name, const RecipeValue &index, const CodeContext &context)
  {
    return "ilike_model_node_row_" + name + "(parameters, " + this->node_data(context) + ", (int)(" + this->scalar_code(index, context) + "))";
  }

  const ModelStatement &deterministic_statement(const std::string &name) const
  {
    for (const ModelStatement &st : this->model_statements)
      if (st.op == "<-" && st.variable == name)
        return st;
    throw std::runtime_error("internal: no deterministic node " + name);
  }

  // literal data, as a static matrix in the generated code (for priors)
  // a scalar constant's value when compiling: the value given to compile(),
  // or the constants section's default
  bool constant_number(const std::string &name, double &value) const
  {
    if (!this->constant_names.count(name))
      return false;
    const RecipeValue *found = NULL;
    if (this->constant_values.is_list() && this->constant_values.contains(name))
      found = &this->constant_values[name];
    else if (this->constants.contains(name))
      found = &this->constants[name];
    if (found == NULL || !found->is_numeric())
      return false;
    std::vector<double> numbers = found->as_doubles();
    if (numbers.size() != 1)
      return false;
    value = numbers[0];
    return true;
  }

  bool is_literal_data(const std::string &name) const
  {
    for (const auto &item : this->literal_data)
      if (item.first == name)
        return true;
    return false;
  }

  std::string literal_data_matrix(const std::string &name, const RecipeValue &node)
  {
    for (const auto &item : this->literal_data)
      if (item.first == name)
      {
        std::string symbol = "ilike_data_" + name;
        if (this->model_header.find("static arma::mat " + symbol + "_make") == std::string::npos)
        {
          arma::mat value = item.second.as_matrix();
          std::string code = "static arma::mat " + symbol + "_make()\n{\n  arma::mat value(" + std::to_string(value.n_rows) +
                             ", " + std::to_string(value.n_cols) + ");\n";
          for (arma::uword k = 0; k < value.n_elem; ++k)
            code += "  value(" + std::to_string(k) + ") = " + number_text(value(k)) + ";\n";
          code += "  return value;\n}\nstatic const arma::mat " + symbol + " = " + symbol + "_make();\n\n";
          this->model_header += code;
        }
        return symbol;
      }
    this->error(node, "the data variable " + name + " is given by a function, so it cannot be used in the prior "
                "(the prior's functions do not receive the data): give it as values in the data section, or as a constant.");
  }

  // a variable as a matrix expression in C++
  std::string variable_matrix(const std::string &name, const RecipeValue &node, const CodeContext &context)
  {
    if (this->constant_names.count(name))
    {
      this->model_constants_used.insert(name);
      return "ilike_constant_" + name;
    }
    if (this->data_names.count(name))
    {
      if (context.prior)
        return this->literal_data_matrix(name, node);
      // a node is also called by the prior, with no data: literal data are
      // then read from their values compiled in (data given by a function
      // cannot reach the prior, deterministic_call)
      if (context.node && this->is_literal_data(name))
        return "(data != nullptr ? (*data)[" + quoted(name) + "] : " + this->literal_data_matrix(name, node) + ")";
      return this->hoisted(context.data + "[" + quoted(name) + "]", "const arma::mat &", context);
    }
    // (C414) a Route B transition's read of another row state's new value
    // (path_rewrite): that state in the proposed parameters
    if ((name.compare(0, 10, "ilike_new_") == 0) && (context.data == "proposed_parameters"))
      return this->hoisted("proposed_parameters[" + quoted(name.substr(10)) + "]", "const arma::mat &", context);
    if (this->is_cpp_node(name) || this->is_whole_node(name)) // (M5c: a whole matrix node likewise)
      return this->hoisted(this->cpp_node_call(name, context), "const arma::mat &", context); // (computed once per statement when hoisted)
    if (this->is_deterministic(name))
    {
      // (dev/plan.md 3.21 (c3)) a node with no index, read whole: a 1 x 1
      // matrix of its value (e.g. a summary s <- … in y ~ abc_gaussian(s, …))
      if (this->deterministic_statement(name).indices.size() == 0)
        return "arma::mat(1, 1, arma::fill::value((double)(" + this->scalar_code(node, context) + ")))";
      this->error(node, name + " is a deterministic node: use it with its indices.");
    }
    // (C368) read through the const operator: a simulator's own copy of its
    // given parameters (Parameters parameters = ilike_given) keeps their fixed
    // marks, and the non-const operator refuses a fixed variable even to read
    // it (an annealed path's moved variables are fixed schedule values)
    return this->hoisted("static_cast<const Parameters&>(parameters)[" + quoted(name) + "]", "const arma::mat &", context);
  }

  // a lookup by name (data["X"], parameters["beta"], ilike_G.find("beta")),
  // done once before a statement's loops when the context collects them: a
  // lookup builds a string and searches a map, which in the innermost loop
  // (a sum over a row of a matrix, say) cost more than the arithmetic. The
  // declaration (type name = expression) goes to the context's Hoist, which
  // the function's code puts before the statement's loops.
  std::string hoisted(const std::string &expression, const std::string &type, const CodeContext &context)
  {
    if (context.hoist == nullptr)
      return expression;
    auto found = context.hoist->names.find(expression);
    if (found != context.hoist->names.end())
      return found->second;
    std::string name = "ilike_ref" + std::to_string(++this->hoist_count);
    context.hoist->declarations += type + " " + name + " = " + expression + ";\n";
    context.hoist->names[expression] = name;
    return name;
  }

  // "x[...] (file:line:column)", for messages about an element. The file is
  // a marker, replaced when the message is made by the file name R sets after
  // loading the model (ilike_model_set_file): the generated code, and so the
  // compile cache's key, then do not depend on where the file is (C208).
  std::string element_description(const std::string &name, const RecipeValue &node)
  {
    this->element_file = this->file;
    std::string where = "@ILIKE_FILE@";
    if (node.is_list() && node.contains("line"))
      where = where + ":" + std::to_string(node["line"].as_int()) + ":" + std::to_string(node["column"].as_int());
    return name + "[...] (" + where + ")";
  }

  // (dev/bugs.md, 2026-11-29; owner: "Refuse it") a variable read as one
  // number: data given as values with more than one element are refused when
  // compiling; otherwise the generated code checks that it has one element
  // (data given by a function, parameters, constants, C++ nodes)
  std::string one_number(const std::string &matrix, const std::string &name, const RecipeValue &node)
  {
    for (const auto &item : this->literal_data)
      if ((item.first == name) && (item.second.as_matrix().n_elem != 1))
      {
        arma::uword n = item.second.as_matrix().n_elem;
        this->error(node, name + " has " + std::to_string(n) + " elements, but is used as one number (a name with no index), "
                    "which would read only its first: write its elements, as in for (i in 1:" + std::to_string(n) + ") " +
                    name + "[i] ~ ….");
      }
    std::string where = "@ILIKE_FILE@";
    this->element_file = this->file;
    if (node.is_list() && node.contains("line"))
      where = where + ":" + std::to_string(node["line"].as_int()) + ":" + std::to_string(node["column"].as_int());
    return "ilike_model_one(" + matrix + ", " + quoted(name + " (" + where + ")") + ")";
  }

  // (step 2b) a row's index, checked as an element's is (outside the
  // variable: an error, or density 0 when the index reads parameters)
  std::string checked_row(const RecipeValue &index, const CodeContext &context, const std::string &base, const std::string &name,
                          const RecipeValue &node)
  {
    const bool stochastic = !this->parameters_read(index, context).empty();
    return "ilike_model_row_index(" + base + ", " + this->index_code(index, context) + ", " + (stochastic ? "true" : "false") + ", " +
           quoted(this->element_description(name, node)) + ")";
  }
  std::string index_code(const RecipeValue &expression, const CodeContext &context)
  {
    if (kind_of(expression) == "empty")
      this->error(expression, "an empty index, x[e, ] (row e of x), stands for a vector: the target of dirichlet, mvnorm, mvt or multinom, or "
                  "one of their vector arguments.");
    return "(int)(" + this->scalar_code(expression, context) + ") - 1";
  }

  // an expression as a double in C++
  std::string scalar_code(const RecipeValue &expression, const CodeContext &context)
  {
    std::string kind = kind_of(expression);
    // (C401) C++ made by the lowering itself (a Route B table's lookup), never by the parser
    if (kind == "generated_code")
      return "((double)(" + expression["code"].as_string() + "))";
    if (kind == "sum")
    {
      CodeContext inner;
      std::string loop = this->sum_loop(expression, context, inner);
      std::string total = "ilike_sum" + std::to_string(++this->sum_temporaries);
      return "([&]() { double " + total + " = 0.0; " + loop + " " + total + " += " +
             this->scalar_code(expression["body"], inner) + "; return " + total + "; }())";
    }
    if (kind == "number")
    {
      // a double literal (C231): 1/2 in a statement is 0.5, not C++'s
      // integer division (whole numbers were written as integer literals)
      std::string text = number_text(expression["value"].as_double());
      if (text.find_first_of(".eEin") == std::string::npos)
        text += ".0";
      return "(" + text + ")";
    }
    if (kind == "name")
    {
      if (!expression["namespace"].as_string().empty())
        this->error(expression, "a function cannot be used here.");
      std::string name = expression["name"].as_string();
      if (context.indices.count(name))
        return "(double)" + name;
      if (this->is_deterministic(name))
        return this->deterministic_call(name, RecipeValue::list(), expression, context);
      return this->one_number(this->variable_matrix(name, expression, context), name, expression);
    }
    if (kind == "index")
    {
      const RecipeValue &target = expression["target"];
      if ((kind_of(target) != "name") && expression.contains("element_of_expression")) // (M5c, Route B)
        return "ilike_model_at(" + this->matrix_code(target, context) + ", " + this->index_code(expression["indices"][0], context) + ", false, " +
               quoted(this->expression_description(expression)) + ")";
      if (kind_of(target) != "name")
        this->error(expression, "only a variable can be indexed.");
      std::string name = target["name"].as_string();
      const RecipeValue &indices = expression["indices"];
      if (this->is_deterministic(name))
        return this->deterministic_call(name, indices, expression, context);
      std::string base = this->variable_matrix(name, target, context);
      bool stochastic = false;
      for (size_t k = 0; k < indices.size(); ++k)
        if (!this->parameters_read(indices[k], context).empty())
          stochastic = true;
      std::string checked = std::string(stochastic ? "true" : "false") + ", " + quoted(this->element_description(name, expression));
      if (indices.size() == 1)
        return "ilike_model_at(" + base + ", " + this->index_code(indices[0], context) + ", " + checked + ")";
      if (indices.size() == 2)
        return "ilike_model_at(" + base + ", " + this->index_code(indices[0], context) + ", " +
               this->index_code(indices[1], context) + ", " + checked + ")";
      this->error(expression, "at most two indices.");
    }
    if (kind == "binary")
    {
      std::string op = expression["operator"].as_string();
      if (op == "%*%")
        return "ilike_model_scalar(" + this->matrix_code(expression, context) + ", " + quoted(this->expression_description(expression)) + ")";
      std::string a = this->scalar_code(expression["left"], context), b = this->scalar_code(expression["right"], context);
      if (op == "^")
        return "std::pow(" + a + ", " + b + ")";
      if (op == ":")
        this->error(expression, "a range is only allowed in a loop.");
      return "(" + a + " " + op + " " + b + ")";
    }
    if (kind == "unary")
      return "(-" + this->scalar_code(expression["operand"], context) + ")";
    if (kind == "call")
    {
      static const std::map<std::string, std::string> one = {
        {"exp", "std::exp"}, {"log", "std::log"}, {"sqrt", "std::sqrt"}, {"abs", "std::fabs"},
        {"lgamma", "std::lgamma"}, {"log1p", "std::log1p"}, {"expm1", "std::expm1"},
        {"sin", "std::sin"}, {"cos", "std::cos"}, {"tanh", "std::tanh"}};
      std::string f = expression["function"].as_string();
      const RecipeValue &arguments = expression["arguments"];
      if (!expression["namespace"].as_string().empty())
        this->error(expression, "calls to other languages are not available in model statements (use them in factors).");
      if (is_matrix_call(expression)) // (M5: 1 x 1, or an error naming the expression)
        return "ilike_model_scalar(" + this->matrix_code(expression, context) + ", " + quoted(this->expression_description(expression)) + ")";
      auto argument = [&](size_t k) { return this->scalar_code(arguments[k], context); };
      if (one.count(f))
      {
        if (arguments.size() != 1) this->error(expression, f + " takes one argument.");
        return one.at(f) + "(" + argument(0) + ")";
      }
      if (f == "inv_logit" || f == "ilogit")
      {
        if (arguments.size() != 1) this->error(expression, f + " takes one argument.");
        return "(1.0/(1.0 + std::exp(-" + argument(0) + ")))";
      }
      if (f == "logit")
      {
        if (arguments.size() != 1) this->error(expression, f + " takes one argument.");
        return "std::log(" + argument(0) + "/(1.0 - " + argument(0) + "))";
      }
      if (f == "pow")
      {
        if (arguments.size() != 2) this->error(expression, "pow takes two arguments.");
        return "std::pow(" + argument(0) + ", " + argument(1) + ")";
      }
      if (f == "min" || f == "max")
      {
        if (arguments.size() != 2) this->error(expression, f + " takes two arguments.");
        // (both double: a number such as 2 is written as an int literal)
        return "std::" + f + "((double)" + argument(0) + ", (double)" + argument(1) + ")";
      }
      // (C234) indicators, as BUGS's: equals(a, b) is 1 if a = b, else 0;
      // step(x) is 1 if x >= 0, else 0
      if (f == "equals")
      {
        if (arguments.size() != 2) this->error(expression, "equals takes two arguments.");
        return "(((double)" + argument(0) + " == (double)" + argument(1) + ") ? 1.0 : 0.0)";
      }
      if (f == "step")
      {
        if (arguments.size() != 1) this->error(expression, "step takes one argument.");
        return "(((double)" + argument(0) + " >= 0.0) ? 1.0 : 0.0)";
      }
      this->error(expression, "unknown function " + f + " in a model statement (functions: exp, log, sqrt, abs, pow, "
                  "inv_logit, logit, lgamma, log1p, expm1, sin, cos, tanh, min, max, equals, step).");
    }
    this->error(expression, "this expression cannot be used in a model statement.");
  }

  // a whole vector or matrix (mvnorm's arguments)
  std::string matrix_code(const RecipeValue &expression, const CodeContext &context)
  {
    if (kind_of(expression) == "name" && expression["namespace"].as_string().empty() &&
        !context.indices.count(expression["name"].as_string()))
      return "arma::mat(" + this->variable_matrix(expression["name"].as_string(), expression, context) + ")";
    // (step 2b) row e of a variable, as a column
    if (is_row(expression) && (kind_of(expression["target"]) == "name") && expression["target"]["namespace"].as_string().empty())
    {
      const std::string name = expression["target"]["name"].as_string();
      if (this->is_row_node(name)) // (M5c)
        return "arma::mat(" + this->row_node_call(name, expression["indices"][0], context) + ")";
      if (this->is_deterministic(name) && !this->is_whole_node(name))
        this->error(expression, "a row x[e, ] of a deterministic node is available for a row node (for (i in …) " + name +
                    "[i, ] <- …) or a whole matrix node (" + name + " <- a matrix expression); write the row of a parameter, data or a constant.");
      const std::string base = this->variable_matrix(name, expression["target"], context);
      return "arma::mat(" + base + ".row(" + this->checked_row(expression["indices"][0], context, base, name, expression) + ").t())";
    }
    arma::mat value;
    if (this->numeric(expression, value))
    {
      // (the nested list's type named: arma::mat({{0}, {0}}) is ambiguous for
      // g++, which can read the inner braces as braced scalars of a flat list)
      std::string code = "arma::mat(std::initializer_list<std::initializer_list<double>>{";
      for (arma::uword r = 0; r < value.n_rows; ++r)
      {
        code += (r ? ", {" : "{");
        for (arma::uword c = 0; c < value.n_cols; ++c)
          code += (c ? ", " : "") + number_text(value(r, c));
        code += "}";
      }
      return code + "})";
    }
    const std::string kind = kind_of(expression);
    const std::string what = quoted(this->expression_description(expression));
    // (C407) a matrix product, R's %*%; +, -, * and / element by element (a
    // number applying to every element); a negated vector; a column [e1, e2]
    // or rows [[e11, e12], [e21, e22]] of expressions; anything else a number
    if ((kind == "binary") && (expression["operator"].as_string() == "%*%"))
      return "ilike_model_matmul(" + this->matrix_code(expression["left"], context) + ", " + this->matrix_code(expression["right"], context) +
             ", " + what + ")";
    const std::string bop = (kind == "binary") ? expression["operator"].as_string() : std::string();
    if ((kind == "binary") && ((bop == "+") || (bop == "-") || (bop == "*") || (bop == "/")) && this->has_matrix_product(expression))
    {
      const std::string op = bop;
      return "ilike_model_elementwise(" + this->matrix_code(expression["left"], context) + ", " + this->matrix_code(expression["right"], context) +
             ", '" + op + "', " + what + ")";
    }
    if ((kind == "unary") && this->has_matrix_product(expression))
      return "arma::mat(-" + this->matrix_code(expression["operand"], context) + ")";
    // (M5a) t(A); (M5b) solve(A, b) and solve(A), a singular A outside the support
    if (is_matrix_call(expression))
    {
      const std::string f = expression["function"].as_string();
      const RecipeValue &arguments = expression["arguments"];
      if (f == "t")
        return "arma::mat(" + this->matrix_code(arguments[0], context) + ".t())";
      if (arguments.size() == 1)
        return "ilike_model_inverse(" + this->matrix_code(arguments[0], context) + ", " + what + ")";
      return "ilike_model_solve(" + this->matrix_code(arguments[0], context) + ", " + this->matrix_code(arguments[1], context) + ", " +
             what + ")";
    }
    if (kind == "vector")
    {
      std::vector<RecipeValue> elements;
      arma::uword rows = 1, columns = 1;
      this->matrix_elements(expression, "the vector", rows, columns, elements);
      std::string code = "([&]() { arma::mat ilike_v(" + std::to_string(rows) + ", " + std::to_string(columns) + ", arma::fill::zeros); ";
      for (size_t k = 0; k < elements.size(); ++k)
        if (!elements[k].is_null())
          code += "ilike_v(" + std::to_string(k) + ") = " + this->scalar_code(elements[k], context) + "; ";
      return code + "return ilike_v; }())";
    }
    if ((kind == "binary") || (kind == "unary") || (kind == "index") || (kind == "call") || (kind == "sum") || (kind == "number") ||
        (kind == "name"))
      return "ilike_model_number(" + this->scalar_code(expression, context) + ")";
    this->error(expression, "a vector or matrix (a variable, a constant or numbers) is needed here.");
  }

  // (M5a, M5b) t(A), solve(A, b) or solve(A) (the number of arguments checked)
  bool is_matrix_call(const RecipeValue &e) const
  {
    if ((kind_of(e) != "call") || !e["namespace"].as_string().empty())
      return false;
    const std::string f = e["function"].as_string();
    if ((f != "t") && (f != "solve"))
      return false;
    const RecipeValue &arguments = e["arguments"];
    for (const std::string &key : arguments.names())
      if (!key.empty())
        this->error(e, f + " takes no named arguments.");
    if ((f == "t") && (arguments.size() != 1))
      this->error(e, "t(A) takes one argument.");
    if ((f == "solve") && ((arguments.size() < 1) || (arguments.size() > 2)))
      this->error(e, "solve(A, b) or solve(A).");
    return true;
  }

  // (C407) whether an expression holds a matrix product, or reads a whole
  // variable or row (so that +, -, * and / in it act on vectors)
  bool has_matrix_product(const RecipeValue &e) const
  {
    if (!e.is_list())
      return false;
    const std::string kind = kind_of(e);
    if ((kind == "binary") && (e["operator"].as_string() == "%*%"))
      return true;
    if (is_matrix_call(e))
      return true;
    if (kind == "vector")
      return true;
    if (is_row(e))
      return true;
    if ((kind == "name") && e["namespace"].as_string().empty())
      return true; // (a variable by name may be a vector)
    if ((kind == "binary"))
      return this->has_matrix_product(e["left"]) || this->has_matrix_product(e["right"]);
    if (kind == "unary")
      return this->has_matrix_product(e["operand"]);
    return false;
  }

  // (C407) where an expression is, for messages from the generated code
  std::string expression_description(const RecipeValue &node)
  {
    this->element_file = this->file;
    std::string where = "@ILIKE_FILE@";
    if (node.is_list() && node.contains("line"))
      where = where + ":" + std::to_string(node["line"].as_int()) + ":" + std::to_string(node["column"].as_int());
    return where;
  }

  // whether an expression reads data given by a function (directly or through deterministic nodes)
  bool uses_runtime_data(const RecipeValue &expression, std::set<std::string> visited = std::set<std::string>()) const
  {
    std::string kind = kind_of(expression);
    if (kind == "name")
    {
      std::string name = expression["name"].as_string();
      if (this->data_names.count(name))
      {
        for (const auto &item : this->literal_data)
          if (item.first == name)
            return false;
        return true;
      }
      if (this->is_deterministic(name) && !visited.count(name))
      {
        visited.insert(name);
        return this->uses_runtime_data(this->deterministic_statement(name).value, visited);
      }
      return false;
    }
    if (!expression.is_list())
      return false;
    for (size_t k = 0; k < expression.size(); ++k)
      if (expression[k].is_list() && this->uses_runtime_data(expression[k], visited))
        return true;
    return false;
  }

  // the parameters (not data, constants, indices) an expression reads, through deterministic nodes
  void read_parameters(const RecipeValue &expression, std::set<std::string> &found, std::set<std::string> visited = std::set<std::string>()) const
  {
    std::string kind = kind_of(expression);
    if (kind == "name" && expression["namespace"].as_string().empty())
    {
      std::string name = expression["name"].as_string();
      if (this->is_deterministic(name))
      {
        if (!visited.count(name))
        {
          visited.insert(name);
          // (the node's own indices are not parameters)
          const ModelStatement &node = this->deterministic_statement(name);
          std::set<std::string> inner;
          this->read_parameters(node.value, inner, visited);
          for (size_t k = 0; k < node.indices.size(); ++k)
            if (kind_of(node.indices[k]) == "name")
              inner.erase(node.indices[k]["name"].as_string());
          found.insert(inner.begin(), inner.end());
        }
      }
      else if (!this->data_names.count(name) && !this->constant_names.count(name))
        found.insert(name);
      return;
    }
    if (kind == "sum")
    {
      // (C233) its index is local to it
      this->read_parameters(expression["range"], found, visited);
      std::set<std::string> inner;
      this->read_parameters(expression["body"], inner, visited);
      inner.erase(expression["index"].as_string());
      found.insert(inner.begin(), inner.end());
      return;
    }
    if (!expression.is_list())
      return;
    for (size_t k = 0; k < expression.size(); ++k)
      if (expression[k].is_list())
        this->read_parameters(expression[k], found, visited);
  }

  // (C233) the C++ loop header of sum(k in a:b, ...), and the context of its body
  std::string sum_loop(const RecipeValue &expression, const CodeContext &context, CodeContext &inner)
  {
    const RecipeValue &range = expression["range"];
    if ((kind_of(range) != "binary") || (range["operator"].as_string() != ":"))
      this->error(expression, "sum's range is a:b, as in sum(k in 1:n, x[k]).");
    std::string k = expression["index"].as_string();
    if (context.indices.count(k) || this->data_names.count(k) || this->constant_names.count(k) || this->is_deterministic(k))
      this->error(expression, "sum's index " + k + " is already the name of a loop index, data, a constant or a node.");
    std::set<std::string> found;
    this->read_parameters(range, found);
    for (const std::string &index : context.indices) found.erase(index);
    if (!found.empty())
      this->error(expression, "sum's range depends on the parameter " + *found.begin() + " (it must be known from the data and loops).");
    inner = context;
    inner.indices.insert(k);
    return "for (int " + k + " = (int)std::lround(" + this->scalar_code(range["left"], context) + "); " + k +
           " <= (int)std::lround(" + this->scalar_code(range["right"], context) + "); ++" + k + ")";
  }

  std::string deterministic_call(const std::string &name, const RecipeValue &indices, const RecipeValue &node, const CodeContext &context)
  {
    const ModelStatement &st = this->deterministic_statement(name);
    if (this->is_row_node(name))
    {
      // (M5c) m[i, d]: element d of row i, the row computed and the element taken
      if ((indices.size() != 2) || (kind_of(indices[1]) == "empty"))
        this->error(node, name + " is a row node (" + name + "[i, ] <- …): read it as " + name + "[i, ] (the row) or " + name + "[i, d] (an element).");
      return "ilike_model_at(" + this->row_node_call(name, indices[0], context) + ", " + this->index_code(indices[1], context) + ", false, " +
             quoted(this->element_description(name, node)) + ")";
    }
    if (this->is_cpp_node(name) || this->is_whole_node(name))
    {
      std::string matrix = this->variable_matrix(name, node, context);
      if ((indices.size() == 0) && this->is_whole_node(name)) // (M5c: one number, or an error naming the expression)
        return "ilike_model_scalar(" + matrix + ", " + quoted(this->expression_description(node)) + ")";
      if (indices.size() == 0)
        return this->one_number(matrix, name, node);
      std::string checked = "false, " + quoted(this->element_description(name, node));
      if (indices.size() == 1)
        return "ilike_model_at(" + matrix + ", " + this->index_code(indices[0], context) + ", " + checked + ")";
      if (indices.size() == 2)
        return "ilike_model_at(" + matrix + ", " + this->index_code(indices[0], context) + ", " + this->index_code(indices[1], context) + ", " + checked + ")";
      this->error(node, "at most two indices.");
    }
    if (indices.size() != st.indices.size())
      this->error(node, "the deterministic node " + name + " takes " + std::to_string(st.indices.size()) + " index(es).");
    if (context.prior && this->uses_runtime_data(st.value))
      this->error(node, "the deterministic node " + name + " reads data given by a function, so it cannot be used in the prior.");
    // (inside a node's function, data is already a pointer)
    std::string data = context.prior ? std::string("nullptr") : (context.node ? std::string("data") : std::string("&data"));
    std::string call = "ilike_model_node_" + name + "(parameters, " + data;
    for (size_t k = 0; k < indices.size(); ++k)
      call += ", (int)(" + this->scalar_code(indices[k], context) + ")";
    return call + ")";
  }

  // the log density of target ~ dist(arguments), and (for priors) the code
  // that simulates it
  // (dev/plan.md 3.21 (c4)) the largest value of one term's log density, as
  // a function of its other arguments: the density at its mode — norm and
  // mvnorm at their mean, the ABC kernels with the simulated data equal to
  // the data — or "" if not known. The factors' maxima (their sums) bound the
  // terms an early rejection has not evaluated yet.
  bool density_at_mode = false;

  // (dev/plan.md 3.21 (c5)) a factor that is one ABC kernel statement (no
  // loop; its scale and p reading no parameters: only epsilon may) gets
  // summaries: the call that writes a point's two numbers, and the kernel at
  // the current tolerance from them; false if not such a factor
  bool abc_summary_code(const ModelStatement &st, std::string &summary_call, std::string &from_summary_call)
  {
    if ((st.op != "~") || !st.loops.empty())
      return false;
    std::string f = st.value["function"].as_string();
    if ((f != "abc_uniform") && (f != "abc_gaussian"))
      return false;
    Arguments split = this->split_arguments(st.value);
    std::map<std::string, RecipeValue> given;
    std::vector<std::string> order = {"summaries", "epsilon"};
    for (size_t k = 0; (k < split.positional.size()) && (k < order.size()); ++k)
      given[order[k]] = split.positional[k];
    for (const auto &kv : split.named)
      given[kv.first] = kv.second;
    if (!given.count("summaries") || !given.count("epsilon"))
      return false;
    for (const std::string &fixed : {"scale", "p"})
      if (given.count(fixed))
      {
        std::set<std::string> found;
        this->read_parameters(given[fixed], found);
        if (!found.empty())
          return false;
      }
    CodeContext context;
    std::string y = this->target_code(st, context, false);
    std::string scale = given.count("scale") ? "arma::mat(" + this->matrix_code(given["scale"], context) + ")" : std::string("ilike_model_one()");
    std::string p = given.count("p") ? this->scalar_code(given["p"], context) : std::string("2.0");
    std::string epsilon = this->scalar_code(given["epsilon"], context);
    std::string n = "(double)arma::mat(" + y + ").n_elem";
    if (f == "abc_uniform")
    {
      summary_call = "ilike_model_sabc_uniform(" + y + ", " + this->matrix_code(given["summaries"], context) + ", " + scale + ", " + p + ", values)";
      from_summary_call = "ilike_model_fabc_uniform(values, " + n + ", " + epsilon + ", " + p + ")";
    }
    else
    {
      summary_call = "ilike_model_sabc_gaussian(" + y + ", " + this->matrix_code(given["summaries"], context) + ", " + scale + ", values)";
      from_summary_call = "ilike_model_fabc_gaussian(values, " + n + ", " + epsilon + ")";
    }
    return true;
  }

  std::string term_maximum_code(const ModelStatement &st, const CodeContext &context)
  {
    // (a term written in C++: its maximum = cpp::g, if given)
    if ((st.op == "+=") && cpp_term(st.value))
    {
      std::string g = this->cpp_term_maximum(st.value);
      return g.empty() ? std::string() : this->cpp_term_code(st.value, context, g);
    }
    if (st.op != "~")
      return "";
    std::string f = st.value["function"].as_string();
    const RecipeValue &arguments = st.value["arguments"];
    std::vector<std::string> keys = arguments.names();
    auto positional = [&](size_t k) { return (arguments.size() > k) && ((k >= keys.size()) || keys[k].empty()); };
    // (the density at its mean: from the sd alone, so that the bound does not
    // read the mean, which may be a latent variable of an integrated block,
    // not among the parameters the bound is given; bug found 2026-11-30, C2)
    if ((f == "norm") && positional(0) && positional(1) && (arguments.size() == 2))
      return "dnorm(0.0, 0.0, (double)(" + this->scalar_code(arguments[1], context) + "))";
    if ((f == "mvnorm") && positional(0) && positional(1) && (arguments.size() == 2))
      return this->density_code(st, "arma::mat(" + this->matrix_code(arguments[0], context) + ")", context);
    if ((f == "abc_uniform") || (f == "abc_gaussian"))
    {
      this->density_at_mode = true;
      std::string code = this->density_code(st, this->target_code(st, context, false), context);
      this->density_at_mode = false;
      return code;
    }
    return "";
  }

  std::string density_code(const ModelStatement &st, const std::string &x, const CodeContext &context)
  {
    const RecipeValue &call = st.value;
    std::string f = call["function"].as_string();
    const RecipeValue &arguments = call["arguments"];
    std::vector<std::string> keys = arguments.names();
    for (const std::string &k : keys)
      if (!k.empty() && (f != "abc_uniform") && (f != "abc_gaussian")) // (the ABC kernels' optional scale and p are named)
        this->error(call, "model statements take the distribution's arguments in order (no names), as in BUGS.");
    static const std::map<std::string, std::pair<size_t, std::string>> densities = {
      {"norm", {2, "dnorm"}}, {"lnorm", {2, "dlnorm"}}, {"gamma", {2, "dgamma"}}, {"unif", {2, "dunif"}},
      {"exp", {1, "dexp"}}, {"pois", {1, "dpois"}}, {"tnorm", {4, "dtnorm"}}, {"beta", {2, "ilike_model_dbeta"}},
      {"bern", {1, "ilike_model_dbern"}}, {"binom", {2, "ilike_model_dbinom"}},
      {"invgamma", {2, "ilike_model_dinvgamma"}}, {"t", {3, "ilike_model_dt"}}, {"cauchy", {2, "ilike_model_dcauchy"}},
      {"halfnorm", {1, "ilike_model_dhalfnorm"}}, {"halfcauchy", {1, "ilike_model_dhalfcauchy"}}, {"halft", {2, "ilike_model_dhalft"}},
      {"negbinom", {2, "ilike_model_dnbinom"}}, {"geom", {1, "ilike_model_dgeom"}}, {"vonmises", {2, "ilike_model_dvonmises"}},
      {"chisq", {1, "ilike_model_dchisq"}}, {"weibull", {2, "ilike_model_dweibull"}}, {"laplace", {2, "ilike_model_dlaplace"}},
      {"logis", {2, "ilike_model_dlogis"}}};
    // (C227) a vector argument or a whole target
    auto check = [&](size_t n, const std::string &form) {
      if (arguments.size() != n)
        this->error(call, f + " takes " + form + ".");
    };
    std::string vx = "arma::colvec(arma::vectorise(" + x + "))";
    if (f == "categorical")
    {
      check(1, "a vector of probabilities");
      return "ilike_model_dcategorical(" + x + ", arma::colvec(arma::vectorise(" + this->matrix_code(arguments[0], context) + ")))";
    }
    if (f == "multinom")
    {
      check(2, "the number of trials and a vector of probabilities");
      return "ilike_model_dmultinom(" + vx + ", " + this->scalar_code(arguments[0], context) + ", arma::colvec(arma::vectorise(" +
             this->matrix_code(arguments[1], context) + ")))";
    }
    if (f == "dirichlet")
    {
      check(1, "a vector of concentrations");
      return "ilike_model_ddirichlet(" + vx + ", arma::colvec(arma::vectorise(" + this->matrix_code(arguments[0], context) + ")))";
    }
    // (T1 stage d) partition priors on the labels 1..n of a vector of n
    if (f == "dirichlet_process")
    {
      check(2, "the concentration and the number of points (z ~ dirichlet_process(alpha, n))");
      return "ilike_model_dpitman_yor(" + vx + ", " + this->scalar_code(arguments[0], context) + ", 0.0)";
    }
    if (f == "pitman_yor")
    {
      check(3, "the concentration, the discount and the number of points (z ~ pitman_yor(alpha, discount, n))");
      return "ilike_model_dpitman_yor(" + vx + ", " + this->scalar_code(arguments[0], context) + ", " +
             this->scalar_code(arguments[1], context) + ")";
    }
    if (f == "mvt")
    {
      check(3, "the degrees of freedom, a location vector and a scale matrix");
      return "ilike_model_dmvt(" + vx + ", " + this->scalar_code(arguments[0], context) + ", arma::colvec(arma::vectorise(" +
             this->matrix_code(arguments[1], context) + ")), " + this->matrix_code(arguments[2], context) + ")";
    }
    if ((f == "wishart") || (f == "invwishart"))
    {
      check(2, "the degrees of freedom and a scale matrix");
      return "ilike_model_d" + f + "(arma::mat(" + x + "), " + this->scalar_code(arguments[0], context) + ", " +
             this->matrix_code(arguments[1], context) + ")";
    }
    if (f == "lkj")
    {
      if ((arguments.size() != 1) && (arguments.size() != 2))
        this->error(call, "lkj takes the shape eta, and optionally the dimension d.");
      return "ilike_model_dlkj(arma::mat(" + x + "), " + this->scalar_code(arguments[0], context) + ")";
    }
    if (f == "mvnorm")
    {
      if (arguments.size() != 2)
        this->error(call, "mvnorm takes a mean vector and a covariance matrix.");
      return "dmvnorm(arma::colvec(arma::vectorise(" + x + ")), arma::colvec(arma::vectorise(" + this->matrix_code(arguments[0], context) +
             ")), " + this->matrix_code(arguments[1], context) + ")";
    }
    if ((f == "abc_uniform") || (f == "abc_gaussian"))
    {
      // y ~ abc_uniform(s, epsilon, scale = …, p = 2) / abc_gaussian(s, epsilon, scale = …)
      // (dev/plan.md 3.21 (2)): the ABC kernel K_epsilon(y | s), y observed
      Arguments split = this->split_arguments(call);
      std::set<std::string> allowed = {"summaries", "epsilon", "scale"};
      if (f == "abc_uniform")
        allowed.insert("p");
      this->allow_only(call, split, allowed, 2);
      std::map<std::string, RecipeValue> given;
      std::vector<std::string> order = {"summaries", "epsilon"};
      for (size_t k = 0; k < split.positional.size(); ++k)
        given[order[k]] = split.positional[k];
      for (const auto &kv : split.named)
        given[kv.first] = kv.second;
      if (!given.count("summaries") || !given.count("epsilon"))
        this->error(call, f + "(s, epsilon, …): the simulated data (or summaries) s and the tolerance epsilon are needed.");
      // (the matrices passed as they are: no copies, c5)
      std::string scale = given.count("scale") ? "arma::mat(" + this->matrix_code(given["scale"], context) + ")"
                                               : std::string("ilike_model_one()");
      // (at the mode, for the kernel's maximum: the simulated data equal to the data)
      std::string summaries = this->density_at_mode ? x : this->matrix_code(given["summaries"], context);
      std::string head = "(" + x + ", " + summaries + ", " + this->scalar_code(given["epsilon"], context) + ", " + scale;
      if (f == "abc_gaussian")
        return "ilike_model_dabc_gaussian" + head + ")";
      return "ilike_model_dabc_uniform" + head + ", " + (given.count("p") ? this->scalar_code(given["p"], context) : std::string("2.0")) + ")";
    }
    auto found = densities.find(f);
    if (found == densities.end())
      this->error(call, "unknown distribution " + f + " in a model statement (norm, lnorm, gamma, invgamma, unif, exp, pois, tnorm, beta, t, cauchy, halfnorm, halfcauchy, halft, vonmises, chisq, weibull, laplace, logis, bern, binom, negbinom, geom, categorical, mvnorm, mvt, multinom, dirichlet, wishart, invwishart, lkj).");
    if (arguments.size() != found->second.first)
      this->error(call, f + " takes " + std::to_string(found->second.first) + " argument(s).");
    std::string code = found->second.second + "(" + x;
    for (size_t k = 0; k < arguments.size(); ++k)
      code += ", " + this->scalar_code(arguments[k], context);
    return code + ")";
  }

  // distributions whose target is a whole vector (mvnorm, multinom,
  // dirichlet, mvt) or matrix (wishart, invwishart, lkj), written without an
  // index (C227)
  static bool whole_target(const std::string &f)
  {
    return (f == "mvnorm") || (f == "multinom") || (f == "dirichlet") || (f == "mvt") ||
           (f == "dirichlet_process") || (f == "pitman_yor") ||
           (f == "wishart") || (f == "invwishart") || (f == "lkj") || (f == "abc_uniform") || (f == "abc_gaussian");
  }
  // (step 2b) x[e, ]: a row of a matrix (the second index empty), as the
  // target of a vector distribution (dirichlet, mvnorm, mvt, multinom) or one
  // of its vector arguments
  static bool row_distribution(const std::string &f)
  {
    return (f == "mvnorm") || (f == "multinom") || (f == "dirichlet") || (f == "mvt");
  }
  static bool is_row(const RecipeValue &expression)
  {
    return (kind_of(expression) == "index") && (expression["indices"].size() == 2) && (kind_of(expression["indices"][1]) == "empty");
  }
  static bool row_target(const ModelStatement &st)
  {
    return (st.indices.size() == 2) && (kind_of(st.indices[1]) == "empty");
  }
  // a statement whose target is its whole variable (not a row)
  static bool whole_statement(const ModelStatement &st)
  {
    return whole_target(st.value["function"].as_string()) && !row_target(st);
  }

  // the dimension of an lkj matrix, for its simulation: lkj(eta, d), or the
  // largest index of the variable in the statements (C227)
  std::string lkj_dimension(const ModelStatement &st)
  {
    const RecipeValue &arguments = st.value["arguments"];
    CodeContext context;
    context.prior = true;
    if (arguments.size() == 2)
      return "(size_t)(" + this->scalar_code(arguments[1], context) + ")";
    std::string rows, cols;
    this->variable_extent(st.variable, rows, cols);
    if ((rows == "1") || rows.empty())
      this->error(st.node, "lkj: the dimension of " + st.variable + " is not known from the statements; give it: lkj(eta, d).");
    return "(size_t)(" + rows + ")";
  }

  // a statement of a likelihood factor: an observed variable's "~", or a
  // "factor name += expression" term
  bool likelihood_term(const ModelStatement &st) const
  {
    if (!st.conjugate.empty())
      return false; // ((C390) its density is in a closed form)
    return (st.op == "~" && st.observed) || st.op == "+=";
  }

  // one term's log value: the log density of a "~", or the expression of a "+="
  // (C235) a term written in C++: factor name += cpp::f(i, …, reads = [...]),
  // calling double f(const Parameters &parameters, const Data &data, int i, …)
  // with the loop indices (or index expressions) given; the reads declared
  // are the term's dependencies (as a statement's indices are)
  static bool cpp_term(const RecipeValue &value)
  {
    return (kind_of(value) == "call") && (value["namespace"].as_string() == "cpp");
  }
  const RecipeValue &cpp_term_reads(const RecipeValue &call)
  {
    const RecipeValue &arguments = call["arguments"];
    std::vector<std::string> keys = arguments.names();
    for (size_t k = 0; k < arguments.size(); ++k)
      if ((k < keys.size()) && (keys[k] == "reads"))
      {
        if (kind_of(arguments[k]) != "vector")
          this->error(arguments[k], "reads is a list of what the term reads: reads = [mu[group[i]], sigma].");
        return arguments[k]["elements"];
      }
    this->error(call, "a term written in C++ declares what it reads: cpp::" + call["function"].as_string() +
                "(i, reads = [mu[group[i]], sigma]) (each a variable, all of it, or an element).");
    return arguments; // (not reached)
  }
  // (function: the C++ function called; another one, with the same
  // arguments, for the term's maximum)
  std::string cpp_term_code(const RecipeValue &call, const CodeContext &context, const std::string &function = "")
  {
    const RecipeValue &arguments = call["arguments"];
    std::vector<std::string> keys = arguments.names();
    // (::f: the user's function is at global scope, and the generated function
    // around this call has arguments, such as term, that would hide it)
    std::string code = "::" + (function.empty() ? call["function"].as_string() : function) + "(parameters, " + context.data;
    for (size_t k = 0; k < arguments.size(); ++k)
    {
      std::string key = (k < keys.size()) ? keys[k] : "";
      if ((key == "reads") || (key == "maximum") || (key == "kernel"))
        continue;
      if (!key.empty())
        this->error(arguments[k], "a term written in C++ takes index arguments, reads = [...], maximum = cpp::g and kernel = true only.");
      code += ", (int)std::lround(" + this->scalar_code(arguments[k], context) + ")";
    }
    this->cpp_term_reads(call); // (checked)
    return "(double)" + code + ")";
  }

  // (dev/plan.md 3.21 (c4)) a C++ term's settings maximum = cpp::g (its
  // largest value, by a function with the same arguments) and kernel = true
  // (it behaves as an ABC kernel along decreasing tolerances: the ratio of
  // its values at two tolerances is largest at its maximum)
  std::string cpp_term_maximum(const RecipeValue &call)
  {
    const RecipeValue &arguments = call["arguments"];
    std::vector<std::string> keys = arguments.names();
    for (size_t k = 0; k < arguments.size(); ++k)
      if ((k < keys.size()) && (keys[k] == "maximum"))
      {
        if (!this->is_function_reference(arguments[k]) || (arguments[k]["namespace"].as_string() != "cpp"))
          this->error(arguments[k], "maximum is a C++ function with the term's arguments: maximum = cpp::g.");
        std::string g = arguments[k]["name"].as_string();
        if (find_cpp_function_signature(this->user_code, g).empty())
          this->error(arguments[k], "cpp::" + g + " is not defined in a cpp section.");
        return g;
      }
    return "";
  }
  bool cpp_term_kernel(const RecipeValue &call)
  {
    const RecipeValue &arguments = call["arguments"];
    std::vector<std::string> keys = arguments.names();
    for (size_t k = 0; k < arguments.size(); ++k)
      if ((k < keys.size()) && (keys[k] == "kernel"))
      {
        // (true/false are logical literals; 1/0 also accepted)
        bool logical = (kind_of(arguments[k]) == "logical");
        arma::mat number;
        bool yes = (logical && arguments[k]["value"].as_bool()) ||
                   (!logical && this->numeric(arguments[k], number) && (number.n_elem == 1) && (number(0) != 0.0));
        bool no = (logical && !arguments[k]["value"].as_bool()) ||
                  (!logical && this->numeric(arguments[k], number) && (number.n_elem == 1) && (number(0) == 0.0));
        if (!yes && !no)
          this->error(arguments[k], "kernel is true or false.");
        if (yes && this->cpp_term_maximum(call).empty())
          this->error(arguments[k], "kernel = true needs the term's maximum: maximum = cpp::g.");
        return yes;
      }
    return false;
  }

  std::string term_code(const ModelStatement &st, const CodeContext &context)
  {
    if ((st.op == "+=") && cpp_term(st.value))
      return this->cpp_term_code(st.value, context);
    if (st.op == "+=")
      return "(double)(" + this->scalar_code(st.value, context) + ")";
    return this->density_code(st, this->target_code(st, context, false), context);
  }

  std::string random_code(const ModelStatement &st, const CodeContext &context)
  {
    const RecipeValue &call = st.value;
    std::string f = call["function"].as_string();
    const RecipeValue &arguments = call["arguments"];
    static const std::map<std::string, std::string> samplers = {
      {"norm", "rnorm"}, {"lnorm", "rlnorm"}, {"gamma", "rgamma"}, {"unif", "runif"}, {"exp", "rexp"},
      {"pois", "(double)rpois"}, {"tnorm", "rtnorm"}, {"beta", "ilike_model_rbeta"},
      {"bern", "ilike_model_rbern"}, {"binom", "ilike_model_rbinom"},
      {"invgamma", "ilike_model_rinvgamma"}, {"t", "ilike_model_rt"}, {"cauchy", "ilike_model_rcauchy"},
      {"halfnorm", "ilike_model_rhalfnorm"}, {"halfcauchy", "ilike_model_rhalfcauchy"}, {"halft", "ilike_model_rhalft"},
      {"negbinom", "ilike_model_rnbinom"}, {"geom", "ilike_model_rgeom"}, {"vonmises", "ilike_model_rvonmises"},
      {"chisq", "ilike_model_rchisq"}, {"weibull", "ilike_model_rweibull"}, {"laplace", "ilike_model_rlaplace"},
      {"logis", "ilike_model_rlogis"}};
    auto vector_argument = [&](size_t k) {
      return "arma::colvec(arma::vectorise(" + this->matrix_code(arguments[k], context) + "))"; };
    if (f == "categorical")
      return "ilike_model_rcategorical(rng, " + vector_argument(0) + ")";
    if (f == "multinom")
      return "ilike_model_rmultinom(rng, " + this->scalar_code(arguments[0], context) + ", " + vector_argument(1) + ")";
    if (f == "dirichlet")
      return "ilike_model_rdirichlet(rng, " + vector_argument(0) + ")";
    if (f == "dirichlet_process")
      return "ilike_model_rpitman_yor(rng, " + this->scalar_code(arguments[0], context) + ", 0.0, " + this->scalar_code(arguments[1], context) + ")";
    if (f == "pitman_yor")
      return "ilike_model_rpitman_yor(rng, " + this->scalar_code(arguments[0], context) + ", " + this->scalar_code(arguments[1], context) + ", " +
             this->scalar_code(arguments[2], context) + ")";
    if (f == "mvt")
      return "ilike_model_rmvt(rng, " + this->scalar_code(arguments[0], context) + ", " + vector_argument(1) + ", " +
             this->matrix_code(arguments[2], context) + ")";
    if ((f == "wishart") || (f == "invwishart"))
      return "ilike_model_r" + f + "(rng, " + this->scalar_code(arguments[0], context) + ", " + this->matrix_code(arguments[1], context) + ")";
    if (f == "lkj")
      return "ilike_model_rlkj(rng, " + this->scalar_code(arguments[0], context) + ", " + this->lkj_dimension(st) + ")";
    if (f == "mvnorm")
      return "arma::mat(rmvnorm(rng, arma::colvec(arma::vectorise(" + this->matrix_code(arguments[0], context) + ")), " +
             this->matrix_code(arguments[1], context) + "))";
    auto found = samplers.find(f);
    if (found == samplers.end())
      this->error(call, "the parameter " + st.variable + " has the distribution " + f +
                  ", which cannot be simulated in a prior.");
    std::string code = found->second + "(rng";
    for (size_t k = 0; k < arguments.size(); ++k)
      code += ", " + this->scalar_code(arguments[k], context);
    return code + ")";
  }

  // the target of a statement as C++ (an element, a scalar, or a whole vector for mvnorm)
  std::string target_code(const ModelStatement &st, const CodeContext &context, bool writable)
  {
    std::string base = st.observed ? (context.data + "[" + quoted(st.variable) + "]") : ("parameters[" + quoted(st.variable) + "]");
    if (!writable)
      base = this->hoisted(base, "const arma::mat &", context);
    if (whole_target(st.value["function"].as_string()))
    {
      if (row_target(st) && row_distribution(st.value["function"].as_string()))
      {
        // (step 2b) row e of the variable: read as a column, written through
        // ilike_model_row (a draw's elements into the row)
        if (writable)
          return "ilike_model_row(" + base + ", " + this->index_code(st.indices[0], context) + ")";
        return "arma::mat(" + base + ".row(" + this->checked_row(st.indices[0], context, base, st.variable, st.node) + ").t())";
      }
      if (st.indices.size() != 0)
        this->error(st.node, st.value["function"].as_string() + "'s target is a whole vector or matrix (no index)" +
                    (row_distribution(st.value["function"].as_string()) ? ", or a row x[e, ]." : "."));
      return base;
    }
    if (st.indices.size() == 0)
      return writable ? "(" + base + ")(0)" : this->one_number(base, st.variable, st.node);
    if (st.indices.size() > 2)
      this->error(st.node, "at most two indices.");
    if (writable)
    {
      if (st.indices.size() == 1)
        return "(" + base + ")(" + this->index_code(st.indices[0], context) + ")";
      return "(" + base + ")(" + this->index_code(st.indices[0], context) + ", " + this->index_code(st.indices[1], context) + ")";
    }
    // a target read (in a log density): checked, as other elements
    bool stochastic = false;
    for (size_t k = 0; k < st.indices.size(); ++k)
      if (!this->parameters_read(st.indices[k], context).empty())
        stochastic = true;
    std::string checked = std::string(stochastic ? "true" : "false") + ", " + quoted(this->element_description(st.variable, st.node));
    if (st.indices.size() == 1)
      return "ilike_model_at(" + base + ", " + this->index_code(st.indices[0], context) + ", " + checked + ")";
    return "ilike_model_at(" + base + ", " + this->index_code(st.indices[0], context) + ", " +
           this->index_code(st.indices[1], context) + ", " + checked + ")";
  }

  // loops around a body: for (int i = from; i <= to; ++i) { … }
  std::string loops_code(const ModelStatement &st, CodeContext &context, const std::string &body, const std::string &indent)
  {
    std::string open, close, pad = indent;
    for (const ModelLoop &loop : st.loops)
    {
      std::string from = this->scalar_code(loop.from, context), to = this->scalar_code(loop.to, context);
      open += pad + "for (int " + loop.index + " = (int)" + from + "; " + loop.index + " <= (int)" + to + "; ++" + loop.index + ")\n" + pad + "{\n";
      context.indices.insert(loop.index);
      close = pad + "}\n" + close;
      pad += "  ";
    }
    std::string inner;
    std::stringstream lines(body);
    std::string line;
    while (std::getline(lines, line))
      inner += pad + line + "\n";
    return open + inner + close;
  }

  // --- gradients (I4e): code generated from each term ---------------------------
  //
  // Each term passes an adjoint (d term / d subexpression, a C++ expression)
  // down its expression; at a parameter's element the adjoint is added to
  // that variable's gradient, if it is one of the variables asked for
  // (ilike_G, a set of variables and their gradients: several variables are
  // computed in one pass over the terms, C204). Deterministic
  // nodes have gradient functions taking the adjoint. Subexpressions that read
  // no parameters are skipped. dev/plan.md, "Gradients of model statements".

  size_t gradient_temporaries = 0;

  static std::string indented_code(const std::string &code)
  {
    std::string out, line;
    std::stringstream lines(code);
    while (std::getline(lines, line))
      out += "  " + line + "\n";
    return out;
  }

  std::string node_gradient_call_checked(const std::string &name) const
  {
    if (this->is_cpp_node(name))
      this->error(this->deterministic_statement(name).node, "the gradient through the C++ node " + name + " is not available.");
    return "";
  }

  std::string node_gradient_call(const std::string &name, const RecipeValue &indices, const std::string &adjoint,
                                 const CodeContext &context)
  {
    this->node_gradient_call_checked(name);
    std::string data = context.prior ? std::string("nullptr") : (context.node ? std::string("data") : std::string("&data"));
    // (M5c) an element of a matrix node: the adjoint at that element of a zero
    // matrix of the node's (or row's) size
    if (this->is_whole_node(name))
    {
      std::string at = "ilike_model_number(" + adjoint + ")";
      const std::string where = quoted(this->element_description(name, RecipeValue()));
      if (indices.size() == 1)
        at = "ilike_model_unit(" + this->cpp_node_call(name, context) + ", " + this->index_code(indices[0], context) + ", " + adjoint + ", " + where + ")";
      else if (indices.size() == 2)
        at = "ilike_model_unit(" + this->cpp_node_call(name, context) + ", " + this->index_code(indices[0], context) + ", " +
             this->index_code(indices[1], context) + ", " + adjoint + ", " + where + ")";
      return "ilike_model_node_gradient_matrix_" + name + "(ilike_G, " + at + ", parameters, " + data + ");\n";
    }
    if (this->is_row_node(name))
    {
      if ((indices.size() != 2) || (kind_of(indices[1]) == "empty"))
        this->error(this->deterministic_statement(name).node, name + " is a row node: read it as " + name + "[i, ] or " + name + "[i, d].");
      return "ilike_model_node_gradient_row_" + name + "(ilike_G, ilike_model_unit(" + this->row_node_call(name, indices[0], context) + ", " +
             this->index_code(indices[1], context) + ", " + adjoint + ", " + quoted(this->element_description(name, RecipeValue())) +
             "), parameters, " + data + ", (int)(" + this->scalar_code(indices[0], context) + "));\n";
    }
    std::string call = "ilike_model_node_gradient_" + name + "(ilike_G, " + adjoint + ", parameters, " + data;
    for (size_t k = 0; k < indices.size(); ++k)
      call += ", (int)(" + this->scalar_code(indices[k], context) + ")";
    return call + ");\n";
  }

  // (C408) a gradient added to the target of a vector distribution: the
  // whole variable, or its row x[e, ] (it was reshaped into the whole
  // variable, misplacing a row's values)
  std::string target_gradient_add(const ModelStatement &st, const std::string &value, const CodeContext &context)
  {
    if (row_target(st))
    {
      const bool stochastic = !this->parameters_read(st.indices[0], context).empty();
      return "  if (arma::mat *ilike_gv = ilike_G.find(" + quoted(st.variable) + ")) ilike_model_add_row(*ilike_gv, " +
             this->index_code(st.indices[0], context) + ", arma::mat(" + value + "), " + (stochastic ? "true" : "false") + ", " +
             quoted(this->element_description(st.variable, st.node)) + ");\n";
    }
    if (st.indices.size() > 0)
      this->error(st.node, "the gradient with respect to " + st.variable + " written with indices other than a row x[e, ] is not available.");
    return "  if (arma::mat *ilike_gv = ilike_G.find(" + quoted(st.variable) + ")) ilike_model_add_whole(*ilike_gv, arma::mat(" + value + "), " +
           quoted(this->expression_description(st.node)) + ");\n";
  }

  // (C407) the gradient of a vector or matrix expression (matrix_code's
  // forms) given its adjoint (C++ code of a matrix of its size): passed back
  // through %*% (ilike_model_matmul_adjoints), +, -, * and / element by
  // element and negation, to parameters read whole or as rows, and to
  // numbers through gradient_code
  std::string matrix_adjoint_code(const RecipeValue &e, const std::string &adjoint, const CodeContext &context)
  {
    if (this->parameters_read(e, context).empty())
      return "";
    const std::string kind = kind_of(e);
    const std::string what = quoted(this->expression_description(e));
    const std::string n = std::to_string(++this->gradient_temporaries);
    if ((kind == "name") && e["namespace"].as_string().empty() && !context.indices.count(e["name"].as_string()))
    {
      const std::string name = e["name"].as_string();
      if (this->is_whole_node(name)) // (M5c)
      {
        this->node_gradient_call_checked(name);
        return "ilike_model_node_gradient_matrix_" + name + "(ilike_G, arma::mat(" + adjoint + "), parameters, " + this->node_data(context) + ");\n";
      }
      if (this->is_deterministic(name))
        this->error(e, "the deterministic node " + name + " read whole in a vector expression cannot be differentiated yet.");
      return "if (arma::mat *ilike_gv = ilike_G.find(" + quoted(name) + ")) ilike_model_add_whole(*ilike_gv, " + adjoint + ", " + what + ");\n";
    }
    if (is_row(e) && (kind_of(e["target"]) == "name"))
    {
      const std::string name = e["target"]["name"].as_string();
      if (this->is_row_node(name)) // (M5c)
        return "ilike_model_node_gradient_row_" + name + "(ilike_G, arma::mat(" + adjoint + "), parameters, " + this->node_data(context) +
               ", (int)(" + this->scalar_code(e["indices"][0], context) + "));\n";
      if (this->is_whole_node(name)) // (M5c: the adjoint in row e of a zero matrix of the node's size)
        return "ilike_model_node_gradient_matrix_" + name + "(ilike_G, ilike_model_row_unit(" + this->cpp_node_call(name, context) + ", " +
               this->index_code(e["indices"][0], context) + ", " + adjoint + ", " + quoted(this->element_description(name, e)) + "), parameters, " +
               this->node_data(context) + ");\n";
      if (this->is_deterministic(name))
        this->error(e, "a row x[e, ] of a deterministic node is not available.");
      if (this->constant_names.count(name) || this->data_names.count(name))
        return "";
      const bool stochastic = !this->parameters_read(e["indices"][0], context).empty();
      return "if (arma::mat *ilike_gv = ilike_G.find(" + quoted(name) + ")) ilike_model_add_row(*ilike_gv, " +
             this->index_code(e["indices"][0], context) + ", " + adjoint + ", " + (stochastic ? "true" : "false") + ", " +
             quoted(this->element_description(name, e)) + ");\n";
    }
    if (kind == "vector")
    {
      std::vector<RecipeValue> elements;
      arma::uword rows = 1, columns = 1;
      this->matrix_elements(e, "the vector", rows, columns, elements);
      std::string code = "{\n  const arma::mat ilike_g" + n + " = " + adjoint + ";\n";
      for (size_t k = 0; k < elements.size(); ++k)
        if (!elements[k].is_null())
          code += indented_code(this->gradient_code(elements[k], "ilike_g" + n + "(" + std::to_string(k) + ")", context));
      return code + "}\n";
    }
    const std::string bop = (kind == "binary") ? e["operator"].as_string() : std::string();
    if ((bop == "%*%") || (((bop == "+") || (bop == "-") || (bop == "*") || (bop == "/")) && this->has_matrix_product(e)))
    {
      const std::string op = e["operator"].as_string();
      std::string code = "{\n  const arma::mat ilike_ma" + n + " = " + this->matrix_code(e["left"], context) + ";\n"
                         "  const arma::mat ilike_mb" + n + " = " + this->matrix_code(e["right"], context) + ";\n"
                         "  arma::mat ilike_ga" + n + ", ilike_gb" + n + ";\n";
      if (op == "%*%")
        code += "  ilike_model_matmul_adjoints(ilike_ma" + n + ", ilike_mb" + n + ", " + adjoint + ", ilike_ga" + n + ", ilike_gb" + n + ", " +
                what + ");\n";
      else
        code += "  ilike_model_elementwise_adjoints(ilike_ma" + n + ", ilike_mb" + n + ", " + adjoint + ", '" + op + "', ilike_ga" + n +
                ", ilike_gb" + n + ");\n";
      code += indented_code(this->matrix_adjoint_code(e["left"], "ilike_ga" + n, context));
      code += indented_code(this->matrix_adjoint_code(e["right"], "ilike_gb" + n, context));
      return code + "}\n";
    }
    if ((kind == "unary") && this->has_matrix_product(e))
      return this->matrix_adjoint_code(e["operand"], "arma::mat(-(" + adjoint + "))", context);
    // (M5a) t(A): A gets the adjoint transposed. (M5b) x = solve(A, b) with
    // adjoint G: b gets A^-T G and A gets -(A^-T G) x^T; X = solve(A): A gets
    // -X^T G X^T
    if (is_matrix_call(e))
    {
      const RecipeValue &arguments = e["arguments"];
      if (e["function"].as_string() == "t")
        return this->matrix_adjoint_code(arguments[0], "arma::mat((" + adjoint + ").t())", context);
      std::string code = "{\n  const arma::mat ilike_sa" + n + " = " + this->matrix_code(arguments[0], context) + ";\n";
      if (arguments.size() == 1)
        code += "  const arma::mat ilike_sx" + n + " = ilike_model_inverse(ilike_sa" + n + ", " + what + ");\n"
                "  const arma::mat ilike_sga" + n + " = -ilike_sx" + n + ".t()*(" + adjoint + ")*ilike_sx" + n + ".t();\n";
      else
      {
        code += "  const arma::mat ilike_sx" + n + " = ilike_model_solve(ilike_sa" + n + ", " + this->matrix_code(arguments[1], context) + ", " +
                what + ");\n"
                "  const arma::mat ilike_sgb" + n + " = ilike_model_solve(arma::mat(ilike_sa" + n + ".t()), arma::mat(" + adjoint + "), " + what + ");\n"
                "  const arma::mat ilike_sga" + n + " = -ilike_sgb" + n + "*ilike_sx" + n + ".t();\n";
        code += indented_code(this->matrix_adjoint_code(arguments[1], "ilike_sgb" + n, context));
      }
      code += indented_code(this->matrix_adjoint_code(arguments[0], "ilike_sga" + n, context));
      return code + "}\n";
    }
    // a number
    return this->gradient_code(e, "ilike_model_scalar(" + adjoint + ", " + what + ")", context);
  }

  // (known: the name of a C++ variable already holding the expression's
  // value, or ""; some functions' derivatives are written from their value,
  // which then saves computing their argument)
  std::string gradient_code(const RecipeValue &expression, const std::string &adjoint, const CodeContext &context,
                            const std::string &known = "")
  {
    if (this->parameters_read(expression, context).empty())
      return "";
    std::string kind = kind_of(expression);
    if (kind == "name")
    {
      const std::string name = expression["name"].as_string();
      if (this->is_deterministic(name))
        return this->node_gradient_call(name, RecipeValue::list(), adjoint, context);
      return "if (arma::mat *ilike_gv = " + this->hoisted("ilike_G.find(" + quoted(name) + ")", "arma::mat *const", context) +
             ") (*ilike_gv)(0) += " + adjoint + ";\n";
    }
    if ((kind == "index") && expression.contains("element_of_expression")) // (M5c, Route B)
    {
      const std::string n = std::to_string(++this->gradient_temporaries);
      return "{\n  const arma::mat ilike_ev" + n + " = " + this->matrix_code(expression["target"], context) + ";\n" +
             indented_code(this->matrix_adjoint_code(expression["target"], "ilike_model_unit(ilike_ev" + n + ", " +
                                                     this->index_code(expression["indices"][0], context) + ", " + adjoint + ", " +
                                                     quoted(this->expression_description(expression)) + ")", context)) + "}\n";
    }
    if (kind == "index")
    {
      const std::string name = expression["target"]["name"].as_string();
      const RecipeValue &indices = expression["indices"];
      if (this->is_deterministic(name))
        return this->node_gradient_call(name, indices, adjoint, context);
      if (this->constant_names.count(name) || this->data_names.count(name))
        return ""; // (an index that reads parameters is piecewise constant in them: no contribution)
      bool stochastic = false;
      for (size_t k = 0; k < indices.size(); ++k)
        if (!this->parameters_read(indices[k], context).empty())
          stochastic = true;
      std::string where = std::string(stochastic ? "true" : "false") + ", " + quoted(this->element_description(name, expression));
      std::string element = this->index_code(indices[0], context);
      if (indices.size() == 2)
        element += ", " + this->index_code(indices[1], context);
      return "if (arma::mat *ilike_gv = " + this->hoisted("ilike_G.find(" + quoted(name) + ")", "arma::mat *const", context) +
             ") ilike_model_add(*ilike_gv, " + element + ", " + adjoint + ", " + where + ");\n";
    }
    if (kind == "sum")
    {
      // (C233) each term gets the sum's adjoint
      CodeContext inner;
      std::string loop = this->sum_loop(expression, context, inner);
      std::string t = "ilike_a" + std::to_string(++this->gradient_temporaries);
      return "{\n  const double " + t + " = " + adjoint + ";\n  " + loop + "\n  {\n" +
             indented_code(indented_code(this->gradient_code(expression["body"], t, inner))) + "  }\n}\n";
    }
    std::string t = "ilike_a" + std::to_string(++this->gradient_temporaries);
    std::string open = "{\n  const double " + t + " = " + adjoint + ";\n";
    if (kind == "unary")
      return open + indented_code(this->gradient_code(expression["operand"], "-" + t, context)) + "}\n";
    if (kind == "binary")
    {
      std::string op = expression["operator"].as_string();
      const RecipeValue &left = expression["left"], &right = expression["right"];
      // (each operand computed once, into a temporary, if the derivatives use it)
      std::string a = "ilike_l" + std::to_string(++this->gradient_temporaries);
      std::string b = "ilike_r" + std::to_string(this->gradient_temporaries);
      std::string inner;
      if (op == "%*%") // (C407: an inner product used as a number)
        return open + indented_code(this->matrix_adjoint_code(expression, "ilike_model_number(" + t + ")", context)) + "}\n";
      if (op == "+")
        inner = this->gradient_code(left, t, context) + this->gradient_code(right, t, context);
      else if (op == "-")
        inner = this->gradient_code(left, t, context) + this->gradient_code(right, "-" + t, context);
      else if (op == "*")
        inner = this->gradient_code(left, t + "*" + b, context) + this->gradient_code(right, t + "*" + a, context);
      else if (op == "/")
        inner = this->gradient_code(left, t + "/" + b, context) +
                this->gradient_code(right, "-" + t + "*" + a + "/(" + b + "*" + b + ")", context);
      else if (op == "^")
        inner = this->gradient_code(left, t + "*" + b + "*std::pow(" + a + ", " + b + " - 1.0)", context) +
                this->gradient_code(right, t + "*std::log(" + a + ")*std::pow(" + a + ", " + b + ")", context);
      else
        this->error(expression, "the operator " + op + " cannot be differentiated.");
      std::string operands;
      if (inner.find(a) != std::string::npos)
        operands += "  const double " + a + " = " + this->scalar_code(left, context) + ";\n";
      if (inner.find(b) != std::string::npos)
        operands += "  const double " + b + " = " + this->scalar_code(right, context) + ";\n";
      return open + operands + indented_code(inner) + "}\n";
    }
    if (kind == "call")
    {
      std::string f = expression["function"].as_string();
      const RecipeValue &arguments = expression["arguments"];
      // (C234) piecewise constant: no contribution (as an index reading a parameter)
      if ((f == "equals") || (f == "step"))
        return "";
      if (is_matrix_call(expression)) // (M5: used as a number)
        return open + indented_code(this->matrix_adjoint_code(expression, "ilike_model_number(" + t + ")", context)) + "}\n";
      // derivatives written from the function's value K, when it is known
      static const std::map<std::string, std::string> from_value = {
        {"exp", "(K)"}, {"expm1", "((K) + 1.0)"}, {"inv_logit", "(K)*(1.0 - (K))"}, {"ilogit", "(K)*(1.0 - (K))"},
        {"tanh", "(1.0 - (K)*(K))"}, {"sqrt", "(0.5/(K))"}};
      auto by_value = from_value.find(f);
      if (!known.empty() && (by_value != from_value.end()))
      {
        std::string d = by_value->second;
        for (size_t at = d.find('K'); at != std::string::npos; at = d.find('K', at + known.size()))
          d.replace(at, 1, known);
        return open + indented_code(this->gradient_code(arguments[0], t + "*" + d, context)) + "}\n";
      }
      // (the argument computed once, into a temporary)
      std::string u = "ilike_u" + std::to_string(++this->gradient_temporaries);
      std::string argument = "  const double " + u + " = " + this->scalar_code(arguments[0], context) + ";\n";
      static const std::map<std::string, std::string> derivative = {
        {"exp", "std::exp(U)"}, {"log", "(1.0/(U))"}, {"sqrt", "(0.5/std::sqrt(U))"},
        {"abs", "(double)(((U) > 0.0) - ((U) < 0.0))"}, {"lgamma", "R::digamma(U)"}, {"log1p", "(1.0/(1.0 + (U)))"},
        {"expm1", "std::exp(U)"}, {"sin", "std::cos(U)"}, {"cos", "(-std::sin(U))"},
        {"tanh", "(1.0 - std::pow(std::tanh(U), 2))"},
        {"inv_logit", "(1.0/(1.0 + std::exp(-(U))))*(1.0 - 1.0/(1.0 + std::exp(-(U))))"},
        {"ilogit", "(1.0/(1.0 + std::exp(-(U))))*(1.0 - 1.0/(1.0 + std::exp(-(U))))"},
        {"logit", "(1.0/((U)*(1.0 - (U))))"}};
      auto found = derivative.find(f);
      if (found != derivative.end())
      {
        std::string d = found->second;
        for (size_t at = d.find('U'); at != std::string::npos; at = d.find('U', at + u.size()))
          d.replace(at, 1, u);
        return open + argument + indented_code(this->gradient_code(arguments[0], t + "*" + d, context)) + "}\n";
      }
      std::string v = this->scalar_code(arguments[1], context);
      if (f == "pow")
        return open + argument + indented_code(this->gradient_code(arguments[0], t + "*" + v + "*std::pow(" + u + ", " + v + " - 1.0)", context) +
                                    this->gradient_code(arguments[1], t + "*std::log(" + u + ")*std::pow(" + u + ", " + v + ")", context)) + "}\n";
      if (f == "min" || f == "max")
      {
        // (the derivative of the argument chosen)
        std::string first = (f == "min") ? "((double)" + u + " <= (double)" + v + ")" : "((double)" + u + " >= (double)" + v + ")";
        return open + argument + "  if " + first + "\n  {\n" + indented_code(indented_code(this->gradient_code(arguments[0], t, context))) +
               "  }\n  else\n  {\n" + indented_code(indented_code(this->gradient_code(arguments[1], t, context))) + "  }\n}\n";
      }
      this->error(expression, "the function " + f + " cannot be differentiated.");
    }
    this->error(expression, "this expression cannot be differentiated.");
  }

  // the gradient of one "~" term: the log density's partial derivatives with
  // respect to the target and the arguments, then the arguments' chain rule
  std::string density_gradient_code(const ModelStatement &st, const CodeContext &context)
  {
    const RecipeValue &call = st.value;
    std::string f = call["function"].as_string();
    const RecipeValue &arguments = call["arguments"];
    if (f == "mvnorm")
    {
      std::string code = "{\n  arma::colvec ilike_x = arma::vectorise(" + this->target_code(st, context, false) + ");\n"
                         "  arma::colvec ilike_m = arma::vectorise(" + this->matrix_code(arguments[0], context) + ");\n"
                         "  arma::mat ilike_S = " + this->matrix_code(arguments[1], context) + ";\n"
                         "  arma::colvec ilike_r = arma::solve(ilike_S, ilike_x - ilike_m, arma::solve_opts::likely_sympd);\n";
      auto is_parameter = [&](const RecipeValue &e) {
        return kind_of(e) == "name" && !this->data_names.count(e["name"].as_string()) &&
               !this->constant_names.count(e["name"].as_string()); };
      (void)is_parameter;
      if (!st.observed)
        code += this->target_gradient_add(st, "-ilike_r", context);
      // (C407) the mean's gradient: r, passed back through the mean's
      // expression (a parameter by name as before; rows, %*%, sums)
      code += indented_code(this->matrix_adjoint_code(arguments[0], "arma::mat(ilike_r)", context));
      // (C232) d/dS = -S^-1/2 + S^-1 r r' S^-1/2 (= -S^-1/2 + r r'/2 in terms
      // of r = S^-1 (x - m)); (C408) passed back through the covariance's
      // expression, as the mean's (it reached only a parameter by name)
      code += indented_code(this->matrix_adjoint_code(arguments[1], "arma::mat(-0.5*arma::inv_sympd(ilike_S) + 0.5*ilike_r*ilike_r.t())", context));
      return code + "}\n";
    }
    if (f == "abc_gaussian")
    {
      // (dev/plan.md 3.21 (c3), for pCN-MALA) y ~ abc_gaussian(s, epsilon,
      // scale = …): sum_j log N(y_j; s_j, (epsilon scale_j)^2), so the
      // derivative with respect to s_j is (y_j - s_j)/(epsilon scale_j)^2 (0
      // at epsilon = Inf: the kernel is 1), passed on to s — a parameter
      // written by its name, or a scalar expression or node (whose chain
      // rule gradient_code writes; a C++ node has none); not with respect to
      // epsilon or the scale
      Arguments given = this->split_arguments(call);
      if (given.positional.size() < 2)
        this->error(call, "abc_gaussian(s, epsilon): the simulated data and the tolerance epsilon are needed.");
      const RecipeValue &s_argument = given.positional[0];
      std::string code = "{\n  arma::colvec ilike_y = arma::vectorise(" + this->target_code(st, context, false) + ");\n"
                         "  arma::colvec ilike_s = arma::vectorise(" + this->matrix_code(s_argument, context) + ");\n"
                         "  double ilike_e = " + this->scalar_code(given.positional[1], context) + ";\n"
                         "  arma::colvec ilike_sc = " + (given.has("scale") ? "arma::vectorise(" + this->matrix_code(given.named["scale"], context) + ")"
                                                                          : std::string("arma::colvec(1, arma::fill::ones)")) + ";\n"
                         "  if (ilike_sc.n_elem == 1) ilike_sc = arma::colvec(ilike_s.n_elem, arma::fill::value(ilike_sc(0)));\n"
                         "  arma::colvec ilike_d = std::isfinite(ilike_e) ? arma::colvec((ilike_y - ilike_s)/arma::square(ilike_e*ilike_sc))\n"
                         "                                                : arma::colvec(ilike_s.n_elem, arma::fill::zeros);\n";
      if ((kind_of(s_argument) == "name") && !this->data_names.count(s_argument["name"].as_string()) &&
          !this->constant_names.count(s_argument["name"].as_string()) && !this->is_deterministic(s_argument["name"].as_string()))
        code += "  if (arma::mat *ilike_gv = ilike_G.find(" + quoted(s_argument["name"].as_string()) +
                ")) *ilike_gv += arma::reshape(ilike_d, ilike_gv->n_rows, ilike_gv->n_cols);\n";
      else
      {
        std::string chain = this->gradient_code(s_argument, "ilike_d(0)", context);
        if (!chain.empty())
          code += "  if (ilike_d.n_elem != 1)\n    Rcpp::stop(\"abc_gaussian: the gradient is available for simulated data that are one number, "
                  "or a parameter written by its name.\");\n" + indented_code(chain);
      }
      return code + "}\n";
    }
    if ((f == "wishart") || (f == "invwishart") || (f == "lkj"))
    {
      // (C232) the gradient with respect to the matrix (each element treated
      // as free: the transforms' chain rule takes the symmetry into account)
      for (size_t k = 0; k < arguments.size(); ++k)
      {
        std::set<std::string> found;
        this->read_parameters(arguments[k], found);
        if (!found.empty())
          this->error(call, "the gradient with respect to the arguments of " + f + " is not available.");
      }
      if (st.observed)
        return "";
      std::string target = this->target_code(st, context, false);
      std::string code = "{\n  arma::mat ilike_X = " + target + ";\n  arma::mat ilike_Xi;\n"
                         "  if (!arma::inv(ilike_Xi, ilike_X)) ilike_Xi = arma::mat(arma::size(ilike_X), arma::fill::value(arma::datum::nan));\n"
                         "  const double ilike_p = (double)ilike_X.n_rows;\n";
      if (f == "wishart")
        code += "  arma::mat ilike_d = 0.5*(" + this->scalar_code(arguments[0], context) + " - ilike_p - 1.0)*ilike_Xi - 0.5*arma::inv(" +
                this->matrix_code(arguments[1], context) + ");\n";
      else if (f == "invwishart")
        code += "  arma::mat ilike_d = -0.5*(" + this->scalar_code(arguments[0], context) + " + ilike_p + 1.0)*ilike_Xi + 0.5*ilike_Xi*" +
                this->matrix_code(arguments[1], context) + "*ilike_Xi;\n";
      else
        code += "  arma::mat ilike_d = (" + this->scalar_code(arguments[0], context) + " - 1.0)*ilike_Xi;\n";
      code += std::string("  if (arma::mat *ilike_gv = ilike_G.find(") + quoted(st.variable) + ")) *ilike_gv += ilike_d;\n";
      return code + "}\n";
    }
    // (C227) the vector distributions: the gradient with respect to the
    // target (if continuous and a parameter) and to a vector argument that
    // is a parameter written by its name; other arguments that read
    // parameters have no gradient (the factor then has none)
    if ((f == "mvt") || (f == "dirichlet") || (f == "multinom") || (f == "categorical"))
    {
      auto parameter_name = [&](const RecipeValue &e) -> std::string {
        if ((kind_of(e) == "name") && !this->data_names.count(e["name"].as_string()) &&
            !this->constant_names.count(e["name"].as_string()) && !this->is_deterministic(e["name"].as_string()))
          return e["name"].as_string();
        return std::string();
      };
      auto refuse_reading = [&](const RecipeValue &e, const std::string &what) {
        std::set<std::string> found;
        this->read_parameters(e, found);
        if (!found.empty())
          this->error(call, "the gradient with respect to " + what + " of " + f + " is available only for a parameter written by its name.");
      };
      std::string target = this->target_code(st, context, false);
      auto add_to = [&](const std::string &name, const std::string &value) {
        return "  if (arma::mat *ilike_gv = ilike_G.find(" + quoted(name) + ")) *ilike_gv += arma::reshape(" + value +
               ", ilike_gv->n_rows, ilike_gv->n_cols);\n";
      };
      std::string code = "{\n";
      if (f == "mvt")
      {
        code += "  arma::colvec ilike_x = arma::vectorise(" + target + ");\n"
                "  const double ilike_nu = " + this->scalar_code(arguments[0], context) + ";\n"
                "  arma::colvec ilike_m = arma::vectorise(" + this->matrix_code(arguments[1], context) + ");\n"
                "  arma::mat ilike_S = " + this->matrix_code(arguments[2], context) + ";\n"
                "  arma::colvec ilike_r = arma::solve(ilike_S, ilike_x - ilike_m, arma::solve_opts::likely_sympd);\n"
                "  const double ilike_q = arma::dot(ilike_x - ilike_m, ilike_r);\n"
                "  arma::colvec ilike_w = ((ilike_nu + ilike_x.n_elem)/(ilike_nu + ilike_q))*ilike_r;\n";
        if (!st.observed)
          code += this->target_gradient_add(st, "-ilike_w", context);
        // (C407) the location's gradient w, passed back through its expression
        code += indented_code(this->matrix_adjoint_code(arguments[1], "arma::mat(ilike_w)", context));
        refuse_reading(arguments[0], "the degrees of freedom");
        // (C232) d/dS = -S^-1/2 + (nu + p)/2 S^-1 r r' S^-1/(nu + q), r = x - m;
        // (C408) passed back through the scale's expression
        code += indented_code(this->matrix_adjoint_code(arguments[2], "arma::mat(-0.5*arma::inv_sympd(ilike_S) + "
                "0.5*((ilike_nu + ilike_x.n_elem)/(ilike_nu + ilike_q))*ilike_r*ilike_r.t())", context));
      }
      else if (f == "dirichlet")
      {
        code += "  arma::colvec ilike_x = arma::vectorise(" + target + ");\n"
                "  arma::colvec ilike_a = arma::vectorise(" + this->matrix_code(arguments[0], context) + ");\n";
        if (!st.observed)
          code += this->target_gradient_add(st, "arma::colvec((ilike_a - 1.0)/ilike_x)", context);
        std::string alpha = parameter_name(arguments[0]);
        if (!alpha.empty())
          code += "  {\n    arma::colvec ilike_d(ilike_a.n_elem);\n    const double ilike_s = R::digamma(arma::accu(ilike_a));\n"
                  "    for (arma::uword k = 0; k < ilike_a.n_elem; ++k) ilike_d[k] = ilike_s - R::digamma(ilike_a[k]) + std::log(ilike_x[k]);\n  " +
                  add_to(alpha, "ilike_d") + "  }\n";
        else
          refuse_reading(arguments[0], "the concentrations");
      }
      else if (f == "multinom")
      {
        // (the target is discrete)
        code += "  arma::colvec ilike_x = arma::vectorise(" + target + ");\n"
                "  arma::colvec ilike_p = arma::vectorise(" + this->matrix_code(arguments[1], context) + ");\n";
        std::string probabilities = parameter_name(arguments[1]);
        if (!probabilities.empty())
          code += add_to(probabilities, "arma::colvec(ilike_x/ilike_p)");
        else
          refuse_reading(arguments[1], "the probabilities");
      }
      else
      {
        // categorical (the target is discrete): d log p[x] / d p[x] = 1/p[x]
        code += "  const double ilike_x = " + target + ";\n"
                "  arma::colvec ilike_p = arma::vectorise(" + this->matrix_code(arguments[0], context) + ");\n";
        std::string probabilities = parameter_name(arguments[0]);
        if (!probabilities.empty())
          code += "  {\n    arma::colvec ilike_d(ilike_p.n_elem, arma::fill::zeros);\n"
                  "    arma::uword ilike_k = (arma::uword)(ilike_x - 1.0);\n"
                  "    if (ilike_k < ilike_p.n_elem) ilike_d[ilike_k] = 1.0/ilike_p[ilike_k];\n  " + add_to(probabilities, "ilike_d") + "  }\n";
        else
          refuse_reading(arguments[0], "the probabilities");
      }
      return code + "}\n";
    }
    std::string x = "ilike_x", v[4] = {"ilike_v0", "ilike_v1", "ilike_v2", "ilike_v3"};
    std::string dx;
    std::vector<std::string> d(arguments.size());
    std::string prelude;
    if (f == "norm")
    {
      dx = "(-(" + x + " - " + v[0] + ")/(" + v[1] + "*" + v[1] + "))";
      d[0] = "((" + x + " - " + v[0] + ")/(" + v[1] + "*" + v[1] + "))";
      d[1] = "(-1.0/" + v[1] + " + (" + x + " - " + v[0] + ")*(" + x + " - " + v[0] + ")/(" + v[1] + "*" + v[1] + "*" + v[1] + "))";
    }
    else if (f == "lnorm")
    {
      std::string l = "(std::log(" + x + ") - " + v[0] + ")";
      dx = "(-1.0/" + x + " - " + l + "/(" + v[1] + "*" + v[1] + "*" + x + "))";
      d[0] = "(" + l + "/(" + v[1] + "*" + v[1] + "))";
      d[1] = "(-1.0/" + v[1] + " + " + l + "*" + l + "/(" + v[1] + "*" + v[1] + "*" + v[1] + "))";
    }
    else if (f == "gamma")
    {
      dx = "((" + v[0] + " - 1.0)/" + x + " - " + v[1] + ")";
      d[0] = "(std::log(" + v[1] + ") - R::digamma(" + v[0] + ") + std::log(" + x + "))";
      d[1] = "(" + v[0] + "/" + v[1] + " - " + x + ")";
    }
    else if (f == "exp")
    {
      dx = "(-" + v[0] + ")";
      d[0] = "(1.0/" + v[0] + " - " + x + ")";
    }
    else if (f == "unif")
    {
      d[0] = "(1.0/(" + v[1] + " - " + v[0] + "))";
      d[1] = "(-1.0/(" + v[1] + " - " + v[0] + "))";
    }
    else if (f == "tnorm")
    {
      prelude = "  const arma::colvec ilike_d = ilike_model_dtnorm_partials(" + x + ", " + v[0] + ", " + v[1] + ", " + v[2] + ", " + v[3] + ");\n";
      dx = "ilike_d[0]";
      for (size_t k = 0; k < 4; ++k)
        d[k] = "ilike_d[" + std::to_string(k + 1) + "]";
    }
    else if (f == "beta")
    {
      dx = "((" + v[0] + " - 1.0)/" + x + " - (" + v[1] + " - 1.0)/(1.0 - " + x + "))";
      d[0] = "(std::log(" + x + ") - R::digamma(" + v[0] + ") + R::digamma(" + v[0] + " + " + v[1] + "))";
      d[1] = "(std::log(1.0 - " + x + ") - R::digamma(" + v[1] + ") + R::digamma(" + v[0] + " + " + v[1] + "))";
    }
    else if (f == "invgamma")
    {
      // log f = a log b - lgamma(a) - (a + 1) log x - b/x
      dx = "(-(" + v[0] + " + 1.0)/" + x + " + " + v[1] + "/(" + x + "*" + x + "))";
      d[0] = "(std::log(" + v[1] + ") - R::digamma(" + v[0] + ") - std::log(" + x + "))";
      d[1] = "(" + v[0] + "/" + v[1] + " - 1.0/" + x + ")";
    }
    else if ((f == "t") || (f == "halft"))
    {
      // t(nu, m, s) (halft(nu, s): m = 0, x >= 0): z = (x - m)/s,
      // log f = lgamma((nu+1)/2) - lgamma(nu/2) - log(nu pi)/2 - log s - (nu+1)/2 log(1 + z^2/nu)
      std::string m = (f == "t") ? v[1] : "0.0", sd = (f == "t") ? v[2] : v[1];
      prelude = "  const double ilike_z = (" + x + " - " + m + ")/" + sd + ";\n";
      std::string q = "(" + v[0] + " + ilike_z*ilike_z)";
      dx = "(-(" + v[0] + " + 1.0)*ilike_z/(" + sd + "*" + q + "))";
      d[0] = "(0.5*(R::digamma((" + v[0] + " + 1.0)/2.0) - R::digamma(" + v[0] + "/2.0) - 1.0/" + v[0] +
             " - std::log1p(ilike_z*ilike_z/" + v[0] + ") + (" + v[0] + " + 1.0)*ilike_z*ilike_z/(" + v[0] + "*" + q + ")))";
      std::string dsd = "(-1.0/" + sd + " + (" + v[0] + " + 1.0)*ilike_z*ilike_z/(" + sd + "*" + q + "))";
      if (f == "t")
      {
        d[1] = "(-" + dx + ")";
        d[2] = dsd;
      }
      else
        d[1] = dsd;
    }
    else if ((f == "cauchy") || (f == "halfcauchy"))
    {
      // cauchy(m, s) (halfcauchy(s): m = 0, x >= 0): log f = -log(pi s) - log(1 + z^2)
      std::string m = (f == "cauchy") ? v[0] : "0.0", sd = (f == "cauchy") ? v[1] : v[0];
      prelude = "  const double ilike_z = (" + x + " - " + m + ")/" + sd + ";\n";
      dx = "(-2.0*ilike_z/(" + sd + "*(1.0 + ilike_z*ilike_z)))";
      std::string dsd = "(-1.0/" + sd + " + 2.0*ilike_z*ilike_z/(" + sd + "*(1.0 + ilike_z*ilike_z)))";
      if (f == "cauchy")
      {
        d[0] = "(-" + dx + ")";
        d[1] = dsd;
      }
      else
        d[0] = dsd;
    }
    else if (f == "halfnorm")
    {
      dx = "(-" + x + "/(" + v[0] + "*" + v[0] + "))";
      d[0] = "(-1.0/" + v[0] + " + " + x + "*" + x + "/(" + v[0] + "*" + v[0] + "*" + v[0] + "))";
    }
    else if (f == "negbinom")
    {
      // (the target is discrete) log f = lgamma(x + n) - lgamma(n) - lgamma(x + 1) + n log p + x log(1 - p)
      d[0] = "(R::digamma(" + x + " + " + v[0] + ") - R::digamma(" + v[0] + ") + std::log(" + v[1] + "))";
      d[1] = "(" + v[0] + "/" + v[1] + " - " + x + "/(1.0 - " + v[1] + "))";
    }
    else if (f == "geom")
      d[0] = "(1.0/" + v[0] + " - " + x + "/(1.0 - " + v[0] + "))"; // (the target is discrete)
    else if (f == "vonmises")
    {
      // log f = kappa cos(x - mu) - log(2 pi I0(kappa))
      dx = "(-" + v[1] + "*std::sin(" + x + " - " + v[0] + "))";
      d[0] = "(" + v[1] + "*std::sin(" + x + " - " + v[0] + "))";
      d[1] = "(std::cos(" + x + " - " + v[0] + ") - R::bessel_i(" + v[1] + ", 1.0, 2.0)/R::bessel_i(" + v[1] + ", 0.0, 2.0))";
    }
    else if (f == "chisq")
    {
      // (C229) log f = (k/2 - 1) log x - x/2 - (k/2) log 2 - lgamma(k/2)
      dx = "((" + v[0] + "/2.0 - 1.0)/" + x + " - 0.5)";
      d[0] = "(0.5*(std::log(" + x + ") - std::log(2.0) - R::digamma(" + v[0] + "/2.0)))";
    }
    else if (f == "weibull")
    {
      // log f = log k - log l + (k - 1) log(x/l) - (x/l)^k
      prelude = "  const double ilike_z = " + x + "/" + v[1] + ";\n  const double ilike_zk = std::pow(ilike_z, " + v[0] + ");\n";
      dx = "((" + v[0] + " - 1.0)/" + x + " - " + v[0] + "*ilike_zk/" + x + ")";
      d[0] = "(1.0/" + v[0] + " + std::log(ilike_z) - ilike_zk*std::log(ilike_z))";
      d[1] = "((-" + v[0] + " + " + v[0] + "*ilike_zk)/" + v[1] + ")";
    }
    else if (f == "laplace")
    {
      // log f = -log(2 b) - |x - m|/b
      std::string sign = "((" + x + " > " + v[0] + ") ? 1.0 : ((" + x + " < " + v[0] + ") ? -1.0 : 0.0))";
      dx = "(-" + sign + "/" + v[1] + ")";
      d[0] = "(" + sign + "/" + v[1] + ")";
      d[1] = "(-1.0/" + v[1] + " + std::abs(" + x + " - " + v[0] + ")/(" + v[1] + "*" + v[1] + "))";
    }
    else if (f == "logis")
    {
      // d log f / d z = -tanh(z/2), z = (x - m)/s
      prelude = "  const double ilike_z = (" + x + " - " + v[0] + ")/" + v[1] + ";\n  const double ilike_t = std::tanh(0.5*ilike_z);\n";
      dx = "(-ilike_t/" + v[1] + ")";
      d[0] = "(ilike_t/" + v[1] + ")";
      d[1] = "(-1.0/" + v[1] + " + ilike_z*ilike_t/" + v[1] + ")";
    }
    else if (f == "pois")
      d[0] = "(" + x + "/" + v[0] + " - 1.0)"; // (the target is discrete)
    else if (f == "bern")
      d[0] = "(" + x + "/" + v[0] + " - (1.0 - " + x + ")/(1.0 - " + v[0] + "))";
    else if (f == "binom")
      d[1] = "(" + x + "/" + v[1] + " - (" + v[0] + " - " + x + ")/(1.0 - " + v[1] + "))"; // (n is discrete)
    else
      this->error(call, "the distribution " + f + " cannot be differentiated.");

    std::string code = "{\n  const double " + x + " = " + this->target_code(st, context, false) + ";\n";
    for (size_t k = 0; k < arguments.size() && k < 4; ++k)
      code += "  const double " + v[k] + " = " + this->scalar_code(arguments[k], context) + ";\n";
    code += prelude;
    if (!st.observed && !dx.empty())
    {
      // the target: an element of a parameter (its indices are loop indices or numbers)
      std::string element = "0";
      if (st.indices.size() >= 1)
        element = this->index_code(st.indices[0], context);
      if (st.indices.size() == 2)
        element += ", " + this->index_code(st.indices[1], context);
      code += "  if (arma::mat *ilike_gv = ilike_G.find(" + quoted(st.variable) + ")) ilike_model_add(*ilike_gv, " + element + ", " + dx + ", false, " +
              quoted(this->element_description(st.variable, st.node)) + ");\n";
    }
    for (size_t k = 0; k < arguments.size(); ++k)
      if (!d[k].empty())
        code += indented_code(this->gradient_code(arguments[k], d[k], context, (k < 4) ? v[k] : std::string()));
    return code + "}\n";
  }

  std::string term_gradient_code(const ModelStatement &st, const CodeContext &context)
  {
    if (st.op == "+=")
      return this->gradient_code(st.value, "1.0", context);
    return this->density_gradient_code(st, context);
  }

  // the gradient functions of a factor made of these statements (one term per
  // statement and loop index): f_many(variables, gradients, parameters[,
  // data]), the gradients of several variables in one pass over the terms
  // (C204), and f(variable, parameters[, data]) for one variable; for the
  // prior also forms with data (for its plate). "" if they cannot be
  // generated (the factor then has no gradient, as before).
  std::string generate_gradient(const std::string &suffix, const std::vector<const ModelStatement*> &statements, bool prior)
  {
    std::string name = "ilike_model_gradient_" + suffix;
    try
    {
      std::string body = "ilike_model_gradients ilike_G(variables, gradients, parameters);\ntry\n{\n";
      // the log density and the gradients in one pass over the terms (C222):
      // every term's value, and the gradients of those reading a variable asked for
      std::string value_body = "ilike_model_gradients ilike_G(variables, gradients, parameters);\ndouble ilike_value = 0.0;\ntry\n{\n";
      for (const ModelStatement* st : statements)
      {
        std::set<std::string> reads = this->statements_read(std::vector<const ModelStatement*>(1, st));
        CodeContext context;
        context.prior = prior;
        for (const ModelLoop &loop : st->loops) context.indices.insert(loop.index);
        // (the lookups by name of the value and of the gradient, made once
        // before the statement's loops; separately for the two functions, whose
        // code is in different places)
        Hoist value_hoist, gradient_hoist;
        CodeContext value_context = context, gradient_context = context;
        value_context.hoist = &value_hoist;
        gradient_context.hoist = &gradient_hoist;
        std::string value = "ilike_value += " + this->term_code(*st, value_context) + ";\n";
        CodeContext fresh;
        fresh.prior = prior;
        if (reads.empty())
        {
          value_body += indented_code("{\n" + value_hoist.declarations + this->loops_code(*st, fresh, value, "") + "}\n");
          continue;
        }
        std::string guard;
        for (const std::string &r : reads)
          guard += (guard.empty() ? "" : " || ") + std::string("ilike_G.find(") + quoted(r) + ")";
        std::string term = this->term_gradient_code(*st, gradient_context);
        body += "  if (" + guard + ")\n  {\n" +
                indented_code(indented_code(gradient_hoist.declarations + this->loops_code(*st, fresh, term, ""))) + "  }\n";
        std::string value_term = this->term_gradient_code(*st, value_context);
        CodeContext fresh2;
        fresh2.prior = prior;
        CodeContext fresh3;
        fresh3.prior = prior;
        value_body += "  {\n" + indented_code(indented_code(value_hoist.declarations)) +
                      "  if (" + guard + ")\n  {\n" + indented_code(indented_code(this->loops_code(*st, fresh2, value + value_term, ""))) +
                      "  }\n  else\n  {\n" + indented_code(indented_code(this->loops_code(*st, fresh3, value, ""))) + "  }\n  }\n";
      }
      body += "}\ncatch (const ilike_model_outside &)\n{\n  for (arma::mat &g : gradients) g.fill(arma::datum::nan); // (density 0 at this point)\n}\n";
      value_body += "}\ncatch (const ilike_model_outside &)\n{\n  for (arma::mat &g : gradients) g.fill(arma::datum::nan);\n"
                    "  return -std::numeric_limits<double>::infinity(); // (density 0 at this point)\n}\nreturn ilike_value;\n";
      std::string many = "(const std::vector<std::string> &variables, std::vector<arma::mat> &gradients, const Parameters &parameters" +
                         std::string(prior ? ")" : ", const Data &data)");
      std::string code = "void " + name + "_many" + many + "\n{\n" + indented_code(body) + "}\n\n";
      code += "double " + name + "_many_value" + many + "\n{\n" + indented_code(value_body) + "}\n\n";
      std::string signature = prior ? "(const std::string &variable, const Parameters &parameters)"
                                    : "(const std::string &variable, const Parameters &parameters, const Data &data)";
      code += "arma::mat " + name + signature + "\n{\n  std::vector<std::string> variables(1, variable);\n  std::vector<arma::mat> gradients;\n  " +
              name + "_many(variables, gradients, parameters" + (prior ? "" : ", data") + ");\n  return gradients[0];\n}\n\n";
      if (prior)
        code += "arma::mat " + name + "_plate(const std::string &variable, const Parameters &parameters, const Data &data)\n{\n"
                "  return " + name + "(variable, parameters);\n}\n\n"
                "void " + name + "_many_plate(const std::vector<std::string> &variables, std::vector<arma::mat> &gradients, "
                "const Parameters &parameters, const Data &data)\n{\n  " + name + "_many(variables, gradients, parameters);\n}\n\n"
                "double " + name + "_many_value_plate(const std::vector<std::string> &variables, std::vector<arma::mat> &gradients, "
                "const Parameters &parameters, const Data &data)\n{\n  return " + name + "_many_value(variables, gradients, parameters);\n}\n\n";
      this->deferred_function_code += code;
      return name;
    }
    catch (std::exception &e)
    {
      return "";
    }
  }

  // --- plates (I4b): what each term reads, and one term at a time ---------------

  size_t plate_variable_id(const std::string &name)
  {
    auto found = this->plate_variable_ids.find(name);
    if (found != this->plate_variable_ids.end())
      return found->second;
    size_t id = this->plate_variable_names.size();
    this->plate_variable_ids[name] = id;
    this->plate_variable_names.push_back(name);
    return id;
  }

  std::string read_code(const std::string &name, const std::string &row, const std::string &col)
  {
    return "ilike_model_read(reads, term, " + std::to_string(this->plate_variable_id(name)) + ", " + row + ", " + col + ");\n";
  }

  // the parameters an expression reads, other than the loop indices in scope
  std::set<std::string> parameters_read(const RecipeValue &expression, const CodeContext &context) const
  {
    std::set<std::string> found;
    this->read_parameters(expression, found);
    for (const std::string &index : context.indices)
      found.erase(index);
    return found;
  }

  // C++ recording what an expression reads, for the plate's structure
  // function: an element (row, column, 0-based) or a whole variable (-1, -1).
  // It mirrors scalar_code (and matrix_code when whole). An index that reads
  // parameters (stochastic indexing) cannot be evaluated without them, so the
  // indexed variable is then read whole.
  std::string reads_code(const RecipeValue &expression, const CodeContext &context, bool whole)
  {
    std::string kind = kind_of(expression);
    if (kind == "sum")
    {
      // (C233) the reads of every term
      CodeContext inner;
      std::string loop = this->sum_loop(expression, context, inner);
      std::string body = this->reads_code(expression["body"], inner, whole);
      return body.empty() ? std::string() : loop + "\n{\n" + indented_code(body) + "}\n";
    }
    if (kind == "name")
    {
      if (!expression["namespace"].as_string().empty())
        return "";
      std::string name = expression["name"].as_string();
      if (context.indices.count(name) || this->constant_names.count(name) || this->data_names.count(name))
        return "";
      if (this->is_deterministic(name))
        return this->node_reads_call(name, RecipeValue::list(), context);
      return whole ? this->read_code(name, "-1", "-1") : this->read_code(name, "0", "0");
    }
    if ((kind == "index") && expression.contains("element_of_expression")) // (M5c, Route B)
      return this->reads_code(expression["target"], context, true) + this->reads_code(expression["indices"][0], context, false);
    if (kind == "index")
    {
      const RecipeValue &target = expression["target"];
      std::string name = target["name"].as_string();
      const RecipeValue &indices = expression["indices"];
      std::string code;
      bool stochastic = false;
      // (step 2b) a row x[e, ]: the variable read whole (the plate's structure
      // does not know a parameter's number of columns)
      if (is_row(expression))
      {
        code = this->reads_code(indices[0], context, false);
        if (this->is_deterministic(name)) // (M5c: a row node's reads at that row; a whole node's)
          return code + (!this->parameters_read(indices[0], context).empty() ? this->node_reads_whole(name)
                                                                              : this->node_reads_call(name, this->is_row_node(name) ? indices : RecipeValue::list(), context));
        if (this->constant_names.count(name) || this->data_names.count(name))
          return code;
        return code + this->read_code(name, "-1", "-1");
      }
      for (size_t k = 0; k < indices.size(); ++k)
      {
        code += this->reads_code(indices[k], context, false);
        if (!this->parameters_read(indices[k], context).empty())
          stochastic = true;
      }
      if (this->is_deterministic(name))
      {
        if (stochastic)
          return code + this->node_reads_whole(name);
        return code + this->node_reads_call(name, indices, context);
      }
      if (this->constant_names.count(name) || this->data_names.count(name))
        return code;
      if (stochastic)
        return code + this->read_code(name, "-1", "-1");
      std::string row = this->index_code(indices[0], context);
      std::string col = (indices.size() == 2) ? this->index_code(indices[1], context) : std::string("0");
      return code + this->read_code(name, row, col);
    }
    if (!expression.is_list())
      return "";
    // (C416) the operands of %*%, t() and solve() are matrices, so a name
    // there is read whole; +, -, *, / and negation keep their context (whole
    // in a vector expression, one number in a scalar one); anything else (a
    // scalar function's argument, an element of [e1, e2]) is one number
    const std::string op = (kind == "binary") ? expression["operator"].as_string() : std::string();
    bool inner = false;
    if ((op == "%*%") || this->is_matrix_call(expression))
      inner = true;
    else if ((op == "+") || (op == "-") || (op == "*") || (op == "/") || (kind == "unary"))
      inner = whole;
    std::string code;
    for (size_t k = 0; k < expression.size(); ++k)
      if (expression[k].is_list())
        code += this->reads_code(expression[k], context, inner);
    return code;
  }

  // every parameter a deterministic node reads, whole
  std::string node_reads_whole(const std::string &name)
  {
    std::set<std::string> found;
    this->read_parameters(this->deterministic_statement(name).value, found);
    const ModelStatement &st = this->deterministic_statement(name);
    for (size_t k = 0; k < st.indices.size(); ++k)
      if (kind_of(st.indices[k]) == "name")
        found.erase(st.indices[k]["name"].as_string());
    std::string code;
    for (const std::string &p : found)
      code += this->read_code(p, "-1", "-1");
    return code;
  }

  std::string node_reads_call(const std::string &name, const RecipeValue &indices, const CodeContext &context)
  {
    const ModelStatement &st = this->deterministic_statement(name);
    if (this->is_row_node(name)) // (M5c: its reads at row i, whichever of its elements is read)
    {
      if (indices.size() != 2)
        return this->node_reads_whole(name);
      return "ilike_model_node_reads_" + name + "(reads, term, " + this->node_data(context) + ", (int)(" + this->scalar_code(indices[0], context) + "));\n";
    }
    if (this->is_whole_node(name)) // (M5c: everything it reads, whichever element is read)
      return "ilike_model_node_reads_" + name + "(reads, term, " + this->node_data(context) + ");\n";
    if (indices.size() != st.indices.size())
      return this->node_reads_whole(name);
    std::string data = context.prior ? std::string("nullptr") : (context.node ? std::string("data") : std::string("&data"));
    std::string call = "ilike_model_node_reads_" + name + "(reads, term, " + data;
    for (size_t k = 0; k < indices.size(); ++k)
      call += ", (int)(" + this->scalar_code(indices[k], context) + ")";
    return call + ");\n";
  }

  // the reads of a statement: its target (a parameter) and its distribution's arguments
  std::string statement_reads_code(const ModelStatement &st, const CodeContext &context)
  {
    if ((st.op == "+=") && cpp_term(st.value))
    {
      // (C235) the declared reads: a variable (all of it) or an element
      std::string code;
      const RecipeValue &reads = this->cpp_term_reads(st.value);
      for (size_t k = 0; k < reads.size(); ++k)
      {
        std::string kind = kind_of(reads[k]);
        if ((kind != "name") && (kind != "index"))
          this->error(reads[k], "each of reads = [...] is a variable or an element (x or x[i]).");
        code += this->reads_code(reads[k], context, true);
      }
      return code;
    }
    if (st.op == "+=")
      return this->reads_code(st.value, context, false);
    std::string code;
    bool mvnorm = whole_target(st.value["function"].as_string());
    if (!st.observed)
    {
      if (mvnorm || st.indices.size() == 0)
        code += mvnorm ? this->read_code(st.variable, "-1", "-1") : this->read_code(st.variable, "0", "0");
      else
        code += this->read_code(st.variable, this->index_code(st.indices[0], context),
                                (st.indices.size() == 2) ? this->index_code(st.indices[1], context) : std::string("0"));
    }
    const RecipeValue &arguments = st.value["arguments"];
    for (size_t k = 0; k < arguments.size(); ++k)
      code += this->reads_code(arguments[k], context, mvnorm);
    return code;
  }

  // a plate needs a number of terms that does not depend on the parameters
  bool plate_possible(const std::vector<const ModelStatement*> &statements) const
  {
    for (const ModelStatement* st : statements)
      for (const ModelLoop &loop : st->loops)
      {
        std::set<std::string> found;
        this->read_parameters(loop.from, found);
        this->read_parameters(loop.to, found);
        for (const ModelLoop &other : st->loops) found.erase(other.index);
        if (!found.empty())
          return false;
      }
    return true;
  }

  // the structure and term functions of the plate of a factor whose terms are
  // the statements' loops, in this order (the order of the factor's sum)
  void generate_plate(const std::string &suffix, const std::vector<const ModelStatement*> &statements, bool prior)
  {
    size_t width = 1;
    for (const ModelStatement* st : statements)
      width = std::max(width, st->loops.size() + 1);
    std::string structure = "Data ilike_model_plate_" + suffix + "(const Data &data)\n{\n"
                            "  std::vector<double> terms, reads;\n  double term = 0.0;\n"
                            "  Parameters parameters; // (no index read here depends on the parameters)\n";
    std::string term = "double ilike_model_term_" + suffix +
                       "(const Parameters &parameters, const Data &data, const arma::mat &terms, size_t term)\n{\n"
                       "  try\n  {\n"
                       "  switch ((int)terms(term, 0))\n  {\n";
    for (size_t s = 0; s < statements.size(); ++s)
    {
      const ModelStatement &st = *statements[s];
      CodeContext context;
      context.prior = prior;
      for (const ModelLoop &loop : st.loops) context.indices.insert(loop.index);
      std::string body = "terms.push_back(" + std::to_string(s) + ");\n";
      for (const ModelLoop &loop : st.loops) body += "terms.push_back((double)" + loop.index + ");\n";
      for (size_t k = st.loops.size() + 1; k < width; ++k) body += "terms.push_back(0.0);\n";
      body += this->statement_reads_code(st, context);
      body += "term += 1.0;\n";
      CodeContext fresh;
      fresh.prior = prior;
      structure += this->loops_code(st, fresh, body, "  ");

      Hoist hoist;
      CodeContext term_context = context;
      term_context.hoist = &hoist;
      std::string term_value = this->term_code(st, term_context);
      term += "    case " + std::to_string(s) + ":\n    {\n" + indented_code(indented_code(indented_code(hoist.declarations)));
      for (size_t k = 0; k < st.loops.size(); ++k)
        term += "      int " + st.loops[k].index + " = (int)terms(term, " + std::to_string(k + 1) + ");\n";
      term += "      return " + term_value + ";\n    }\n";
    }
    structure += "  Data result;\n  result[\"terms\"] = ilike_model_table(terms, " + std::to_string(width) + ");\n"
                 "  result[\"reads\"] = ilike_model_table(reads, 4);\n  return result;\n}\n\n";
    term += "  }\n  }\n" + std::string("  catch (const ilike_model_outside &)\n  {\n    return -std::numeric_limits<double>::infinity(); // (an index that reads parameters is outside its variable)\n  }\n") + "  return 0.0;\n}\n\n";
    this->deferred_function_code += structure + term;
  }

  // the parameters a factor's statements read (with the prior's targets)
  std::set<std::string> statements_read(const std::vector<const ModelStatement*> &statements) const
  {
    std::set<std::string> found;
    for (const ModelStatement* st : statements)
    {
      std::set<std::string> one;
      this->read_parameters(st->value, one);
      for (size_t i = 0; i < st->indices.size(); ++i) this->read_parameters(st->indices[i], one);
      for (const ModelLoop &loop : st->loops) { this->read_parameters(loop.from, one); this->read_parameters(loop.to, one); }
      for (const ModelLoop &loop : st->loops) one.erase(loop.index);
      if (!st->observed) one.insert(st->variable);
      found.insert(one.begin(), one.end());
    }
    return found;
  }

  RecipeValue plate_entry(const std::string &suffix, const std::string &factor_name)
  {
    RecipeValue plate = RecipeValue::list();
    plate.push_back(this->placeholder("ilike_model_plate_" + suffix, "plate_structure"), "structure");
    plate.push_back(this->placeholder("ilike_model_term_" + suffix, "plate_term"), "term");
    plate.push_back(RecipeValue(factor_name), "name");
    return plate;
  }

  // --- MFDS (dev/plan.md 3.16): a joint simulator of the likelihood, the
  // Gaussian prior's moments, and the exp of log-normal variables -------------

  // the data variables an expression reads, through the deterministic nodes it uses
  void data_read_by(const RecipeValue &node, std::set<std::string> &found, std::set<std::string> &nodes_seen) const
  {
    if (!node.is_list())
      return;
    if (kind_of(node) == "name" && node["namespace"].as_string().empty())
    {
      std::string name = node["name"].as_string();
      if (this->data_names.count(name))
        found.insert(name);
      if (this->is_deterministic(name) && !nodes_seen.count(name))
      {
        nodes_seen.insert(name);
        this->data_read_by(this->deterministic_statement(name).value, found, nodes_seen);
      }
    }
    for (size_t k = 0; k < node.size(); ++k)
      this->data_read_by(node[k], found, nodes_seen);
  }

  // a matrix of a Gaussian data model as C++: numbers, or a C++ function
  // (with or without the parameters); "" if it cannot be (another language)
  std::string mfds_matrix_code(const RecipeValue &expression)
  {
    arma::mat value;
    if (!this->is_function_value(expression) && this->numeric(expression, value))
    {
      std::string list;
      for (arma::uword k = 0; k < value.n_elem; ++k)
        list += (k ? ", " : "") + number_text(value(k));
      return "arma::mat(std::vector<double>{" + list + "}.data(), " + std::to_string(value.n_rows) + ", " +
             std::to_string(value.n_cols) + ")";
    }
    if (!this->is_function_reference(expression) || expression["namespace"].as_string() != "cpp")
      return "";
    std::string name = this->cpp_function(expression, "a matrix");
    return name + (this->functions_take_parameters({expression}) ? "(parameters)" : "()");
  }

  // the names of a data argument (y, or [y1, y2])
  static std::vector<std::string> mfds_names(const RecipeValue &expression)
  {
    std::vector<std::string> names;
    if (kind_of(expression) == "name")
      names.push_back(expression["name"].as_string());
    else if (kind_of(expression) == "vector")
      for (size_t k = 0; k < expression["elements"].size(); ++k)
        if (kind_of(expression["elements"][k]) == "name")
          names.push_back(expression["elements"][k]["name"].as_string());
    return names;
  }

  static std::string joined(const std::vector<std::string> &items, const std::string &separator)
  {
    std::string out;
    for (size_t k = 0; k < items.size(); ++k)
      out += (k ? separator : "") + items[k];
    return out;
  }

  void finish_mfds()
  {
    std::vector<std::string> reasons = this->mfds_reasons;
    std::vector<std::string> observed;
    std::vector<std::string> potentials;
    for (const ModelStatement &st : this->model_statements)
    {
      if (st.op == "~" && st.observed && std::find(observed.begin(), observed.end(), st.variable) == observed.end())
        observed.push_back(st.variable);
      if (st.op == "+=" && std::find(potentials.begin(), potentials.end(), st.variable) == potentials.end())
      {
        potentials.push_back(st.variable);
        reasons.push_back("the factor " + st.variable + " is made of += terms, which cannot be simulated");
      }
    }

    // the likelihood's simulator: generated, unless the likelihood is one
    // sbi factor, which MFDS uses directly (in any language, with summaries)
    size_t likelihoods = observed.size() + this->mfds_parts.size();
    bool one_sbi = this->mfds_parts.size() == 1 && this->mfds_parts[0].kind == "sbi" && observed.empty();
    if (reasons.empty() && likelihoods > 0 && !one_sbi && this->mfds_sbi_needs_direct)
      reasons.push_back("with several likelihood factors, each simulator must be a C++ function without summaries");
    std::vector<std::string> data_variables;
    std::string body;
    if (reasons.empty() && likelihoods > 0 && !one_sbi)
    {
      for (const std::string &y : observed)
      {
        std::set<std::string> read, nodes_seen;
        for (const ModelStatement &st : this->model_statements)
          if (st.op == "~" && st.variable == y)
          {
            this->data_read_by(st.value, read, nodes_seen);
            for (size_t i = 0; i < st.indices.size(); ++i) this->data_read_by(st.indices[i], read, nodes_seen);
            for (const ModelLoop &loop : st.loops) { this->data_read_by(loop.from, read, nodes_seen); this->data_read_by(loop.to, read, nodes_seen); }
          }
        for (const std::string &name : read)
          if (!this->is_literal_data(name))
            reasons.push_back("the statements of " + y + " use the data " + name +
                              ", which is given by a function (MFDS's simulator receives no data)");
      }
      for (const MfdsPart &part : this->mfds_parts)
      {
        Arguments arguments = this->split_arguments(part.call);
        if (part.kind == "sbi")
          continue;
        std::vector<std::string> order = (part.kind == "linear") ? std::vector<std::string>{"data", "state", "matrix", "covariance"}
                                                                 : std::vector<std::string>{"data", "function", "covariance"};
        for (size_t k = 0; k < arguments.positional.size() && k < order.size(); ++k)
          arguments.named[order[k]] = arguments.positional[k];
        if (mfds_names(arguments.named["data"]).size() != 1)
          reasons.push_back("the factor " + part.name + " has several data variables");
        if (this->mfds_matrix_code(arguments.named["covariance"]).empty() ||
            (part.kind == "linear" && this->mfds_matrix_code(arguments.named["matrix"]).empty()) ||
            (part.kind == "nonlinear" && (!this->is_function_reference(arguments.named["function"]) ||
                                         arguments.named["function"]["namespace"].as_string() != "cpp")))
          reasons.push_back("the factor " + part.name + " uses a function in another language");
      }
    }
    bool generated = false;
    if (reasons.empty() && likelihoods > 0 && !one_sbi)
    {
     // (a model MFDS cannot simulate must still compile: an error here is
     // MFDS's reason, not the file's)
     try
     {
      for (const std::string &y : observed)
      {
        std::string rows, cols;
        this->variable_extent(y, rows, cols);
        body += "output[" + quoted(y) + "] = arma::mat(" + rows + ", " + cols + ", arma::fill::zeros);\n";
        for (const ModelStatement &st : this->model_statements)
        {
          if (st.op != "~" || st.variable != y)
            continue;
          CodeContext context;
          context.prior = true;
          context.data = "output";
          for (const ModelLoop &loop : st.loops) context.indices.insert(loop.index);
          std::string assign = whole_statement(st)
                               ? "output[" + quoted(y) + "] = " + this->random_code(st, context) + ";\n"
                               : this->target_code(st, context, true) + " = " + this->random_code(st, context) + ";\n";
          CodeContext fresh;
          fresh.prior = true;
          body += this->loops_code(st, fresh, assign, "");
        }
        data_variables.push_back(y);
      }
      for (const MfdsPart &part : this->mfds_parts)
      {
        Arguments arguments = this->split_arguments(part.call);
        if (part.kind == "sbi")
        {
          std::string f = this->cpp_function(arguments.named["simulate"], "the simulator");
          body += "{\n  Data simulated = " + f + "(rng, parameters);\n";
          for (const std::string &v : mfds_names(arguments.named["data"]))
          {
            body += "  output[" + quoted(v) + "] = simulated[" + quoted(v) + "];\n";
            data_variables.push_back(v);
          }
          body += "}\n";
          continue;
        }
        std::vector<std::string> order = (part.kind == "linear") ? std::vector<std::string>{"data", "state", "matrix", "covariance"}
                                                                 : std::vector<std::string>{"data", "function", "covariance"};
        for (size_t k = 0; k < arguments.positional.size() && k < order.size(); ++k)
          arguments.named[order[k]] = arguments.positional[k];
        const std::string y = mfds_names(arguments.named["data"])[0]; // (const: the file's quoted, not std::quoted)
        body += "{\n";
        if (part.kind == "linear")
        {
          std::vector<std::string> state;
          for (const std::string &x : mfds_names(arguments.named["state"]))
            state.push_back("arma::vectorise(parameters[" + quoted(x) + "])");
          std::string stacked = state.empty() ? "arma::colvec()" : state[0];
          for (size_t k = 1; k < state.size(); ++k)
            stacked = "arma::join_cols(" + stacked + ", " + state[k] + ")";
          body += "  arma::colvec mean = arma::vectorise(" + this->mfds_matrix_code(arguments.named["matrix"]) + " * " + stacked + ");\n";
        }
        else
          body += "  arma::colvec mean = arma::vectorise(" + this->cpp_function(arguments.named["function"], "the function") +
                  "(parameters)[" + quoted(y) + "]);\n";
        body += "  arma::mat covariance = " + this->mfds_matrix_code(arguments.named["covariance"]) + ";\n"
                "  output[" + quoted(y) + "] = arma::mat(mean + rmvnorm(rng, arma::zeros<arma::colvec>(mean.n_elem), covariance));\n}\n";
        data_variables.push_back(y);
      }
      std::string indented, line;
      std::stringstream lines(body);
      while (std::getline(lines, line)) indented += "  " + line + "\n";
      this->mfds_code += "// MFDS: the likelihood's simulator (dev/plan.md 3.16)\n"
                         "Data ilike_mfds_simulate(RandomNumberGenerator &rng, const Parameters &parameters)\n{\n"
                         "  Data output;\n" + indented + "  return output;\n}\n\n";
      this->mfds_entry.push_back(this->placeholder("ilike_mfds_simulate", "mfds_simulate"), "simulate");
      this->mfds_entry.push_back(this->placeholder(this->generate_string_function(joined(data_variables, ";")), "data_variable"),
                                 "data_variable");
      generated = true;
     }
     catch (std::exception &e)
     {
       reasons.push_back(std::string("its simulator could not be generated (") + e.what() + ")");
     }
    }
    if (generated)
      ;
    else if (!reasons.empty())
      this->mfds_entry.push_back(RecipeValue(joined(reasons, "; ")), "simulate_reason");
    else if (likelihoods == 0)
      this->mfds_entry.push_back(RecipeValue(std::string("the model has no likelihood")), "simulate_reason");

    // the Gaussian prior's moments, from prior statements
    std::vector<std::string> log_variables = this->mfds_log_variables;
    std::vector<size_t> prior;
    for (size_t k = 0; k < this->model_statements.size(); ++k)
      if (this->model_statements[k].op == "~" && !this->model_statements[k].observed)
        prior.push_back(k);
    std::vector<std::string> prior_reasons = this->mfds_prior_reasons;
    std::vector<std::string> variables;
    std::map<std::string, std::string> family;
    for (size_t k : prior)
    {
      const ModelStatement &st = this->model_statements[k];
      std::string f = st.value["function"].as_string();
      if (f != "norm" && f != "mvnorm" && f != "lnorm")
      {
        prior_reasons.push_back("the prior of " + st.variable + " is " + f + ", not norm, mvnorm or lnorm");
        continue;
      }
      std::set<std::string> found;
      this->read_parameters(st.value, found);
      for (size_t i = 0; i < st.indices.size(); ++i) this->read_parameters(st.indices[i], found);
      for (const ModelLoop &loop : st.loops) { this->read_parameters(loop.from, found); this->read_parameters(loop.to, found); }
      for (const ModelLoop &loop : st.loops) found.erase(loop.index);
      found.erase(st.variable);
      if (!found.empty())
      {
        prior_reasons.push_back("the prior of " + st.variable + " depends on " + *found.begin() +
                                " (a prior with parameters in its arguments is not Gaussian)");
        continue;
      }
      std::string kind = (f == "lnorm") ? "lnorm" : "norm";
      if (family.count(st.variable) && family[st.variable] != kind)
        prior_reasons.push_back("the elements of " + st.variable + " mix log-normal and normal priors");
      if (!family.count(st.variable))
        variables.push_back(st.variable);
      family[st.variable] = kind;
    }
    bool prior_generated = false;
    if (!prior.empty() && prior_reasons.empty())
    {
     try
     {
      std::string code = "// MFDS: the Gaussian prior's means and covariances (dev/plan.md 3.16)\n"
                         "Data ilike_mfds_prior()\n{\n  Data output;\n"
                         "  Parameters parameters; // (for deterministic nodes: the prior's arguments read no parameters)\n";
      for (size_t v = 0; v < variables.size(); ++v)
      {
        const std::string &name = variables[v];
        bool whole = false;
        for (size_t k : prior)
        {
          const ModelStatement &st = this->model_statements[k];
          if (st.variable == name && st.value["function"].as_string() == "mvnorm")
          {
            CodeContext context;
            context.prior = true;
            const RecipeValue &arguments = st.value["arguments"];
            code += "  output[" + quoted(name) + "] = arma::mat(arma::vectorise(" + this->matrix_code(arguments[0], context) + "));\n"
                    "  output[" + quoted(name + ":cov") + "] = " + this->matrix_code(arguments[1], context) + ";\n";
            whole = true;
          }
        }
        if (!whole)
        {
          std::string rows, cols, mean = "mean_" + std::to_string(v), variance = "variance_" + std::to_string(v);
          this->variable_extent(name, rows, cols);
          code += "  arma::mat " + mean + "(" + rows + ", " + cols + ", arma::fill::zeros), " + variance + "(" + rows + ", " + cols +
                  ", arma::fill::zeros);\n";
          for (size_t k : prior)
          {
            const ModelStatement &st = this->model_statements[k];
            if (st.variable != name)
              continue;
            CodeContext context;
            context.prior = true;
            for (const ModelLoop &loop : st.loops) context.indices.insert(loop.index);
            std::string element = "(0)";
            if (st.indices.size() == 1)
              element = "(" + this->index_code(st.indices[0], context) + ")";
            else if (st.indices.size() == 2)
              element = "(" + this->index_code(st.indices[0], context) + ", " + this->index_code(st.indices[1], context) + ")";
            const RecipeValue &arguments = st.value["arguments"];
            std::string assign = mean + element + " = " + this->scalar_code(arguments[0], context) + ";\n" +
                                 variance + element + " = std::pow(" + this->scalar_code(arguments[1], context) + ", 2);\n";
            CodeContext fresh;
            fresh.prior = true;
            code += this->loops_code(st, fresh, assign, "  ");
          }
          code += "  if (arma::any(arma::vectorise(" + variance + ") <= 0.0))\n"
                  "    Rcpp::stop(" + quoted("MFDS: every element of " + name + " needs a prior with a positive standard deviation.") + ");\n"
                  "  output[" + quoted(name) + "] = " + mean + ";\n"
                  "  output[" + quoted(name + ":cov") + "] = arma::mat(arma::diagmat(arma::vectorise(" + variance + ")));\n";
        }
        if (family[name] == "lnorm")
        {
          code += "  output[" + quoted(name + ":log") + "] = arma::mat(1, 1, arma::fill::ones);\n";
          log_variables.push_back(name);
        }
      }
      code += "  return output;\n}\n\n";
      this->mfds_code += code;
      this->mfds_entry.push_back(this->placeholder("ilike_mfds_prior", "mfds_prior"), "prior");
      prior_generated = true;
     }
     catch (std::exception &e)
     {
       prior_reasons.push_back(std::string("its Gaussian moments could not be generated (") + e.what() + ")");
       log_variables = this->mfds_log_variables;
     }
    }
    if (prior_generated)
      ;
    else if (!prior_reasons.empty())
      this->mfds_entry.push_back(RecipeValue(joined(prior_reasons, "; ")), "prior_reason");

    // the map from the Gaussian scale to the model's, for log-normal variables
    if (!log_variables.empty())
    {
      std::string code = "// MFDS: from the Gaussian scale to the model's (dev/plan.md 3.16)\n"
                         "Parameters ilike_mfds_log_transform(const Parameters &u)\n{\n"
                         "  Parameters theta = u.deep_copy(); // (a plain copy shares u's matrices, which must not change)\n";
      for (const std::string &name : log_variables)
        code += "  theta[" + quoted(name) + "] = arma::exp(u[" + quoted(name) + "]);\n";
      code += "  return theta;\n}\n\n";
      this->mfds_code += code;
      this->mfds_entry.push_back(this->placeholder("ilike_mfds_log_transform", "mfds_transform"), "log_transform");
    }
  }

  // the size of a variable with "~" statements (a parameter, or data when
  // simulating it): the largest index of its statements, as C++ expressions
  // (dev/plan.md 3.22 U6) the largest value of a model indicator k, from its
  // statement k ~ categorical([p1, …, pK]) (K); 0 if k is not one
  size_t dimension_maximum(const std::string &k) const
  {
    for (const ModelStatement &st : this->model_statements)
    {
      if ((st.variable != k) || (st.op != "~") || st.observed || !st.loops.empty() || (kind_of(st.value) != "call") ||
          (st.value["function"].as_string() != "categorical"))
        continue;
      const RecipeValue &arguments = st.value["arguments"];
      if (arguments.size() < 1)
        return 0;
      arma::mat probabilities;
      if (!this->numeric(arguments[0], probabilities))
        return 0;
      return size_t(probabilities.n_elem);
    }
    return 0;
  }

  void variable_extent(const std::string &variable, std::string &rows, std::string &cols)
  {
    rows = "1";
    cols = "1";
    for (const ModelStatement &other : this->model_statements)
    {
      if (other.op != "~" || other.variable != variable)
        continue;
      CodeContext size_context;
      size_context.prior = true;
      for (size_t i = 0; i < other.indices.size() && i < 2; ++i)
      {
        std::string extent;
        const RecipeValue &index = other.indices[i];
        if (kind_of(index) == "empty")
        {
          // (step 2b) a row x[e, ]: as many columns as the distribution's vector has elements
          const std::string f = other.value["function"].as_string();
          const RecipeValue &arguments = other.value["arguments"];
          const size_t a = (f == "multinom") ? 1 : 0;
          if (!row_distribution(f) || (arguments.size() <= a))
            this->error(other.node, "an empty index, " + variable + "[e, ], is the target of dirichlet, mvnorm, mvt or multinom.");
          extent = "(int)arma::mat(" + this->matrix_code(arguments[a], size_context) + ").n_elem";
          cols = "std::max(" + cols + ", " + extent + ")";
          continue;
        }
        if (kind_of(index) == "name")
        {
          std::string name = index["name"].as_string();
          for (const ModelLoop &loop : other.loops)
            if (loop.index == name)
            {
              // (dev/plan.md 3.22 U6) a loop running to a model indicator k:
              // the variable padded to k's largest value
              size_t padded = ((kind_of(loop.to) == "name") && loop.to["namespace"].as_string().empty())
                              ? this->dimension_maximum(loop.to["name"].as_string()) : 0;
              extent = (padded > 0) ? std::to_string(padded) : "(int)" + this->scalar_code(loop.to, size_context);
            }
        }
        if (extent.empty())
        {
          arma::mat number;
          if (!this->numeric(index, number))
            this->error(other.node, "an index of " + variable + " in its statements is a loop index or a number (e.g. x[1], x[t]).");
          extent = std::to_string((int)number(0));
        }
        std::string &dimension = (i == 0) ? rows : cols;
        dimension = "std::max(" + dimension + ", " + extent + ")";
      }
    }
  }

  void finish_model_statements()
  {
    // (C376) a Gaussian model's matrix written as an expression was lowered
    // where it stands: a name it reads that turned out to be a deterministic
    // node or a state defined further down would have been read as a parameter
    for (int means = 0; means < 2; ++means)
      for (const auto &item : (means ? this->gaussian_mean_expressions : this->gaussian_expressions))
      {
        std::set<std::string> now;
        this->read_parameters(item.first, now);
        if (!means)
          for (const std::string &name : now)
            if (this->state_names.count(name))
              this->error(item.first, "this matrix reads the state " + name + ": a linear-Gaussian model's matrix and covariance "
                          "may read only parameters.");
        if (now != item.second)
          for (const std::string &name : item.second)
            if (!now.count(name))
              this->error(item.first, name + " is defined below the statement that uses it here: define it above.");
      }
    if (this->model_statements.empty() && this->gaussian_expressions.empty() && this->gaussian_mean_expressions.empty())
      return;
    // (Route B) the path models' statements leave for their inner models
    this->find_path_models();
    // (C390) the statements whose densities closed forms hold
    this->find_conjugate_integrations();
    this->check_conjugate_overlap();
    // (T1 stage d) partition priors, as grouped plates of their own
    this->find_partition_priors();
    // (C260) in a state-space model, "y ~ dist(…x…)" with y not data and x a
    // state would be a prior on a parameter y that depends on the state: a
    // filter has no use for it (it gave a filter that ignored the
    // measurement, silently). It is almost always a measurement whose data
    // were not declared.
    if (this->state_space)
      for (const ModelStatement &st : this->model_statements)
      {
        if ((st.op != "~") || st.observed)
          continue;
        std::set<std::string> found;
        this->read_parameters(st.value, found);
        for (const std::string &name : found)
          if (this->state_names.count(name) && (name != st.variable))
            this->error(st.node, st.variable + " ~ …: " + st.variable + " is not data, so this would be a prior on a parameter " +
                        st.variable + " that depends on the state " + name + ". If " + st.variable +
                        " is the measurement, declare it as data (data { vector " + st.variable +
                        " }): its values then come from the data of the file that runs the filter.");
      }
    std::string code = R"ILIKE(// model statements (generated by the ilike language, I4a)
inline double ilike_model_dbeta(double x, double a, double b)
{
  if (x <= 0.0 || x >= 1.0) return -std::numeric_limits<double>::infinity();
  return std::lgamma(a + b) - std::lgamma(a) - std::lgamma(b) + (a - 1.0)*std::log(x) + (b - 1.0)*std::log(1.0 - x);
}
// an element read by a model statement, checked: outside the variable, an
// index that reads parameters (a proposed value outside its range) makes the
// log density -Inf (ilike_model_outside, caught by the log density's
// function), and any other index is an error in the model
struct ilike_model_outside : public std::runtime_error
{
  ilike_model_outside(const std::string &what) : std::runtime_error(what) {}
};
// the model's file, for messages (set by R after loading: the generated code
// holds the marker @ILIKE_FILE@ instead, so that it does not depend on the path)
inline std::string &ilike_model_file()
{
  static std::string file;
  return file;
}
inline std::string ilike_model_where(const char *what)
{
  std::string text(what);
  size_t at = text.find("@ILIKE_FILE@");
  if (at != std::string::npos)
    text.replace(at, 12, ilike_model_file());
  return text;
}
inline void ilike_model_outside_index(const arma::mat &m, int i, int j, bool stochastic, const char *what)
{
  std::string message = ilike_model_where(what) + ": the index (" + std::to_string(i + 1) +
                        (j >= 0 ? ", " + std::to_string(j + 1) : std::string("")) + ") is outside the variable, which has " +
                        std::to_string(m.n_rows) + " row(s) and " + std::to_string(m.n_cols) + " column(s)";
  if (stochastic)
    throw ilike_model_outside(message + " (the index reads parameters, so this point has density 0).");
  Rcpp::stop(message + ".");
}
inline double ilike_model_at(const arma::mat &m, int i, bool stochastic, const char *what)
{
  if ((i < 0) || ((arma::uword)i >= m.n_elem))
    ilike_model_outside_index(m, i, -1, stochastic, what);
  return m(i);
}
// a variable read as one number (a name with no index where one number is
// expected) must have one element: otherwise only its first would be read
inline double ilike_model_one(const arma::mat &m, const char *what)
{
  if (m.n_elem != 1)
    Rcpp::stop(ilike_model_where(what) + " has " + std::to_string(m.n_rows) + " row(s) and " + std::to_string(m.n_cols) +
               " column(s), but is used as one number (a name with no index): write its elements, x[i], in a loop.");
  return m(0);
}
inline double ilike_model_at(const arma::mat &m, int i, int j, bool stochastic, const char *what)
{
  if ((i < 0) || (j < 0) || ((arma::uword)i >= m.n_rows) || ((arma::uword)j >= m.n_cols))
    ilike_model_outside_index(m, i, j, stochastic, what);
  return m(i, j);
}
// (step 2b) row i of m, read (x[e, ]): the index checked as an element's
inline arma::uword ilike_model_row_index(const arma::mat &m, int i, bool stochastic, const char *what)
{
  if ((i < 0) || ((arma::uword)i >= m.n_rows))
    ilike_model_outside_index(m, i, 0, stochastic, what);
  return (arma::uword)i;
}
// row i of m, written by a draw (x[e, ] ~ dirichlet(…), …): its elements in turn
struct ilike_model_row_ref
{
  arma::mat &m;
  arma::uword i;
  void operator=(const arma::mat &value)
  {
    if ((i >= m.n_rows) || (value.n_elem != m.n_cols))
      Rcpp::stop("a draw of " + std::to_string(value.n_elem) + " element(s) does not fit row " + std::to_string(i + 1) + " of a matrix with " +
                 std::to_string(m.n_rows) + " row(s) and " + std::to_string(m.n_cols) + " column(s).");
    for (arma::uword j = 0; j < m.n_cols; ++j)
      m(i, j) = value(j);
  }
};
inline ilike_model_row_ref ilike_model_row(arma::mat &m, int i)
{
  return ilike_model_row_ref{m, (arma::uword)i};
}
// gradients (I4e): an adjoint added to element i (or (i, j)) of the gradient
// of the variable asked for, with the same check as ilike_model_at
inline void ilike_model_add(arma::mat &g, int i, double a, bool stochastic, const char *what)
{
  if ((i < 0) || ((arma::uword)i >= g.n_elem))
    ilike_model_outside_index(g, i, -1, stochastic, what);
  g(i) += a;
}
inline void ilike_model_add(arma::mat &g, int i, int j, double a, bool stochastic, const char *what)
{
  if ((i < 0) || (j < 0) || ((arma::uword)i >= g.n_rows) || ((arma::uword)j >= g.n_cols))
    ilike_model_outside_index(g, i, j, stochastic, what);
  g(i, j) += a;
}
// (C407) a %*% b, R's matrix product: matrices multiply when they conform; a
// vector (kept as a column) is used as a row when that conforms (a vector
// times a matrix, or the inner product of two vectors of the same length),
// and a second vector as a row after a column (an outer product)
inline void ilike_model_promote(const arma::mat &a, const arma::mat &b, bool &ta, bool &tb, const char *what)
{
  ta = tb = false;
  if (a.n_cols == b.n_rows)
    return;
  if ((a.n_cols == 1) && (a.n_rows == b.n_rows))
  {
    ta = true;
    return;
  }
  if ((b.n_cols == 1) && (a.n_cols == 1))
  {
    tb = true;
    return;
  }
  Rcpp::stop(ilike_model_where(what) + ": the two sides of %*% do not conform (" + std::to_string(a.n_rows) + " x " +
             std::to_string(a.n_cols) + " and " + std::to_string(b.n_rows) + " x " + std::to_string(b.n_cols) + ").");
}
inline arma::mat ilike_model_matmul(const arma::mat &a, const arma::mat &b, const char *what)
{
  bool ta, tb;
  ilike_model_promote(a, b, ta, tb, what);
  return arma::mat((ta ? arma::mat(a.t()) : a)*(tb ? arma::mat(b.t()) : b));
}
// its adjoints: with adjoint G of the product, A' gets G B'^T and B' gets
// A'^T G (A', B' the sides as used), returned in the sides' own shapes
inline void ilike_model_matmul_adjoints(const arma::mat &a, const arma::mat &b, const arma::mat &g, arma::mat &ga, arma::mat &gb,
                                        const char *what)
{
  bool ta, tb;
  ilike_model_promote(a, b, ta, tb, what);
  const arma::mat ua = ta ? arma::mat(a.t()) : a, ub = tb ? arma::mat(b.t()) : b;
  const arma::mat da = g*ub.t(), db = ua.t()*g;
  ga = ta ? arma::mat(da.t()) : da;
  gb = tb ? arma::mat(db.t()) : db;
}
// (M5b) solve(A, b) and solve(A), R's: a singular A makes the log density
// -Inf there (ilike_model_outside), as a covariance that is not positive
// definite does
inline arma::mat ilike_model_solve(const arma::mat &a, const arma::mat &b, const char *what)
{
  if (a.n_rows != a.n_cols)
    Rcpp::stop(ilike_model_where(what) + ": solve: A is " + std::to_string(a.n_rows) + " x " + std::to_string(a.n_cols) + ", not square.");
  if (b.n_rows != a.n_rows)
    Rcpp::stop(ilike_model_where(what) + ": solve: b has " + std::to_string(b.n_rows) + " row(s), A " + std::to_string(a.n_rows) + ".");
  arma::mat x;
  if (!a.is_finite() || (arma::rcond(a) < 1e-14) || !arma::solve(x, a, b, arma::solve_opts::no_approx))
    throw ilike_model_outside(ilike_model_where(what) + ": solve: A is singular");
  return x;
}
inline arma::mat ilike_model_inverse(const arma::mat &a, const char *what)
{
  return ilike_model_solve(a, arma::mat(arma::eye(a.n_rows, a.n_rows)), what);
}
// (M5c) the adjoint of one element (or row) of a matrix node: a zero matrix
// of the value's size with the adjoint there; and an adjoint reshaped to the
// value's shape (a row node's row comes as a column)
inline arma::mat ilike_model_unit(const arma::mat &v, int i, double a, const char *what)
{
  if ((i < 0) || ((arma::uword)i >= v.n_elem))
    Rcpp::stop(ilike_model_where(what) + ": an element outside the node (index " + std::to_string(i + 1) + " of " + std::to_string(v.n_elem) + ").");
  arma::mat u(arma::size(v), arma::fill::zeros);
  u(i) = a;
  return u;
}
inline arma::mat ilike_model_unit(const arma::mat &v, int i, int j, double a, const char *what)
{
  if ((i < 0) || (j < 0) || ((arma::uword)i >= v.n_rows) || ((arma::uword)j >= v.n_cols))
    Rcpp::stop(ilike_model_where(what) + ": an element outside the node.");
  arma::mat u(arma::size(v), arma::fill::zeros);
  u(i, j) = a;
  return u;
}
inline arma::mat ilike_model_row_unit(const arma::mat &v, int i, const arma::mat &a, const char *what)
{
  if ((i < 0) || ((arma::uword)i >= v.n_rows) || (a.n_elem != v.n_cols))
    Rcpp::stop(ilike_model_where(what) + ": a row outside the node, or of the wrong length.");
  arma::mat u(arma::size(v), arma::fill::zeros);
  for (arma::uword j = 0; j < v.n_cols; ++j)
    u(i, j) = a(j);
  return u;
}
inline arma::mat ilike_model_shaped(const arma::mat &a, const arma::mat &v, const char *what)
{
  if (a.n_elem != v.n_elem)
    Rcpp::stop(ilike_model_where(what) + ": the gradient has " + std::to_string(a.n_elem) + " element(s), the node " + std::to_string(v.n_elem) + ".");
  return arma::reshape(a, v.n_rows, v.n_cols);
}
// a number as a 1 x 1 matrix; a 1 x 1 matrix as a number
inline arma::mat ilike_model_number(double x)
{
  return arma::mat(1, 1, arma::fill::value(x));
}
inline double ilike_model_scalar(const arma::mat &m, const char *what)
{
  if (m.n_elem != 1)
    Rcpp::stop(ilike_model_where(what) + " is used as one number but has " + std::to_string(m.n_rows) + " row(s) and " +
               std::to_string(m.n_cols) + " column(s).");
  return m(0);
}
// (IF1 (d)) a drawn variable against its declaration in the parameters
// section: its kind, sizes (-1: not stated) and range
const double ilike_model_inf = std::numeric_limits<double>::infinity();
inline void ilike_model_check_declared(const Parameters &parameters, const char *name, const char *type, double rows, double cols,
                                       double lower, double upper)
{
  const arma::mat &x = parameters[std::string(name)];
  const std::string t(type), n(name);
  const std::string size = std::to_string(x.n_rows) + " x " + std::to_string(x.n_cols);
  if (((t == "real") || (t == "int")) && (x.n_elem != 1))
    Rcpp::stop(ilike_model_where("@ILIKE_FILE@") + ": " + n + " is declared " + t + ", but the model gives it " + size + " values.");
  if ((t == "vector") && ((x.n_rows != 1) && (x.n_cols != 1)))
    Rcpp::stop(ilike_model_where("@ILIKE_FILE@") + ": " + n + " is declared a vector, but the model gives it a " + size + " matrix.");
  if ((t == "vector") && (rows >= 0.0) && (double(x.n_elem) != rows))
    Rcpp::stop(ilike_model_where("@ILIKE_FILE@") + ": " + n + " is declared vector[" + std::to_string(long(rows)) + "], but the model gives it " +
               std::to_string(x.n_elem) + " values.");
  if ((t == "matrix") && (((rows >= 0.0) && (double(x.n_rows) != rows)) || ((cols >= 0.0) && (double(x.n_cols) != cols))))
    Rcpp::stop(ilike_model_where("@ILIKE_FILE@") + ": " + n + " is declared matrix[" + (rows >= 0.0 ? std::to_string(long(rows)) : std::string("")) +
               ", " + (cols >= 0.0 ? std::to_string(long(cols)) : std::string("")) + "], but the model gives it " + size + " values.");
  for (arma::uword i = 0; i < x.n_elem; ++i)
  {
    if (std::isnan(x(i)))
      continue; // (a padded entry)
    if ((t == "int") && (x(i) != std::floor(x(i))))
      Rcpp::stop(ilike_model_where("@ILIKE_FILE@") + ": " + n + " is declared int, but the model gives it the value " + std::to_string(x(i)) + ".");
    if ((x(i) < lower) || (x(i) > upper))
      Rcpp::stop(ilike_model_where("@ILIKE_FILE@") + ": " + n + " is declared on [" + std::to_string(lower) + ", " + std::to_string(upper) +
                 "], but the model gives it the value " + std::to_string(x(i)) + ".");
  }
}
// (C407) +, -, * and / in a vector or matrix expression: element by element,
// a number (1 x 1) applying to every element, as in R; a product of two
// matrices is written %*%
inline arma::mat ilike_model_elementwise(const arma::mat &a, const arma::mat &b, char op, const char *what)
{
  const bool sa = (a.n_elem == 1), sb = (b.n_elem == 1);
  if (!sa && !sb && ((a.n_rows != b.n_rows) || (a.n_cols != b.n_cols)))
    Rcpp::stop(ilike_model_where(what) + ": the two sides of \"" + std::string(1, op) + "\" have different sizes (" +
               std::to_string(a.n_rows) + " x " + std::to_string(a.n_cols) + " and " + std::to_string(b.n_rows) + " x " +
               std::to_string(b.n_cols) + ").");
  if ((op == '*') && !sa && !sb)
    Rcpp::stop(ilike_model_where(what) + ": \"*\" between two matrices or vectors is not available (the matrix product is written %*%).");
  if ((op == '/') && !sb)
    Rcpp::stop(ilike_model_where(what) + ": a vector or matrix can be divided only by a number.");
  const arma::mat x = sa ? arma::mat(arma::size(b), arma::fill::value(a(0))) : a;
  const arma::mat y = sb ? arma::mat(arma::size(a), arma::fill::value(b(0))) : b;
  if (op == '+') return x + y;
  if (op == '-') return x - y;
  if (op == '*') return x % y;
  return x / y;
}
// its adjoints, summed over the elements a number was applied to
inline void ilike_model_elementwise_adjoints(const arma::mat &a, const arma::mat &b, const arma::mat &g, char op,
                                             arma::mat &ga, arma::mat &gb)
{
  const bool sa = (a.n_elem == 1), sb = (b.n_elem == 1);
  const arma::mat x = sa ? arma::mat(arma::size(g), arma::fill::value(a(0))) : a;
  const arma::mat y = sb ? arma::mat(arma::size(g), arma::fill::value(b(0))) : b;
  arma::mat da, db;
  if (op == '+') { da = g; db = g; }
  else if (op == '-') { da = g; db = -g; }
  else if (op == '*') { da = g % y; db = g % x; }
  else { da = g / y; db = -g % x / (y % y); }
  ga = sa ? ilike_model_number(arma::accu(da)) : da;
  gb = sb ? ilike_model_number(arma::accu(db)) : db;
}
// an adjoint added to a whole variable, or to its row i
inline void ilike_model_add_whole(arma::mat &g, const arma::mat &a, const char *what)
{
  if (g.n_elem != a.n_elem)
    Rcpp::stop(ilike_model_where(what) + ": the gradient has " + std::to_string(a.n_elem) + " element(s), the variable " +
               std::to_string(g.n_elem) + ".");
  g += arma::reshape(a, g.n_rows, g.n_cols);
}
inline void ilike_model_add_row(arma::mat &g, int i, const arma::mat &a, bool stochastic, const char *what)
{
  if ((i < 0) || ((arma::uword)i >= g.n_rows))
    ilike_model_outside_index(g, i, 0, stochastic, what);
  if (a.n_elem != g.n_cols)
    Rcpp::stop(ilike_model_where(what) + ": the gradient of a row has " + std::to_string(a.n_elem) + " element(s), the row " +
               std::to_string(g.n_cols) + ".");
  for (arma::uword j = 0; j < g.n_cols; ++j)
    g(i, j) += a(j);
}
// the variables whose gradients are asked for, and their gradients (C204):
// find(name) is the gradient of name, or NULL if it is not asked for
struct ilike_model_gradients
{
  const std::vector<std::string> &names;
  std::vector<arma::mat> &values;
  std::unordered_map<std::string, size_t> index; // (only for many variables)
  ilike_model_gradients(const std::vector<std::string> &names_in, std::vector<arma::mat> &values_in,
                        const Parameters &parameters)
  : names(names_in), values(values_in)
  {
    this->values.resize(this->names.size());
    for (size_t k = 0; k < this->names.size(); ++k)
      this->values[k].zeros(arma::size(parameters[this->names[k]]));
    if (this->names.size() > 8)
      for (size_t k = 0; k < this->names.size(); ++k)
        this->index[this->names[k]] = k;
  }
  arma::mat* find(const char *name)
  {
    if (this->index.empty())
    {
      for (size_t k = 0; k < this->names.size(); ++k)
        if (this->names[k] == name)
          return &this->values[k];
      return NULL;
    }
    auto found = this->index.find(name);
    return (found == this->index.end()) ? NULL : &this->values[found->second];
  }
};
// the partial derivatives of log dtnorm(x, m, s, l, u) with respect to x, m, s, l, u
inline arma::colvec ilike_model_dtnorm_partials(double x, double m, double s, double l, double u)
{
  // phi(alpha)/Z and phi(beta)/Z as exp(log phi - log Z), with log Z from
  // log_normal_mass: accurate when both limits are far out on one side (C218;
  // Z itself would underflow or cancel there)
  double alpha = (l - m)/s, beta = (u - m)/s;
  double log_Z = log_normal_mass(alpha, beta);
  double ra = std::isfinite(alpha) ? std::exp(R::dnorm(alpha, 0.0, 1.0, 1) - log_Z) : 0.0;
  double rb = std::isfinite(beta) ? std::exp(R::dnorm(beta, 0.0, 1.0, 1) - log_Z) : 0.0;
  double a_ra = std::isfinite(alpha) ? alpha*ra : 0.0, b_rb = std::isfinite(beta) ? beta*rb : 0.0;
  arma::colvec d(5);
  d[0] = -(x - m)/(s*s);
  d[1] = (x - m)/(s*s) + (rb - ra)/s;
  d[2] = -1.0/s + (x - m)*(x - m)/(s*s*s) + (b_rb - a_ra)/s;
  d[3] = ra/s;
  d[4] = -rb/s;
  return d;
}
inline double ilike_model_rbeta(RandomNumberGenerator &rng, double a, double b)
{
  double x = rgamma(rng, a, 1.0), y = rgamma(rng, b, 1.0);
  return x/(x + y);
}
inline double ilike_model_rbern(RandomNumberGenerator &rng, double p)
{
  return (runif(rng) < p) ? 1.0 : 0.0;
}
inline double ilike_model_rbinom(RandomNumberGenerator &rng, double n, double p)
{
  double count = 0.0;
  for (int k = 0; k < (int)n; ++k)
    if (runif(rng) < p) count = count + 1.0;
  return count;
}
inline double ilike_model_dbern(double x, double p)
{
  if (x == 1.0) return std::log(p);
  if (x == 0.0) return std::log(1.0 - p);
  return -std::numeric_limits<double>::infinity();
}
// (C214) invgamma(a, b): density b^a / Gamma(a) x^(-a-1) exp(-b/x), x > 0
// (1/x ~ gamma(a, rate b)); t(nu, m, s): Student t, location m, scale s;
// cauchy(m, s); halfnorm(s), halfcauchy(s), halft(nu, s): twice the
// density of the zero-centred distribution on x >= 0
inline double ilike_model_dinvgamma(double x, double a, double b)
{
  if (x <= 0.0 || a <= 0.0 || b <= 0.0) return -std::numeric_limits<double>::infinity();
  return a*std::log(b) - std::lgamma(a) - (a + 1.0)*std::log(x) - b/x;
}
inline double ilike_model_dt(double x, double nu, double m, double s)
{
  if (nu <= 0.0 || s <= 0.0) return -std::numeric_limits<double>::infinity();
  double z = (x - m)/s;
  return std::lgamma((nu + 1.0)/2.0) - std::lgamma(nu/2.0) - 0.5*std::log(nu*3.14159265358979323846) - std::log(s) -
         0.5*(nu + 1.0)*std::log1p(z*z/nu);
}
inline double ilike_model_dcauchy(double x, double m, double s)
{
  if (s <= 0.0) return -std::numeric_limits<double>::infinity();
  double z = (x - m)/s;
  return -std::log(3.14159265358979323846*s) - std::log1p(z*z);
}
inline double ilike_model_dhalfnorm(double x, double s)
{
  if (x < 0.0 || s <= 0.0) return -std::numeric_limits<double>::infinity();
  return std::log(2.0) + dnorm(x, 0.0, s);
}
inline double ilike_model_dhalfcauchy(double x, double s)
{
  if (x < 0.0) return -std::numeric_limits<double>::infinity();
  return std::log(2.0) + ilike_model_dcauchy(x, 0.0, s);
}
inline double ilike_model_dhalft(double x, double nu, double s)
{
  if (x < 0.0) return -std::numeric_limits<double>::infinity();
  return std::log(2.0) + ilike_model_dt(x, nu, 0.0, s);
}
inline double ilike_model_rinvgamma(RandomNumberGenerator &rng, double a, double b)
{
  return 1.0/rgamma(rng, a, b);
}
inline double ilike_model_rt(RandomNumberGenerator &rng, double nu, double m, double s)
{
  // a normal over the square root of a chi-squared on nu degrees of freedom, divided by nu
  double z = rnorm(rng, 0.0, 1.0), w = rgamma(rng, nu/2.0, 0.5);
  return m + s*z/std::sqrt(w/nu);
}
inline double ilike_model_rcauchy(RandomNumberGenerator &rng, double m, double s)
{
  return m + s*std::tan(3.14159265358979323846*(runif(rng) - 0.5));
}
inline double ilike_model_rhalfnorm(RandomNumberGenerator &rng, double s)
{
  return std::abs(rnorm(rng, 0.0, s));
}
inline double ilike_model_rhalfcauchy(RandomNumberGenerator &rng, double s)
{
  return std::abs(ilike_model_rcauchy(rng, 0.0, s));
}
inline double ilike_model_rhalft(RandomNumberGenerator &rng, double nu, double s)
{
  return std::abs(ilike_model_rt(rng, nu, 0.0, s));
}
// (C227) negbinom(size, prob) (R's), geom(prob) (failures before the first
// success, R's), categorical(p) (x in 1, ..., K, p the probabilities),
// vonmises(mu, kappa); the vector and matrix distributions multinom(n, p),
// dirichlet(alpha), mvt(df, location, scale), wishart(df, S),
// invwishart(df, S) (R's parameterisations, as MCMCpack's riwish) and
// lkj(eta) (correlation matrices, Lewandowski, Kurowicka & Joe 2009)
// (C229) chisq(df), weibull(shape, scale), logis(location, scale) (R's);
// laplace(location, scale)
inline double ilike_model_dchisq(double x, double k)
{
  if (!(x > 0.0) || !(k > 0.0)) return -std::numeric_limits<double>::infinity();
  return (0.5*k - 1.0)*std::log(x) - 0.5*x - 0.5*k*std::log(2.0) - std::lgamma(0.5*k);
}
inline double ilike_model_rchisq(RandomNumberGenerator &rng, double k)
{
  return rgamma(rng, 0.5*k, 0.5);
}
inline double ilike_model_dweibull(double x, double k, double l)
{
  if (!(x > 0.0) || !(k > 0.0) || !(l > 0.0)) return -std::numeric_limits<double>::infinity();
  double z = x/l;
  return std::log(k/l) + (k - 1.0)*std::log(z) - std::pow(z, k);
}
inline double ilike_model_rweibull(RandomNumberGenerator &rng, double k, double l)
{
  return l*std::pow(-std::log(runif(rng)), 1.0/k);
}
inline double ilike_model_dlaplace(double x, double m, double b)
{
  if (!(b > 0.0)) return -std::numeric_limits<double>::infinity();
  return -std::log(2.0*b) - std::abs(x - m)/b;
}
inline double ilike_model_rlaplace(RandomNumberGenerator &rng, double m, double b)
{
  // the difference of two exponentials
  return m + b*(std::log(runif(rng)) - std::log(runif(rng)));
}
inline double ilike_model_dlogis(double x, double m, double s)
{
  if (!(s > 0.0)) return -std::numeric_limits<double>::infinity();
  double z = std::abs((x - m)/s);
  return -std::log(s) - z - 2.0*std::log1p(std::exp(-z));
}
inline double ilike_model_rlogis(RandomNumberGenerator &rng, double m, double s)
{
  double u = runif(rng);
  return m + s*(std::log(u) - std::log1p(-u));
}
inline double ilike_model_dnbinom(double x, double n, double p)
{
  if (x < 0.0 || x != std::floor(x) || !(n > 0.0) || !(p > 0.0) || p > 1.0) return -std::numeric_limits<double>::infinity();
  return std::lgamma(x + n) - std::lgamma(n) - std::lgamma(x + 1.0) + n*std::log(p) + ((x > 0.0) ? x*std::log1p(-p) : 0.0);
}
inline double ilike_model_rnbinom(RandomNumberGenerator &rng, double n, double p)
{
  // a Poisson with a gamma-distributed mean
  if (p >= 1.0) return 0.0;
  return (double)rpois(rng, rgamma(rng, n, p/(1.0 - p)));
}
inline double ilike_model_dgeom(double x, double p)
{
  if (x < 0.0 || x != std::floor(x) || !(p > 0.0) || p > 1.0) return -std::numeric_limits<double>::infinity();
  return std::log(p) + ((x > 0.0) ? x*std::log1p(-p) : 0.0);
}
inline double ilike_model_rgeom(RandomNumberGenerator &rng, double p)
{
  if (p >= 1.0) return 0.0;
  return std::floor(std::log(runif(rng))/std::log1p(-p));
}
inline double ilike_model_dcategorical(double x, const arma::colvec &p)
{
  if (x < 1.0 || x > double(p.n_elem) || x != std::floor(x)) return -std::numeric_limits<double>::infinity();
  return std::log(p[(arma::uword)(x - 1.0)]);
}
inline double ilike_model_rcategorical(RandomNumberGenerator &rng, const arma::colvec &p)
{
  double u = runif(rng)*arma::accu(p), cumulative = 0.0;
  for (arma::uword k = 0; k < p.n_elem; ++k)
  {
    cumulative = cumulative + p[k];
    if (u < cumulative) return double(k + 1);
  }
  return double(p.n_elem);
}
inline double ilike_model_dvonmises(double x, double mu, double kappa)
{
  if (!(kappa >= 0.0)) return -std::numeric_limits<double>::infinity();
  // log I0(kappa) from the exponentially scaled Bessel function
  return kappa*(std::cos(x - mu) - 1.0) - std::log(2.0*3.14159265358979323846*R::bessel_i(kappa, 0.0, 2.0));
}
inline double ilike_model_rvonmises(RandomNumberGenerator &rng, double mu, double kappa)
{
  // Best & Fisher (1979)
  const double pi = 3.14159265358979323846;
  if (kappa < 1e-8) return mu + pi*(2.0*runif(rng) - 1.0);
  double tau = 1.0 + std::sqrt(1.0 + 4.0*kappa*kappa);
  double rho = (tau - std::sqrt(2.0*tau))/(2.0*kappa);
  double r = (1.0 + rho*rho)/(2.0*rho);
  double f;
  while (true)
  {
    double u1 = runif(rng), u2 = runif(rng);
    double z = std::cos(pi*u1);
    f = (1.0 + r*z)/(r + z);
    double c = kappa*(r - f);
    if ((c*(2.0 - c) - u2 > 0.0) || (std::log(c/u2) + 1.0 - c >= 0.0)) break;
  }
  double u3 = runif(rng);
  return mu + ((u3 > 0.5) ? 1.0 : -1.0)*std::acos(std::max(-1.0, std::min(1.0, f)));
}
inline double ilike_model_dmultinom(const arma::colvec &x, double n, const arma::colvec &p)
{
  if (x.n_elem != p.n_elem) Rcpp::stop("multinom: the counts and the probabilities differ in length.");
  double total = 0.0, value = std::lgamma(n + 1.0);
  for (arma::uword k = 0; k < x.n_elem; ++k)
  {
    if (x[k] < 0.0 || x[k] != std::floor(x[k])) return -std::numeric_limits<double>::infinity();
    total = total + x[k];
    value = value - std::lgamma(x[k] + 1.0) + ((x[k] > 0.0) ? x[k]*std::log(p[k]) : 0.0);
  }
  return (total == n) ? value : -std::numeric_limits<double>::infinity();
}
inline arma::mat ilike_model_rmultinom(RandomNumberGenerator &rng, double n, const arma::colvec &p)
{
  arma::colvec x(p.n_elem, arma::fill::zeros);
  double total = arma::accu(p);
  for (int i = 0; i < (int)n; ++i)
    x[(arma::uword)(ilike_model_rcategorical(rng, p/total) - 1.0)] += 1.0;
  return x;
}
inline double ilike_model_ddirichlet(const arma::colvec &x, const arma::colvec &alpha)
{
  if (x.n_elem != alpha.n_elem) Rcpp::stop("dirichlet: the vector and the concentrations differ in length.");
  if (arma::any(x <= 0.0) || std::abs(arma::accu(x) - 1.0) > 1e-8) return -std::numeric_limits<double>::infinity();
  double value = std::lgamma(arma::accu(alpha));
  for (arma::uword k = 0; k < x.n_elem; ++k)
    value = value - std::lgamma(alpha[k]) + (alpha[k] - 1.0)*std::log(x[k]);
  return value;
}
inline arma::mat ilike_model_rdirichlet(RandomNumberGenerator &rng, const arma::colvec &alpha)
{
  arma::colvec x(alpha.n_elem);
  for (arma::uword k = 0; k < alpha.n_elem; ++k) x[k] = rgamma(rng, alpha[k], 1.0);
  return x/arma::accu(x);
}
// (T1 stage d) the Pitman–Yor partition prior on n labels 1..n (the
// Dirichlet process: discount 0): the EPPF
//   ∏_{j=1}^{J−1} (α + j d) / (α + 1)_{n−1} × ∏_b (1 − d)_{n_b − 1}
// times a uniform choice of the J blocks' labels, (n − J)!/n!
inline double ilike_model_dpitman_yor(const arma::colvec &z, double alpha, double d)
{
  const arma::uword n = z.n_elem;
  if (!(d >= 0.0) || !(d < 1.0) || !(alpha > -d)) return -std::numeric_limits<double>::infinity();
  std::vector<double> counts(n + 1, 0.0);
  for (arma::uword i = 0; i < n; ++i)
  {
    if ((z[i] < 1.0) || (z[i] > double(n)) || (z[i] != std::floor(z[i]))) return -std::numeric_limits<double>::infinity();
    counts[(arma::uword)z[i]] += 1.0;
  }
  double J = 0.0, value = std::lgamma(alpha + 1.0) - std::lgamma(alpha + double(n));
  for (arma::uword k = 1; k <= n; ++k)
    if (counts[k] > 0.0)
    {
      J = J + 1.0;
      value = value + std::lgamma(counts[k] - d) - std::lgamma(1.0 - d);
    }
  for (double j = 1.0; j < J; j = j + 1.0)
    value = value + std::log(alpha + j*d);
  return value - (std::lgamma(double(n) + 1.0) - std::lgamma(double(n) - J + 1.0));
}
inline arma::mat ilike_model_rpitman_yor(RandomNumberGenerator &rng, double alpha, double d, double size)
{
  const arma::uword n = (arma::uword)size;
  if (!(d >= 0.0) || !(d < 1.0) || !(alpha > -d) || (size != std::floor(size)) || (size < 1.0))
    Rcpp::stop("pitman_yor / dirichlet_process: a discount in [0, 1), a concentration above minus the discount, and a whole number of points are needed.");
  // the Chinese restaurant draw: point i joins block b with weight n_b − d,
  // or a new block with weight α + J d
  std::vector<double> sizes;
  std::vector<arma::uword> block(n);
  for (arma::uword i = 0; i < n; ++i)
  {
    // (the weights sum to i + α; the first point always starts a block)
    double u = runif(rng)*(double(i) + alpha), cumulative = 0.0;
    arma::uword b = sizes.size();
    for (arma::uword k = 0; k < sizes.size(); ++k)
    {
      cumulative = cumulative + sizes[k] - d;
      if (u < cumulative) { b = k; break; }
    }
    if (b == sizes.size()) sizes.push_back(0.0);
    sizes[b] += 1.0;
    block[i] = b;
  }
  // the blocks' labels: a uniform injection into 1..n
  std::vector<double> labels(n);
  for (arma::uword k = 0; k < n; ++k) labels[k] = double(k + 1);
  for (arma::uword k = 0; k < sizes.size(); ++k)
  {
    arma::uword j = k + (arma::uword)std::floor(runif(rng)*double(n - k));
    if (j >= n) j = n - 1;
    std::swap(labels[k], labels[j]);
  }
  arma::colvec z(n);
  for (arma::uword i = 0; i < n; ++i) z[i] = labels[block[i]];
  return z;
}
inline double ilike_model_dmvt(const arma::colvec &x, double nu, const arma::colvec &m, const arma::mat &S)
{
  double p = double(x.n_elem), log_det, sign;
  arma::log_det(log_det, sign, S);
  if (!(nu > 0.0) || !(sign > 0.0)) return -std::numeric_limits<double>::infinity();
  arma::colvec r = arma::solve(S, x - m, arma::solve_opts::likely_sympd);
  double q = arma::dot(x - m, r);
  return std::lgamma(0.5*(nu + p)) - std::lgamma(0.5*nu) - 0.5*p*std::log(nu*3.14159265358979323846) - 0.5*log_det -
         0.5*(nu + p)*std::log1p(q/nu);
}
inline arma::mat ilike_model_rmvt(RandomNumberGenerator &rng, double nu, const arma::colvec &m, const arma::mat &S)
{
  arma::colvec z(m.n_elem);
  for (arma::uword k = 0; k < m.n_elem; ++k) z[k] = rnorm(rng, 0.0, 1.0);
  double w = rgamma(rng, 0.5*nu, 0.5);
  return m + arma::chol(S, "lower")*z/std::sqrt(w/nu);
}
// log of the multivariate gamma function Gamma_p(a)
inline double ilike_model_lmvgamma(double a, double p)
{
  double value = 0.25*p*(p - 1.0)*std::log(3.14159265358979323846);
  for (int j = 1; j <= (int)p; ++j) value = value + std::lgamma(a + 0.5*(1.0 - j));
  return value;
}
inline bool ilike_model_sympd(const arma::mat &X)
{
  return (X.n_rows == X.n_cols) && X.is_symmetric(1e-10*(1.0 + arma::abs(X).max())) && arma::mat(X).is_sympd();
}
inline double ilike_model_dwishart(const arma::mat &X, double nu, const arma::mat &S)
{
  double p = double(X.n_rows), log_det_X, log_det_S, sign;
  if (!ilike_model_sympd(X) || !(nu > p - 1.0)) return -std::numeric_limits<double>::infinity();
  arma::log_det(log_det_X, sign, X);
  arma::log_det(log_det_S, sign, S);
  return 0.5*(nu - p - 1.0)*log_det_X - 0.5*arma::trace(arma::solve(S, X)) - 0.5*nu*p*std::log(2.0) - 0.5*nu*log_det_S -
         ilike_model_lmvgamma(0.5*nu, p);
}
inline arma::mat ilike_model_rwishart(RandomNumberGenerator &rng, double nu, const arma::mat &S)
{
  // Bartlett: A lower triangular, A_ii^2 ~ chisq(nu - i + 1), A_ij ~ N(0, 1)
  arma::uword p = S.n_rows;
  arma::mat A(p, p, arma::fill::zeros);
  for (arma::uword i = 0; i < p; ++i)
  {
    A(i, i) = std::sqrt(rgamma(rng, 0.5*(nu - double(i)), 0.5));
    for (arma::uword j = 0; j < i; ++j) A(i, j) = rnorm(rng, 0.0, 1.0);
  }
  arma::mat LA = arma::chol(S, "lower")*A;
  return LA*LA.t();
}
inline double ilike_model_dinvwishart(const arma::mat &X, double nu, const arma::mat &Psi)
{
  double p = double(X.n_rows), log_det_X, log_det_Psi, sign;
  if (!ilike_model_sympd(X) || !(nu > p - 1.0)) return -std::numeric_limits<double>::infinity();
  arma::log_det(log_det_X, sign, X);
  arma::log_det(log_det_Psi, sign, Psi);
  return 0.5*nu*log_det_Psi - 0.5*nu*p*std::log(2.0) - ilike_model_lmvgamma(0.5*nu, p) - 0.5*(nu + p + 1.0)*log_det_X -
         0.5*arma::trace(arma::solve(X, Psi));
}
inline arma::mat ilike_model_rinvwishart(RandomNumberGenerator &rng, double nu, const arma::mat &Psi)
{
  arma::mat W = ilike_model_rwishart(rng, nu, arma::inv_sympd(Psi));
  return arma::inv_sympd(W);
}
inline double ilike_model_dlkj(const arma::mat &R, double eta)
{
  // density det(R)^(eta - 1)/c_d(eta), Lewandowski, Kurowicka & Joe (2009):
  // c_d = 2^(sum_k (2 eta - 2 + d - k)(d - k)) prod_k B(b_k, b_k)^(d - k),
  // b_k = eta + (d - k - 1)/2, k = 1, ..., d - 1
  double d = double(R.n_rows), log_det, sign;
  if (!(eta > 0.0) || !ilike_model_sympd(R) || arma::any(arma::abs(R.diag() - 1.0) > 1e-10))
    return -std::numeric_limits<double>::infinity();
  arma::log_det(log_det, sign, R);
  double log_c = 0.0;
  for (int k = 1; k < (int)d; ++k)
  {
    double b = eta + 0.5*(d - k - 1.0);
    log_c = log_c + (2.0*eta - 2.0 + d - k)*(d - k)*std::log(2.0) + (d - k)*(2.0*std::lgamma(b) - std::lgamma(2.0*b));
  }
  return (eta - 1.0)*log_det - log_c;
}
inline arma::mat ilike_model_rlkj(RandomNumberGenerator &rng, double eta, size_t d)
{
  // the C-vine method of Lewandowski, Kurowicka & Joe (2009): partial
  // correlations P[k][i] ~ 2 Beta(b_k, b_k) - 1, b_k = eta + (d - 1 - k)/2
  // (k = 1, ..., d - 1), turned into correlations
  arma::mat P(d, d, arma::fill::zeros), S(d, d, arma::fill::eye);
  for (size_t k = 0; k + 1 < d; ++k)
  {
    double b = eta + 0.5*(double(d) - 2.0 - double(k));
    for (size_t i = k + 1; i < d; ++i)
    {
      double g1 = rgamma(rng, b, 1.0), g2 = rgamma(rng, b, 1.0);
      P(k, i) = 2.0*g1/(g1 + g2) - 1.0;
      double p = P(k, i);
      for (int l = int(k) - 1; l >= 0; --l)
        p = p*std::sqrt((1.0 - P(l, i)*P(l, i))*(1.0 - P(l, k)*P(l, k))) + P(l, i)*P(l, k);
      S(k, i) = p;
      S(i, k) = p;
    }
  }
  return S;
}
inline void ilike_model_read(std::vector<double> &reads, double term, double variable, double row, double col)
{
  reads.push_back(term); reads.push_back(variable); reads.push_back(row); reads.push_back(col);
}
inline arma::mat ilike_model_table(const std::vector<double> &values, size_t width)
{
  arma::mat table(values.size()/width, width);
  for (size_t r = 0; r < table.n_rows; ++r)
    for (size_t c = 0; c < width; ++c)
      table(r, c) = values[r*width + c];
  return table;
}
inline double ilike_model_dbinom(double x, double n, double p)
{
  if (x < 0.0 || x > n || x != std::floor(x)) return -std::numeric_limits<double>::infinity();
  return std::lgamma(n + 1.0) - std::lgamma(x + 1.0) - std::lgamma(n - x + 1.0) + x*std::log(p) + (n - x)*std::log(1.0 - p);
}
// ABC kernels as distributions of observed data y given simulated s (dev/plan.md
// 3.21 (2)): scale is a standard deviation per element; at epsilon = Inf the
// kernel is 1 (log 0), so an SMC can start from the prior predictive
// (dev/plan.md 3.21 (c5)) the ABC kernels evaluate element by element from
// the matrices as they are (no copies: they are called for every point at
// every trial tolerance); scale is one number or one per element
inline const arma::mat &ilike_model_one()
{
  static const arma::mat one(1, 1, arma::fill::ones);
  return one;
}
inline void ilike_model_abc_check(const char *kernel, const arma::mat &y, const arma::mat &s, const arma::mat &scale)
{
  if (y.n_elem != s.n_elem)
    Rcpp::stop(std::string(kernel) + ": the data have " + std::to_string(y.n_elem) + " elements, the simulated data " + std::to_string(s.n_elem) + ".");
  if ((scale.n_elem != 1) && (scale.n_elem != y.n_elem))
    Rcpp::stop("abc kernel: scale has " + std::to_string(scale.n_elem) + " elements, the data " + std::to_string(y.n_elem) + ".");
}
// the kernels' summaries of a point (dev/plan.md 3.21 (c5)): values[0] the
// scaled distance (uniform: the Lp distance; Gaussian: the sum of squares),
// values[1] the sum of the logs of the scale; the kernel at any tolerance is
// then a function of them alone (the densities below are made from these, so
// a value from a summary is the density's to the last bit)
inline void ilike_model_sabc_uniform(const arma::mat &y, const arma::mat &s, const arma::mat &scale, double p, double *values)
{
  ilike_model_abc_check("abc_uniform", y, s, scale);
  const arma::uword n = y.n_elem;
  const bool one_scale = (scale.n_elem == 1);
  double distance = 0.0, log_scale = 0.0;
  for (arma::uword k = 0; k < n; ++k)
  {
    const double sc = one_scale ? scale(0) : scale(k);
    const double d = std::abs(y(k) - s(k))/sc;
    if (!one_scale) log_scale += std::log(sc);
    if (std::isinf(p)) distance = std::max(distance, d);
    else if (p == 2.0) distance += d*d;
    else if (p == 1.0) distance += d;
    else distance += std::pow(d, p);
  }
  if (one_scale) log_scale = double(n)*std::log(scale(0));
  if (!std::isinf(p))
    distance = (p == 2.0) ? std::sqrt(distance) : ((p == 1.0) ? distance : std::pow(distance, 1.0/p));
  values[0] = distance;
  values[1] = log_scale;
}
inline double ilike_model_fabc_uniform(const double *values, double n, double epsilon, double p)
{
  if (std::isinf(epsilon)) return 0.0;
  if (!(values[0] <= epsilon)) return -std::numeric_limits<double>::infinity();
  // 1 / the volume of the scaled Lp ball of radius epsilon
  double log_unit_ball = std::isinf(p) ? n*std::log(2.0) : n*(std::log(2.0) + std::lgamma(1.0 + 1.0/p)) - std::lgamma(1.0 + n/p);
  return -log_unit_ball - n*std::log(epsilon) - values[1];
}
inline double ilike_model_dabc_uniform(const arma::mat &y, const arma::mat &s, double epsilon, const arma::mat &scale, double p)
{
  if (std::isinf(epsilon)) return 0.0;
  double values[2];
  ilike_model_sabc_uniform(y, s, scale, p, values);
  return ilike_model_fabc_uniform(values, double(y.n_elem), epsilon, p);
}
inline void ilike_model_sabc_gaussian(const arma::mat &y, const arma::mat &s, const arma::mat &scale, double *values)
{
  ilike_model_abc_check("abc_gaussian", y, s, scale);
  const arma::uword n = y.n_elem;
  const bool one_scale = (scale.n_elem == 1);
  double sum_d2 = 0.0, log_scale = 0.0;
  for (arma::uword k = 0; k < n; ++k)
  {
    const double sc = one_scale ? scale(0) : scale(k);
    const double d = (y(k) - s(k))/sc;
    sum_d2 += d*d;
    if (!one_scale) log_scale += std::log(sc);
  }
  if (one_scale) log_scale = double(n)*std::log(scale(0));
  values[0] = sum_d2;
  values[1] = log_scale;
}
inline double ilike_model_fabc_gaussian(const double *values, double n, double epsilon)
{
  if (std::isinf(epsilon)) return 0.0;
  return -0.5*n*std::log(2.0*M_PI) - n*std::log(epsilon) - values[1] - 0.5*values[0]/(epsilon*epsilon);
}
inline double ilike_model_dabc_gaussian(const arma::mat &y, const arma::mat &s, double epsilon, const arma::mat &scale)
{
  if (std::isinf(epsilon)) return 0.0;
  double values[2];
  ilike_model_sabc_gaussian(y, s, scale, values);
  return ilike_model_fabc_gaussian(values, double(y.n_elem), epsilon);
}

)ILIKE";
    // (C405: not when the path models took every statement, a model whose
    // only parameter is the path: their factors are built below)
    if (this->model_statements.empty() && this->path_models.empty())
    {
      // (C376) only the support code, for the Gaussian models' expressions
      this->model_code = code;
      return;
    }
    // deterministic nodes: one function each (data may be absent, in the prior)
    std::set<std::string> deterministic_done;
    std::string node_code;
    for (const ModelStatement &st : this->model_statements)
    {
      if (st.op != "<-")
        continue;
      if (deterministic_done.count(st.variable))
        this->error(st.node, "the deterministic node " + st.variable + " is defined more than once.");
      deterministic_done.insert(st.variable);
      CodeContext context;
      context.data = "(*data)";
      context.node = true;
      if (this->is_cpp_node(st.variable))
      {
        // x <- cpp::f(a, b, …): the user's arma::mat f(const arma::mat &a, …),
        // each argument a variable (or data, a constant, numbers), read whole
        if ((st.indices.size() != 0) || !st.loops.empty())
          this->error(st.node, "a node computed by C++ (" + st.variable + " <- cpp::f(…)) is a whole variable: no index, no loop.");
        std::string f = st.value["function"].as_string();
        if (find_cpp_function_signature(this->user_code, f).empty())
          this->error(st.value, "cpp::" + f + " is not defined in a cpp section.");
        const RecipeValue &arguments = st.value["arguments"];
        std::string matrix_signature = "inline arma::mat ilike_model_node_matrix_" + st.variable + "(const Parameters &parameters, const Data *data)";
        std::string call = "::" + f + "(";
        std::string reads;
        for (size_t k = 0; k < arguments.size(); ++k)
        {
          if (this->is_deterministic(kind_of(arguments[k]) == "name" ? arguments[k]["name"].as_string() : std::string("")))
            this->error(arguments[k], "the arguments of a C++ node are variables, data, constants or numbers (not other nodes, for now).");
          call += (k ? ", " : "") + this->matrix_code(arguments[k], context);
          reads += this->reads_code(arguments[k], context, true);
        }
        node_code += matrix_signature + ";\n";
        this->deferred_node_code += matrix_signature + "\n{\n  return arma::mat(" + call + "));\n}\n\n";
        std::string reads_signature = "inline void ilike_model_node_reads_" + st.variable + "(std::vector<double> &reads, double term, const Data *data)";
        node_code += reads_signature + ";\n";
        this->deferred_node_code += reads_signature + "\n{\n  Parameters parameters; // (no index read here depends on the parameters)\n" + reads + "}\n\n";
        continue;
      }
      // (M5c) a whole matrix node, M <- e, and a row node, m[i, ] <- e: the
      // value (a matrix; a row as a column), what it reads, and its gradient
      // taking a matrix adjoint (passed back through e by matrix_adjoint_code)
      const bool whole_node = this->is_whole_node(st.variable), row_node = this->is_row_node(st.variable);
      if (row_target(st) && !row_node)
        this->error(st.node, "a row node is for (i in …) " + st.variable + "[i, ] <- …, its row index the loop's index.");
      if (whole_node || row_node)
      {
        std::string index_arguments;
        if (row_node)
        {
          const std::string index = st.indices[0]["name"].as_string();
          bool loop_index = false;
          for (const ModelLoop &loop : st.loops)
            loop_index = loop_index || (loop.index == index);
          if (!loop_index || (st.loops.size() != 1))
            this->error(st.node, "a row node is for (i in …) " + st.variable + "[i, ] <- …, in one loop over its row index.");
          index_arguments = ", int " + index;
          context.indices.insert(index);
        }
        const std::string value_name = whole_node ? "ilike_model_node_matrix_" : "ilike_model_node_row_";
        const std::string value_signature = "inline arma::mat " + value_name + st.variable + "(const Parameters &parameters, const Data *data" +
                                            index_arguments + ")";
        const std::string value_code = whole_node ? "arma::mat(" + this->matrix_code(st.value, context) + ")"
                                                  : "arma::mat(arma::vectorise(" + this->matrix_code(st.value, context) + "))";
        node_code += value_signature + ";\n";
        this->deferred_node_code += value_signature + "\n{\n  return " + value_code + ";\n}\n\n";
        const std::string reads_signature = "inline void ilike_model_node_reads_" + st.variable +
                                            "(std::vector<double> &reads, double term, const Data *data" + index_arguments + ")";
        node_code += reads_signature + ";\n";
        this->deferred_node_code += reads_signature + "\n{\n  Parameters parameters; // (no index read here depends on the parameters)\n" +
                                    this->reads_code(st.value, context, true) + "}\n\n";
        const std::string gradient_signature = "inline void ilike_model_node_gradient_" + std::string(whole_node ? "matrix_" : "row_") + st.variable +
                                               "(ilike_model_gradients &ilike_G, const arma::mat &ilike_adjoint, const Parameters &parameters, "
                                               "const Data *data" + index_arguments + ")";
        node_code += gradient_signature + ";\n";
        std::string gradient_body;
        try
        {
          // (the adjoint in the shape of the expression's value: a row comes as a column)
          gradient_body = "const arma::mat ilike_nv = " + this->matrix_code(st.value, context) + ";\n"
                          "const arma::mat ilike_na = ilike_model_shaped(ilike_adjoint, ilike_nv, " +
                          quoted(this->expression_description(st.value)) + ");\n" + this->matrix_adjoint_code(st.value, "ilike_na", context);
        }
        catch (std::exception &e)
        {
          gradient_body = "Rcpp::stop(" + quoted("The gradient through the deterministic node " + st.variable + " is not available.") + ");\n";
        }
        this->deferred_node_code += gradient_signature + "\n{\n" + indented_code(gradient_body) + "}\n\n";
        continue;
      }
      std::string signature = "inline double ilike_model_node_" + st.variable + "(const Parameters &parameters, const Data *data";
      for (size_t k = 0; k < st.indices.size(); ++k)
      {
        if (kind_of(st.indices[k]) != "name")
          this->error(st.node, "a deterministic node's indices are the loop's indices (e.g. mu[i] <- …).");
        std::string index = st.indices[k]["name"].as_string();
        signature += ", int " + index;
        context.indices.insert(index);
      }
      node_code += signature + ");\n";
      std::string body = signature + ")\n{\n  return " + this->scalar_code(st.value, context) + ";\n}\n\n";
      this->deferred_node_code += body;
      // what the node reads (I4b), with the same arguments
      std::string reads_signature = "inline void ilike_model_node_reads_" + st.variable +
                                    "(std::vector<double> &reads, double term, const Data *data";
      for (size_t k = 0; k < st.indices.size(); ++k)
        reads_signature += ", int " + st.indices[k]["name"].as_string();
      node_code += reads_signature + ");\n";
      this->deferred_node_code += reads_signature + ")\n{\n  Parameters parameters; // (no index read here depends on the parameters)\n" +
                                  this->reads_code(st.value, context, false) + "}\n\n";
      // its gradient (I4e): the adjoint passed on to what the node reads
      std::string gradient_signature = "inline void ilike_model_node_gradient_" + st.variable +
                                       "(ilike_model_gradients &ilike_G, double ilike_adjoint, "
                                       "const Parameters &parameters, const Data *data";
      for (size_t k = 0; k < st.indices.size(); ++k)
        gradient_signature += ", int " + st.indices[k]["name"].as_string();
      gradient_signature += ")";
      node_code += gradient_signature + ";\n";
      std::string gradient_body;
      try
      {
        gradient_body = this->gradient_code(st.value, "ilike_adjoint", context);
      }
      catch (std::exception &e)
      {
        gradient_body = "Rcpp::stop(" + quoted("The gradient through the deterministic node " + st.variable + " is not available.") + ");\n";
      }
      this->deferred_node_code += gradient_signature + "\n{\n" + indented_code(gradient_body) + "}\n\n";
    }
    code += node_code + "\n";

    // a factor's name is not a parameter
    for (const ModelStatement &st : this->model_statements)
      if (st.op == "+=")
        for (const ModelStatement &other : this->model_statements)
          if (other.op != "+=" && other.variable == st.variable)
            this->error(st.node, st.variable + " is a variable in the model statements, so it cannot name a factor of terms.");

    // the likelihood factors: one per observed variable, and one per name of
    // "factor name += expression" terms
    struct PendingPlate { size_t position; std::string suffix; std::string name; std::string gradient; };
    std::vector<PendingPlate> plates;
    std::vector<std::string> observed_done;
    for (const ModelStatement &first : this->model_statements)
    {
      if (!this->likelihood_term(first) ||
          std::find(observed_done.begin(), observed_done.end(), first.variable) != observed_done.end())
        continue;
      observed_done.push_back(first.variable);
      std::string function = "ilike_model_log_likelihood_" + first.variable;
      std::string body = "double log_density = 0.0;\n";
      for (const ModelStatement &st : this->model_statements)
      {
        if (!this->likelihood_term(st) || st.variable != first.variable)
          continue;
        // (the loop indices in scope for the target and the arguments)
        CodeContext inner_context;
        for (const ModelLoop &loop : st.loops) inner_context.indices.insert(loop.index);
        Hoist hoist;
        inner_context.hoist = &hoist;
        std::string statement_body = "log_density += " + this->term_code(st, inner_context) + ";\n";
        CodeContext fresh;
        body += "{\n" + hoist.declarations + this->loops_code(st, fresh, statement_body, "") + "}\n";
      }
      body += "return log_density;\n";
      std::string indented;
      std::stringstream lines(body);
      std::string line;
      while (std::getline(lines, line)) indented += "  " + line + "\n";
      this->deferred_function_code += "double " + function + "(const Parameters &parameters, const Data &data)\n{\n  try\n  {\n" +
                                      indented + "  }\n" + std::string("  catch (const ilike_model_outside &)\n  {\n    return -std::numeric_limits<double>::infinity(); // (an index that reads parameters is outside its variable)\n  }\n") + "}\n\n";
      RecipeValue factor = RecipeValue::list();
      factor.push_back(this->placeholder(function, "evaluate_log_likelihood"), "evaluate_log_likelihood");

      // (dev/plan.md 3.21 (c4)) its largest value given the parameters its
      // terms' maxima read (the sum of the terms' maxima), when every term's
      // is known: for early rejection, which bounds the terms not evaluated
      // yet by it
      {
        std::string maximum_body = "double log_maximum = 0.0;\n";
        bool known = true;
        for (const ModelStatement &st : this->model_statements)
        {
          if (!this->likelihood_term(st) || st.variable != first.variable)
            continue;
          CodeContext maximum_context;
          for (const ModelLoop &loop : st.loops) maximum_context.indices.insert(loop.index);
          Hoist hoist;
          maximum_context.hoist = &hoist;
          std::string term = this->term_maximum_code(st, maximum_context);
          if (term.empty())
          {
            known = false;
            break;
          }
          CodeContext fresh;
          maximum_body += "{\n" + hoist.declarations + this->loops_code(st, fresh, "log_maximum += " + term + ";\n", "") + "}\n";
        }
        if (known)
        {
          maximum_body += "return log_maximum;\n";
          std::string maximum_function = "ilike_model_log_maximum_" + first.variable;
          std::string indented_maximum;
          std::stringstream maximum_lines(maximum_body);
          std::string maximum_line;
          while (std::getline(maximum_lines, maximum_line)) indented_maximum += "  " + maximum_line + "\n";
          this->deferred_function_code += "double " + maximum_function + "(const Parameters &parameters, const Data &data)\n{\n  try\n  {\n" +
                                          indented_maximum + "  }\n  catch (const ilike_model_outside &)\n  {\n    return arma::datum::inf; // (not known here)\n  }\n"
                                          "  catch (const std::exception &)\n  {\n    return arma::datum::inf; // (a variable it reads is not given: a latent of an integrated block)\n  }\n}\n\n";
          factor.push_back(this->placeholder(maximum_function, "evaluate_log_likelihood"), "maximum_log_likelihood");
        }
      }

      // (dev/plan.md 3.21 (c5)) a factor that is one ABC kernel: its points'
      // summaries, from which the kernel at any tolerance is computed
      {
        const ModelStatement *only = NULL;
        size_t count = 0;
        for (const ModelStatement &st : this->model_statements)
          if (this->likelihood_term(st) && st.variable == first.variable)
          {
            only = &st;
            ++count;
          }
        std::string summary_call, from_summary_call;
        if ((count == 1) && this->abc_summary_code(*only, summary_call, from_summary_call))
        {
          std::string summary_function = "ilike_model_abc_summary_" + first.variable;
          std::string from_function = "ilike_model_abc_from_summary_" + first.variable;
          this->deferred_function_code += "void " + summary_function + "(const Parameters &parameters, const Data &data, double *values)\n{\n  " +
                                          summary_call + ";\n}\n\n";
          this->deferred_function_code += "double " + from_function + "(const double *values, const Parameters &parameters, const Data &data)\n{\n  return " +
                                          from_summary_call + ";\n}\n\n";
          factor.push_back(this->placeholder(summary_function, "abc_summary"), "abc_summary");
          factor.push_back(this->placeholder(from_function, "abc_from_summary"), "abc_from_summary");
        }
      }

      // its plate (I4b): the same terms, in the same order
      std::vector<const ModelStatement*> statements;
      for (const ModelStatement &st : this->model_statements)
        if (this->likelihood_term(st) && st.variable == first.variable)
          statements.push_back(&st);
      // and its gradient (I4e)
      std::string gradient = this->generate_gradient("likelihood_" + first.variable, statements, false);
      if (!gradient.empty())
        factor.push_back(this->placeholder(gradient, "evaluate_gradient_log_likelihood"), "evaluate_gradient_log_likelihood");
      this->factor_entries[this->model_factor_position.at(first.variable)] = factor;
      this->generated_factor_reads[this->factor_numbers.at(first.variable)] = this->statements_read(statements);
      if (this->plate_possible(statements))
      {
        this->generate_plate("likelihood_" + first.variable, statements, false);
        plates.push_back({this->model_factor_position.at(first.variable), "likelihood_" + first.variable, first.variable, gradient});
      }
    }

    // the joint prior: its log density, and its simulation in dependency order.
    // (dev/plan.md 3.21, step (b)) With "integrate u with is(…)", u's prior is
    // a separate factor of the inner model (part 1), simulated given the outer
    // parameters, which it may read; the rest is the outer prior (part 0).
    std::vector<size_t> outer_prior, inner_prior;
    std::set<std::string> prior_variables;
    for (size_t k = 0; k < this->model_statements.size(); ++k)
      if (this->model_statements[k].op == "~" && !this->model_statements[k].observed)
      {
        (this->integrated_variables.count(this->model_statements[k].variable) ? inner_prior : outer_prior).push_back(k);
        prior_variables.insert(this->model_statements[k].variable);
      }
    RecipeValue inner_prior_factor;
    std::set<std::string> inner_prior_reads;
    for (int part = 0; part < 2; ++part)
    {
      const bool inner = (part == 1);
      const std::vector<size_t> &prior = inner ? inner_prior : outer_prior;
      const std::string suffix = inner ? "_integrated" : "";
      if (prior.empty())
        continue;
      std::set<std::string> part_variables;
      for (size_t k : prior)
        part_variables.insert(this->model_statements[k].variable);
      // the parameters each statement reads (arguments, indices and loop bounds)
      std::map<size_t, std::set<std::string>> reads;
      bool reads_outer = false; // (the inner prior reads outer parameters)
      for (size_t k : prior)
      {
        const ModelStatement &st = this->model_statements[k];
        std::set<std::string> found;
        this->read_parameters(st.value, found);
        for (size_t i = 0; i < st.indices.size(); ++i) this->read_parameters(st.indices[i], found);
        for (const ModelLoop &loop : st.loops) { this->read_parameters(loop.from, found); this->read_parameters(loop.to, found); }
        for (const ModelLoop &loop : st.loops) found.erase(loop.index);
        for (const std::string &name : found)
        {
          if (!prior_variables.count(name))
            this->error(st.node, "the prior of " + st.variable + " depends on " + name +
                        ", which has no distribution in the model statements (and is not data or a constant).");
          if (!inner && this->integrated_variables.count(name))
            this->error(st.node, "the prior of " + st.variable + " depends on " + name + ", which is integrated out "
                        "(integrate " + name + " with …): only data may depend on a variable integrated out.");
          if (!part_variables.count(name))
            reads_outer = true;
        }
        found.erase(st.variable); // (an element may depend on earlier elements, e.g. x[t] on x[t-1])
        reads[k] = found;
      }
      // order: a statement after every statement of the variables it reads;
      // statements of one variable in the file's order
      std::vector<size_t> order;
      std::set<size_t> placed;
      while (order.size() < prior.size())
      {
        bool progress = false;
        for (size_t k : prior)
        {
          if (placed.count(k))
            continue;
          bool ready = true;
          for (size_t j : prior)
            if (!placed.count(j) && j != k &&
                (reads[k].count(this->model_statements[j].variable) ||
                 (this->model_statements[j].variable == this->model_statements[k].variable && j < k)))
              ready = false;
          if (ready)
          {
            order.push_back(k);
            placed.insert(k);
            progress = true;
          }
        }
        if (!progress)
          this->error(this->model_statements[prior[0]].node, "the prior's statements depend on each other in a cycle.");
      }

      std::string log_body = "double log_density = 0.0;\n";
      // (the inner prior given the outer parameters starts from them, and
      // returns only its own variables)
      std::string simulate_body = (inner && reads_outer) ? "Parameters parameters = ilike_given;\n" : "Parameters parameters;\n";
      std::set<std::string> allocated;
      for (size_t k : order)
      {
        const ModelStatement &st = this->model_statements[k];
        CodeContext loop_context;
        loop_context.prior = true;
        for (const ModelLoop &loop : st.loops) loop_context.indices.insert(loop.index);
        Hoist hoist;
        CodeContext log_context = loop_context;
        log_context.hoist = &hoist;
        std::string x = this->target_code(st, log_context, false);
        CodeContext fresh;
        fresh.prior = true;
        std::string log_term = "log_density += " + this->density_code(st, x, log_context) + ";\n";
        if (st.conjugate.empty()) // ((C390) a term of a closed form gives none of its own)
          log_body += "{\n" + hoist.declarations + this->loops_code(st, fresh, log_term, "") + "}\n";

        if (!allocated.count(st.variable))
        {
          allocated.insert(st.variable);
          // the variable's size: the largest index of its statements
          if (!whole_statement(st))
          {
            std::string rows, cols;
            this->variable_extent(st.variable, rows, cols);
            simulate_body += "parameters[" + quoted(st.variable) + "] = arma::mat(" + rows + ", " + cols + ", arma::fill::zeros);\n";
          }
        }
        std::string assign;
        if (whole_statement(st))
          assign = "parameters[" + quoted(st.variable) + "] = " + this->random_code(st, loop_context) + ";\n";
        else
          assign = this->target_code(st, loop_context, true) + " = " + this->random_code(st, loop_context) + ";\n";
        CodeContext fresh2;
        fresh2.prior = true;
        simulate_body += this->loops_code(st, fresh2, assign, "");
      }
      // ((C390) the variables integrated out are drawn, for their allocations, and
      // then left out of the parameters)
      for (const ConjugateIntegration &c : this->conjugate_integrations)
        if (part_variables.count(c.variable) && !c.partition())
          simulate_body += "parameters.erase_variable(" + quoted(c.variable) + ");\n";
      log_body += "return log_density;\n";
      simulate_body += this->declared_checks_code(part_variables);
      if (inner && reads_outer)
      {
        simulate_body += "Parameters ilike_own;\n";
        for (const std::string &v : part_variables)
          simulate_body += "ilike_own[" + quoted(v) + "] = parameters[" + quoted(v) + "];\n";
        simulate_body += "return ilike_own;\n";
      }
      else
        simulate_body += "return parameters;\n";
      auto indent = [](const std::string &body) {
        std::string out, line;
        std::stringstream lines(body);
        while (std::getline(lines, line)) out += "  " + line + "\n";
        return out;
      };
      this->deferred_function_code += "double ilike_model_log_prior" + suffix + "(const Parameters &parameters)\n{\n  try\n  {\n" + indent(log_body) +
                                      "  }\n" + std::string("  catch (const ilike_model_outside &)\n  {\n    return -std::numeric_limits<double>::infinity(); // (an index that reads parameters is outside its variable)\n  }\n") + "}\n\n";
      RecipeValue factor = RecipeValue::list();
      factor.push_back(this->placeholder("ilike_model_log_prior" + suffix, "evaluate_log_prior"), "evaluate_log_prior");
      if (inner)
      {
        // simulated given the outer parameters (proposal_parameters merged
        // with them, CustomIndependentProposalKernel)
        this->deferred_function_code += "Parameters ilike_model_simulate_prior" + suffix +
                                        "(RandomNumberGenerator &rng, const Parameters &ilike_given)\n{\n" + indent(simulate_body) + "}\n\n";
        factor.push_back(this->placeholder("ilike_model_simulate_prior" + suffix, "simulate_prior_given"), "simulate_prior_given");
      }
      else
      {
        this->deferred_function_code += "Parameters ilike_model_simulate_prior(RandomNumberGenerator &rng)\n{\n" + indent(simulate_body) + "}\n\n";
        factor.push_back(this->placeholder("ilike_model_simulate_prior", "simulate_prior"), "simulate_prior");
      }

      // ((C390) a statement whose density is in a closed form is not a term here)
      std::vector<const ModelStatement*> statements;
      for (size_t k : order)
        if (this->model_statements[k].conjugate.empty())
          statements.push_back(&this->model_statements[k]);
      if (inner)
      {
        // (no plate: the inner algorithm cancels this factor in its weights;
        // its gradient is for gradient-based moves on u in an inner SMC, e.g.
        // pcn_mala, dev/plan.md 3.21 (c3))
        std::string gradient = this->generate_gradient("prior" + suffix, statements, true);
        if (!gradient.empty())
          factor.push_back(this->placeholder(gradient, "evaluate_gradient_log_prior"), "evaluate_gradient_log_prior");
        inner_prior_factor = factor;
        inner_prior_reads = this->statements_read(statements);
        continue;
      }
      // its gradient (I4e)
      std::string gradient = this->generate_gradient("prior", statements, true);
      if (!gradient.empty())
        factor.push_back(this->placeholder(gradient, "evaluate_gradient_log_prior"), "evaluate_gradient_log_prior");
      this->factor_entries[this->model_factor_position.at("model_prior")] = factor;
      this->generated_factor_reads[this->factor_numbers.at("model_prior")] = this->statements_read(statements);
      if (this->plate_possible(statements))
      {
        this->generate_plate("prior", statements, true);
        plates.push_back({this->model_factor_position.at("model_prior"), "prior", "model_prior",
                          gradient.empty() ? gradient : gradient + "_plate"});
      }
    }

    // the plates' entries, now that every parameter read has its number
    for (const PendingPlate &plate : plates)
    {
      RecipeValue entry = this->plate_entry(plate.suffix, plate.name);
      if (!plate.gradient.empty())
      {
        entry.push_back(this->placeholder(plate.gradient, "evaluate_gradient_log_likelihood"), "gradient");
        // the gradients of several variables in one pass (C204): f_many, or
        // for the prior f_many_plate (f_plate's counterpart)
        std::string many = plate.gradient, many_value;
        if (many.size() > 6 && many.compare(many.size() - 6, 6, "_plate") == 0)
        {
          many_value = many.substr(0, many.size() - 6) + "_many_value_plate";
          many = many.substr(0, many.size() - 6) + "_many_plate";
        }
        else
        {
          many_value = many + "_many_value";
          many = many + "_many";
        }
        entry.push_back(this->placeholder(many, "plate_gradients"), "gradients");
        // and the value with them, in one pass (C222)
        entry.push_back(this->placeholder(many_value, "plate_value_gradients"), "value_gradients");
      }
      RecipeValue variables = RecipeValue::list();
      for (const std::string &name : this->plate_variable_names)
        variables.push_back(RecipeValue(name));
      entry.push_back(variables, "variables");
      this->factor_entries[plate.position].push_back(entry, "plate");
    }

    // (C390) the closed forms' factors
    this->build_conjugate_integrations();
    // (Route B) the inner models of the path models
    this->build_path_models();

    if (!this->integrations.empty())
      this->integrate_out(inner_prior_factor, inner_prior_reads, outer_prior.empty());
    // (dev/plan.md 3.22 U4) the inner models of distributions written as blocks
    this->build_block_engines();

    // a deterministic node defined but never used is harmless; a parameter
    // read by a likelihood but given no distribution may be given by another factor
    this->model_code = code;
  }

  // (dev/plan.md 3.21, step (b)) integrate u with is(points = N): u's prior
  // and the factors of the data that depend on u (directly or through nodes)
  // become an inner model. Its likelihood, ∫ p(y | θ, u) φ(u | θ) du, is
  // estimated for each value of the outer parameters θ by an importance
  // sampler over u whose proposal is φ (which cancels, so the weights are the
  // data's densities): with an ABC kernel as the data's distribution this is
  // the usual ABC likelihood estimate. The inner factors leave the outer list
  // (which is renumbered), and the factor named u, at the integrate
  // statement's place, holds the importance sampler.
  // --- (T1 stage a, C390) integrate u with conjugate: u in closed form -------

  // finds each integrated variable's family and marks the statements whose
  // density its closed form holds: u's own, and every term reading u (a
  // categorical allocation of a Dirichlet u; a normal datum whose mean is an
  // element of a normal u, with a known standard deviation)
  // --- (T1 stage e) the terms of the conjugate families -------------------

  // an expression's text without its positions (to compare two expressions)
  static std::string expression_key(const RecipeValue &e)
  {
    if (e.is_list())
    {
      std::string out = "(";
      std::vector<std::string> names = e.names();
      for (size_t k = 0; k < e.size(); ++k)
      {
        const std::string key = (k < names.size()) ? names[k] : std::string();
        if ((key == "line") || (key == "column"))
          continue;
        out += key + ":" + expression_key(e[k]) + ",";
      }
      return out + ")";
    }
    if (e.is_string())
      return "'" + e.as_string() + "'";
    if (e.is_numeric() && (e.size() == 1))
      return number_text(e.as_double());
    return e.kind_name();
  }

  // the occurrences of u in e: u itself (index empty) or elements u[c]; false
  // if they differ (two elements, or u and an element)
  bool element_of(const RecipeValue &e, const std::string &u, bool &found, RecipeValue &index, std::string &key) const
  {
    if (!e.is_list())
      return true;
    const std::string kind = kind_of(e);
    if (((kind == "name") && is_name_node(e, u)) ||
        ((kind == "index") && is_name_node(e["target"], u)))
    {
      RecipeValue here = (kind == "index") ? e["indices"] : RecipeValue();
      const std::string here_key = (kind == "index") ? expression_key(e["indices"]) : std::string("whole");
      if (found && (here_key != key))
        return false;
      found = true;
      index = here;
      key = here_key;
      return true;
    }
    for (size_t k = 0; k < e.size(); ++k)
      if (!this->element_of(e[k], u, found, index, key))
        return false;
    return true;
  }

  // e with u (or its elements) set to 1
  static RecipeValue with_one(const RecipeValue &e, const std::string &u)
  {
    if (!e.is_list())
      return e;
    const std::string kind = kind_of(e);
    if (((kind == "name") && is_name_node(e, u)) || ((kind == "index") && is_name_node(e["target"], u)))
    {
      RecipeValue number = RecipeValue::list();
      number.push_back(RecipeValue("number"), "expression");
      number.push_back(RecipeValue(1.0), "value");
      if (e.contains("line")) number.push_back(e["line"], "line");
      if (e.contains("column")) number.push_back(e["column"], "column");
      return number;
    }
    RecipeValue copy = RecipeValue::list();
    std::vector<std::string> names = e.names();
    for (size_t k = 0; k < e.size(); ++k)
      copy.push_back(with_one(e[k], u), (k < names.size()) ? names[k] : std::string());
    return copy;
  }

  // A datum's term in u's family (beta, gamma, invgamma): the argument
  // through which u enters is c·u^p, p fixed by the family and the datum's
  // distribution (as gibbs's conjugate_problem), with u read directly (u
  // itself, or one element u[c]); the other arguments, the target's indices
  // and c do not read u. The problem (empty if none); the element's indices
  // (a list, or null for u itself); c.
  struct ConjugateTerm
  {
    std::string problem;
    std::string function;
    size_t which = 0;
    RecipeValue index;     // u[c]'s indices (null: u itself)
    RecipeValue coefficient;
  };
  ConjugateTerm conjugate_term(const ModelStatement &st, const std::string &u, const std::string &family)
  {
    ConjugateTerm term;
    term.function = st.value["function"].as_string();
    const std::string &f = term.function;
    const RecipeValue &arguments = st.value["arguments"];
    double wanted = 1.0;
    std::string forms;
    if (family == "beta")
    {
      forms = "y ~ bern(" + u + "[c]) or y ~ binom(m, " + u + "[c])";
      if ((f == "bern") && (arguments.size() == 1)) term.which = 0;
      else if ((f == "binom") && (arguments.size() == 2)) term.which = 1;
      else { term.problem = "its distribution is not one of " + forms; return term; }
    }
    else
    {
      const bool gamma = (family == "gamma");
      forms = gamma ? "y ~ pois(c*" + u + "[k]), exp(c*" + u + "[k]), gamma(s, c*" + u + "[k]) (a rate), or norm(m, c/sqrt(" + u + "[k])), lnorm(m, c/sqrt(" + u + "[k])) (a precision)"
                    : "y ~ pois(c/" + u + "[k]), exp(c/" + u + "[k]), gamma(s, c/" + u + "[k]) (a scale), or norm(m, c*sqrt(" + u + "[k])), lnorm(m, c*sqrt(" + u + "[k])) (a variance)";
      if (((f == "pois") || (f == "exp")) && (arguments.size() == 1)) { term.which = 0; wanted = gamma ? 1.0 : -1.0; }
      else if ((f == "gamma") && (arguments.size() == 2)) { term.which = 1; wanted = gamma ? 1.0 : -1.0; }
      else if (((f == "norm") || (f == "lnorm")) && (arguments.size() == 2)) { term.which = 1; wanted = gamma ? -0.5 : 0.5; }
      else { term.problem = "its distribution is not one of " + forms; return term; }
    }
    if ((st.op != "~") || !st.observed)
    {
      term.problem = "it is not a datum (" + forms + ", y data)";
      return term;
    }
    for (size_t k = 0; k < arguments.size(); ++k)
      if ((k != term.which) && this->reads_name(arguments[k], u))
      {
        term.problem = "an argument other than the " + std::string(family == "beta" ? "probability" : (term.which == 1 && (f == "norm" || f == "lnorm") ? "standard deviation" : "rate")) +
                       " reads " + u;
        return term;
      }
    if (this->reads_name(st.indices, u))
    {
      term.problem = "an index of the datum reads " + u;
      return term;
    }
    const RecipeValue &argument = arguments[term.which];
    double power;
    std::string why;
    if (!this->power_of(argument, u, power, why) || (power != wanted))
    {
      term.problem = "the argument through which " + u + " enters is not of the form needed (" + forms + ")" + (why.empty() ? "" : ": " + why);
      return term;
    }
    bool found = false;
    std::string key;
    if (!this->element_of(argument, u, found, term.index, key) || !found)
    {
      term.problem = "it reads more than one element of " + u + ", or reads " + u + " through a deterministic node (write " + u + "[c] in the term)";
      return term;
    }
    // (one index, or two for u[k, d]: checked by term_block)
    if (!term.index.is_null() && ((term.index.size() > 2) || this->reads_name(term.index, u)))
    {
      term.problem = "the element of " + u + " it reads has one index (or two), which do not read " + u;
      return term;
    }
    term.coefficient = with_one(argument, u);
    if (this->reads_name(term.coefficient, u))
    {
      term.problem = "it reads " + u + " through a deterministic node (write " + u + "[c] in the term)";
      return term;
    }
    if ((family == "beta") && !((kind_of(term.coefficient) == "number") && (term.coefficient["value"].as_double() == 1.0)))
    {
      term.problem = "the probability is " + u + "[c] itself (" + forms + ")";
      return term;
    }
    return term;
  }

  // the first distribution statement of u (its function), or ""
  std::string own_function(const std::string &u) const
  {
    for (const ModelStatement &st : this->model_statements)
      if ((st.variable == u) && (st.op == "~") && !st.observed)
        return st.value["function"].as_string();
    return "";
  }

  // (T1 stage e) the normal–inverse-gamma pairs among the integrations: a
  // mean u (norm) whose statements' standard deviations read a variance v
  // (invgamma), both integrated, by two statements or one list
  void find_conjugate_pairs()
  {
    for (ConjugateIntegration &m : this->conjugate_integrations)
    {
      if (this->own_function(m.variable) != "norm")
        continue;
      for (ConjugateIntegration &v : this->conjugate_integrations)
      {
        if ((&v == &m) || (this->own_function(v.variable) != "invgamma"))
          continue;
        bool reads = false;
        for (const ModelStatement &st : this->model_statements)
          if ((st.variable == m.variable) && (st.op == "~") && !st.observed && (st.value["arguments"].size() == 2) &&
              this->reads_name(st.value["arguments"][1], v.variable))
            reads = true;
        if (!reads)
          continue;
        if (!m.partner.empty() || !v.partner.empty())
          this->error(m.node, "integrate " + m.variable + " with conjugate: " + m.variable + " and " + v.variable +
                      " belong to more than one normal–inverse-gamma pair.");
        m.family = "nig_mean";
        m.partner = v.variable;
        v.family = "nig";
        v.partner = m.variable;
      }
    }
    for (const ConjugateIntegration &c : this->conjugate_integrations)
      if (!c.listed_with.empty() && ((c.listed_with.size() != 1) || (c.partner != c.listed_with[0])))
        this->error(c.node, "integrate [" + c.variable + ", …] with conjugate: the variables integrated together are a normal "
                    "mean and its inverse-gamma variance, mu[k] ~ norm(m, c0*sqrt(v[k])) and v[k] ~ invgamma(a, b) (a "
                    "normal–inverse-gamma pair); " + c.variable + " is not one of such a pair with the others listed.");
  }

  // (step 2b, item 1) a component's parameter with two indices, u[k, d] ~ …
  // in loops over k and d, the label k first: the loop of d (the block: the
  // closed form's statistics have one block per d, side by side), or NULL for
  // u[k] in a loop over k or a scalar u; refused otherwise (form: the forms, for
  // the message)
  const ModelLoop* own_block(const ModelStatement &st, const std::string &who, const std::string &form)
  {
    if ((st.indices.size() == 0) && st.loops.empty())
      return NULL;
    if ((st.indices.size() == 1) && (st.loops.size() == 1) && is_name_node(st.indices[0], st.loops[0].index))
      return NULL;
    if ((st.indices.size() == 2) && (st.loops.size() == 2))
      for (size_t a = 0; a < 2; ++a)
        if (is_name_node(st.indices[0], st.loops[a].index) && is_name_node(st.indices[1], st.loops[1 - a].index))
        {
          double from, to;
          this->block_range(st, st.loops[1 - a], who, from, to);
          return &st.loops[1 - a];
        }
    this->error(st.node, who + ": " + form);
  }
  // the range of a block's loop: numbers or constants (the statistics' width is fixed when the model is compiled)
  void block_range(const ModelStatement &st, const ModelLoop &loop, const std::string &who, double &from, double &to)
  {
    if (!this->compile_time_number(loop.from, from) || !this->compile_time_number(loop.to, to) || (from != std::floor(from)) ||
        (to != std::floor(to)) || (to < from))
      this->error(st.node, who + ": the loop over " + loop.index + " (the second index of a component's parameter) runs between whole numbers "
                  "or constants known when the model is compiled.");
  }
  // (step 2b, item 1) the block of a term reading the element index of u (whose
  // own block is own, or NULL): NULL with no problem when u has one index;
  // with two, the term's loop over the second index (the same range as u's),
  // the first (the label) not reading it; problem set otherwise
  const ModelLoop* term_block(const ModelStatement &st, const RecipeValue &index, const ModelStatement &own_statement, const ModelLoop* own,
                              const std::string &u, std::string &problem)
  {
    if (own == NULL)
    {
      if (!index.is_null() && (index.size() != 1))
        problem = "the element of " + u + " it reads has one index";
      return NULL;
    }
    const std::string forms = "the element of " + u + " it reads is " + u + "[c, " + own->index + "], the second index a loop of the term "
                              "over the same range as " + u + "'s and the first (the label) not reading it";
    if (index.is_null() || (index.size() != 2))
    {
      problem = forms;
      return NULL;
    }
    for (const ModelLoop &loop : st.loops)
      if (is_name_node(index[1], loop.index))
      {
        double from, to, own_from, own_to;
        this->block_range(own_statement, *own, "integrate " + u + " with conjugate", own_from, own_to);
        if (!this->compile_time_number(loop.from, from) || !this->compile_time_number(loop.to, to) || (from != own_from) || (to != own_to) ||
            this->reads_name(index[0], loop.index))
        {
          problem = forms;
          return NULL;
        }
        return &loop;
      }
    problem = forms;
    return NULL;
  }
  // (step 2b) the number of categories of theta[k, ] ~ dirichlet(beta): beta's
  // length, known when the model is compiled (numbers, constants, data given
  // in the file, or a parameter vector beta[c] ~ … for c in 1:C)
  size_t conjugate_categories(const ModelStatement &st, const std::string &who)
  {
    const RecipeValue &beta = st.value["arguments"][0];
    arma::mat value;
    if (this->numeric(beta, value) && (value.n_elem >= 1))
      return value.n_elem;
    if ((kind_of(beta) == "name") && beta["namespace"].as_string().empty())
    {
      const std::string name = beta["name"].as_string();
      double c;
      if (this->constant_names.count(name) && this->constant_number(name, c))
        return 1;
      for (const auto &item : this->literal_data)
        if (item.first == name)
          return item.second.as_matrix().n_elem;
      for (const ModelStatement &other : this->model_statements)
        if ((other.op == "~") && !other.observed && (other.variable == name) && (other.indices.size() == 1) && (other.loops.size() == 1) &&
            is_name_node(other.indices[0], other.loops[0].index))
        {
          double from, to;
          if (this->compile_time_number(other.loops[0].from, from) && this->compile_time_number(other.loops[0].to, to) && (from == 1.0) && (to >= 1.0))
            return size_t(to);
        }
    }
    this->error(st.node, who + ": the number of categories (the length of the concentrations) is known when the model is compiled: "
                "concentrations that are numbers, constants, data given in the file, or a parameter vector beta[c] ~ … for c in 1:C with C a number.");
  }
  // (step 2b) the dimension D of mu[k, ] ~ mvnorm(m, S0), known when the model
  // is compiled: m's length (numbers, constants, data given in the file, a
  // parameter vector m[d] ~ … for d in 1:D), or the columns of the data the
  // term reads (given in the file)
  size_t conjugate_dimension(const ModelStatement &own, const ModelStatement &term, const std::string &who)
  {
    const RecipeValue &m = own.value["arguments"][0];
    arma::mat value;
    if (this->numeric(m, value) && (value.n_elem >= 1))
      return value.n_elem;
    std::string name = ((kind_of(m) == "name") && m["namespace"].as_string().empty()) ? m["name"].as_string() : std::string();
    for (const auto &item : this->literal_data)
    {
      if (!name.empty() && (item.first == name))
        return item.second.as_matrix().n_elem;
      if (item.first == term.variable)
        return row_target(term) ? item.second.as_matrix().n_cols : item.second.as_matrix().n_elem;
    }
    for (const ModelStatement &other : this->model_statements)
      if (!name.empty() && (other.op == "~") && !other.observed && (other.variable == name) && (other.indices.size() == 1) && (other.loops.size() == 1) &&
          is_name_node(other.indices[0], other.loops[0].index))
      {
        double from, to;
        if (this->compile_time_number(other.loops[0].from, from) && this->compile_time_number(other.loops[0].to, to) && (from == 1.0) && (to >= 1.0))
          return size_t(to);
      }
    this->error(own.node, who + ": the dimension (the length of the prior's mean) is known when the model is compiled: a mean that is "
                "numbers, constants or data given in the file, a parameter vector m[d] ~ … for d in 1:D with D a number, or data rows given in the file.");
  }
  void find_conjugate_integrations()
  {
    this->find_conjugate_pairs();
    for (ConjugateIntegration &c : this->conjugate_integrations)
    {
      if (c.nig_mean())
        continue; // (with its variance)
      const std::string &u = c.variable;
      const std::string who = "integrate " + u + " with conjugate";
      std::vector<size_t> own, others;
      for (size_t k = 0; k < this->model_statements.size(); ++k)
      {
        const ModelStatement &st = this->model_statements[k];
        if (st.variable == u)
        {
          if ((st.op != "~") || st.observed)
            this->error(st.node, who + ": " + u + " is given by distribution statements (" + u + " ~ …).");
          own.push_back(k);
        }
        else if (this->statement_parameters(st).count(u))
          others.push_back(k);
      }
      if (own.empty())
        this->error(c.node, who + ": " + u + " has no distribution in the model statements (" + u + " ~ …).");
      if (others.empty())
        this->error(c.node, who + ": nothing reads " + u + ", so there is nothing to integrate.");
      const std::string f = this->model_statements[own[0]].value["function"].as_string();
      for (size_t k : own)
        if (this->model_statements[k].value["function"].as_string() != f)
          this->error(this->model_statements[k].node, who + ": " + u + "'s statements have one distribution.");
      auto reads = [&](const RecipeValue &e, const std::string &name) {
        std::set<std::string> found;
        this->read_parameters(e, found);
        return found.count(name) > 0;
      };
      std::string family = f;
      bool observed_terms = false;
      for (size_t k : others)
        if (this->model_statements[k].observed)
          observed_terms = true;
      if ((f == "dirichlet") && (row_target(this->model_statements[own[0]]) || observed_terms))
      {
        // (step 2b) Dirichlet–categorical components: theta[k, ] ~ dirichlet(beta)
        // in a loop over k (or one vector theta ~ dirichlet(beta)), every term
        // a datum y[i] ~ categorical(theta[c, ]) or a row of counts y[i, ] ~
        // multinom(N, theta[c, ]) (c may read the allocations; N reads no parameter)
        family = "dircat";
        const ModelStatement &first = this->model_statements[own[0]];
        const bool rows = row_target(first);
        const std::string element = rows ? u + "[c, ]" : u;
        for (size_t k : own)
        {
          const ModelStatement &st = this->model_statements[k];
          const bool ok = rows ? (row_target(st) && (st.loops.size() == 1) && is_name_node(st.indices[0], st.loops[0].index))
                               : ((own.size() == 1) && st.loops.empty() && (st.indices.size() == 0));
          if (!ok)
            this->error(st.node, who + ": " + u + "'s rows are written " + u + "[k, ] ~ dirichlet(beta) in a loop over k (or one vector " + u +
                        " ~ dirichlet(beta)).");
          if (reads(st.value, u))
            this->error(st.node, who + ": the concentrations of " + u + " read " + u + ".");
        }
        this->conjugate_categories(first, who);
        for (size_t k : others)
        {
          const ModelStatement &other = this->model_statements[k];
          const RecipeValue &arguments = other.value["arguments"];
          const std::string g = other.value["function"].as_string();
          const RecipeValue* p = NULL;
          bool ok = (other.op == "~") && other.observed;
          CodeContext loops;
          for (const ModelLoop &loop : other.loops)
            loops.indices.insert(loop.index);
          if (ok && (g == "multinom") && (arguments.size() == 2) && !reads(arguments[0], u) &&
              this->parameters_read(arguments[0], loops).empty() && (row_target(other) || other.indices.size() == 0))
            p = &arguments[1];
          else if (ok && (g == "categorical") && (arguments.size() == 1) && (other.indices.size() <= 1))
            p = &arguments[0];
          ok = ok && (p != NULL) && !reads(other.indices, u) &&
               (rows ? (is_row(*p) && is_name_node((*p)["target"], u) && !reads((*p)["indices"][0], u)) : is_name_node(*p, u));
          if (!ok)
            this->error(other.node, who + ": every term reading " + u + " is a datum y[i] ~ categorical(" + element + ") or a row of counts y[i, ] ~ "
                        "multinom(N, " + element + ") (" + (rows ? "c may read the allocations; " : "") + "N reading no parameter) "
                        "(Dirichlet–categorical components, in closed form); this one is not.");
        }
      }
      else if (f == "dirichlet")
      {
        const ModelStatement &st = this->model_statements[own[0]];
        if ((own.size() != 1) || !st.loops.empty() || (st.indices.size() != 0))
          this->error(st.node, who + ": " + u + " ~ dirichlet(alpha), one statement for the whole vector.");
        const RecipeValue &alpha = st.value["arguments"][0];
        if (reads(alpha, u))
          this->error(st.node, who + ": the concentrations of " + u + " read " + u + ".");
        for (size_t k : others)
        {
          const ModelStatement &other = this->model_statements[k];
          const RecipeValue &arguments = other.value["arguments"];
          if ((other.op != "~") || other.observed || (other.value["function"].as_string() != "categorical") ||
              (arguments.size() != 1) || !is_name_node(arguments[0], u))
            this->error(other.node, who + ": every term reading " + u + " is an allocation z[i] ~ categorical(" + u +
                        ") of a parameter (a Dirichlet–categorical pair, in closed form); this one is not.");
          if (reads(alpha, other.variable))
            this->error(st.node, who + ": the concentrations of " + u + " read the allocations " + other.variable + ".");
        }
      }
      else if (f == "norm")
      {
        const ModelLoop* block = NULL;
        for (size_t k : own)
        {
          const ModelStatement &st = this->model_statements[k];
          const ModelLoop* b = this->own_block(st, who, u + "'s elements are written " + u + "[k] ~ norm(m, s) in a loop over k, " + u +
                                                         "[k, d] ~ norm(m, s) in loops over k and d, or " + u + " ~ norm(m, s) for one.");
          if ((k != own[0]) && ((b == NULL) != (block == NULL)))
            this->error(st.node, who + ": " + u + "'s statements all have one index, or all two.");
          block = b;
          if (reads(st.value, u))
            this->error(st.node, who + ": the mean and standard deviation of " + u + " read " + u + ".");
        }
        for (size_t k : others)
        {
          const ModelStatement &other = this->model_statements[k];
          const RecipeValue &arguments = other.value["arguments"];
          bool ok = (other.op == "~") && other.observed && (other.value["function"].as_string() == "norm") && (arguments.size() == 2) &&
                    !reads(arguments[1], u) && !reads(other.indices, u);
          std::string problem;
          if (ok)
          {
            const RecipeValue &mean = arguments[0];
            ok = (is_name_node(mean, u) && (block == NULL)) ||
                 ((kind_of(mean) == "index") && is_name_node(mean["target"], u) && !reads(mean["indices"], u));
            if (ok && !is_name_node(mean, u))
            {
              this->term_block(other, mean["indices"], this->model_statements[own[0]], block, u, problem);
              ok = problem.empty();
            }
          }
          if (!ok)
            this->error(other.node, who + ": every term reading " + u + " is a datum y[i] ~ norm(" + u + (block ? "[c, " + block->index + "]" : "[c]") +
                        ", sd) whose mean is an element of " + u + " (c may read the allocations) and whose standard deviation does not read " + u +
                        " (normal means, in closed form); this one is not" + (problem.empty() ? "" : ": " + problem) + ".");
        }
      }
      else if (f == "mvnorm")
      {
        // (step 2b) multivariate normal means with a known covariance:
        // mu[k, ] ~ mvnorm(m, S0) in a loop over k (or one vector mu ~
        // mvnorm(m, S0)), every term a row of data y[i, ] ~ mvnorm(mu[c, ], S)
        // (c may read the allocations), S the same in every term and reading
        // no loop index (one covariance for all the data)
        const ModelStatement &first = this->model_statements[own[0]];
        const bool rows = row_target(first);
        const std::string element = rows ? u + "[c, ]" : u;
        for (size_t k : own)
        {
          const ModelStatement &st = this->model_statements[k];
          const bool ok = rows ? (row_target(st) && (st.loops.size() == 1) && is_name_node(st.indices[0], st.loops[0].index))
                               : ((own.size() == 1) && st.loops.empty() && (st.indices.size() == 0));
          if (!ok || (st.value["arguments"].size() != 2))
            this->error(st.node, who + ": " + u + "'s rows are written " + u + "[k, ] ~ mvnorm(m, S0) in a loop over k (or one vector " + u +
                        " ~ mvnorm(m, S0)).");
          if (reads(st.value, u))
            this->error(st.node, who + ": the mean and covariance of " + u + " read " + u + ".");
        }
        std::string covariance;
        for (size_t k : others)
        {
          const ModelStatement &other = this->model_statements[k];
          const RecipeValue &arguments = other.value["arguments"];
          bool ok = (other.op == "~") && other.observed && (other.value["function"].as_string() == "mvnorm") && (arguments.size() == 2) &&
                    (row_target(other) || (other.indices.size() == 0)) && !reads(other.indices, u) && !reads(arguments[1], u) &&
                    (rows ? (is_row(arguments[0]) && is_name_node(arguments[0]["target"], u) && !reads(arguments[0]["indices"][0], u))
                          : is_name_node(arguments[0], u));
          for (const ModelLoop &loop : other.loops)
            if (ok && this->reads_name(arguments[1], loop.index))
              ok = false;
          if (ok && !covariance.empty() && (expression_key(arguments[1]) != covariance))
            ok = false;
          if (ok)
            covariance = expression_key(arguments[1]);
          if (!ok)
            this->error(other.node, who + ": every term reading " + u + " is a row of data y[i, ] ~ mvnorm(" + element + ", S)" +
                        (rows ? " (c may read the allocations)" : "") + ", with one covariance S for all of them, reading no loop index "
                        "(multivariate normal means with a known covariance, in closed form); this one is not.");
        }
        this->conjugate_dimension(first, this->model_statements[others[0]], who);
      }
      else if ((f == "beta") || (f == "gamma") || (f == "invgamma"))
      {
        // (T1 stage e) u[k] ~ beta / gamma / invgamma in a loop over k (or a
        // scalar u), every term reading u a datum of the family
        if (c.family == "nig")
        {
          // the variance of a normal–inverse-gamma pair: v[k] ~ invgamma(a,
          // b); mu[k] ~ norm(m, c0*sqrt(v[k])), the same element; data y ~
          // norm(mu[c], c_i*sqrt(v[c])), the same index for both
          const std::string &mu = c.partner;
          std::vector<const ModelStatement*> means;
          for (const ModelStatement &st : this->model_statements)
            if ((st.variable == mu) && !st.observed)
              means.push_back(&st);
          const ModelStatement &vs = this->model_statements[own[0]];
          if ((own.size() != 1) || (means.size() != 1))
            this->error(vs.node, who + ": the normal–inverse-gamma pair " + mu + ", " + u + " has one statement each, " + u +
                        "[k] ~ invgamma(a, b) and " + mu + "[k] ~ norm(m, c0*sqrt(" + u + "[k])), in loops over k (or one each for scalars).");
          const ModelStatement &ms = *means[0];
          auto element_form = [&](const ModelStatement &st, const std::string &name) {
            return this->own_block(st, who, name + "'s elements are written " + name + "[k] ~ … in a loop over k, " + name + "[k, d] ~ … in loops "
                                   "over k and d, or " + name + " ~ … for one.");
          };
          const ModelLoop* block = element_form(vs, u);
          element_form(ms, mu);
          bool same = (vs.loops.size() == ms.loops.size()) && (vs.indices.size() == ms.indices.size());
          // (the same range for each index, in the order of the indices)
          for (size_t j = 0; same && (j < vs.indices.size()); ++j)
          {
            const ModelLoop *a = NULL, *b = NULL;
            for (const ModelLoop &loop : vs.loops) if (is_name_node(vs.indices[j], loop.index)) a = &loop;
            for (const ModelLoop &loop : ms.loops) if (is_name_node(ms.indices[j], loop.index)) b = &loop;
            same = (a != NULL) && (b != NULL) && (expression_key(a->from) == expression_key(b->from)) && (expression_key(a->to) == expression_key(b->to));
          }
          if (!same)
            this->error(ms.node, who + ": " + mu + " and " + u + " have the same elements (loops over the same range).");
          if (reads(vs.value, u) || reads(vs.value, mu))
            this->error(vs.node, who + ": the arguments of " + u + "'s distribution read " + mu + " or " + u + ".");
          const RecipeValue &margs = ms.value["arguments"];
          if (ms.op != "~" || margs.size() != 2 || reads(margs[0], mu) || reads(margs[0], u) || reads(margs[1], mu))
            this->error(ms.node, who + ": " + mu + "'s mean reads neither " + mu + " nor " + u + ", and its standard deviation does not read " + mu + ".");
          {
            double power;
            std::string why;
            bool found = false;
            RecipeValue index;
            std::string key;
            bool ok = this->power_of(margs[1], u, power, why) && (power == 0.5) && this->element_of(margs[1], u, found, index, key) && found &&
                            !reads(with_one(margs[1], u), u) &&
                            (ms.loops.empty() ? index.is_null() : (!index.is_null() && (index.size() == ms.indices.size())));
            // (the same element of u as mu's own: mu[k] reads u[k], mu[k, d] u[k, d])
            for (size_t j = 0; ok && (j < ms.indices.size()); ++j)
              ok = (expression_key(index[j]) == expression_key(ms.indices[j]));
            std::string element;
            for (size_t j = 0; j < ms.indices.size(); ++j)
              element += (j ? ", " : "[") + ms.indices[j]["name"].as_string() + ((j + 1 == ms.indices.size()) ? "]" : "");
            if (!ok)
              this->error(ms.node, who + ": the standard deviation of " + mu + element + " is c0*sqrt(" + u + element + "), c0 not reading " + u + " (the normal–inverse-gamma form; " +
                          "independent priors on a mean and a variance have no closed form)." + (why.empty() ? "" : " Here: " + why + "."));
          }
          for (size_t k : others)
          {
            const ModelStatement &other = this->model_statements[k];
            if (&other == &ms)
              continue;
            const RecipeValue &arguments = other.value["arguments"];
            bool ok = (other.op == "~") && other.observed && (other.value["function"].as_string() == "norm") && (arguments.size() == 2) &&
                      !reads(arguments[0], u) && !reads(arguments[1], mu) && !reads(other.indices, u) && !reads(other.indices, mu);
            RecipeValue mean_index, sd_index;
            if (ok)
            {
              bool found = false;
              std::string key;
              ok = this->element_of(arguments[0], mu, found, mean_index, key) && found &&
                   (is_name_node(arguments[0], mu) || ((kind_of(arguments[0]) == "index") && is_name_node(arguments[0]["target"], mu)));
            }
            if (ok)
            {
              double power;
              std::string why, key;
              bool found = false;
              ok = this->power_of(arguments[1], u, power, why) && (power == 0.5) && this->element_of(arguments[1], u, found, sd_index, key) && found &&
                   !reads(with_one(arguments[1], u), u) && (expression_key(mean_index) == expression_key(sd_index)) &&
                   (mean_index.is_null() ? (block == NULL) : (!reads(mean_index, mu) && !reads(mean_index, u)));
            }
            std::string problem;
            if (ok && !mean_index.is_null())
            {
              this->term_block(other, mean_index, vs, block, u, problem);
              ok = problem.empty();
            }
            const std::string element = block ? "[c, " + block->index + "]" : "[c]";
            if (!ok)
              this->error(other.node, who + ": every term reading " + mu + " or " + u + " is a datum y[i] ~ norm(" + mu + element + ", s*sqrt(" + u +
                          element + ")), the same element of both (c may read the allocations), s not reading " + u + " (a normal–inverse-gamma "
                          "pair, in closed form); this one is not" + (problem.empty() ? "" : ": " + problem) + ".");
          }
          for (const ModelStatement &st : this->model_statements)
            if ((st.op != "<-") && (&st != &ms) && (st.variable != u) && this->statement_parameters(st).count(mu) &&
                (std::find_if(others.begin(), others.end(), [&](size_t k) { return &this->model_statements[k] == &st; }) == others.end()))
              this->error(st.node, who + ": this term reads " + mu + " but not " + u + "; every term reading the mean of a normal–inverse-gamma "
                          "pair is a datum y ~ norm(" + mu + "[c], s*sqrt(" + u + "[c])).");
          for (size_t k = 0; k < this->model_statements.size(); ++k)
            if (this->model_statements[k].variable == mu)
              this->model_statements[k].conjugate = u;
        }
        else
        {
          const ModelLoop* block = NULL;
          for (size_t k : own)
          {
            const ModelStatement &st = this->model_statements[k];
            const ModelLoop* b = this->own_block(st, who, u + "'s elements are written " + u + "[k] ~ " + f + "(a, b) in a loop over k, " + u +
                                                           "[k, d] ~ " + f + "(a, b) in loops over k and d, or " + u + " ~ " + f + "(a, b) for one.");
            if ((k != own[0]) && ((b == NULL) != (block == NULL)))
              this->error(st.node, who + ": " + u + "'s statements all have one index, or all two.");
            block = b;
            if (reads(st.value, u))
              this->error(st.node, who + ": the arguments of " + u + "'s distribution read " + u + ".");
          }
          for (size_t k : others)
          {
            const ModelStatement &other = this->model_statements[k];
            ConjugateTerm term = this->conjugate_term(other, u, f);
            if (term.problem.empty() && !term.index.is_null() && (own.size() == 1) && this->model_statements[own[0]].loops.empty())
              term.problem = u + " is a scalar, so a term reads " + u + " itself";
            if (term.problem.empty() && (block != NULL) && term.index.is_null())
              term.problem = u + " has two indices, so a term reads " + u + "[c, " + block->index + "]";
            if (term.problem.empty() && !term.index.is_null())
              this->term_block(other, term.index, this->model_statements[own[0]], block, u, term.problem);
            if (!term.problem.empty())
              this->error(other.node, who + ": every term reading " + u + " is a datum of " + u + "'s conjugate family; here " + term.problem + ".");
          }
        }
      }
      else
        this->error(this->model_statements[own[0]].node, who + ": " + u + " ~ " + f + "(…) has no closed form here: the families are "
                    "dirichlet (with categorical allocations), norm (the means of normal data with known standard deviations), "
                    "beta (bern and binom data), gamma and invgamma (a rate, scale, precision or variance), a normal mean "
                    "with its inverse-gamma variance integrated together, dirichlet rows (categorical or multinom data) and mvnorm "
                    "rows (multivariate normal data with a known covariance).");
      if (c.family != "nig")
        c.family = family;
      for (size_t k : own)
        this->model_statements[k].conjugate = u;
      for (size_t k : others)
        this->model_statements[k].conjugate = u;
      // the data variables left with no term of their own
      for (size_t k : others)
      {
        const ModelStatement &other = this->model_statements[k];
        if (!other.observed)
          continue;
        bool left = false;
        for (const ModelStatement &st : this->model_statements)
          if ((st.variable == other.variable) && st.conjugate.empty())
            left = true;
        if (!left)
          this->conjugate_emptied.insert(other.variable);
      }
    }
  }

  // (T1 stage e) no term in two closed forms: a term reading two variables
  // integrated separately (other than a normal–inverse-gamma pair) has no
  // closed form (each would be integrated with the other still in the term)
  void check_conjugate_overlap()
  {
    for (const ModelStatement &st : this->model_statements)
    {
      if (st.conjugate.empty() || (st.op == "<-"))
        continue;
      std::set<std::string> found = this->statement_parameters(st);
      if (!st.observed)
        found.insert(st.variable);
      const ConjugateIntegration* own = NULL;
      for (const ConjugateIntegration &c : this->conjugate_integrations)
        if (c.variable == st.conjugate)
          own = &c;
      for (const ConjugateIntegration &c : this->conjugate_integrations)
        if (!c.partition() && found.count(c.variable) && (c.variable != st.conjugate) && ((own == NULL) || (c.variable != own->partner)))
          this->error(st.node, "integrate " + st.conjugate + " with conjugate: this term reads " + st.conjugate + " and " + c.variable +
                      ", integrated separately, which have no closed form together (a normal mean and a variance are integrated together "
                      "only as a normal–inverse-gamma pair, mu[k] ~ norm(m, c0*sqrt(v[k])); independent priors have no closed form).");
    }
  }

  // (T1 stage d) z ~ dirichlet_process(alpha, n) or pitman_yor(alpha, discount,
  // n): z's density as a factor of its own, a grouped plate (items z[1..n],
  // groups the labels 1..n, a constant and a term in the number of labels
  // used), so that a change of one label recomputes two groups
  void find_partition_priors()
  {
    for (size_t k = 0; k < this->model_statements.size(); ++k)
    {
      ModelStatement &st = this->model_statements[k];
      if (st.op != "~")
        continue;
      const std::string f = st.value["function"].as_string();
      if ((f != "dirichlet_process") && (f != "pitman_yor"))
        continue;
      const std::string &z = st.variable;
      const std::string who = z + " ~ " + f + "(…)";
      if (st.observed)
        this->error(st.node, who + ": a partition prior on data (an observed partition) is not available yet.");
      if (!st.loops.empty() || (st.indices.size() != 0))
        this->error(st.node, who + ": one statement for the whole vector of labels (" + z + " ~ " + f + "(…, n)), not in a loop.");
      const RecipeValue &arguments = st.value["arguments"];
      const size_t expected = (f == "pitman_yor") ? 3 : 2;
      if (arguments.size() != expected)
        this->error(st.node, (f == "pitman_yor") ? who + ": pitman_yor(alpha, discount, n) takes the concentration, the discount and the number of points."
                                                 : who + ": dirichlet_process(alpha, n) takes the concentration and the number of points.");
      double n = 0.0;
      if (!this->compile_time_number(arguments[expected - 1], n) || (n < 1.0) || (n != std::floor(n)))
        this->error(st.node, who + ": the number of points is a whole number known when compiling (a number, or a constant).");
      for (size_t a = 0; a + 1 < expected; ++a)
      {
        std::set<std::string> found;
        this->read_parameters(arguments[a], found);
        if (found.count(z))
          this->error(st.node, who + ": the concentration and discount do not read " + z + ".");
        double value;
        if (this->compile_time_number(arguments[a], value))
        {
          if ((a == 1) && !((value >= 0.0) && (value < 1.0)))
            this->error(arguments[a], who + ": the discount is in [0, 1).");
        }
      }
      if ((f == "pitman_yor") || (f == "dirichlet_process"))
      {
        double alpha, d = 0.0;
        if (this->compile_time_number(arguments[0], alpha) && ((f == "dirichlet_process") || this->compile_time_number(arguments[1], d)) &&
            !(alpha > -d))
          this->error(arguments[0], who + ": the concentration is above minus the discount (above 0 for the Dirichlet process).");
      }
      for (const ModelStatement &other : this->model_statements)
        if ((&other != &st) && (other.variable == z))
          this->error(other.node, who + ": " + z + " has one statement, its partition prior.");
      // the items: z[ilike_partition_i] for ilike_partition_i in 1..n
      ModelStatement item = st;
      RecipeValue index = RecipeValue::list();
      index.push_back(RecipeValue("name"), "expression");
      index.push_back(RecipeValue("ilike_partition_i"), "name");
      index.push_back(RecipeValue(""), "namespace");
      index = positioned(index, st.node);
      item.indices = RecipeValue::list();
      item.indices.push_back(index);
      ModelLoop loop;
      loop.index = "ilike_partition_i";
      loop.from = number_element(1.0, st.node);
      loop.to = number_element(n, st.node);
      item.loops.push_back(loop);
      item.conjugate = z;
      {
        // (an element's target: the item's distribution is read only for
        // that, and for what it reads, its arguments)
        RecipeValue call = RecipeValue::list();
        call.push_back(RecipeValue("call"), "expression");
        call.push_back(RecipeValue("categorical"), "function");
        call.push_back(RecipeValue(""), "namespace");
        call.push_back(st.value["arguments"], "arguments");
        item.value = positioned(call, st.node);
      }
      this->partition_items.push_back(item);
      st.conjugate = z;
      this->factor_entries.push_back(RecipeValue::list());
      this->factor_numbers[z] = this->factor_entries.size();
      this->conjugate_integrations.push_back({z, st.node, "pitman_yor"});
    }
  }

  // --- (C390, C391) the closed forms' factors -----------------------------
  //
  // Each closed form is Σ_groups g_k(S_k) + c: the items (the data reading a
  // normal u, the allocations of a Dirichlet u) each give a label and additive
  // statistics, S_k is the sum over the items labelled k, and g_k reads S_k
  // and group k's hyperparameters. The factor is generated as a function of
  // the whole (used when plates are off) and as a grouped plate (C391), whose
  // outputs keep each group's members and recompute only the groups a change
  // touches.

  // (step 2a) an input of a family's formula read from the model: its
  // expression (in its context, after alias), or a vector's name whose
  // element ilike_k − 1 (each: every element) the input is
  struct ClosedFormInput
  {
    RecipeValue expression;
    CodeContext context;
    std::string alias;
    size_t position = 0;
    std::string vector_name;
    bool every = false;
    std::string element; // (step 2b) the vector's element, 0-based (empty: ilike_k − 1)
  };
  // (step 2a) one of a closed form's pieces (an item, a group, the constant,
  // the count term): setup (in its loops, with ilike_S, ilike_n or ilike_J
  // and ilike_K as needed: the validity checks, then double ilike_x[width]),
  // call (the family's template, with @x for the inputs and, for an item, @s
  // for the statistics), the inputs read from the model; empty call: no
  // formula (an item whose statistics read no parameter, set by setup)
  struct ClosedFormPiece
  {
    std::string setup, call;
    size_t width = 0;
    std::vector<ClosedFormInput> inputs;
    std::string empty; // (a group) the condition under which its value is 0
    bool fixed = true; // (an item with no call) its statistics read no parameter
    bool sparse = false; // (step 2b) the gradient asks only for the inputs' partials (and ∂g/∂S when items need them)
    // (step 2b, item 1) u[k, d]: the piece runs in a loop over its block index
    // d (from block_from, block_count values), each d's statistics block_width
    // long, side by side (the item a datum's row, the group a row of u)
    std::string block_index;
    long block_from = 0;
    size_t block_count = 0, block_width = 0;
    bool blocked() const { return !block_index.empty(); }
    std::string block_loop() const
    {
      return "for (int " + block_index + " = " + std::to_string(block_from) + "; " + block_index + " <= " +
             std::to_string(block_from + long(block_count) - 1) + "; ++" + block_index + ")\n";
    }
    std::string block_offset() const
    {
      return "(size_t)(" + block_index + " - " + std::to_string(block_from) + ")*" + std::to_string(block_width);
    }
  };

  struct ClosedForm
  {
    std::vector<const ModelStatement*> groups, items; // u's statements, and the terms reading u
    size_t statistics = 0;
    // the code of an item (in its loops: sets ilike_label and ilike_s[…]) and
    // of a group (in its loops, with ilike_k its label: returns g_k from ilike_S[…])
    std::vector<std::string> item_code, group_code;
    std::vector<std::string> group_label; // a group's label, in its loops
    std::vector<std::string> item_reads, group_reads; // what each reads (ilike_model_read calls), in its loops
    std::string constant_code;  // c, from ilike_n (the number of items); empty: none
    std::string constant_reads;
    std::string size_code;      // (Dirichlet) K, in the structure's context
    // (T1 stage d) a term in the number J of labels used, from ilike_J and
    // ilike_K (the number of labels); empty: none
    std::string count_code;
    std::string count_reads;
    // (T1 stage e) the statements whose hyperparameters a group also reads
    // (a normal–inverse-gamma pair's mean)
    std::vector<const ModelStatement*> hyper;
    // (step 2a) the same as pieces, for the gradient (the code above is made from them)
    std::vector<ClosedFormPiece> item_pieces, group_pieces;
    ClosedFormPiece constant_piece, count_piece;
    // (step 2b, item 1) the items' and groups' statements with their block's
    // loop removed (the loops of an item or a group; the same statements when
    // not blocked)
    std::vector<ModelStatement> item_outer, group_outer;
  };

  static std::string closed_form_call(const std::string &call, const std::string &x, const std::string &s = "")
  {
    std::string out = call;
    for (size_t at = out.find("@x"); at != std::string::npos; at = out.find("@x", at + x.size()))
      out.replace(at, 2, x);
    for (size_t at = out.find("@s"); at != std::string::npos; at = out.find("@s", at + s.size()))
      out.replace(at, 2, s);
    return out;
  }
  // the value code of a group, the constant or the count term, from its piece
  static std::string closed_form_value(const ClosedFormPiece &piece)
  {
    const std::string plain = (piece.empty.empty() ? std::string() : "if (" + piece.empty + ") return 0.0;\n") + piece.setup +
                              "return " + closed_form_call(piece.call, "ilike_x") + ";\n";
    if (!piece.blocked())
      return plain;
    // (step 2b) Σ_d g(S_kd, h_kd): each block's statistics in turn
    return "double ilike_v = 0.0;\nconst double* const ilike_S_all = ilike_S;\n" + piece.block_loop() +
           "{\n  const double* ilike_S = ilike_S_all + " + piece.block_offset() + ";\n"
           "  ilike_v += [&]() -> double {\n" + indented_code(indented_code(plain)) + "  }();\n}\nreturn ilike_v;\n";
  }
  // the value code of an item (sets ilike_label and ilike_s)
  // (C412) a pass over the items with each lookup of a variable by name
  // (parameters["v"], data["v"]) done once, before it: a reference to the
  // matrix, which stays valid since the parameters and data are const in
  // these functions. Each lookup is a search of a map by string, which on
  // a pass over n items cost more than the items' arithmetic.
  static std::string hoist_lookups(const std::string &code, const std::string &prefix)
  {
    std::string out = code, declarations;
    std::map<std::string, std::string> names;
    const char* patterns[] = {"static_cast<const Parameters&>(parameters)[\"", "parameters[\"", "data[\""};
    for (const char* pattern : patterns)
    {
      const std::string open(pattern);
      for (size_t at = out.find(open); at != std::string::npos; at = out.find(open, at))
      {
        // (not the tail of a longer name, e.g. ilike_parameters[")
        if ((at > 0) && (std::isalnum((unsigned char)out[at - 1]) || (out[at - 1] == '_')))
        {
          at += open.size();
          continue;
        }
        const size_t close = out.find("\"]", at + open.size());
        if (close == std::string::npos)
          break;
        const std::string lookup = out.substr(at, close + 2 - at);
        auto found = names.find(lookup);
        if (found == names.end())
        {
          const std::string name = prefix + std::to_string(names.size());
          found = names.insert(std::make_pair(lookup, name)).first;
          declarations += "const arma::mat &" + name + " = " + lookup + ";\n";
        }
        out.replace(at, lookup.size(), found->second);
        at += found->second.size();
      }
    }
    return declarations + out;
  }
  static std::string closed_form_item_value(const ClosedFormPiece &piece)
  {
    const std::string plain = piece.setup + (piece.call.empty() ? std::string() : closed_form_call(piece.call, "ilike_x", "ilike_s") + ";\n");
    if (!piece.blocked())
      return plain;
    // (step 2b) the datum's row: each d's statistics in its block
    return "{\n  double* const ilike_s_all = ilike_s;\n" + indented_code(piece.block_loop()) +
           "  {\n    double* ilike_s = ilike_s_all + " + piece.block_offset() + ";\n" + indented_code(indented_code(plain)) + "  }\n}\n";
  }
  static std::string packed(const std::vector<std::string> &values)
  {
    std::string out = "double ilike_x[" + std::to_string(values.size()) + "] = {";
    for (size_t k = 0; k < values.size(); ++k)
      out += (k ? ", " : "") + values[k];
    return out + "};\n";
  }

  // the item and group code of u's closed form
  ClosedForm closed_form(const ConjugateIntegration &c)
  {
    const std::string &u = c.variable;
    ClosedForm form;
    for (const ModelStatement &st : this->model_statements)
      if (st.conjugate == u)
        (st.variable == u ? form.groups : form.items).push_back(&st);
    auto context_of = [](const ModelStatement &st, bool prior) {
      CodeContext context;
      context.prior = prior;
      for (const ModelLoop &loop : st.loops)
        context.indices.insert(loop.index);
      return context;
    };
    auto input = [](const RecipeValue &expression, const CodeContext &context, size_t position, const std::string &alias = "") {
      ClosedFormInput in;
      in.expression = expression;
      in.context = context;
      in.position = position;
      in.alias = alias;
      return in;
    };
    // (step 2b, item 1) a piece of u[k, d] in a loop over d (index_node, the
    // name of one of st's loops: its block), each d's statistics
    // form.statistics long; and what it reads, in that loop
    auto block = [&](ClosedFormPiece &piece, const ModelStatement &st, const RecipeValue &index_node) {
      const std::string name = index_node["name"].as_string();
      for (const ModelLoop &loop : st.loops)
        if (loop.index == name)
        {
          double from, to;
          this->block_range(st, loop, "integrate " + u + " with conjugate", from, to);
          piece.block_index = name;
          piece.block_from = long(from);
          piece.block_count = size_t(to - from + 1.0);
          piece.block_width = form.statistics;
        }
    };
    auto block_reads = [](const ClosedFormPiece &piece, const std::string &reads) {
      return (piece.blocked() && !reads.empty()) ? piece.block_loop() + "{\n" + indented_code(reads) + "}\n" : reads;
    };
    // (the code made from the pieces)
    auto finish = [&]() {
      // (step 2b) the statements without their blocks' loops, and the
      // statistics of all the blocks
      size_t blocked = 0, count = 0;
      long from = 0;
      auto outer = [&](const ModelStatement &st, const ClosedFormPiece &piece) {
        ModelStatement o = st;
        if (piece.blocked())
        {
          if ((blocked > 0) && ((piece.block_count != count) || (piece.block_from != from)))
            this->error(st.node, "integrate " + u + " with conjugate: the second indices of " + u + " and of the terms reading it run over one range.");
          count = piece.block_count;
          from = piece.block_from;
          ++blocked;
          o.loops.erase(std::remove_if(o.loops.begin(), o.loops.end(), [&](const ModelLoop &loop) { return loop.index == piece.block_index; }),
                        o.loops.end());
        }
        return o;
      };
      for (size_t s = 0; s < form.items.size(); ++s)
        form.item_outer.push_back(outer(*form.items[s], form.item_pieces[s]));
      for (size_t s = 0; s < form.groups.size(); ++s)
        form.group_outer.push_back(outer(*form.groups[s], form.group_pieces[s]));
      if ((blocked > 0) && (blocked != form.items.size() + form.groups.size()))
        this->error(form.groups[0]->node, "integrate " + u + " with conjugate: " + u + " and every term reading it have two indices, or none does.");
      if (blocked > 0)
        form.statistics *= count;
      for (const ClosedFormPiece &piece : form.item_pieces)
        form.item_code.push_back(closed_form_item_value(piece));
      for (const ClosedFormPiece &piece : form.group_pieces)
        form.group_code.push_back(closed_form_value(piece));
      if (!form.constant_piece.call.empty())
        form.constant_code = closed_form_value(form.constant_piece);
      if (!form.count_piece.call.empty())
        form.count_code = closed_form_value(form.count_piece);
    };
    if (c.partition())
    {
      // (T1 stage d) items: z[i] (label z[i], statistic 1); groups: the labels
      // 1..n, g(n_b) = log Γ(n_b − d) − log Γ(1 − d) (0 when empty); the
      // constant log Γ(α + 1) − log Γ(α + n); the term in J:
      // Σ_{j<J} log(α + j d) − log n!/(n − J)! (the uniform choice of labels)
      form.items.clear();
      for (const ModelStatement &item : this->partition_items)
        if (item.variable == u)
          form.items.push_back(&item);
      const ModelStatement &own = *form.groups[0];
      const RecipeValue &arguments = own.value["arguments"];
      const bool py = (own.value["function"].as_string() == "pitman_yor");
      CodeContext context;
      context.prior = true;
      const std::string alpha = this->scalar_code(arguments[0], context);
      const std::string discount = py ? this->scalar_code(arguments[1], context) : std::string("0.0");
      const std::string reads = this->reads_code(arguments[0], context, false) + (py ? this->reads_code(arguments[1], context, false) : std::string());
      form.statistics = 1;
      {
        const ModelStatement &item = *form.items[0];
        CodeContext item_context = context_of(item, true);
        ClosedFormPiece piece;
        piece.setup = "ilike_label = " + this->target_code(item, item_context, false) + ";\nilike_s[0] = 1.0;\n";
        form.item_pieces.push_back(piece);
        form.item_reads.push_back(this->read_code(u, this->index_code(item.indices[0], item_context), "0"));
      }
      form.size_code = "(double)(" + this->scalar_code(arguments[arguments.size() - 1], context) + ")";
      form.group_label.push_back("(double)ilike_k");
      {
        ClosedFormPiece piece;
        piece.empty = "ilike_S[0] == 0.0";
        piece.setup = "const double ilike_d = " + discount + ";\n"
                      "if (!((ilike_d >= 0.0) && (ilike_d < 1.0))) throw ilike_model_outside(\"a discount outside [0, 1)\");\n" +
                      packed({"ilike_S[0]", "ilike_d"});
        piece.call = "ilike::conjugate_partition_group(@x)";
        piece.width = 2;
        if (py)
          piece.inputs.push_back(input(arguments[1], context, 1));
        form.group_pieces.push_back(piece);
      }
      form.group_reads.push_back(py ? this->reads_code(arguments[1], context, false) : std::string());
      const std::string checked = "const double ilike_a = " + alpha + ", ilike_d = " + discount + ";\n"
                                  "if (!(ilike_a > -ilike_d)) throw ilike_model_outside(\"a concentration not above minus the discount\");\n";
      form.constant_piece.setup = checked + packed({"ilike_a"});
      form.constant_piece.call = "ilike::conjugate_partition_constant(@x, ilike_n)";
      form.constant_piece.width = 1;
      form.constant_piece.inputs.push_back(input(arguments[0], context, 0));
      form.constant_reads = reads;
      form.count_piece.setup = "const double ilike_a = " + alpha + ", ilike_d = " + discount + ";\n" + packed({"ilike_a", "ilike_d"});
      form.count_piece.call = "ilike::conjugate_partition_count(@x, ilike_J, ilike_K)";
      form.count_piece.width = 2;
      form.count_piece.inputs.push_back(input(arguments[0], context, 0));
      if (py)
        form.count_piece.inputs.push_back(input(arguments[1], context, 1));
      form.count_reads = reads;
      finish();
      return form;
    }
    if ((c.family == "beta") || (c.family == "gamma") || (c.family == "invgamma"))
    {
      // (T1 stage e) beta: statistics successes, failures, log C(m, y), 1;
      // g = log B(a + S, b + F) − log B(a, b) + C. gamma and invgamma: each
      // datum's density is exp(C) w^A e^{−B w} in the rate or precision w
      // (u, or 1/v); statistics A, B, C, 1; g = a log b − log Γ(a) +
      // log Γ(a + A) − (a + A) log(b + B) + C
      const bool beta = (c.family == "beta");
      form.statistics = 4;
      for (const ModelStatement* st : form.items)
      {
        CodeContext context = context_of(*st, false);
        ConjugateTerm term = this->conjugate_term(*st, u, c.family);
        const RecipeValue &arguments = st->value["arguments"];
        const std::string label = term.index.is_null() ? std::string("1.0") : this->scalar_code(term.index[0], context);
        ClosedFormPiece piece;
        std::string body = "ilike_label = " + label + ";\nconst double ilike_y = " + this->target_code(*st, context, false) + ";\n";
        const std::string &f = term.function;
        if (beta)
        {
          if (f == "bern")
            body += "if (!((ilike_y == 0.0) || (ilike_y == 1.0))) throw ilike_model_outside(\"a Bernoulli datum other than 0 or 1\");\n"
                    "ilike_s[0] = ilike_y; ilike_s[1] = 1.0 - ilike_y; ilike_s[2] = 0.0; ilike_s[3] = 1.0;\n";
          else
          {
            body += "const double ilike_m = " + this->scalar_code(arguments[0], context) + ";\n"
                    "if (!((ilike_y >= 0.0) && (ilike_y <= ilike_m) && (ilike_y == std::floor(ilike_y)) && (ilike_m == std::floor(ilike_m)))) "
                    "throw ilike_model_outside(\"a binomial datum outside 0, ..., m\");\n"
                    "ilike_s[0] = ilike_y; ilike_s[1] = ilike_m - ilike_y;\n"
                    "ilike_s[2] = std::lgamma(ilike_m + 1.0) - std::lgamma(ilike_y + 1.0) - std::lgamma(ilike_m - ilike_y + 1.0); ilike_s[3] = 1.0;\n";
            piece.fixed = this->parameters_read(arguments[0], context).empty();
          }
          piece.setup = body;
        }
        else
        {
          body += "const double ilike_c = " + this->scalar_code(term.coefficient, context) + ";\n"
                  "if (!(ilike_c > 0.0)) throw ilike_model_outside(\"a coefficient of the rate or scale that is not positive\");\n";
          piece.inputs.push_back(input(term.coefficient, context, 1));
          if (f == "pois")
          {
            body += "if (!((ilike_y >= 0.0) && (ilike_y == std::floor(ilike_y)))) throw ilike_model_outside(\"a Poisson datum that is not a count\");\n" +
                    packed({"ilike_y", "ilike_c"});
            piece.call = "ilike::conjugate_pois_item(@x, @s)";
            piece.width = 2;
          }
          else if (f == "exp")
          {
            body += "if (!(ilike_y >= 0.0)) throw ilike_model_outside(\"a negative exponential datum\");\n" + packed({"ilike_y", "ilike_c"});
            piece.call = "ilike::conjugate_exp_item(@x, @s)";
            piece.width = 2;
          }
          else if (f == "gamma")
          {
            body += "const double ilike_shape = " + this->scalar_code(arguments[0], context) + ";\n"
                    "if (!((ilike_y > 0.0) && (ilike_shape > 0.0))) throw ilike_model_outside(\"a gamma datum or shape that is not positive\");\n" +
                    packed({"ilike_y", "ilike_c", "ilike_shape"});
            piece.call = "ilike::conjugate_gamma_item(@x, @s)";
            piece.width = 3;
            piece.inputs.push_back(input(arguments[0], context, 2));
          }
          else
          {
            const bool lnorm = (f == "lnorm");
            if (lnorm)
              body += "if (!(ilike_y > 0.0)) throw ilike_model_outside(\"a lognormal datum that is not positive\");\n";
            body += "const double ilike_location = " + this->scalar_code(arguments[0], context) + ";\n" +
                    packed({lnorm ? "std::log(ilike_y)" : "ilike_y", "ilike_c", "ilike_location"});
            piece.call = lnorm ? "ilike::conjugate_lnorm_scale_item(@x, @s)" : "ilike::conjugate_norm_scale_item(@x, @s)";
            piece.width = 3;
            piece.inputs.push_back(input(arguments[0], context, 2));
          }
          piece.setup = body;
        }
        if (!term.index.is_null() && (term.index.size() == 2))
          block(piece, *st, term.index[1]);
        form.item_pieces.push_back(piece);
        std::string reads = beta ? std::string() : this->reads_code(term.coefficient, context, false);
        for (size_t k = 0; k < arguments.size(); ++k)
          if (k != term.which)
            reads += this->reads_code(arguments[k], context, false);
        if (!term.index.is_null())
          reads += this->reads_code(term.index[0], context, false);
        for (size_t k = 0; k < st->indices.size(); ++k)
          reads += this->reads_code(st->indices[k], context, false);
        form.item_reads.push_back(block_reads(piece, reads));
      }
      for (const ModelStatement* st : form.groups)
      {
        CodeContext context = context_of(*st, true);
        const RecipeValue &arguments = st->value["arguments"];
        form.group_label.push_back((st->indices.size() == 0) ? std::string("1.0") : this->scalar_code(st->indices[0], context));
        ClosedFormPiece piece;
        piece.empty = "ilike_S[3] == 0.0";
        piece.setup = "const double ilike_a = " + this->scalar_code(arguments[0], context) + ", ilike_b = " + this->scalar_code(arguments[1], context) + ";\n"
                      "if (!((ilike_a > 0.0) && (ilike_b > 0.0))) throw ilike_model_outside(\"a hyperparameter that is not positive\");\n" +
                      packed({"ilike_S[0]", "ilike_S[1]", "ilike_S[2]", "ilike_S[3]", "ilike_a", "ilike_b"});
        piece.call = beta ? "ilike::conjugate_beta_group(@x)" : "ilike::conjugate_gamma_group(@x)";
        piece.width = 6;
        piece.inputs.push_back(input(arguments[0], context, 4));
        piece.inputs.push_back(input(arguments[1], context, 5));
        if (st->indices.size() == 2)
          block(piece, *st, st->indices[1]);
        form.group_pieces.push_back(piece);
        form.group_reads.push_back(block_reads(piece, this->reads_code(arguments[0], context, false) + this->reads_code(arguments[1], context, false)));
      }
      finish();
      return form;
    }
    if (c.family == "mvnorm")
    {
      // (step 2b) items the data rows (statistics 1, y, the upper triangle of
      // y y', by columns); groups the rows of u, g as conjugate_mvnorm_group
      const ModelStatement &first = *form.groups[0];
      const size_t D = this->conjugate_dimension(first, *form.items[0], "integrate " + u + " with conjugate");
      const size_t Q = D*(D + 1)/2;
      const std::string ds = std::to_string(D);
      form.statistics = 1 + D + Q;
      for (const ModelStatement* st : form.items)
      {
        CodeContext context = context_of(*st, false);
        const RecipeValue &mean = st->value["arguments"][0];
        ClosedFormPiece piece;
        piece.setup = "ilike_label = " + (is_row(mean) ? this->scalar_code(mean["indices"][0], context) : std::string("1.0")) + ";\n"
                      "const arma::mat ilike_y = " + this->target_code(*st, context, false) + ";\n"
                      "if (ilike_y.n_elem != " + ds + ") Rcpp::stop(\"integrate " + u + " with conjugate: a row of data with \" + std::to_string(ilike_y.n_elem) + "
                      "\" element(s), for dimension " + ds + ".\");\n"
                      "ilike_s[0] = 1.0;\n"
                      "for (size_t ilike_j = 0; ilike_j < " + ds + "; ++ilike_j)\n{\n"
                      "  ilike_s[1 + ilike_j] = ilike_y(ilike_j);\n"
                      "  for (size_t ilike_i = 0; ilike_i <= ilike_j; ++ilike_i) ilike_s[" + std::to_string(1 + D) + " + ilike_j*(ilike_j + 1)/2 + ilike_i] = ilike_y(ilike_i)*ilike_y(ilike_j);\n}\n";
        form.item_pieces.push_back(piece);
        std::string reads = is_row(mean) ? this->reads_code(mean["indices"][0], context, false) : std::string();
        for (size_t k = 0; k < st->indices.size(); ++k)
          if (kind_of(st->indices[k]) != "empty")
            reads += this->reads_code(st->indices[k], context, false);
        form.item_reads.push_back(reads);
      }
      const RecipeValue &sigma = form.items[0]->value["arguments"][1];
      for (const ModelStatement* st : form.groups)
      {
        CodeContext context = context_of(*st, true);
        CodeContext data_context = context_of(*st, false);
        const RecipeValue &m = st->value["arguments"][0];
        const RecipeValue &s0 = st->value["arguments"][1];
        form.group_label.push_back(row_target(*st) ? this->scalar_code(st->indices[0], context) : std::string("1.0"));
        ClosedFormPiece piece;
        piece.empty = "ilike_S[0] == 0.0";
        auto covariance_check = [&](const std::string &name, const std::string &what) {
          return "if ((" + name + ".n_rows != " + ds + ") || (" + name + ".n_cols != " + ds + ")) Rcpp::stop(\"integrate " + u + " with conjugate: " + what +
                 " is not " + ds + " x " + ds + ".\");\n"
                 "{\n  arma::mat ilike_l;\n  if (!arma::approx_equal(" + name + ", " + name + ".t(), \"absdiff\", 1e-12*(1.0 + arma::abs(" + name + ").max())) || "
                 "!arma::chol(ilike_l, " + name + ")) throw ilike_model_outside(\"" + what + " that is not symmetric positive definite\");\n}\n";
        };
        const size_t W = 1 + D + Q + D + 2*D*D;
        piece.setup = "const arma::colvec ilike_m = arma::colvec(arma::vectorise(" + this->matrix_code(m, context) + "));\n"
                      "if (ilike_m.n_elem != " + ds + ") Rcpp::stop(\"integrate " + u + " with conjugate: a prior mean of \" + std::to_string(ilike_m.n_elem) + "
                      "\" element(s), for dimension " + ds + ".\");\n"
                      "const arma::mat ilike_S0 = " + this->matrix_code(s0, context) + ";\n" + covariance_check("ilike_S0", "a prior covariance") +
                      "const arma::mat ilike_Sigma = " + this->matrix_code(sigma, data_context) + ";\n" + covariance_check("ilike_Sigma", "a covariance of the data") +
                      "double ilike_x[" + std::to_string(W) + "];\n"
                      "for (size_t ilike_j = 0; ilike_j < " + std::to_string(1 + D + Q) + "; ++ilike_j) ilike_x[ilike_j] = ilike_S[ilike_j];\n"
                      "for (size_t ilike_j = 0; ilike_j < " + ds + "; ++ilike_j) ilike_x[" + std::to_string(1 + D + Q) + " + ilike_j] = ilike_m(ilike_j);\n"
                      "for (size_t ilike_j = 0; ilike_j < " + std::to_string(D*D) + "; ++ilike_j)\n{\n"
                      "  ilike_x[" + std::to_string(1 + D + Q + D) + " + ilike_j] = ilike_S0(ilike_j);\n"
                      "  ilike_x[" + std::to_string(1 + D + Q + D + D*D) + " + ilike_j] = ilike_Sigma(ilike_j);\n}\n";
        piece.call = "ilike::conjugate_mvnorm_group(@x, " + ds + ")";
        piece.width = W;
        piece.sparse = true;
        // (the gradient: through the elements of a parameter vector or matrix
        // given by name; another expression reading parameters gives none)
        auto vector_inputs = [&](const RecipeValue &e, const CodeContext &in_context, size_t start, size_t count) {
          if (this->parameters_read(e, in_context).empty())
            return;
          const bool parameter = (kind_of(e) == "name") && e["namespace"].as_string().empty() && !this->data_names.count(e["name"].as_string()) &&
                                 !this->constant_names.count(e["name"].as_string()) && !this->is_deterministic(e["name"].as_string());
          for (size_t j = 0; j < count; ++j)
          {
            ClosedFormInput in;
            in.position = start + j;
            in.vector_name = parameter ? e["name"].as_string() : std::string();
            in.element = std::to_string(j);
            piece.inputs.push_back(in);
          }
        };
        vector_inputs(m, context, 1 + D + Q, D);
        vector_inputs(s0, context, 1 + D + Q + D, D*D);
        vector_inputs(sigma, data_context, 1 + D + Q + D + D*D, D*D);
        form.group_pieces.push_back(piece);
        form.group_reads.push_back(this->reads_code(m, context, true) + this->reads_code(s0, context, true) + this->reads_code(sigma, data_context, true));
      }
      finish();
      return form;
    }
    if (c.family == "dircat")
    {
      // (step 2b) Dirichlet–categorical components: items the data (a
      // category y: its indicator; a row of counts y ~ multinom(N, ·): the
      // counts and log N!/Π y_c!), statistics the counts per category, Σ log
      // coefficients and the number of items; groups the rows of u, g as
      // conjugate_dircat_group
      const ModelStatement &first = *form.groups[0];
      const size_t C = this->conjugate_categories(first, "integrate " + u + " with conjugate");
      const std::string cs = std::to_string(C);
      form.statistics = C + 2;
      for (const ModelStatement* st : form.items)
      {
        CodeContext context = context_of(*st, false);
        const RecipeValue &arguments = st->value["arguments"];
        const bool multinom = (st->value["function"].as_string() == "multinom");
        const RecipeValue &p = arguments[multinom ? 1 : 0];
        const std::string label = is_row(p) ? this->scalar_code(p["indices"][0], context) : std::string("1.0");
        ClosedFormPiece piece;
        std::string body = "ilike_label = " + label + ";\nfor (size_t ilike_j = 0; ilike_j < " + std::to_string(C + 2) + "; ++ilike_j) ilike_s[ilike_j] = 0.0;\n";
        if (!multinom)
          body += "const double ilike_y = " + this->target_code(*st, context, false) + ";\n"
                  "if (!((ilike_y >= 1.0) && (ilike_y <= " + cs + ".0) && (ilike_y == std::floor(ilike_y)))) "
                  "throw ilike_model_outside(\"a categorical datum outside 1, ..., " + cs + "\");\n"
                  "ilike_s[(size_t)ilike_y - 1] = 1.0;\n";
        else
          body += "const arma::mat ilike_y = " + this->target_code(*st, context, false) + ";\n"
                  "const double ilike_N = " + this->scalar_code(arguments[0], context) + ";\n"
                  "if (ilike_y.n_elem != " + cs + ") Rcpp::stop(\"integrate " + u + " with conjugate: a row of counts with \" + std::to_string(ilike_y.n_elem) + "
                  "\" element(s), for " + cs + " categories.\");\n"
                  "double ilike_total = 0.0, ilike_c = std::lgamma(ilike_N + 1.0);\n"
                  "for (arma::uword ilike_j = 0; ilike_j < ilike_y.n_elem; ++ilike_j)\n{\n"
                  "  if (!((ilike_y(ilike_j) >= 0.0) && (ilike_y(ilike_j) == std::floor(ilike_y(ilike_j))))) throw ilike_model_outside(\"a count that is not a whole number\");\n"
                  "  ilike_s[ilike_j] = ilike_y(ilike_j);\n  ilike_total += ilike_y(ilike_j);\n  ilike_c -= std::lgamma(ilike_y(ilike_j) + 1.0);\n}\n"
                  "if (ilike_total != ilike_N) throw ilike_model_outside(\"counts whose total is not the number of trials\");\n"
                  "ilike_s[" + cs + "] = ilike_c;\n";
        body += "ilike_s[" + std::to_string(C + 1) + "] = 1.0;\n";
        piece.setup = body;
        form.item_pieces.push_back(piece);
        std::string reads = multinom ? this->reads_code(arguments[0], context, false) : std::string();
        if (is_row(p))
          reads += this->reads_code(p["indices"][0], context, false);
        for (size_t k = 0; k < st->indices.size(); ++k)
          if (kind_of(st->indices[k]) != "empty")
            reads += this->reads_code(st->indices[k], context, false);
        form.item_reads.push_back(reads);
      }
      for (const ModelStatement* st : form.groups)
      {
        CodeContext context = context_of(*st, true);
        const RecipeValue &beta = st->value["arguments"][0];
        form.group_label.push_back(row_target(*st) ? this->scalar_code(st->indices[0], context) : std::string("1.0"));
        ClosedFormPiece piece;
        piece.empty = "ilike_S[" + std::to_string(C + 1) + "] == 0.0";
        piece.setup = "const arma::colvec ilike_beta = arma::colvec(arma::vectorise(" + this->matrix_code(beta, context) + "));\n"
                      "if (ilike_beta.n_elem != " + cs + ") Rcpp::stop(\"integrate " + u + " with conjugate: \" + std::to_string(ilike_beta.n_elem) + "
                      "\" concentration(s), for " + cs + " categories.\");\n"
                      "if (!(ilike_beta.min() > 0.0)) throw ilike_model_outside(\"a concentration that is not positive\");\n"
                      "double ilike_x[" + std::to_string(2*C + 2) + "];\n"
                      "for (size_t ilike_j = 0; ilike_j < " + std::to_string(C + 2) + "; ++ilike_j) ilike_x[ilike_j] = ilike_S[ilike_j];\n"
                      "for (size_t ilike_j = 0; ilike_j < " + cs + "; ++ilike_j) ilike_x[" + std::to_string(C + 2) + " + ilike_j] = ilike_beta(ilike_j);\n";
        piece.call = "ilike::conjugate_dircat_group(@x, " + cs + ")";
        piece.width = 2*C + 2;
        // (the gradient in the concentrations: through a parameter vector's
        // elements; another expression reading parameters gives none)
        const bool parameter_vector = (kind_of(beta) == "name") && beta["namespace"].as_string().empty() &&
                                      !this->data_names.count(beta["name"].as_string()) && !this->constant_names.count(beta["name"].as_string());
        if (!this->parameters_read(beta, context).empty())
          for (size_t c = 0; c < C; ++c)
          {
            ClosedFormInput in;
            in.position = C + 2 + c;
            in.vector_name = parameter_vector ? beta["name"].as_string() : std::string();
            in.element = std::to_string(c);
            piece.inputs.push_back(in);
          }
        form.group_pieces.push_back(piece);
        form.group_reads.push_back(this->reads_code(beta, context, true));
      }
      finish();
      return form;
    }
    if (c.family == "nig")
    {
      // (T1 stage e) a normal–inverse-gamma pair (mean c.partner, variance
      // u): items the data, statistics as norm's (w = 1/s², w y, w y²,
      // log w − log 2π, 1); one group per element of u, reading the mean's
      // hyperparameters m and c0 (κ0 = 1/c0²): with T = κ0 + Σw, M = (κ0 m +
      // Σw y)/T, Q = κ0 m² + Σw y² − T M²,
      // g = ½Σ(log w − log 2π) + ½ log(κ0/T) + a log b − log Γ(a) +
      //     log Γ(a + n/2) − (a + n/2) log(b + Q/2)
      const std::string &mu = c.partner;
      std::vector<const ModelStatement*> items;
      for (const ModelStatement* st : form.items)
        if (st->variable == mu)
          form.hyper.push_back(st);
        else
          items.push_back(st);
      form.items = items;
      form.statistics = 5;
      for (const ModelStatement* st : form.items)
      {
        CodeContext context = context_of(*st, false);
        const RecipeValue &mean = st->value["arguments"][0];
        const RecipeValue s = with_one(st->value["arguments"][1], u);
        std::string label = is_name_node(mean, mu) ? std::string("1.0") : this->scalar_code(mean["indices"][0], context);
        ClosedFormPiece piece;
        piece.setup = "ilike_label = " + label + ";\n"
                      "const double ilike_y = " + this->target_code(*st, context, false) + ";\n"
                      "const double ilike_c = " + this->scalar_code(s, context) + ";\n"
                      "if (!(ilike_c > 0.0)) throw ilike_model_outside(\"a coefficient of the standard deviation that is not positive\");\n" +
                      packed({"ilike_y", "ilike_c"});
        piece.call = "ilike::conjugate_nig_item(@x, @s)";
        piece.width = 2;
        piece.inputs.push_back(input(s, context, 1));
        if (!is_name_node(mean, mu) && (mean["indices"].size() == 2))
          block(piece, *st, mean["indices"][1]);
        form.item_pieces.push_back(piece);
        std::string reads = this->reads_code(s, context, false);
        if (!is_name_node(mean, mu))
          reads += this->reads_code(mean["indices"][0], context, false);
        for (size_t k = 0; k < st->indices.size(); ++k)
          reads += this->reads_code(st->indices[k], context, false);
        form.item_reads.push_back(block_reads(piece, reads));
      }
      const ModelStatement &ms = *form.hyper[0];
      for (const ModelStatement* st : form.groups)
      {
        CodeContext context = context_of(*st, true);
        CodeContext mean_context = context_of(ms, true);
        // (mu's loop indices named as v's, index by index)
        std::string alias;
        for (size_t j = 0; j < st->indices.size(); ++j)
          if (ms.indices[j]["name"].as_string() != st->indices[j]["name"].as_string())
            alias += "const int " + ms.indices[j]["name"].as_string() + " = " + st->indices[j]["name"].as_string() + "; (void)" +
                     ms.indices[j]["name"].as_string() + ";\n";
        const RecipeValue &arguments = st->value["arguments"];
        const RecipeValue c0 = with_one(ms.value["arguments"][1], u);
        form.group_label.push_back((st->indices.size() == 0) ? std::string("1.0") : this->scalar_code(st->indices[0], context));
        ClosedFormPiece piece;
        piece.empty = "ilike_S[4] == 0.0";
        piece.setup = alias +
                      "const double ilike_a = " + this->scalar_code(arguments[0], context) + ", ilike_b = " + this->scalar_code(arguments[1], context) + ";\n"
                      "if (!((ilike_a > 0.0) && (ilike_b > 0.0))) throw ilike_model_outside(\"a hyperparameter that is not positive\");\n"
                      "const double ilike_m = " + this->scalar_code(ms.value["arguments"][0], mean_context) + ";\n"
                      "const double ilike_c0 = " + this->scalar_code(c0, mean_context) + ";\n"
                      "if (!(ilike_c0 > 0.0)) throw ilike_model_outside(\"a coefficient of the standard deviation that is not positive\");\n" +
                      packed({"ilike_S[0]", "ilike_S[1]", "ilike_S[2]", "ilike_S[3]", "ilike_S[4]", "ilike_a", "ilike_b", "ilike_m", "ilike_c0"});
        piece.call = "ilike::conjugate_nig_group(@x)";
        piece.width = 9;
        piece.inputs.push_back(input(arguments[0], context, 5));
        piece.inputs.push_back(input(arguments[1], context, 6));
        piece.inputs.push_back(input(ms.value["arguments"][0], mean_context, 7, alias));
        piece.inputs.push_back(input(c0, mean_context, 8, alias));
        if (st->indices.size() == 2)
          block(piece, *st, st->indices[1]);
        form.group_pieces.push_back(piece);
        form.group_reads.push_back(block_reads(piece, alias + this->reads_code(arguments[0], context, false) + this->reads_code(arguments[1], context, false) +
                                   this->reads_code(ms.value["arguments"][0], mean_context, false) + this->reads_code(c0, mean_context, false)));
      }
      finish();
      return form;
    }
    if (c.family == "norm")
    {
      // items: a datum's precision τ, τ y, τ y², log τ − log 2π, and 1
      form.statistics = 5;
      for (const ModelStatement* st : form.items)
      {
        CodeContext context = context_of(*st, false);
        const RecipeValue &mean = st->value["arguments"][0];
        const RecipeValue &sd = st->value["arguments"][1];
        std::string label = is_name_node(mean, u) ? std::string("1.0") : this->scalar_code(mean["indices"][0], context);
        ClosedFormPiece piece;
        piece.setup = "ilike_label = " + label + ";\n"
                      "const double ilike_y = " + this->target_code(*st, context, false) + ";\n"
                      "const double ilike_sd = " + this->scalar_code(sd, context) + ";\n"
                      "if (!(ilike_sd > 0.0)) throw ilike_model_outside(\"a standard deviation that is not positive\");\n" +
                      packed({"ilike_y", "ilike_sd"});
        piece.call = "ilike::conjugate_norm_item(@x, @s)";
        piece.width = 2;
        piece.inputs.push_back(input(sd, context, 1));
        if (!is_name_node(mean, u) && (mean["indices"].size() == 2))
          block(piece, *st, mean["indices"][1]);
        form.item_pieces.push_back(piece);
        std::string reads = this->reads_code(sd, context, false);
        if (!is_name_node(mean, u))
          reads += this->reads_code(mean["indices"][0], context, false);
        for (size_t k = 0; k < st->indices.size(); ++k)
          reads += this->reads_code(st->indices[k], context, false);
        form.item_reads.push_back(block_reads(piece, reads));
      }
      // groups: the evidence of the data with mean u[k] ~ N(m, s²)
      for (const ModelStatement* st : form.groups)
      {
        CodeContext context = context_of(*st, true);
        form.group_label.push_back((st->indices.size() == 0) ? std::string("1.0") : this->scalar_code(st->indices[0], context));
        ClosedFormPiece piece;
        piece.empty = "ilike_S[4] == 0.0";
        piece.setup = "const double ilike_m = " + this->scalar_code(st->value["arguments"][0], context) + ";\n"
                      "const double ilike_sd0 = " + this->scalar_code(st->value["arguments"][1], context) + ";\n"
                      "if (!(ilike_sd0 > 0.0)) throw ilike_model_outside(\"a standard deviation that is not positive\");\n" +
                      packed({"ilike_S[0]", "ilike_S[1]", "ilike_S[2]", "ilike_S[3]", "ilike_S[4]", "ilike_m", "ilike_sd0"});
        piece.call = "ilike::conjugate_norm_group(@x)";
        piece.width = 7;
        piece.inputs.push_back(input(st->value["arguments"][0], context, 5));
        piece.inputs.push_back(input(st->value["arguments"][1], context, 6));
        if (st->indices.size() == 2)
          block(piece, *st, st->indices[1]);
        form.group_pieces.push_back(piece);
        form.group_reads.push_back(block_reads(piece, this->reads_code(st->value["arguments"][0], context, false) +
                                   this->reads_code(st->value["arguments"][1], context, false)));
      }
      finish();
      return form;
    }
    // Dirichlet: items are the allocations (label: the allocation, statistic: 1);
    // groups are the components 1, ..., K, with g_k = log Γ(α_k + n_k) − log Γ(α_k),
    // and c = log Γ(Σα) − log Γ(Σα + n)
    form.statistics = 1;
    for (const ModelStatement* st : form.items)
    {
      CodeContext context = context_of(*st, true);
      ClosedFormPiece piece;
      piece.setup = "ilike_label = " + this->target_code(*st, context, false) + ";\nilike_s[0] = 1.0;\n";
      form.item_pieces.push_back(piece);
      std::string reads = (st->indices.size() == 0)
                          ? this->read_code(st->variable, "0", "0")
                          : this->read_code(st->variable, this->index_code(st->indices[0], context),
                                            (st->indices.size() == 2) ? this->index_code(st->indices[1], context) : std::string("0"));
      for (size_t k = 0; k < st->indices.size(); ++k)
        reads += this->reads_code(st->indices[k], context, false);
      form.item_reads.push_back(reads);
    }
    const ModelStatement &own = *form.groups[0];
    const RecipeValue &alpha = own.value["arguments"][0];
    // (the allocations' prior: in the prior's context, with no data)
    CodeContext context;
    context.prior = true;
    std::string alpha_code = "arma::colvec(arma::vectorise(arma::mat(" + this->matrix_code(alpha, context) + ")))";
    // K: the concentrations' length, from numbers, data or constants, or the
    // loop of a parameter vector alpha[k] ~ … (whose bound reads no parameter)
    const bool parameter_vector = (kind_of(alpha) == "name") && alpha["namespace"].as_string().empty() &&
                                  !this->data_names.count(alpha["name"].as_string()) && !this->constant_names.count(alpha["name"].as_string());
    if (!parameter_vector)
      form.size_code = "(double)" + alpha_code + ".n_elem";
    else
    {
      for (const ModelStatement &st : this->model_statements)
        if ((st.op == "~") && !st.observed && (st.variable == alpha["name"].as_string()) && (st.indices.size() == 1) &&
            (st.loops.size() == 1) && is_name_node(st.indices[0], st.loops[0].index) && this->parameters_read(st.loops[0].to, CodeContext()).empty())
          form.size_code = "(double)(" + this->scalar_code(st.loops[0].to, context) + ")";
      if (form.size_code.empty())
        this->error(own.node, "integrate " + u + " with conjugate: the number of components must be known before the parameters "
                    "are: concentrations that are numbers, data or constants, or a vector " + alpha["name"].as_string() + "[k] ~ … in a loop "
                    "for (k in 1:K) with K a number, data or a constant.");
    }
    // (step 2a) the concentrations' gradient: through the parameter vector's
    // elements; concentrations given by another expression reading parameters
    // get none (the factor then has no gradient)
    const bool alpha_reads = !this->parameters_read(alpha, context).empty();
    form.group_label.push_back("(double)ilike_k");
    {
      ClosedFormPiece piece;
      piece.setup = "const arma::colvec ilike_alpha = " + alpha_code + ";\n"
                    "if ((ilike_k < 1) || (ilike_k > (int)ilike_alpha.n_elem)) throw ilike_model_outside(\"a component with no concentration\");\n"
                    "const double ilike_a = ilike_alpha(ilike_k - 1);\n"
                    "if (!(ilike_a > 0.0)) throw ilike_model_outside(\"a concentration that is not positive\");\n" +
                    packed({"ilike_S[0]", "ilike_a"});
      piece.call = "ilike::conjugate_dirichlet_group(@x)";
      piece.width = 2;
      if (alpha_reads)
      {
        ClosedFormInput in;
        in.position = 1;
        in.vector_name = parameter_vector ? alpha["name"].as_string() : std::string();
        piece.inputs.push_back(in);
      }
      form.group_pieces.push_back(piece);
    }
    form.group_reads.push_back(parameter_vector ? this->read_code(alpha["name"].as_string(), "ilike_k - 1", "0") : this->reads_code(alpha, context, false));
    form.constant_piece.setup = "const arma::colvec ilike_alpha = " + alpha_code + ";\n"
                                "if (!(ilike_alpha.min() > 0.0)) throw ilike_model_outside(\"a concentration that is not positive\");\n" +
                                packed({"arma::accu(ilike_alpha)"});
    form.constant_piece.call = "ilike::conjugate_dirichlet_constant(@x, ilike_n)";
    form.constant_piece.width = 1;
    if (alpha_reads)
    {
      ClosedFormInput in;
      in.position = 0;
      in.vector_name = parameter_vector ? alpha["name"].as_string() : std::string();
      in.every = true;
      form.constant_piece.inputs.push_back(in);
    }
    form.constant_reads = parameter_vector ? this->read_code(alpha["name"].as_string(), "-1", "-1") : this->reads_code(alpha, context, false);
    finish();
    return form;
  }

  // (step 2a) the gradient of a closed form F = Σ_k g_k(S_k, h_k) + c + t(J),
  // S_k = Σ_{i in k} s_i(a_i): the items' statistics by label (as the value),
  // then each group's partials ∂g/∂S (kept by label) and ∂g/∂h (chained into
  // the parameters through h's expressions), the constant's and the count
  // term's, then, when an item's inputs read a variable asked for, each item's
  // Σ_j ∂g/∂S_j ∂s_j/∂a (chained through a's expressions). The family's
  // partials come from its template with dual numbers (ilike_conjugate.h).
  template <class LoopsOf, class GroupLoops>
  std::string closed_form_gradient(const ClosedForm &form, const std::string &suffix, bool dirichlet, const std::string &items_pass,
                                   LoopsOf loops_of, GroupLoops group_loops)
  {
    const std::string name = "ilike_model_gradient_" + suffix;
    const size_t S = form.statistics;
    try
    {
      // an input's contribution, its adjoint the code adjoint
      auto chain = [&](const ClosedFormInput &in, const std::string &adjoint) -> std::string {
        // (an alias the input reads is declared by its piece's setup, in the same scope)
        if (!in.expression.is_null())
          return this->gradient_code(in.expression, adjoint, in.context);
        if (in.vector_name.empty())
          throw std::runtime_error("no gradient");
        const std::string find = "ilike_G.find(" + quoted(in.vector_name) + ")";
        return in.every ? "if (arma::mat *ilike_gv = " + find + ") (*ilike_gv) += " + adjoint + ";\n"
                        : "if (arma::mat *ilike_gv = " + find + ") (*ilike_gv)(" + (in.element.empty() ? std::string("ilike_k - 1") : in.element) + ") += " +
                          adjoint + ";\n";
      };
      // a scalar piece's partials and their contributions
      // (step 2b) do the items need ∂g/∂S (some item's statistics read parameters)?
      bool items_need = false;
      for (const ClosedFormPiece &piece : form.item_pieces)
        if (!piece.call.empty() || !piece.fixed)
          items_need = true;
      auto scalar_piece = [&](const ClosedFormPiece &piece) -> std::string {
        if (piece.sparse)
        {
          // only the partials asked for: the inputs', and the statistics' when the items need them
          std::vector<size_t> at;
          if (items_need)
            for (size_t k = 0; k < S && k < piece.width; ++k)
              at.push_back(k);
          for (const ClosedFormInput &in : piece.inputs)
            at.push_back(in.position);
          std::string list;
          for (size_t k = 0; k < at.size(); ++k)
            list += (k ? ", " : "") + std::to_string(at[k]);
          std::string code = piece.setup + "double ilike_dx[" + std::to_string(piece.width) + "];\n"
                             "static const size_t ilike_at[" + std::to_string(std::max<size_t>(at.size(), 1)) + "] = {" + (list.empty() ? std::string("0") : list) + "};\n"
                             "ilike::conjugate_partials_at([&](const ilike::Dual *ilike_xd) { return " + closed_form_call(piece.call, "ilike_xd") +
                             "; }, ilike_x, " + std::to_string(piece.width) + ", ilike_at, " + std::to_string(at.size()) + ", ilike_dx);\n";
          for (const ClosedFormInput &in : piece.inputs)
            code += chain(in, "ilike_dx[" + std::to_string(in.position) + "]");
          return code;
        }
        std::string code = piece.setup + "double ilike_dx[" + std::to_string(piece.width) + "];\n"
                           "ilike::conjugate_partials([&](const ilike::Dual *ilike_xd) { return " + closed_form_call(piece.call, "ilike_xd") +
                           "; }, ilike_x, " + std::to_string(piece.width) + ", ilike_dx);\n";
        for (const ClosedFormInput &in : piece.inputs)
          code += chain(in, "ilike_dx[" + std::to_string(in.position) + "]");
        return code;
      };
      std::string body = "ilike_model_gradients ilike_G(variables, gradients, parameters);\ntry\n{\n";
      std::string inner = items_pass + "std::map<double, std::vector<double>> ilike_adjoint;\nsize_t ilike_used = 0;\n"
                          "const std::vector<double> ilike_none(" + std::to_string(S) + ", 0.0);\n";
      for (size_t s = 0; s < form.groups.size(); ++s)
      {
        const ClosedFormPiece &piece = form.group_pieces[s];
        const std::string own = piece.blocked() ? "ilike_S_all" : "ilike_S";
        std::string group = "auto ilike_f = ilike_by_label.find(" + form.group_label[s] + ");\n"
                            "const double* " + own + " = (ilike_f == ilike_by_label.end()) ? ilike_none.data() : ilike_f->second.data();\n"
                            "if (ilike_f != ilike_by_label.end()) ++ilike_used;\n";
        if (!piece.blocked())
        {
          std::string partials = scalar_piece(piece) +
                                 "if (ilike_f != ilike_by_label.end()) ilike_adjoint[" + form.group_label[s] + "].assign(ilike_dx, ilike_dx + " +
                                 std::to_string(S) + ");\n";
          group += piece.empty.empty() ? partials : "if (!(" + piece.empty + "))\n{\n" + indented_code(partials) + "}\n";
        }
        else
        {
          // (step 2b) each block's partials, kept in its place of the label's adjoint
          std::string partials = scalar_piece(piece) +
                                 "if (ilike_f != ilike_by_label.end()) std::copy(ilike_dx, ilike_dx + " + std::to_string(piece.block_width) +
                                 ", ilike_adjoint[" + form.group_label[s] + "].begin() + " + piece.block_offset() + ");\n";
          group += "if (ilike_f != ilike_by_label.end()) ilike_adjoint[" + form.group_label[s] + "].assign(" + std::to_string(S) + ", 0.0);\n" +
                   piece.block_loop() + "{\n  const double* ilike_S = ilike_S_all + " + piece.block_offset() + ";\n" +
                   indented_code(piece.empty.empty() ? partials : "if (!(" + piece.empty + "))\n{\n" + indented_code(partials) + "}\n") + "}\n";
        }
        inner += group_loops(form.group_outer[s], "{\n" + indented_code(group) + "}\n");
      }
      inner += "if (ilike_used != ilike_by_label.size())\n  throw ilike_model_outside(\"a label with no group\");\n";
      if (!form.constant_piece.call.empty())
        inner += "{\n" + indented_code(scalar_piece(form.constant_piece)) + "}\n";
      if (!form.count_piece.call.empty())
        inner += "{\n  const double ilike_J = (double)ilike_used, ilike_K = " + form.size_code + ";\n" +
                 indented_code(scalar_piece(form.count_piece)) + "}\n";
      // the items whose statistics read parameters
      std::set<std::string> item_reads;
      for (size_t s = 0; s < form.items.size(); ++s)
      {
        const ClosedFormPiece &piece = form.item_pieces[s];
        if (piece.call.empty())
        {
          if (!piece.fixed)
            throw std::runtime_error("no gradient"); // (statistics reading parameters, with no formula)
          continue;
        }
        for (const ClosedFormInput &in : piece.inputs)
        {
          std::set<std::string> found = this->parameters_read(in.expression, in.context);
          item_reads.insert(found.begin(), found.end());
        }
      }
      if (!item_reads.empty())
      {
        std::string guard;
        for (const std::string &r : item_reads)
          guard += (guard.empty() ? "" : " || ") + std::string("ilike_G.find(") + quoted(r) + ")";
        std::string items;
        for (size_t s = 0; s < form.items.size(); ++s)
        {
          const ClosedFormPiece &piece = form.item_pieces[s];
          if (piece.call.empty() || piece.inputs.empty())
            continue;
          // (step 2b) a blocked item: each d's statistics against its block of the adjoint
          const size_t width = piece.blocked() ? piece.block_width : S;
          std::string item = piece.setup +
                             "auto ilike_a = ilike_adjoint.find(ilike_label);\n"
                             "if (ilike_a != ilike_adjoint.end())\n{\n"
                             "  double ilike_e[" + std::to_string(piece.width) + "];\n"
                             "  ilike::conjugate_item_partials([&](const ilike::Dual *ilike_xd, ilike::Dual *ilike_sd) { " +
                             closed_form_call(piece.call, "ilike_xd", "ilike_sd") + "; }, ilike_x, " + std::to_string(piece.width) + ", " +
                             std::to_string(width) + ", ilike_a->second.data()" + (piece.blocked() ? " + " + piece.block_offset() : std::string()) +
                             ", ilike_e);\n";
          for (const ClosedFormInput &in : piece.inputs)
            item += indented_code(chain(in, "ilike_e[" + std::to_string(in.position) + "]"));
          item += "}\n";
          if (piece.blocked())
            item = piece.block_loop() + "{\n" + indented_code(item) + "}\n";
          item = "double ilike_label = 0.0;\n" + item;
          items += loops_of(form.item_outer[s], dirichlet, "{\n" + indented_code(item) + "}\n");
        }
        inner += "if (" + guard + ")\n{\n" + indented_code(hoist_lookups(items, "ilike_read2_")) + "}\n";
      }
      body += indented_code(inner) +
              "}\ncatch (const ilike_model_outside &)\n{\n  for (arma::mat &g : gradients) g.fill(arma::datum::nan); // (density 0 at this point)\n}\n";
      const std::string many = "(const std::vector<std::string> &variables, std::vector<arma::mat> &gradients, const Parameters &parameters" +
                               std::string(dirichlet ? ")" : ", const Data &data)");
      std::string code = "// the gradient of " + suffix + " (step 2a)\nvoid " + name + "_many" + many + "\n{\n" + indented_code(body) + "}\n\n";
      const std::string signature = dirichlet ? "(const std::string &variable, const Parameters &parameters)"
                                              : "(const std::string &variable, const Parameters &parameters, const Data &data)";
      code += "arma::mat " + name + signature + "\n{\n  std::vector<std::string> variables(1, variable);\n  std::vector<arma::mat> gradients;\n  " +
              name + "_many(variables, gradients, parameters" + (dirichlet ? "" : ", data") + ");\n  return gradients[0];\n}\n\n";
      if (dirichlet)
        code += "arma::mat " + name + "_plate(const std::string &variable, const Parameters &parameters, const Data &data)\n{\n"
                "  return " + name + "(variable, parameters);\n}\n\n"
                "void " + name + "_many_plate(const std::vector<std::string> &variables, std::vector<arma::mat> &gradients, "
                "const Parameters &parameters, const Data &data)\n{\n  " + name + "_many(variables, gradients, parameters);\n}\n\n";
      this->deferred_function_code += code;
      return name;
    }
    catch (std::exception &e)
    {
      return "";
    }
  }

  // u's closed form as a factor in u's slot: the function of the whole, and
  // the grouped plate
  void build_closed_form(const ConjugateIntegration &c)
  {
    const std::string &u = c.variable;
    const std::string suffix = "conjugate_" + u;
    ClosedForm form = this->closed_form(c);
    const size_t S = form.statistics;
    const bool dirichlet = !form.size_code.empty();
    const std::string outside = "  catch (const ilike_model_outside &)\n  {\n    return -std::numeric_limits<double>::infinity();\n  }\n";
    auto loops_of = [&](const ModelStatement &st, bool prior, const std::string &body) {
      CodeContext fresh;
      fresh.prior = prior;
      return this->loops_code(st, fresh, body, "");
    };
    auto group_loops = [&](const ModelStatement &st, const std::string &body) {
      if (!dirichlet)
        return loops_of(st, true, body);
      return "for (int ilike_k = 1; ilike_k <= (int)(" + form.size_code + "); ++ilike_k)\n{\n" + indented_code(body) + "}\n";
    };

    // the function of the whole: the items' statistics by label, then the groups
    std::string items_pass = "std::map<double, std::vector<double>> ilike_by_label;\ndouble ilike_n = 0.0;\n";
    for (size_t s = 0; s < form.items.size(); ++s)
      items_pass += loops_of(form.item_outer[s], !dirichlet ? false : true,
                        "{\n  double ilike_label = 0.0;\n  double ilike_s[" + std::to_string(S) + "];\n" + indented_code(form.item_code[s]) +
                        // (C412) a label's vector made only when the label is new
                        "  auto ilike_it = ilike_by_label.find(ilike_label);\n"
                        "  if (ilike_it == ilike_by_label.end())\n"
                        "    ilike_it = ilike_by_label.emplace(ilike_label, std::vector<double>(" + std::to_string(S) + ", 0.0)).first;\n"
                        "  std::vector<double> &ilike_t = ilike_it->second;\n"
                        "  for (size_t ilike_j = 0; ilike_j < " + std::to_string(S) + "; ++ilike_j) ilike_t[ilike_j] += ilike_s[ilike_j];\n"
                        "  ilike_n += 1.0;\n}\n");
    items_pass = hoist_lookups(items_pass, "ilike_read_");
    std::string whole = items_pass;
    whole += "double ilike_value = 0.0;\nsize_t ilike_used = 0;\n"
             "const std::vector<double> ilike_none(" + std::to_string(S) + ", 0.0);\n";
    for (size_t s = 0; s < form.groups.size(); ++s)
      whole += group_loops(form.group_outer[s],
                           "{\n  auto ilike_f = ilike_by_label.find(" + form.group_label[s] + ");\n"
                           "  const double* ilike_S = (ilike_f == ilike_by_label.end()) ? ilike_none.data() : ilike_f->second.data();\n"
                           "  if (ilike_f != ilike_by_label.end()) ++ilike_used;\n"
                           "  ilike_value += [&]() -> double {\n" + indented_code(indented_code(form.group_code[s])) + "  }();\n}\n");
    whole += "if (ilike_used != ilike_by_label.size())\n  throw ilike_model_outside(\"a label with no group\");\n";
    if (!form.constant_code.empty())
      whole += "ilike_value += [&]() -> double {\n" + indented_code(form.constant_code) + "}();\n";
    if (!form.count_code.empty())
      whole += "ilike_value += [&]() -> double {\n  const double ilike_J = (double)ilike_used, ilike_K = " + form.size_code + ";\n" +
               indented_code(form.count_code) + "}();\n";
    whole += "return ilike_value;\n";
    const std::string function = "ilike_" + suffix;
    // (a Dirichlet's closed form is the allocations' prior: a prior factor,
    // which is not annealed and cancels with the prior's simulation, as the
    // prior's own terms do; its functions have no data)
    this->deferred_function_code += "// " + u + " integrated out in closed form (C390)\ndouble " + function +
                                    (dirichlet ? "(const Parameters &parameters)" : "(const Parameters &parameters, const Data &data)") +
                                    "\n{\n  try\n  {\n" + indented_code(indented_code(whole)) + "  }\n" + outside + "}\n\n";

    // (step 2a) its gradient, from the whole (O(n + K)); "" if some input's
    // derivative cannot be generated (the factor then has no gradient)
    const std::string gradient = this->closed_form_gradient(form, suffix, dirichlet, items_pass, loops_of, group_loops);

    // the grouped plate (C391): its structure (the groups, then a term for c;
    // the items), an item's label and statistics, a group's value
    size_t group_width = 2, item_width = 1;
    for (const ModelStatement &st : form.group_outer) group_width = std::max(group_width, st.loops.size() + 2);
    for (const ModelStatement &st : form.item_outer) item_width = std::max(item_width, st.loops.size() + 1);
    if (dirichlet) group_width = std::max(group_width, size_t(3));
    std::string structure = "Data ilike_model_plate_" + suffix + "(const Data &data)\n{\n"
                            "  std::vector<double> terms, reads, items, item_reads;\n  double term = 0.0, item = 0.0, count_term = -1.0;\n"
                            "  Parameters parameters; // (no index read here depends on the parameters)\n";
    {
      std::string section = "std::vector<double> &reads = item_reads; // (what the items read)\ndouble &term = item;\n";
      for (size_t s = 0; s < form.items.size(); ++s)
      {
        const ModelStatement &st = form.item_outer[s];
        std::string body = "items.push_back(" + std::to_string(s) + ");\n";
        for (const ModelLoop &loop : st.loops) body += "items.push_back((double)" + loop.index + ");\n";
        for (size_t k = st.loops.size() + 1; k < item_width; ++k) body += "items.push_back(0.0);\n";
        body += form.item_reads[s] + "term += 1.0;\n";
        section += loops_of(st, dirichlet, body);
      }
      structure += indented_code("{\n" + indented_code(section) + "}\n");
    }
    for (size_t s = 0; s < form.groups.size(); ++s)
    {
      const ModelStatement &st = form.group_outer[s];
      std::string body = "terms.push_back(" + std::to_string(s) + ");\nterms.push_back(" + form.group_label[s] + ");\n";
      size_t used = 2;
      if (dirichlet) { body += "terms.push_back((double)ilike_k);\n"; ++used; }
      else
        for (const ModelLoop &loop : st.loops) { body += "terms.push_back((double)" + loop.index + ");\n"; ++used; }
      for (size_t k = used; k < group_width; ++k) body += "terms.push_back(0.0);\n";
      body += form.group_reads[s] + "term += 1.0;\n";
      structure += indented_code(group_loops(st, body));
    }
    const std::string constant_case = std::to_string(form.groups.size());
    if (!form.constant_code.empty())
    {
      std::string body = "terms.push_back(" + constant_case + ");\nterms.push_back(std::numeric_limits<double>::quiet_NaN());\n"
                         "terms.push_back(item); // (the number of items)\n";
      for (size_t k = 3; k < group_width; ++k) body += "terms.push_back(0.0);\n";
      body += form.constant_reads + "term += 1.0;\n";
      structure += indented_code("{\n" + indented_code(body) + "}\n");
    }
    const std::string count_case = std::to_string(form.groups.size() + 1);
    if (!form.count_code.empty())
    {
      std::string body = "count_term = (double)(terms.size()/" + std::to_string(group_width) + ");\n"
                         "terms.push_back(" + count_case + ");\nterms.push_back(std::numeric_limits<double>::quiet_NaN());\n";
      for (size_t k = 2; k < group_width; ++k) body += "terms.push_back(0.0);\n";
      body += form.count_reads + "term += 1.0;\n";
      structure += indented_code("{\n" + indented_code(body) + "}\n");
    }
    structure += "  Data result;\n  result[\"terms\"] = ilike_model_table(terms, " + std::to_string(group_width) + ");\n"
                 "  result[\"reads\"] = ilike_model_table(reads, 4);\n"
                 "  result[\"items\"] = ilike_model_table(items, " + std::to_string(item_width) + ");\n"
                 "  result[\"item_reads\"] = ilike_model_table(item_reads, 4);\n"
                 "  result[\"statistics\"] = arma::mat(1, 1, arma::fill::value(" + std::to_string(S) + ".0));\n" +
                 (form.count_code.empty() ? std::string() : std::string("  result[\"count_term\"] = arma::mat(1, 1, arma::fill::value(count_term));\n")) +
                 "  (void)count_term;\n  return result;\n}\n\n";
    // (C410) the item's own checks mark it outside without an exception: the
    // plate calls this for every item when all change (a parameter every item
    // reads), and a thrown and caught exception costs about 16 µs, so n
    // throws when that parameter leaves its range. Exceptions from helpers
    // (an index outside its variable) are still caught below.
    std::string item = "#define ILIKE_ITEM_OUTSIDE(what) do { (void)(what); ilike_label = std::numeric_limits<double>::quiet_NaN(); goto ilike_item_outside; } while (0)\n"
                       "void ilike_model_item_" + suffix + "(const Parameters &parameters, const Data &data, const arma::mat &items, size_t item, "
                       "double *ilike_out_label, double *ilike_s)\n{\n  double ilike_label = 0.0;\n  try\n  {\n    switch ((int)items(item, 0))\n    {\n";
    for (size_t s = 0; s < form.items.size(); ++s)
    {
      const ModelStatement &st = form.item_outer[s];
      item += "    case " + std::to_string(s) + ":\n    {\n";
      for (size_t k = 0; k < st.loops.size(); ++k)
        item += "      int " + st.loops[k].index + " = (int)items(item, " + std::to_string(k + 1) + "); (void)" + st.loops[k].index + ";\n";
      std::string code = form.item_code[s];
      const std::string thrown = "throw ilike_model_outside(";
      for (size_t at = code.find(thrown); at != std::string::npos; at = code.find(thrown, at))
        code.replace(at, thrown.size(), "ILIKE_ITEM_OUTSIDE(");
      item += indented_code(indented_code(indented_code(code))) + "      break;\n    }\n";
    }
    item += "    }\n  }\n  catch (const ilike_model_outside &)\n  {\n    ilike_label = std::numeric_limits<double>::quiet_NaN(); // (outside: the factor is -Inf)\n  }\n"
            "ilike_item_outside:\n  *ilike_out_label = ilike_label;\n}\n#undef ILIKE_ITEM_OUTSIDE\n\n";
    std::string group = "double ilike_model_group_" + suffix + "(const Parameters &parameters, const Data &data, const arma::mat &terms, size_t term, "
                        "const double *ilike_S)\n{\n  try\n  {\n    switch ((int)terms(term, 0))\n    {\n";
    for (size_t s = 0; s < form.groups.size(); ++s)
    {
      const ModelStatement &st = form.group_outer[s];
      group += "    case " + std::to_string(s) + ":\n    {\n";
      if (dirichlet)
        group += "      int ilike_k = (int)terms(term, 2);\n";
      else
        for (size_t k = 0; k < st.loops.size(); ++k)
          group += "      int " + st.loops[k].index + " = (int)terms(term, " + std::to_string(k + 2) + "); (void)" + st.loops[k].index + ";\n";
      group += indented_code(indented_code(indented_code(form.group_code[s]))) + "    }\n";
    }
    if (!form.constant_code.empty())
      group += "    case " + constant_case + ":\n    {\n      const double ilike_n = terms(term, 2);\n" +
               indented_code(indented_code(indented_code(form.constant_code))) + "    }\n";
    if (!form.count_code.empty())
      group += "    case " + count_case + ":\n    {\n      const double ilike_J = ilike_S[0], ilike_K = ilike_S[1];\n" +
               indented_code(indented_code(indented_code(form.count_code))) + "    }\n";
    group += "    }\n  }\n" + outside + "  return 0.0;\n}\n\n";
    // (a grouped plate's terms are its groups: the term function is not used)
    std::string term = "double ilike_model_term_" + suffix + "(const Parameters &parameters, const Data &data, const arma::mat &terms, size_t term)\n{\n"
                       "  Rcpp::stop(\"internal error: the term function of a grouped plate was called.\");\n  return 0.0;\n}\n\n";
    this->deferred_function_code += structure + item + group + term;

    RecipeValue factor = RecipeValue::list();
    if (dirichlet)
      factor.push_back(this->placeholder(function, "evaluate_log_prior"), "evaluate_log_prior");
    else
      factor.push_back(this->placeholder(function, "evaluate_log_likelihood"), "evaluate_log_likelihood");
    if (!gradient.empty())
      factor.push_back(this->placeholder(gradient, dirichlet ? "evaluate_gradient_log_prior" : "evaluate_gradient_log_likelihood"),
                       dirichlet ? "evaluate_gradient_log_prior" : "evaluate_gradient_log_likelihood");
    {
      RecipeValue plate = this->plate_entry(suffix, u);
      plate.push_back(this->placeholder("ilike_model_item_" + suffix, "plate_item"), "item");
      plate.push_back(this->placeholder("ilike_model_group_" + suffix, "plate_group"), "group");
      // (step 2a; not the one-pass value with gradients, C222: it would leave
      // the output without its groups, G-Q3)
      if (!gradient.empty())
      {
        const std::string plate_suffix = dirichlet ? "_plate" : "";
        plate.push_back(this->placeholder(gradient + plate_suffix, "evaluate_gradient_log_likelihood"), "gradient");
        plate.push_back(this->placeholder(gradient + "_many" + plate_suffix, "plate_gradients"), "gradients");
      }
      RecipeValue variables = RecipeValue::list();
      for (const std::string &name : this->plate_variable_names)
        variables.push_back(RecipeValue(name));
      plate.push_back(variables, "variables");
      factor.push_back(plate, "plate");
    }
    size_t position = this->factor_numbers.at(u) - 1;
    this->factor_entries[position] = factor;
    std::set<std::string> reads;
    for (const ModelStatement* st : form.items)
    {
      std::set<std::string> found = this->statement_parameters(*st);
      reads.insert(found.begin(), found.end());
      if (!st->observed)
        reads.insert(st->variable);
    }
    for (const ModelStatement* st : form.groups)
    {
      std::set<std::string> found = this->statement_parameters(*st);
      reads.insert(found.begin(), found.end());
    }
    for (const ModelStatement* st : form.hyper)
    {
      std::set<std::string> found = this->statement_parameters(*st);
      reads.insert(found.begin(), found.end());
    }
    if (!c.partition())
      reads.erase(u);
    if (!c.partner.empty())
      reads.erase(c.partner);
    this->generated_factor_reads[position + 1] = reads;
  }

  // the closed forms' factors, and the data variables left with no term of their own
  void build_conjugate_integrations()
  {
    std::set<size_t> removed;
    for (const ConjugateIntegration &c : this->conjugate_integrations)
      if (c.nig_mean())
        removed.insert(this->factor_numbers.at(c.variable) - 1); // (in its variance's closed form)
      else
        this->build_closed_form(c);
    for (const std::string &name : this->conjugate_emptied)
      if (this->model_factor_position.count(name))
        removed.insert(this->model_factor_position.at(name));
    this->remove_factor_positions(removed);
  }

  // --- Route B (dev/algorithms/conditional-smc.md): a state-space model
  // written as model statements, for conditional_smc(x, …) ---------------------

  // the calls conditional_smc(x, …) anywhere in the algorithm sections: x ->
  // the call
  void find_conditional_smc(const RecipeValue &node, std::map<std::string, RecipeValue> &found) const
  {
    if (!node.is_list())
      return;
    if ((kind_of(node) == "call") && (node["function"].as_string() == "conditional_smc") &&
        (node["namespace"].as_string().empty() || (node["namespace"].as_string() == "ilike")))
    {
      const RecipeValue &arguments = node["arguments"];
      std::vector<std::string> keys = arguments.names();
      for (size_t k = 0; k < arguments.size(); ++k)
      {
        const std::string key = (k < keys.size()) ? keys[k] : std::string();
        if (!key.empty() && (key != "variable"))
          continue;
        if ((kind_of(arguments[k]) == "name") && arguments[k]["namespace"].as_string().empty())
          found.insert(std::make_pair(arguments[k]["name"].as_string(), node));
        // (C404) [x, v]: several path variables, joined as the move joins them
        if (kind_of(arguments[k]) == "vector")
        {
          std::string joined;
          bool names_only = arguments[k]["elements"].size() > 0;
          for (size_t e = 0; e < arguments[k]["elements"].size(); ++e)
          {
            const RecipeValue &item = arguments[k]["elements"][e];
            if ((kind_of(item) != "name") || !item["namespace"].as_string().empty())
              names_only = false;
            else
              joined += (joined.empty() ? "" : ",") + item["name"].as_string();
          }
          if (names_only)
            found.insert(std::make_pair(joined, node));
        }
        break;
      }
    }
    for (size_t k = 0; k < node.size(); ++k)
      this->find_conditional_smc(node[k], found);
  }

  // (C409) the latents of averaged(…, latent = x) moves (not already found)
  void find_averaged_paths(const RecipeValue &node, std::map<std::string, RecipeValue> &found) const
  {
    if (!node.is_list())
      return;
    if ((kind_of(node) == "call") && (node["function"].as_string() == "averaged") &&
        (node["namespace"].as_string().empty() || (node["namespace"].as_string() == "ilike")))
    {
      const RecipeValue &arguments = node["arguments"];
      std::vector<std::string> keys = arguments.names();
      for (size_t k = 0; k < arguments.size(); ++k)
        if ((k < keys.size()) && (keys[k] == "latent") && (kind_of(arguments[k]) == "name") && arguments[k]["namespace"].as_string().empty())
          found.insert(std::make_pair(arguments[k]["name"].as_string(), node));
    }
    for (size_t k = 0; k < node.size(); ++k)
      this->find_averaged_paths(node[k], found);
  }

  static bool is_name_node(const RecipeValue &e, const std::string &name)
  {
    return (kind_of(e) == "name") && e["namespace"].as_string().empty() && (e["name"].as_string() == name);
  }

  // t - 1
  static bool is_previous(const RecipeValue &e, const std::string &t)
  {
    return (kind_of(e) == "binary") && (e["operator"].as_string() == "-") && is_name_node(e["left"], t) &&
           (kind_of(e["right"]) == "number") && (e["right"]["value"].as_double() == 1.0);
  }

  // a statement's parameters read (its value, indices and loop bounds)
  std::set<std::string> statement_parameters(const ModelStatement &st) const
  {
    std::set<std::string> found;
    this->read_parameters(st.value, found);
    for (size_t i = 0; i < st.indices.size(); ++i)
      this->read_parameters(st.indices[i], found);
    for (const ModelLoop &loop : st.loops)
    {
      this->read_parameters(loop.from, found);
      this->read_parameters(loop.to, found);
    }
    for (const ModelLoop &loop : st.loops)
      found.erase(loop.index);
    return found;
  }


  // (C401, step 3 item 3) a deterministic node read in a statement of a path
  // model is substituted into it when it reads x: the inner model then has the expression itself, which the rules
  // of path_rewrite check and the generators differentiate directly. (The
  // node stays in the outer model as written.) A C++ node is never
  // substituted: its arguments are whole variables.
  bool path_substituted(const std::string &name, int mode, const std::string &x) const
  {
    const ModelStatement &node = this->deterministic_statement(name);
    std::set<std::string> found;
    this->read_parameters(node.value, found);
    (void)mode;
    bool wanted = found.count(x) > 0;
    for (const std::string &v : this->path_vars)
      wanted = wanted || (found.count(v) > 0);
    if (!wanted)
      return false;
    if (this->is_cpp_node(name))
      return false; // (check_node refuses it, naming why)
    return true;
  }

  static void sum_indices(const RecipeValue &e, std::set<std::string> &found)
  {
    if (!e.is_list())
      return;
    if (kind_of(e) == "sum")
      found.insert(e["index"].as_string());
    for (size_t k = 0; k < e.size(); ++k)
      sum_indices(e[k], found);
  }

  static RecipeValue replace_names(const RecipeValue &e, const std::map<std::string, RecipeValue> &by)
  {
    if (!e.is_list())
      return e;
    if ((kind_of(e) == "name") && e["namespace"].as_string().empty())
    {
      auto found = by.find(e["name"].as_string());
      if (found != by.end())
        return found->second;
      return e;
    }
    RecipeValue copy = RecipeValue::list();
    std::vector<std::string> names = e.names();
    for (size_t k = 0; k < e.size(); ++k)
      copy.push_back(replace_names(e[k], by), (k < names.size()) ? names[k] : std::string());
    return copy;
  }

  // the node's value with its indices bound to those of the read (m[t] of
  // m[i] <- f(i) is f(t))
  RecipeValue node_substituted(const RecipeValue &read, const std::string &x, const std::string &who) const
  {
    const bool indexed = (kind_of(read) == "index");
    const std::string name = indexed ? read["target"]["name"].as_string() : read["name"].as_string();
    const ModelStatement &node = this->deterministic_statement(name);
    const RecipeValue empty = RecipeValue::list();
    const RecipeValue &indices = indexed ? read["indices"] : empty;
    if (indices.size() != node.indices.size())
      this->error(read, who + ": the deterministic node " + name + " reads " + x + " (or data) and is read here " +
                  (indices.size() == 0 ? std::string("whole") : std::string("with ") + std::to_string(indices.size()) + " indices") +
                  "; read it with its " + std::to_string(node.indices.size()) + " indices, at the statement's time.");
    std::map<std::string, RecipeValue> by;
    bool element_of_row = false; // (M5c) m[t, d] of a row node m[t, ] <- e: element d of e
    for (size_t k = 0; k < node.indices.size(); ++k)
    {
      if (kind_of(node.indices[k]) == "empty")
      {
        element_of_row = (kind_of(indices[k]) != "empty");
        continue;
      }
      bool loop_index = false;
      if ((kind_of(node.indices[k]) == "name") && node.indices[k]["namespace"].as_string().empty())
        for (const ModelLoop &loop : node.loops)
          if (loop.index == node.indices[k]["name"].as_string())
            loop_index = true;
      if (!loop_index)
        this->error(node.node, who + ": the deterministic node " + name + " reads " + x + " (or data), so it is written into "
                    "the statements that read it, which needs each of its indices to be its loop's index (as in for (t in 1:T) " +
                    name + "[t] <- …).");
      by[node.indices[k]["name"].as_string()] = indices[k];
    }
    for (const ModelLoop &loop : node.loops)
      if (!by.count(loop.index))
        this->error(node.node, who + ": the deterministic node " + name + " has a loop over " + loop.index +
                    " that is not one of its indices.");
    std::set<std::string> local, outer;
    sum_indices(node.value, local);
    for (size_t k = 0; k < indices.size(); ++k)
    {
      std::set<std::string> names;
      this->names_in(indices[k], names);
      for (const std::string &n : names)
        if (local.count(n))
          this->error(read, who + ": the deterministic node " + name + " has a sum over " + n + ", which is also read in its "
                      "index here; rename the sum's index.");
    }
    RecipeValue value = positioned(replace_names(node.value, by), read);
    if (!element_of_row)
      return value;
    RecipeValue element = RecipeValue::list();
    element.push_back(RecipeValue("index"), "expression");
    element.push_back(value, "target");
    RecipeValue element_indices = RecipeValue::list();
    element_indices.push_back(indices[1], "");
    element.push_back(element_indices, "indices");
    element.push_back(RecipeValue(true), "element_of_expression");
    return positioned(element, read);
  }

  static void names_in_static(const RecipeValue &e, std::set<std::string> &found)
  {
    if (!e.is_list())
      return;
    if ((kind_of(e) == "name") && e["namespace"].as_string().empty())
      found.insert(e["name"].as_string());
    for (size_t k = 0; k < e.size(); ++k)
      names_in_static(e[k], found);
  }
  void names_in(const RecipeValue &e, std::set<std::string> &found) const { names_in_static(e, found); }

  // the expression of a statement of the path model, for the inner model:
  // mode 0 (x[1]'s statement) reads no x; mode 1 (x[t]'s) reads x only as
  // x[t - 1], read as x (the previous state); mode 2 (a measurement at t)
  // reads x only as x[t], read as x (the state). (C401) Data are passed to
  // the filter whole and read as written, y[t] at the time t = index + 1
  RecipeValue path_rewrite(const RecipeValue &e, const std::string &x, const std::string &t, int mode, size_t T,
                           const std::string &who)
  {
    if (!e.is_list())
      return e;
    const std::string kind = kind_of(e);
    auto check_node = [&](const std::string &name, const RecipeValue &at) {
      const ModelStatement &node = this->deterministic_statement(name);
      std::set<std::string> found;
      this->read_parameters(node.value, found);
      std::string read_path = found.count(x) ? x : std::string();
      for (const std::string &v : this->path_vars)
        if (read_path.empty() && found.count(v))
          read_path = v;
      if (!read_path.empty())
        this->error(at, who + ": the C++ node " + name + " reads " + read_path + ", which it can read only whole (its arguments are "
                    "whole variables); a path model reads " + read_path + " one time at a time: write the node in the language, "
                    "or the expression in the statement itself.");
    };
    if ((kind == "name") && e["namespace"].as_string().empty())
    {
      const std::string name = e["name"].as_string();
      if ((name == x) || this->path_vars.count(name))
        this->error(e, who + ": " + name + " is read whole; it may be read only as " + name + "[t - 1] in a transition (or " + name +
                    "[t] in another variable's transition), as " + name + "[1] in another variable's first state, and as " + name +
                    "[t] in a measurement at t.");
      if (this->is_deterministic(name))
      {
        if (this->path_substituted(name, mode, x))
          return this->path_rewrite(this->node_substituted(e, x, who), x, t, mode, T, who);
        check_node(name, e);
      }
      return e;
    }
    if ((kind == "index") && (kind_of(e["target"]) == "name"))
    {
      const std::string name = e["target"]["name"].as_string();
      const RecipeValue &indices = e["indices"];
      if ((name == x) || this->path_vars.count(name))
      {
        // (C404) mode 0 (a first state): another variable at time 1, drawn
        // before it; mode 1 (a transition at t): any variable at t - 1 (the
        // previous state), or another at t (its new value, drawn before);
        // mode 2 (a measurement at t): any variable at t
        double number = 0.0;
        // (C405) a row state x[t, ] is read as x[t, ] (the whole state, a
        // column in the inner model) or x[t, d] (its element d); a number
        // state as x[t]
        const bool row = this->path_rows.count(name);
        if ((indices.size() == 2) != row)
          this->error(e, who + ": " + (row ? name + "'s state is a row " + name + "[t, ] (a vector), so it is read as " + name +
                                             "[t, ] or " + name + "[t, d], with two indices."
                                           : name + "'s state is one number " + name + "[t], so it is read with one index."));
        const bool one = (indices.size() == 1) || row;
        // the state read: x whole (a number, or the row), or its element d
        auto state = [&]() {
          if (!row || (kind_of(indices[1]) == "empty"))
            return positioned(e["target"], e);
          RecipeValue element = e;
          RecipeValue inner_indices = RecipeValue::list();
          inner_indices.push_back(this->path_rewrite(indices[1], x, t, mode, T, who), "");
          element.set("indices", inner_indices);
          return element;
        };
        if (one && (mode == 0) && (name != x) && this->known_bound(indices[0], number) && (number == 1.0))
        {
          this->path_depends.insert(name);
          return state();
        }
        if (one && (mode == 1) && is_previous(indices[0], t))
          return state();
        if (one && (mode == 1) && (name != x) && is_name_node(indices[0], t) && row)
        {
          // (C414) a row state's new value, whole x[t, ] or its element
          // x[t, d]: read as ilike_new_<x>, which variable_matrix reads from
          // the state being proposed (in the draw, the variables already
          // drawn at t; in the density, the proposed state), as the scalar
          // case below does
          this->path_depends.insert(name);
          RecipeValue read = state();
          RecipeValue renamed = (kind_of(read) == "name") ? read : read["target"];
          renamed.set("name", RecipeValue("ilike_new_" + name));
          if (kind_of(read) == "name")
            return renamed;
          read.set("target", renamed);
          return read;
        }
        if (one && (mode == 1) && (name != x) && is_name_node(indices[0], t))
        {
          // (the new value, from the state being proposed: in the draw, the
          // variables already drawn at t; in the density, the proposed state)
          this->path_depends.insert(name);
          RecipeValue g = RecipeValue::list();
          g.push_back(RecipeValue("generated_code"), "expression");
          g.push_back(RecipeValue("static_cast<const Parameters&>(proposed_parameters)[" + quoted(name) + "](0)"), "code");
          return positioned(g, e);
        }
        if (one && (mode == 2) && is_name_node(indices[0], t))
          return state();
        if (one && (mode == 2) && is_previous(indices[0], t))
        {
          // (C406) a measurement reading the previous state: the filter
          // gives it the ancestor's state as ilike_previous_<v>
          this->path_lagged.insert(name);
          RecipeValue read = state();
          RecipeValue renamed = (kind_of(read) == "name") ? read : read["target"];
          renamed.set("name", RecipeValue("ilike_previous_" + name));
          if (kind_of(read) == "name")
            return renamed;
          read.set("target", renamed);
          return read;
        }
        this->error(e, who + ": " + name + " may be read only as " + name + "[" + (t.empty() ? std::string("t") : t) + " - 1] in a "
                    "transition (or " + name + "[t] in another variable's transition, drawn before it), as " + name + "[1] in another "
                    "variable's first state, and as " + name + "[t] or " + name + "[t - 1] in a measurement at t (a model whose terms "
                    "read other times is not a first-order state-space model).");
      }
      if (this->is_deterministic(name))
      {
        if (this->path_substituted(name, mode, x))
          return this->path_rewrite(this->node_substituted(e, x, who), x, t, mode, T, who);
        check_node(name, e);
      }
    }
    RecipeValue copy = RecipeValue::list();
    std::vector<std::string> names = e.names();
    for (size_t k = 0; k < e.size(); ++k)
      copy.push_back(this->path_rewrite(e[k], x, t, mode, T, who), (k < names.size()) ? names[k] : std::string());
    return copy;
  }

  // a statement of the inner model: its loop over the time the filter is at
  // (index ilike_path_index, from 0: t = index + 1), so that the model
  // statements' generators (term_code, generate_gradient, …) apply as they are
  ModelStatement path_statement(const ModelStatement &st, const std::string &t, const RecipeValue &value, const RecipeValue &indices)
  {
    ModelStatement out = st;
    out.value = value;
    out.indices = indices;
    out.loops.clear();
    if (t.empty())
      out.loops = st.loops; // (C405: a first state's elements, for (d in 1:D) x[1, d] ~ …)
    else
    {
      RecipeValue index = RecipeValue::list();
      index.push_back(RecipeValue("name"), "expression");
      index.push_back(RecipeValue("ilike_path_index"), "name");
      index.push_back(RecipeValue(""), "namespace");
      RecipeValue at = binary_element("+", positioned(index, st.node), number_element(1.0, st.node), st.node);
      ModelLoop loop;
      loop.index = t;
      loop.from = at;
      loop.to = at;
      out.loops.push_back(loop);
      // (inner loops of a measurement, y[t, k] for k in 1:K, as written)
      for (size_t k = 1; k < st.loops.size(); ++k)
        out.loops.push_back(st.loops[k]);
    }
    return out;
  }

  size_t path_tables = 0;

  // (C401) the nodes reading x in an expression written into it (recursively)
  RecipeValue inline_path_nodes(const RecipeValue &e, const std::string &x, const std::string &who)
  {
    if (!e.is_list())
      return e;
    const std::string kind = kind_of(e);
    std::string name;
    if ((kind == "name") && e["namespace"].as_string().empty())
      name = e["name"].as_string();
    else if ((kind == "index") && (kind_of(e["target"]) == "name") && e["target"]["namespace"].as_string().empty())
      name = e["target"]["name"].as_string();
    if (!name.empty() && this->is_deterministic(name) && this->path_substituted(name, 1, x))
      return this->inline_path_nodes(this->node_substituted(e, x, who), x, who);
    RecipeValue copy = RecipeValue::list();
    std::vector<std::string> names = e.names();
    for (size_t k = 0; k < e.size(); ++k)
      copy.push_back(this->inline_path_nodes(e[k], x, who), (k < names.size()) ? names[k] : std::string());
    return copy;
  }

  // the reads x[…] of an expression (whole: x read with no index)
  static void x_reads(const RecipeValue &e, const std::string &x, std::vector<RecipeValue> &found, bool &whole)
  {
    if (!e.is_list())
      return;
    if ((kind_of(e) == "index") && is_name_node(e["target"], x))
    {
      found.push_back(e);
      for (size_t k = 0; k < e["indices"].size(); ++k)
        x_reads(e["indices"][k], x, found, whole);
      return;
    }
    if (is_name_node(e, x))
    {
      whole = true;
      return;
    }
    for (size_t k = 0; k < e.size(); ++k)
      x_reads(e[k], x, found, whole);
  }

  // the reads x[tau[j]] (or a row's x[tau[j], …], C405) as x[time]
  static RecipeValue replace_x_times(const RecipeValue &e, const std::string &x, const RecipeValue &time)
  {
    if (!e.is_list())
      return e;
    if ((kind_of(e) == "index") && is_name_node(e["target"], x))
    {
      RecipeValue out = e;
      RecipeValue indices = RecipeValue::list();
      indices.push_back(positioned(time, e), "");
      for (size_t k = 1; k < e["indices"].size(); ++k)
        indices.push_back(replace_x_times(e["indices"][k], x, time), "");
      out.set("indices", indices);
      return out;
    }
    RecipeValue copy = RecipeValue::list();
    std::vector<std::string> names = e.names();
    for (size_t k = 0; k < e.size(); ++k)
      copy.push_back(replace_x_times(e[k], x, time), (k < names.size()) ? names[k] : std::string());
    return copy;
  }

  // Route B: finds the path models (before the factors are made): x's
  // statements and the measurements reading x leave the model statements
  // for the inner model; the factors they leave empty are recorded
  void find_path_models()
  {
    std::map<std::string, RecipeValue> calls;
    for (size_t t = 0; t < this->trees.size(); ++t)
    {
      const RecipeValue &sections = this->trees[t]["sections"];
      for (size_t s = 0; s < sections.size(); ++s)
        if (sections[s]["section"].as_string() == "algorithm")
          this->find_conditional_smc(sections[s], calls);
    }
    // (C409) averaged(…, latent = x) on a path also makes it one (MHAAR on
    // the path alone); a conditional_smc move on x, if any, gives the settings
    for (size_t t = 0; t < this->trees.size(); ++t)
    {
      const RecipeValue &sections = this->trees[t]["sections"];
      for (size_t s = 0; s < sections.size(); ++s)
        if (sections[s]["section"].as_string() == "algorithm")
          this->find_averaged_paths(sections[s], calls);
    }
    for (const auto &call : calls)
    {
      // (C404) x, or [x, v]: one path variable or several in step
      const std::string &x = call.first;
      std::vector<std::string> names;
      {
        std::stringstream split(x);
        std::string item;
        while (std::getline(split, item, ','))
          names.push_back(item);
      }
      // (only on a path: a statement x[t] ~ … in a loop over t. Not the
      // conditional sampler on a variable in the model (bridges, kernel,
      // sequence: CS2b-4), nor a variable integrated out (CS2b-2); with no
      // statement of x, the inner-file route, or a refusal by the move)
      {
        Arguments arguments = this->split_arguments(call.second);
        bool integrated = false;
        for (const std::string &n : names)
          integrated = integrated || this->integrated_variables.count(n);
        if (arguments.has("bridges") || arguments.has("kernel") || arguments.has("sequence") || integrated)
          continue;
      }
      // (C405) a transition: for (t in 2:T) x[t] ~ …, a row
      // for (t in 2:T) x[t, ] ~ …, or a row's elements
      // for (t in 2:T) for (d in 1:D) x[t, d] ~ …
      auto transition_shaped = [](const ModelStatement &st) {
        if ((st.op != "~") || st.observed || st.loops.empty() || (st.indices.size() == 0) || !is_name_node(st.indices[0], st.loops[0].index))
          return false;
        if (st.loops.size() == 1)
          return (st.indices.size() == 1) || row_target(st);
        return (st.loops.size() == 2) && (st.indices.size() == 2) && is_name_node(st.indices[1], st.loops[1].index);
      };
      auto path_shaped = [&](const std::string &v) {
        for (const ModelStatement &st : this->model_statements)
          if ((st.variable == v) && transition_shaped(st))
            return true;
        return false;
      };
      size_t shaped = 0;
      for (const std::string &n : names)
        shaped += path_shaped(n) ? 1 : 0;
      if (shaped == 0)
        continue;
      // (C409) averaged(…, latent = z) is also the MHAAR-RB move for
      // independent latents (C378): the statements become a path only when z
      // is a chain, a statement of z in a loop reading z itself (z[t - 1]),
      // directly or through deterministic nodes
      if (call.second["function"].as_string() == "averaged")
      {
        std::function<bool(const RecipeValue&, const std::string&, int)> reads_through =
          [&](const RecipeValue &e, const std::string &v, int depth) {
            if (this->reads_name(e, v))
              return true;
            if (depth > 50)
              return false;
            for (const ModelStatement &st : this->model_statements)
              if ((st.op == "<-") && (st.variable != v) && this->reads_name(e, st.variable) && reads_through(st.value, v, depth + 1))
                return true;
            return false;
          };
        bool chain = false;
        for (const std::string &n : names)
          for (const ModelStatement &st : this->model_statements)
            if ((st.variable == n) && transition_shaped(st) && reads_through(st.value, n, 0))
              chain = true;
        if (!chain)
          continue;
      }
      std::string listed;
      for (const std::string &n : names)
        listed += (listed.empty() ? "" : ", ") + n;
      const std::string label = (names.size() > 1) ? "[" + listed + "]" : listed;
      const bool by_averaged = (call.second["function"].as_string() == "averaged"); // (C409)
      const std::string who = by_averaged ? "averaged(…, latent = " + label + ") on model statements"
                                          : "conditional_smc(" + label + ", …) on model statements";
      for (const std::string &n : names)
        if (!path_shaped(n))
          this->error(call.second, who + ": " + n + " has no statement for (t in 2:T) " + n + "[t] ~ …, so it is not a path in step "
                      "with the others (each variable of the path needs its first state and its transition).");
      PathModel m;
      m.x = x;
      m.names = names;
      {
        Arguments arguments = this->split_arguments(call.second);
        arma::mat value;
        if (arguments.has("particles") && this->numeric(arguments.named["particles"], value) && (value.n_elem == 1))
          m.particles = value(0);
        // (C409) for averaged alone, the filter drawing a first path has the move's points
        if (by_averaged && arguments.has("points") && this->numeric(arguments.named["points"], value) && (value.n_elem == 1))
          m.particles = value(0);
        if (arguments.has("gradient"))
        {
          this->check_block_differences(arguments.named["gradient"], who + " (gradient = …)");
          m.block_differences = true;
        }
      }
      this->path_vars = std::set<std::string>(names.begin(), names.end());
      // each variable's two statements (and whether its state is a row),
      // then rewritten for the inner model, with the variables each reads at
      // its own time
      std::map<std::string, const ModelStatement*> initial_of, transition_of;
      for (const std::string &v : names)
      {
        const ModelStatement *initial = nullptr, *transition = nullptr;
        for (const ModelStatement &st : this->model_statements)
        {
          if (st.variable != v)
            continue;
          if (st.op != "~")
            this->error(st.node, who + ": " + v + " is a path, so it is given by " + v + "[1] ~ … and for (t in 2:T) " + v + "[t] ~ … only.");
          double number = 0.0;
          // (C405) x[1] ~ …, x[1, ] ~ …, or for (d in 1:D) x[1, d] ~ …
          const bool first = (st.indices.size() != 0) && this->known_bound(st.indices[0], number) && (number == 1.0) &&
                             ((st.loops.empty() && ((st.indices.size() == 1) || row_target(st))) ||
                              ((st.loops.size() == 1) && (st.indices.size() == 2) && is_name_node(st.indices[1], st.loops[0].index)));
          if (first && !initial)
            initial = &st;
          else if (transition_shaped(st) && !transition)
            transition = &st;
          else
            this->error(st.node, who + ": " + v + "'s statements are " + v + "[1] ~ … (the first state) and for (t in 2:T) " + v +
                        "[t] ~ … (the transition, reading " + v + "[t - 1]), or for a vector state the rows " + v + "[1, ] and " + v +
                        "[t, ] (or their elements " + v + "[1, d], " + v + "[t, d] in a loop over d); this statement is neither (or a second one).");
        }
        if (!initial || !transition)
          this->error((initial ? initial : transition)->node, who + ": " + v + " needs both " + v + "[1] ~ … (the first state) and "
                      "for (t in 2:T) " + v + "[t] ~ … (the transition, reading " + v + "[t - 1]).");
        const std::string t = transition->loops[0].index;
        double from = 0.0, to = 0.0;
        if (!this->known_bound(transition->loops[0].from, from) || (from != 2.0) || !this->known_bound(transition->loops[0].to, to) ||
            (to < 2.0) || (to != std::floor(to)))
          this->error(transition->node, who + ": the transition's loop runs from 2 to the number of times T, a number or a constant "
                      "known when compiling (for (" + t + " in 2:T) " + v + "[" + t + "] ~ …).");
        if (m.T == 0)
          m.T = (size_t)to;
        else if ((size_t)to != m.T)
          this->error(transition->node, who + ": the transitions of the path's variables run to different times (" +
                      std::to_string(m.T) + " and " + number_text(to) + ").");
        // (C405) a row state: both statements rows or elements of rows; a
        // row written whole has a vector distribution (mvnorm, …), an
        // element a distribution of a number
        const bool row = (initial->indices.size() == 2);
        if ((transition->indices.size() == 2) != row)
          this->error(transition->node, who + ": " + v + "'s first state and transition differ in shape: both are numbers, " + v +
                      "[1] and " + v + "[t], or both rows, " + v + "[1, ] and " + v + "[t, ] (or their elements " + v + "[1, d] and " +
                      v + "[t, d]).");
        for (const ModelStatement *st : {initial, transition})
        {
          const std::string f = st->value["function"].as_string();
          if (row_target(*st) ? !row_distribution(f) : whole_target(f))
            this->error(st->node, who + ": " + (row_target(*st) ? "a row " + v + "[…, ] has a distribution of a vector (mvnorm, mvt, "
                                                                  "dirichlet or multinom), not " + f + "."
                                                                : f + " is a distribution of a vector; a state " + v + "[t] or an "
                                                                  "element " + v + "[t, d] has a distribution of a number (a row is " +
                                                                  v + "[t, ] ~ " + f + "(…))."));
        }
        for (const ModelStatement *st : {initial, transition})
          if ((st->indices.size() == 2) && !row_target(*st))
          {
            // (the elements of a row: d runs over all of them, from 1)
            const ModelLoop &over = st->loops.back();
            double d_from = 0.0;
            if (!this->known_bound(over.from, d_from) || (d_from != 1.0))
              this->error(st->node, who + ": the loop over " + v + "'s elements runs from 1 to the state's length (for (" +
                          over.index + " in 1:D) " + v + "[…, " + over.index + "] ~ …).");
          }
        if (row)
          m.rows.insert(v);
        initial_of[v] = initial;
        transition_of[v] = transition;
      }
      this->path_rows = m.rows;
      std::map<std::string, ModelStatement> initials, transitions;
      std::map<std::string, std::set<std::string>> initial_needs, transition_needs;
      for (const std::string &v : names)
      {
        const ModelStatement *initial = initial_of[v], *transition = transition_of[v];
        const std::string t = transition->loops[0].index;
        // the target in the inner model: the state (a number or the row's
        // column), or its element d
        auto inner_indices = [](const ModelStatement *st) {
          RecipeValue out = RecipeValue::list();
          if ((st->indices.size() == 2) && (kind_of(st->indices[1]) != "empty"))
            out.push_back(st->indices[1], "");
          return out;
        };
        const std::string v_who = who + " (" + v + "'s statements)";
        this->path_depends.clear();
        initials[v] = this->path_statement(*initial, "", this->path_rewrite(initial->value, v, "", 0, m.T, v_who), inner_indices(initial));
        initial_needs[v] = this->path_depends;
        this->path_depends.clear();
        transitions[v] = this->path_statement(*transition, t, this->path_rewrite(transition->value, v, t, 1, m.T, v_who), inner_indices(transition));
        transition_needs[v] = this->path_depends;
        initials[v].observed = false;
        // (the transition's target, the new state, is read from the proposed
        // parameters: as an observed variable with the data held there)
        transitions[v].observed = true;
      }
      // the order of the draws within a time: each after the variables it
      // reads at that time (a cycle cannot be drawn)
      auto ordered = [&](std::map<std::string, std::set<std::string>> &needs, std::map<std::string, ModelStatement> &statements,
                         const std::string &what) {
        std::vector<ModelStatement> out;
        std::set<std::string> done;
        while (out.size() < names.size())
        {
          bool progressed = false;
          for (const std::string &v : names)
          {
            if (done.count(v))
              continue;
            bool ready = true;
            for (const std::string &n : needs[v])
              ready = ready && done.count(n);
            if (ready)
            {
              out.push_back(statements[v]);
              done.insert(v);
              progressed = true;
            }
          }
          if (!progressed)
          {
            std::string left;
            for (const std::string &v : names)
              if (!done.count(v))
                left += (left.empty() ? "" : ", ") + v;
            this->error(call.second, who + ": the " + what + " of " + left + " read each other at the same time, so they cannot be "
                        "drawn one after the other.");
          }
        }
        return out;
      };
      m.initials = ordered(initial_needs, initials, "first states");
      m.transitions = ordered(transition_needs, transitions, "transitions");
      // the measurements: every other statement reading x
      std::vector<size_t> taken;
      for (size_t k = 0; k < this->model_statements.size(); ++k)
      {
        const ModelStatement &st = this->model_statements[k];
        if (this->path_vars.count(st.variable))
        {
          taken.push_back(k);
          continue;
        }
        bool reads_path = false;
        {
          const std::set<std::string> read = this->statement_parameters(st);
          for (const std::string &v : names)
            reads_path = reads_path || read.count(v);
        }
        if (!reads_path)
          continue;
        if (st.op == "<-")
          continue; // (C401: substituted where a path statement reads it; kept in the outer model as written)
        if (st.op == "+=")
          this->error(st.node, who + ": a term factor " + st.variable + " += … reading " + listed + " is not available yet: write the "
                      "measurement as y[t] ~ ….");
        if (!st.observed)
          this->error(st.node, who + ": " + st.variable + " ~ … reads " + listed + " but " + st.variable + " is not data, so it is not a "
                      "measurement (only data may depend on the path).");
        const std::string m_who = who + " (the measurement of " + st.variable + ")";
        const std::string shape = "a measurement reading " + names[0] + " is for (t in a:b) " + st.variable + "[t] ~ … reading " + names[0] +
                                  "[t] (1 ≤ a ≤ b ≤ " + std::to_string(m.T) + ", numbers or constants), and " + names[0] + "[t - 1] too when a ≥ 2, or for (j in 1:M) " +
                                  st.variable + "[j] ~ … reading " + names[0] + "[tau[j]] (tau data given as values, or a constant, "
                                  "with whole numbers from 1 to " + std::to_string(m.T) + ")";
        double mfrom = 0.0, mto = 0.0;
        if (st.loops.empty() || (st.indices.size() == 0) || !is_name_node(st.indices[0], st.loops[0].index) ||
            !this->known_bound(st.loops[0].from, mfrom) || !this->known_bound(st.loops[0].to, mto))
          this->error(st.node, who + ": " + shape + ".");
        const std::string j = st.loops[0].index;
        // (C401) nodes reading x written into the statement, then the times
        // it reads x at: x[j] (times a:b) or x[tau[j]] (mapped times)
        RecipeValue value = this->inline_path_nodes(st.value, x, m_who);
        std::vector<RecipeValue> reads;
        std::string whole;
        for (const std::string &v : names)
        {
          bool whole_v = false;
          x_reads(value, v, reads, whole_v);
          if (whole_v && whole.empty())
            whole = v;
        }
        if (!whole.empty())
          this->error(st.node, m_who + ": " + whole + " is read whole; " + shape + ".");
        bool at_j = true, mapped = true, lags = false;
        std::string tau;
        for (const RecipeValue &r : reads)
        {
          // (the time is the first index: x[j], or a row's x[j, ], x[j, d], C405)
          const RecipeValue &ri = r["indices"];
          const bool timed = (ri.size() == 1) || (ri.size() == 2);
          at_j = at_j && timed && (is_name_node(ri[0], j) || is_previous(ri[0], j)); // (C406: or x[j - 1])
          lags = lags || (timed && is_previous(ri[0], j));
          const bool lookup = timed && (kind_of(ri[0]) == "index") && (kind_of(ri[0]["target"]) == "name") &&
                              ri[0]["target"]["namespace"].as_string().empty() && (ri[0]["indices"].size() == 1) &&
                              is_name_node(ri[0]["indices"][0], j);
          if (lookup && tau.empty())
            tau = ri[0]["target"]["name"].as_string();
          mapped = mapped && lookup && (ri[0]["target"]["name"].as_string() == tau);
        }
        if (reads.empty())
          this->error(st.node, m_who + ": " + shape + ".");
        if (at_j)
        {
          // (1a) times a:b: the time loop runs once at the filter's time when
          // it is in a:b, not at all otherwise (incremental weight 1)
          if ((mfrom < 1.0) || (mto > (double)m.T) || (mfrom > mto) || (mfrom != std::floor(mfrom)) || (mto != std::floor(mto)))
            this->error(st.node, m_who + ": the times " + number_text(mfrom) + ":" + number_text(mto) + " are not within 1:" +
                        std::to_string(m.T) + "; " + shape + ".");
          // (C406) a measurement reading x[j - 1] is at the times 2..T only
          if (lags && (mfrom < 2.0))
            this->error(st.node, m_who + ": it reads the previous state at the times from " + number_text(mfrom) + ", and there is "
                        "none at the first time: start its loop at 2 (and write the first time's measurement, if any, as its own statement, for (t in 1:1) " + st.variable + "[t] ~ …).");
          ModelStatement in = st;
          in.value = value;
          this->path_lagged.clear();
          ModelStatement out = this->path_statement(in, j, this->path_rewrite(value, x, j, 2, m.T, m_who), st.indices);
          if ((mfrom > 1.0) || (mto < (double)m.T))
          {
            auto bound = [&](const std::string &f, double number) {
              RecipeValue call = RecipeValue::list();
              call.push_back(RecipeValue("call"), "expression");
              call.push_back(RecipeValue(f), "function");
              call.push_back(RecipeValue(""), "namespace");
              RecipeValue arguments = RecipeValue::list();
              arguments.push_back(out.loops[0].from, "");
              arguments.push_back(number_element(number, st.node), "");
              call.push_back(arguments, "arguments");
              return positioned(call, st.node);
            };
            const RecipeValue from = bound("max", mfrom), to = bound("min", mto);
            out.loops[0].from = from;
            out.loops[0].to = to;
          }
          if (lags)
          {
            m.lagged.push_back(out);
            m.lagged_states.insert(this->path_lagged.begin(), this->path_lagged.end());
          }
          else
            m.measurements.push_back(out);
        }
        else if (mapped)
        {
          // (1b) mapped times: a table made when compiling gives, for each
          // time, the j's with tau[j] = t (ordered by time); the statement
          // loops over them, so a time with none has no term
          arma::mat times;
          bool known = false;
          for (const auto &item : this->literal_data)
            if (item.first == tau)
            {
              times = item.second.as_matrix();
              known = true;
            }
          if (!known && this->constant_names.count(tau))
          {
            const RecipeValue *given = NULL;
            if (this->constant_values.is_list() && this->constant_values.contains(tau))
              given = &this->constant_values[tau];
            else if (this->constants.contains(tau))
              given = &this->constants[tau];
            if ((given != NULL) && given->is_numeric())
            {
              times = given->as_matrix();
              known = true;
            }
          }
          if (!known)
            this->error(st.node, m_who + ": the times " + tau + " are not data given as values or a constant, so they are not known "
                        "when compiling (times given by a function are not available yet).");
          if ((mfrom != 1.0) || (mto != std::floor(mto)) || (mto < 1.0) || ((double)times.n_elem < mto))
            this->error(st.node, m_who + ": the loop over " + j + " runs from 1 to M, with M at most the " +
                        std::to_string(times.n_elem) + " elements of " + tau + ".");
          const size_t M = (size_t)mto;
          std::vector<std::vector<size_t>> at(m.T);
          for (size_t q = 0; q < M; ++q)
          {
            const double v = times(q);
            if ((v < 1.0) || (v > (double)m.T) || (v != std::floor(v)))
              this->error(st.node, m_who + ": " + tau + "[" + std::to_string(q + 1) + "] = " + number_text(v) + " is not a time "
                          "(a whole number from 1 to " + std::to_string(m.T) + ").");
            at[(size_t)v - 1].push_back(q + 1);
          }
          const std::string table = "ilike_path_" + names[0] + "_" + std::to_string(++this->path_tables);
          std::string first = "static const int " + table + "_first[] = {0", order = "static const int " + table + "_order[] = {";
          size_t count = 0;
          for (size_t t = 0; t < m.T; ++t)
          {
            for (size_t q : at[t])
              order += std::string(count++ == 0 ? "" : ", ") + std::to_string(q);
            first += ", " + std::to_string(count);
          }
          m.tables += "// the observations of " + st.variable + " at each time of " + x + " (" + tau + ", Route B)\n" + first +
                      "};\n" + order + "};\n";
          // x[tau[j]] is x at the time; j is the table's entry
          const std::string time = "ilike_path_time_index";
          const std::string position = "ilike_path_position";
          RecipeValue time_node = RecipeValue::list();
          time_node.push_back(RecipeValue("name"), "expression");
          time_node.push_back(RecipeValue(time), "name");
          time_node.push_back(RecipeValue(""), "namespace");
          RecipeValue mapped_value = value;
          for (const std::string &v : names)
            mapped_value = replace_x_times(mapped_value, v, time_node);
          auto generated = [&](const std::string &code) {
            RecipeValue g = RecipeValue::list();
            g.push_back(RecipeValue("generated_code"), "expression");
            g.push_back(RecipeValue(code), "code");
            return positioned(g, st.node);
          };
          std::map<std::string, RecipeValue> by;
          by[j] = generated(table + "_order[" + position + "]");
          ModelStatement out = st;
          out.value = this->path_rewrite(replace_names(mapped_value, by), x, time, 2, m.T, m_who);
          out.indices = replace_names(st.indices, by);
          out.loops.clear();
          ModelStatement timed = this->path_statement(st, time, RecipeValue::list(), RecipeValue::list());
          out.loops.push_back(timed.loops[0]);
          ModelLoop over;
          over.index = position;
          over.from = generated(table + "_first[" + time + " - 1]");
          over.to = generated(table + "_first[" + time + "] - 1");
          out.loops.push_back(over);
          for (size_t q = 1; q < st.loops.size(); ++q)
          {
            ModelLoop inner = st.loops[q];
            inner.from = replace_names(inner.from, by);
            inner.to = replace_names(inner.to, by);
            out.loops.push_back(inner);
          }
          m.measurements.push_back(out);
        }
        else
          this->error(st.node, m_who + ": " + listed + " is read at different times, or not as " + names[0] + "[" + j + "], " + names[0] + "[" + j +
                      " - 1] or " + names[0] + "[tau[" + j + "]]; " + shape + ".");
        taken.push_back(k);
      }
      for (size_t k : taken)
      {
        std::set<std::string> found = this->statement_parameters(this->model_statements[k]);
        m.reads.insert(found.begin(), found.end());
      }
      for (const std::string &v : names)
        m.reads.erase(v);
      // the statements leave the model; the factors left without one
      std::set<std::string> touched;
      for (size_t k : taken)
        touched.insert(this->model_statements[k].observed ? this->model_statements[k].variable : std::string("model_prior"));
      std::vector<ModelStatement> kept;
      for (size_t k = 0; k < this->model_statements.size(); ++k)
        if (std::find(taken.begin(), taken.end(), k) == taken.end())
          kept.push_back(this->model_statements[k]);
      this->model_statements = kept;
      for (const std::string &factor : touched)
      {
        bool left = false;
        for (const ModelStatement &st : this->model_statements)
          if ((st.op != "<-") && ((factor == "model_prior") ? ((st.op == "~") && !st.observed) : (st.variable == factor)))
            left = true;
        if (!left)
          this->path_emptied.insert(factor);
      }
      this->path_models.push_back(m);
      this->path_vars.clear();
      this->path_rows.clear();
    }
  }

  // Route B: the inner model of each path model, in this file's library, and
  // its factor ssm(…, path = x) in place of the statements
  void build_path_models()
  {
    for (const PathModel &m : this->path_models)
    {
      const std::string &x = m.x;
      std::string suffix = "path_" + x;
      std::replace(suffix.begin(), suffix.end(), ',', '_');
      auto indent = [](const std::string &body) {
        std::string out, line;
        std::stringstream lines(body);
        while (std::getline(lines, line)) out += "  " + line + "\n";
        return out;
      };
      const std::string outside = "  catch (const ilike_model_outside &)\n  {\n    return -std::numeric_limits<double>::infinity();\n  }\n";
      RecipeValue inner_factors = RecipeValue::list();
      std::vector<const ModelStatement*> initials, transition_statements;
      for (const ModelStatement &st : m.initials)
        initials.push_back(&st);
      for (const ModelStatement &st : m.transitions)
        transition_statements.push_back(&st);

      // the first state: its log density (the sum over the path's
      // variables), its draw given the parameters (the variables in their
      // order, each draw readable by the next: C404), its gradient
      {
        CodeContext context;
        context.prior = true;
        std::string log = "ilike_model_log_prior_" + suffix;
        // (C405: a row's elements, for (d in 1:D) x[1, d] ~ …, are summed in their loop)
        std::string sum = "double log_density = 0.0;\n";
        for (const ModelStatement *st : initials)
        {
          CodeContext with_loops = context, loop_context = context;
          for (const ModelLoop &loop : st->loops)
            with_loops.indices.insert(loop.index);
          sum += this->loops_code(*st, loop_context, "log_density += " + this->density_code(*st, this->target_code(*st, with_loops, false), with_loops) + ";\n", "");
        }
        this->deferred_function_code += "// the first state of the path " + x + " (Route B)\ndouble " + log +
                                        "(const Parameters &parameters)\n{\n  try\n  {\n" + indent(indent(sum)) + "    return log_density;\n  }\n" +
                                        outside + "}\n\n";
        std::string simulate = "ilike_model_simulate_prior_" + suffix;
        std::string draws;
        for (const ModelStatement *st : initials)
        {
          const std::string v = quoted(st->variable);
          if (!m.rows.count(st->variable))
            draws += "  {\n    arma::mat ilike_drawn(1, 1, arma::fill::value((double)(" + this->random_code(*st, context) + ")));\n"
                     "    ilike_own[" + v + "] = ilike_drawn;\n    parameters[" + v + "] = ilike_drawn;\n  }\n";
          else if ((st->indices.size() == 0))
            // (C405) a row x[1, ] ~ mvnorm(…): the draw is the state's column
            draws += "  {\n    arma::mat ilike_drawn = arma::mat(" + this->random_code(*st, context) + ");\n"
                     "    ilike_own[" + v + "] = ilike_drawn;\n    parameters[" + v + "] = ilike_drawn;\n  }\n";
          else
          {
            // (C405) a row's elements x[1, d]: the column sized by d's loop, its elements drawn in order
            CodeContext with_loops = context, loop_context = context;
            for (const ModelLoop &loop : st->loops)
              with_loops.indices.insert(loop.index);
            draws += "  parameters[" + v + "] = arma::mat((arma::uword)(" + this->scalar_code(st->loops.back().to, context) + "), 1, arma::fill::zeros);\n" +
                     indent(this->loops_code(*st, loop_context, this->target_code(*st, with_loops, true) + " = (double)(" +
                                             this->random_code(*st, with_loops) + ");\n", "")) +
                     "  ilike_own[" + v + "] = parameters[" + v + "];\n";
          }
        }
        this->deferred_function_code += "Parameters " + simulate + "(RandomNumberGenerator &rng, const Parameters &ilike_given)\n{\n"
                                        "  Parameters parameters = ilike_given;\n  Parameters ilike_own;\n" + draws + "  return ilike_own;\n}\n\n";
        RecipeValue factor = RecipeValue::list();
        factor.push_back(this->placeholder(log, "evaluate_log_prior"), "evaluate_log_prior");
        factor.push_back(this->placeholder(simulate, "simulate_prior_given"), "simulate_prior_given");
        std::string gradient = this->generate_gradient("prior_" + suffix, initials, true);
        if (!gradient.empty())
          factor.push_back(this->placeholder(gradient, "evaluate_gradient_log_prior"), "evaluate_gradient_log_prior");
        inner_factors.push_back(factor);
      }

      // the transition: each variable's x[t] statement, in order, the new
      // state read from the proposed parameters (in the draw, the variables
      // already drawn: proposed_parameters is then the draw so far) and the
      // previous one from the parameters
      RecipeValue transition = RecipeValue::list();
      {
        CodeContext context;
        context.prior = true;
        context.data = "proposed_parameters";
        std::string simulate = "ilike_model_simulate_transition_" + suffix;
        std::string draws, sums, gradients;
        bool gradient_available = true;
        for (const ModelStatement *st : transition_statements)
        {
          CodeContext loop_context = context;
          CodeContext with_t = context;
          for (const ModelLoop &loop : st->loops)
            with_t.indices.insert(loop.index);
          const std::string v = quoted(st->variable);
          std::string draw;
          if (!m.rows.count(st->variable))
            draw = "ilike_own[" + v + "] = arma::mat(1, 1, arma::fill::value((double)(" + this->random_code(*st, with_t) + ")));\n";
          else if ((st->indices.size() == 0))
            draw = "ilike_own[" + v + "] = arma::mat(" + this->random_code(*st, with_t) + ");\n"; // (C405: a row x[t, ])
          else
          {
            // (C405) a row's elements x[t, d]: the column sized by d's loop
            draws += "ilike_own[" + v + "] = arma::mat((arma::uword)(" + this->scalar_code(st->loops.back().to, context) + "), 1, arma::fill::zeros);\n";
            draw = "ilike_own[" + v + "](" + this->index_code(st->indices[0], with_t) + ") = (double)(" + this->random_code(*st, with_t) + ");\n";
          }
          draws += this->loops_code(*st, loop_context, draw, "");
          CodeContext log_loop = context;
          sums += this->loops_code(*st, log_loop, "log_density += " + this->term_code(*st, with_t) + ";\n", "");
          try
          {
            CodeContext gradient_loop = context;
            gradients += this->loops_code(*st, gradient_loop, this->term_gradient_code(*st, with_t), "");
          }
          catch (std::exception &)
          {
            gradient_available = false; // (no gradient: refused, or differenced if chosen, C402/C403)
          }
        }
        this->deferred_function_code += "// the transition of the path " + x + " (Route B)\nParameters " + simulate +
                                        "(RandomNumberGenerator &rng, const Parameters &parameters)\n{\n  Parameters ilike_own;\n"
                                        "  const Parameters &proposed_parameters = ilike_own;\n  (void)proposed_parameters;\n" +
                                        indent(draws) + "  return ilike_own;\n}\n\n";
        std::string log = "ilike_model_log_transition_" + suffix;
        this->deferred_function_code += "double " + log + "(const Parameters &proposed_parameters, const Parameters &parameters)\n{\n"
                                        "  try\n  {\n    double log_density = 0.0;\n" + indent(indent(sums)) +
                                        "    return log_density;\n  }\n" + outside + "}\n\n";
        transition.push_back(this->placeholder(simulate, "simulate_transition_model"), "simulate_transition_model");
        transition.push_back(this->placeholder(log, "evaluate_log_transition_model"), "evaluate_log_transition_model");
        if (gradient_available)
        {
          std::string gradient = "ilike_model_gradient_transition_" + suffix;
          this->deferred_function_code += "arma::mat " + gradient + "(const std::string &variable, const Parameters &proposed_parameters, "
                                          "const Parameters &parameters)\n{\n  std::vector<std::string> variables(1, variable);\n"
                                          "  std::vector<arma::mat> gradients;\n  ilike_model_gradients ilike_G(variables, gradients, parameters);\n"
                                          "  try\n  {\n" + indent(indent(gradients)) + "  }\n  catch (const ilike_model_outside &)\n  {\n"
                                          "    for (arma::mat &g : gradients) g.fill(arma::datum::nan);\n  }\n  return gradients[0];\n}\n\n";
          transition.push_back(this->placeholder(gradient, "evaluate_gradient_log_transition_model"), "evaluate_gradient_log_transition_model");
        }
        transition.push_back(RecipeValue(m.names[0]), "transition_variable");
      }

      // the measurements at time t; (C406) those reading the previous state
      // in a factor of their own, which the filter evaluates with the
      // ancestor's state (ilike_previous_<v>)
      this->deferred_function_code += m.tables;
      size_t lagged_factor = 0;
      for (int group = 0; group < 2; ++group)
      {
      const std::vector<ModelStatement> &these = (group == 0) ? m.measurements : m.lagged;
      const std::string kind = (group == 0) ? std::string("") : std::string("lagged_");
      if (!these.empty())
      {
        std::string log = "ilike_model_log_likelihood_" + kind + suffix;
        std::string body = "double log_density = 0.0;\n";
        std::vector<const ModelStatement*> statements;
        for (const ModelStatement &st : these)
        {
          CodeContext term_context;
          for (const ModelLoop &loop : st.loops)
            term_context.indices.insert(loop.index);
          CodeContext fresh;
          body += this->loops_code(st, fresh, "log_density += " + this->term_code(st, term_context) + ";\n", "");
          statements.push_back(&st);
        }
        body += "return log_density;\n";
        this->deferred_function_code += "// the measurements of the path " + x + std::string(group == 0 ? "" : " reading the previous state") +
                                        " at one time (Route B)\ndouble " + log +
                                        "(const Parameters &parameters, const Data &data)\n{\n  try\n  {\n" + indent(indent(body)) +
                                        "  }\n" + outside + "}\n\n";
        RecipeValue factor = RecipeValue::list();
        factor.push_back(this->placeholder(log, "evaluate_log_likelihood"), "evaluate_log_likelihood");
        std::string gradient = this->generate_gradient("likelihood_" + kind + suffix, statements, false);
        if (!gradient.empty())
          factor.push_back(this->placeholder(gradient, "evaluate_gradient_log_likelihood"), "evaluate_gradient_log_likelihood");
        inner_factors.push_back(factor);
        if (group == 1)
          lagged_factor = inner_factors.size();
      }
      }

      // the times: index ilike_path_index from 0 to T - 1 (t = index + 1)
      RecipeValue time_arguments = RecipeValue::list();
      auto name_argument = [&](const std::string &name) {
        RecipeValue node = RecipeValue::list();
        node.push_back(RecipeValue("name"), "expression");
        node.push_back(RecipeValue(name), "name");
        node.push_back(RecipeValue(""), "namespace");
        return positioned(node, m.transitions[0].node);
      };
      time_arguments.push_back(name_argument("ilike_path_index"), "");
      time_arguments.push_back(number_element(0.0, m.transitions[0].node), "");
      time_arguments.push_back(number_element((double)(m.T - 1), m.transitions[0].node), "");
      time_arguments.push_back(name_argument("ilike_path_time"), "");
      time_arguments.push_back(number_element(0.0, m.transitions[0].node), "");
      time_arguments.push_back(name_argument("ilike_path_dt"), "");
      time_arguments.push_back(number_element(1.0, m.transitions[0].node), "");
      time_arguments.push_back(number_element(1.0, m.transitions[0].node), "");
      RecipeValue time_call = RecipeValue::list();
      time_call.push_back(RecipeValue("call"), "expression");
      time_call.push_back(RecipeValue("ssm"), "function");
      time_call.push_back(RecipeValue(""), "namespace");
      time_call.push_back(time_arguments, "arguments");
      RecipeValue method = RecipeValue::list();
      method.push_back(this->builtin_node(positioned(time_call, m.transitions[0].node), false), "ssm");
      RecipeValue methods = RecipeValue::list();
      methods.push_back(method);
      RecipeValue transitions = RecipeValue::list();
      transitions.push_back(transition);

      RecipeValue inner = RecipeValue::list();
      inner.push_back(inner_factors, "factor");
      inner.push_back(transitions, "transition_model");
      inner.push_back(methods, "method");
      RecipeValue parameters = RecipeValue::list();
      parameters.push_back(RecipeValue(x), "path");
      if (m.particles > 0.0)
        parameters.push_back(RecipeValue(m.particles), "particles");
      // (C401) the data are passed to the filter whole (no series read by
      // the time's row)
      parameters.push_back(RecipeValue::list(), "series");
      if (m.block_differences)
        parameters.push_back(RecipeValue(true), "block_differences");
      if (lagged_factor > 0)
      {
        parameters.push_back(RecipeValue((double)lagged_factor), "lagged");
        parameters.push_back(RecipeValue(std::vector<std::string>(m.lagged_states.begin(), m.lagged_states.end())), "lagged_states");
      }
      RecipeValue node = RecipeValue::list();
      node.push_back(RecipeValue("ssm"), "type");
      node.push_back(RecipeValue(x), "model_file");
      node.push_back(inner, "model");
      node.push_back(parameters, "parameters");
      RecipeValue factor = RecipeValue::list();
      factor.push_back(node, "algorithmic_likelihood");
      this->factor_entries.push_back(factor);
      this->factor_numbers[x] = this->factor_entries.size();
      std::set<std::string> reads = m.reads;
      reads.erase("ilike_path_index");
      this->generated_factor_reads[this->factor_entries.size()] = reads;
    }
    // the factors the path models left with no statement
    std::set<size_t> removed;
    for (const std::string &name : this->path_emptied)
      if (this->model_factor_position.count(name))
        removed.insert(this->model_factor_position.at(name));
    this->remove_factor_positions(removed);
  }

  void integrate_out(const RecipeValue &inner_prior_factor, const std::set<std::string> &inner_prior_reads, bool no_outer_prior)
  {
    const Integration &integration = this->integrations[0];
    const std::string &u = integration.variable;
    if (inner_prior_factor.is_null())
      this->error(integration.node, "integrate " + u + ": " + u + " has no distribution in the model statements (" + u + " ~ …).");
    // (found 2026-12-04, dev/bugs.md) a parameter of a field's normalising
    // constant: the field's normaliser (an estimate, normaliser = sav(…), or
    // unknown) is a factor of its own, outside the statements the inner
    // model is made from, so it would stay in the outer model and read u,
    // which the integration takes out (the run stopped with "variable not
    // found"). Refused, with what to do instead.
    for (const UnnormalisedStatement &field : this->unnormalised)
      if (std::find(field.normaliser.begin(), field.normaliser.end(), u) != field.normaliser.end())
        this->error(integration.node, "integrate " + u + ": " + u + " is a parameter of the normalising constant of the field " + field.variable +
                    (field.estimated ? ", whose normaliser is estimated by a factor of its own (normaliser = …)"
                                     : ", whose normaliser is not known") +
                    ". That factor is not part of the model the inner algorithm integrates over (only the statements' data terms are), "
                    "so integrating out " + u + " is not available: keep " + u + " in the model and move it (with exchange(…), or with "
                    "moves using the estimate of the normaliser).");
    // the data factors that read u, in their order
    std::vector<std::string> inner_observed;
    for (const ModelStatement &st : this->model_statements)
    {
      if (!this->likelihood_term(st) ||
          std::find(inner_observed.begin(), inner_observed.end(), st.variable) != inner_observed.end())
        continue;
      if (this->statements_read({&st}).count(u))
        inner_observed.push_back(st.variable);
    }
    // (AS5, owner 2026-12-04: "via theta") in a model with reparameterise
    // theta = …, a likelihood written as a function reads theta = A a + B i,
    // so it depends on a and i: integrating out either takes it in. Elsewhere
    // ilike cannot tell what such a function reads, so it stays outside.
    std::vector<size_t> inner_function_factors;
    if (!this->reparameterisation_info.is_null() &&
        ((u == this->reparameterisation_info["active"].as_string()) || (u == this->reparameterisation_info["inactive"].as_string())))
      for (const std::string &name : this->reparameterised_factor_names)
        inner_function_factors.push_back(this->factor_numbers.at(name) - 1);
    // (AS7, C442) when u is the model's only parameter (beside the variable
    // that holds its points, is(…, as = T)), a likelihood written as a
    // function can read nothing else: it is taken in too
    if (this->reparameterisation_info.is_null() && !this->function_likelihood_names.empty())
    {
      std::string points_variable;
      if (kind_of(integration.method) == "call")
      {
        Arguments arguments = this->split_arguments(integration.method);
        if (arguments.has("as") && (kind_of(arguments.named["as"]) == "name"))
          points_variable = arguments.named["as"]["name"].as_string();
      }
      bool only_parameter = true;
      for (const std::string &name : this->model_parameter_names())
        if ((name != u) && (name != points_variable))
          only_parameter = false;
      if (only_parameter)
        for (const std::string &name : this->function_likelihood_names)
          inner_function_factors.push_back(this->factor_numbers.at(name) - 1);
    }
    if (inner_observed.empty() && inner_function_factors.empty())
      this->error(integration.node, "integrate " + u + ": no data depend on " + u + ", so there is nothing to integrate" +
                  (this->function_likelihood_names.empty() ? std::string(".") :
                   std::string(" (a likelihood written as a function, such as factor " + this->function_likelihood_names[0] +
                               ", is taken in only when integrating out the model's only parameter, or in a model with reparameterise "
                               "theta = … when integrating out one of its new variables: the function reads theta; otherwise ilike "
                               "cannot tell what it reads).")));
    // the positions of the inner data factors, in the model's order
    std::vector<size_t> inner_positions = inner_function_factors;
    for (const std::string &name : inner_observed)
      inner_positions.push_back(this->model_factor_position.at(name));
    std::sort(inner_positions.begin(), inner_positions.end());
    RecipeValue inner_factors = RecipeValue::list();
    inner_factors.push_back(inner_prior_factor);
    std::set<size_t> removed;
    // what the factor reads (so that a move on other parameters skips it); a
    // function may read anything, so with one inside, no reads are recorded
    std::set<std::string> reads = inner_prior_reads;
    for (size_t position : inner_positions)
    {
      inner_factors.push_back(this->factor_entries[position]);
      removed.insert(position);
      auto found = this->generated_factor_reads.find(position + 1);
      if (found != this->generated_factor_reads.end())
        reads.insert(found->second.begin(), found->second.end());
    }
    reads.erase(u);
    // (R2c) with as = P the points are P's rows: the factor reads P
    {
      const RecipeValue &settings = integration.method["arguments"];
      std::vector<std::string> keys = settings.names();
      for (size_t k = 0; k < settings.size(); ++k)
        if ((k < keys.size()) && (keys[k] == "as") && (kind_of(settings[k]) == "name"))
          reads.insert(settings[k]["name"].as_string());
    }
    // (a model whose only prior was u's: its outer prior factor is empty)
    if (no_outer_prior && this->model_factor_position.count("model_prior"))
      removed.insert(this->model_factor_position.at("model_prior"));

    // the settings: named (abc(…) is the same as is(…), rare_event_abc(…) as
    // smc(…)); for smc, the moves, sequence, termination, target and
    // resampling make the inner algorithm, as in an algorithm section
    const std::string method = integration.method["function"].as_string();
    const bool smc = (method == "smc") || (method == "rare_event_abc");
    static const std::set<std::string> algorithm_keys = {"move", "sequence", "termination", "target", "resampling", "resampling_scheme"};
    const RecipeValue &arguments = integration.method["arguments"];
    std::vector<std::string> keys = arguments.names();
    RecipeValue parameters = RecipeValue::list();
    RecipeValue statements = RecipeValue::list();
    for (size_t k = 0; k < arguments.size(); ++k)
    {
      std::string key = (k < keys.size()) ? keys[k] : "";
      if (key.empty())
        this->error(arguments[k], method + "(…): its settings are named (e.g. " + (smc ? "particles" : "points") + " = 1000).");
      if (smc && algorithm_keys.count(key))
      {
        // as the statement "key = value" (or "move m = value") of an algorithm section
        RecipeValue statement = integration.node;
        RecipeValue target = integration.node["target"];
        target.set("name", RecipeValue(key == "move" ? "m" + std::to_string(statements.size() + 1) : key));
        statement.set("keyword", RecipeValue(key == "move" ? "move" : ""));
        statement.set("target", target);
        statement.set("operator", RecipeValue("="));
        statement.set("value", arguments[k]);
        statements.push_back(statement);
        continue;
      }
      // (R2c) as = P: the name of the variable whose rows are the points
      if (key == "as")
      {
        if (method != "is")
          this->error(arguments[k], "integrate " + u + ": as = P (the points as a variable) goes with is(points = N, …).");
        parameters.push_back(RecipeValue(arguments[k]["name"].as_string()), key);
        continue;
      }
      parameters.push_back(this->value_of(arguments[k]), key);
    }
    RecipeValue inner = RecipeValue::list();
    inner.push_back(inner_factors, "factor");
    if (smc)
    {
      // the inner algorithm: its moves on u evaluate every inner factor (no
      // index computed from the outer factors' numbers), and may move u
      RecipeValue section = RecipeValue::list();
      section.push_back(RecipeValue("integrate_" + u), "name");
      section.push_back(statements, "statements");
      std::map<size_t, std::set<std::string>> outer_reads;
      std::swap(outer_reads, this->generated_factor_reads);
      this->lowering_inner_algorithm = true;
      RecipeValue algorithm = this->build_algorithm(section);
      this->lowering_inner_algorithm = false;
      std::swap(outer_reads, this->generated_factor_reads);
      RecipeValue algorithms = RecipeValue::list();
      algorithms.push_back(algorithm, "main");
      inner.push_back(algorithms, "algorithms");
    }
    RecipeValue node = RecipeValue::list();
    node.push_back(RecipeValue(smc ? "smc" : "is"), "type");
    node.push_back(RecipeValue(u), "model_file");
    node.push_back(inner, "model");
    node.push_back(parameters, "parameters");
    // (dev/plan.md 3.21 (c4)) the data depending on u are ABC kernels only:
    // an inner SMC through decreasing tolerances may then stop early in an
    // outer MCMC move (its increments are bounded by the kernels' maxima)
    bool kernels_only = inner_function_factors.empty();
    for (const ModelStatement &st : this->model_statements)
      if (this->likelihood_term(st) &&
          (std::find(inner_observed.begin(), inner_observed.end(), st.variable) != inner_observed.end()))
      {
        std::string f = (st.op == "~") ? st.value["function"].as_string() : std::string();
        bool kernel = (f == "abc_uniform") || (f == "abc_gaussian") ||
                      ((st.op == "+=") && cpp_term(st.value) && this->cpp_term_kernel(st.value));
        if (!kernel)
          kernels_only = false;
      }
    node.push_back(RecipeValue(kernels_only), "kernels_only");
    RecipeValue factor = RecipeValue::list();
    factor.push_back(node, "algorithmic_likelihood");
    size_t position = this->factor_numbers.at(u) - 1;
    this->factor_entries[position] = factor;
    if (inner_function_factors.empty())
      this->generated_factor_reads[position + 1] = reads;
    else
      this->generated_factor_reads.erase(position + 1);
    this->remove_factor_positions(removed);
  }

  // remove factor entries (positions from 0), renumbering the factors after them
  void remove_factor_positions(const std::set<size_t> &removed)
  {
    if (removed.empty())
      return;
    std::vector<size_t> new_position(this->factor_entries.size(), 0);
    std::vector<RecipeValue> kept;
    for (size_t p = 0; p < this->factor_entries.size(); ++p)
      if (!removed.count(p))
      {
        new_position[p] = kept.size();
        kept.push_back(this->factor_entries[p]);
      }
    this->factor_entries = kept;
    for (auto it = this->factor_numbers.begin(); it != this->factor_numbers.end();)
    {
      size_t p = it->second - 1;
      if (removed.count(p))
        it = this->factor_numbers.erase(it);
      else
      {
        it->second = new_position[p] + 1;
        ++it;
      }
    }
    for (auto it = this->model_factor_position.begin(); it != this->model_factor_position.end();)
    {
      if (removed.count(it->second))
        it = this->model_factor_position.erase(it);
      else
      {
        it->second = new_position[it->second];
        ++it;
      }
    }
    std::map<size_t, std::set<std::string>> reads;
    for (const auto &kv : this->generated_factor_reads)
      if (!removed.count(kv.first - 1))
        reads[new_position[kv.first - 1] + 1] = kv.second;
    this->generated_factor_reads = reads;
  }

  // a matrix argument of a Gaussian model: a function (cpp::f, r::f, …), or
  // numbers, for which a function is generated (taking the parameters if
  // with_parameters)
  // (C375, dev/algorithms/conditional-smc.md E (b)) the vector-Jacobian
  // product of a function written as a template, by forward mode (one Dual
  // evaluation per element of the variable) below 10 elements, else reverse
  // mode; `value` is the T expression of the function's output contracted
  // with the adjoint (given p, the ParametersT<T>)
  std::string generated_vjp(const std::string &adjoint_argument, const std::string &dual_value, const std::string &var_value)
  {
    std::string v = "ilike_generated_vjp_" + std::to_string(++this->generated_count);
    this->generated_code += "arma::mat " + v + "(const std::string &variable, " + adjoint_argument + ", const Parameters &parameters)\n{\n"
      "  if (parameters[variable].n_elem < 10)\n  {\n"
      "    const arma::mat &x = parameters[variable];\n    arma::mat gradient(x.n_rows, x.n_cols);\n"
      "    for (arma::uword k = 0; k < x.n_elem; ++k)\n    {\n"
      "      ParametersT<Dual> p(parameters, variable, k);\n" + dual_value + "\n      gradient(k) = s.derivative;\n    }\n"
      "    return gradient;\n  }\n"
      "  return reverse_gradient([&](const ParametersT<Var> &p) {\n" + var_value + "\n    return s; }, variable, parameters);\n}\n\n";
    return v;
  }

  // (C375) a matrix argument of a Gaussian transition or data model (matrix,
  // covariance): as matrix_placeholder; for a C++ function written as a
  // template, template <class T> MatrixT<T> f(const ParametersT<T> &parameters),
  // its double instance in the role, and (role + "_vjp") the gradient of
  // <adjoint, f> in a variable it reads, from which the kernel's gradient in
  // that variable is exact
  // (C376, dev/algorithms/conditional-smc.md E (c)) returns TRUE if the
  // argument is an expression of the parameters (filling reads with what it
  // reads); state names the variables it may not read
  bool push_gaussian_matrix(RecipeValue &entry, const RecipeValue &expression, const std::string &what, bool with_parameters,
                            const std::string &role, const std::set<std::string> &state = std::set<std::string>(),
                            std::set<std::string> *reads = nullptr)
  {
    if (this->is_gaussian_expression(expression))
    {
      std::set<std::string> found = this->push_expression_matrix(entry, expression, what, with_parameters, role, state);
      if (reads != nullptr)
        reads->insert(found.begin(), found.end());
      return true;
    }
    if (!this->is_template_log(expression))
    {
      entry.push_back(this->matrix_placeholder(expression, what, with_parameters, role), role);
      // (numbers: it reads no parameter, so its part of a gradient is zero)
      arma::mat value;
      if (!this->is_function_value(expression) && this->numeric(expression, value))
        entry.push_back(RecipeValue::logicals(std::vector<int>(1, 1)), role + "_numeric");
      return false;
    }
    std::string f = this->cpp_function(expression, what);
    std::string w = "ilike_generated_matrix_" + std::to_string(++this->generated_count);
    this->generated_code += "arma::mat " + w + "(const Parameters &parameters)\n{\n  return matrix_to_arma(::" + f +
                            "<double>(ParametersT<double>(parameters)));\n}\n\n";
    std::string contract = "for (arma::uword i = 0; i < m.n_elem; ++i) s += m(i)*adjoint(i);";
    std::string v = this->generated_vjp("const arma::mat &adjoint",
                                        "      MatrixT<Dual> m = ::" + f + "<Dual>(p); Dual s(0.0); " + contract,
                                        "    MatrixT<Var> m = ::" + f + "<Var>(p); Var s(0.0); " + contract);
    entry.push_back(this->placeholder(w, role), role);
    entry.push_back(this->placeholder(v, "gaussian_matrix_vjp"), role + "_vjp");
    return false;
  }

  // (C376) a matrix argument of a Gaussian model written as an expression of
  // the parameters: not numbers (folded), not a function
  bool is_gaussian_expression(const RecipeValue &expression) const
  {
    if (this->is_function_value(expression))
      return false;
    arma::mat value;
    return !this->numeric(expression, value);
  }

  // (C376, dev/algorithms/conditional-smc.md E (c)) a matrix or covariance
  // written in the language: a scalar expression (1 x 1), a column [e1, e2]
  // or rows [[e11, e12], [e21, e22]] of scalar expressions. Lowered to the two
  // functions a template gives (C375): its value, element by element as the
  // model statements' code (scalar_code), and (role + "_vjp") the gradient of
  // <adjoint, M> in a variable, by the model statements' reverse-mode adjoint
  // code (gradient_code), so its part of a gradient is exact. Returns the
  // parameters it reads.
  std::set<std::string> push_expression_matrix(RecipeValue &entry, const RecipeValue &expression, const std::string &what,
                                               bool with_parameters, const std::string &role, const std::set<std::string> &state)
  {
    if (!with_parameters)
      this->error(expression, what + " is an expression of the parameters, so the C++ functions beside it must take the "
                  "parameters (const Parameters &parameters).");
    if (this->uses_runtime_data(expression))
      this->error(expression, what + " reads data given at run time, which its function does not receive: "
                  "write the values in the data section, or as a constant.");
    // (C380) a whole matrix by name (covariance = S: a parameter, a constant
    // or data given as values), or the diagonal matrix of a vector so named
    // (diag(v)): its value read whole, its adjoint added to the variable's
    // gradient whole (or on the diagonal)
    {
      const bool is_diag = (kind_of(expression) == "call") && expression["namespace"].as_string().empty() &&
                           (expression["function"].as_string() == "diag") && (expression["arguments"].size() == 1);
      const RecipeValue &target = is_diag ? expression["arguments"][0] : expression;
      if ((kind_of(target) == "name") && target["namespace"].as_string().empty() &&
          !this->is_deterministic(target["name"].as_string()))
        return this->push_whole_matrix(entry, target, what, role, state, is_diag);
    }
    // the elements, column-major ((C380) a null element is a zero; (C388)
    // matrix arithmetic lowered element by element)
    std::vector<RecipeValue> elements;
    arma::uword rows = 1, columns = 1;
    this->matrix_elements(expression, what, rows, columns, elements);
    if (elements.empty())
      this->error(expression, what + " has no elements.");
    std::set<std::string> found;
    this->read_parameters(expression, found);
    for (const std::string &name : found)
      if (state.count(name) || this->state_names.count(name))
        this->error(expression, what + " reads the state " + name + ": a linear-Gaussian model's matrix and covariance may "
                    "read only parameters (a mean that depends on the state is nonlinear_gaussian(function = …)).");
    this->gaussian_expressions.push_back(std::make_pair(expression, found));
    CodeContext context;
    context.prior = true;
    std::string w = "ilike_generated_matrix_" + std::to_string(++this->generated_count);
    std::string value = "arma::mat " + w + "(const Parameters &parameters)\n{\n  arma::mat ilike_m(" + std::to_string(rows) + ", " +
                        std::to_string(columns) + ");\n";
    std::string vjp = "arma::mat " + w + "_vjp(const std::string &variable, const arma::mat &adjoint, const Parameters &parameters)\n{\n"
                      "  std::vector<std::string> variables(1, variable);\n  std::vector<arma::mat> gradients;\n"
                      "  ilike_model_gradients ilike_G(variables, gradients, parameters);\n";
    for (size_t k = 0; k < elements.size(); ++k)
    {
      if (elements[k].is_null())
      {
        value += "  ilike_m(" + std::to_string(k) + ") = 0.0;\n";
        continue;
      }
      value += "  ilike_m(" + std::to_string(k) + ") = " + this->scalar_code(elements[k], context) + ";\n";
      vjp += indented_code(this->gradient_code(elements[k], "adjoint(" + std::to_string(k) + ")", context));
    }
    value += "  return ilike_m;\n}\n\n";
    vjp += "  return gradients[0];\n}\n\n";
    this->deferred_function_code += "// " + what + " written as an expression (C376)\n" + value + vjp;
    entry.push_back(this->placeholder(w, role), role);
    if (found.empty())
      entry.push_back(RecipeValue::logicals(std::vector<int>(1, 1)), role + "_numeric");
    else
      entry.push_back(this->placeholder(w + "_vjp", "gaussian_matrix_vjp"), role + "_vjp");
    return found;
  }

  // (C388) small nodes for the element-by-element lowering below, at the
  // position of `at` (for messages)
  static RecipeValue positioned(RecipeValue node, const RecipeValue &at)
  {
    if (at.is_list() && at.contains("line")) node.push_back(at["line"], "line");
    if (at.is_list() && at.contains("column")) node.push_back(at["column"], "column");
    return node;
  }
  static RecipeValue number_element(double x, const RecipeValue &at)
  {
    RecipeValue node = RecipeValue::list();
    node.push_back(RecipeValue("number"), "expression");
    node.push_back(RecipeValue(x), "value");
    return positioned(node, at);
  }
  static RecipeValue binary_element(const std::string &op, const RecipeValue &left, const RecipeValue &right, const RecipeValue &at)
  {
    RecipeValue node = RecipeValue::list();
    node.push_back(RecipeValue("binary"), "expression");
    node.push_back(RecipeValue(op), "operator");
    node.push_back(left, "left");
    node.push_back(right, "right");
    return positioned(node, at);
  }
  static RecipeValue negated_element(const RecipeValue &operand, const RecipeValue &at)
  {
    RecipeValue node = RecipeValue::list();
    node.push_back(RecipeValue("unary"), "expression");
    node.push_back(RecipeValue("-"), "operator");
    node.push_back(operand, "operand");
    return positioned(node, at);
  }

  // (C388) a loop bound known when compiling: numbers, or a scalar constant
  bool known_bound(const RecipeValue &bound, double &value) const
  {
    arma::mat folded;
    if (this->numeric(bound, folded) && (folded.n_elem == 1))
    {
      value = folded(0);
      return true;
    }
    return (kind_of(bound) == "name") && bound["namespace"].as_string().empty() &&
           this->constant_number(bound["name"].as_string(), value);
  }

  // (C388) a deterministic node read whole (S, with S[i] <- … or
  // S[i, j] <- … in loops from 1 to bounds known when compiling): its
  // elements S[1, 1], S[2, 1], … column-major, each read as the node is
  // with its indices (so its value and gradient are the node's own)
  void node_elements(const RecipeValue &name_node, const std::string &what, arma::uword &rows, arma::uword &columns,
                     std::vector<RecipeValue> &elements)
  {
    const std::string name = name_node["name"].as_string();
    const ModelStatement &st = this->deterministic_statement(name);
    if (this->is_cpp_node(name))
      this->error(name_node, what + ": the C++ node " + name + " cannot be read here (its gradient is not available).");
    if (this->is_whole_node(name) || this->is_row_node(name)) // (M5c)
      this->error(name_node, what + ": the matrix node " + name + " cannot be read here (the matrices of linear_gaussian are lowered element "
                  "by element): write its expression here, or its elements as a node with indices (" + name + "[i, j] <- …).");
    const size_t n = st.indices.size();
    if (n == 0)
    {
      rows = columns = 1;
      elements.push_back(name_node);
      return;
    }
    if (n > 2)
      this->error(name_node, what + ": the deterministic node " + name + " has more than two indices.");
    std::vector<arma::uword> size(2, 1);
    for (size_t k = 0; k < n; ++k)
    {
      const std::string index = (kind_of(st.indices[k]) == "name") ? st.indices[k]["name"].as_string() : std::string();
      const ModelLoop *loop = nullptr;
      for (const ModelLoop &l : st.loops)
        if (l.index == index)
          loop = &l;
      double from = 0.0, to = 0.0;
      if ((loop == nullptr) || !this->known_bound(loop->from, from) || !this->known_bound(loop->to, to) ||
          (from != 1.0) || (to < 1.0) || (to != std::floor(to)))
        this->error(name_node, what + " reads the deterministic node " + name + " whole, so its loops must run from 1 to "
                    "numbers or constants known when compiling (e.g. for (i in 1:2) " + name + "[i] <- …).");
      size[k] = (arma::uword)to;
    }
    rows = size[0];
    columns = size[1];
    for (arma::uword c = 0; c < columns; ++c)
      for (arma::uword r = 0; r < rows; ++r)
      {
        RecipeValue indices = RecipeValue::list();
        indices.push_back(number_element((double)(r + 1), name_node), "");
        if (n == 2)
          indices.push_back(number_element((double)(c + 1), name_node), "");
        RecipeValue indexed = RecipeValue::list();
        indexed.push_back(RecipeValue("index"), "expression");
        indexed.push_back(name_node, "target");
        indexed.push_back(indices, "indices");
        elements.push_back(positioned(indexed, name_node));
      }
  }

  // (C376, C380, C388) the elements (column-major; a null element is a zero)
  // of a matrix written in the language: numbers; a column [e1, e2] or rows
  // [[e11, e12], [e21, e22]] of scalar expressions; diag([e1, e2]) or diag(n);
  // a deterministic node read whole; and, element by element, a scalar times
  // or divided into a matrix, the sum or difference of two matrices of the
  // same size (or of a matrix and a scalar, added to every element, as in
  // R), a matrix negated. Anything else is a scalar expression (1 x 1).
  void matrix_elements(const RecipeValue &expression, const std::string &what, arma::uword &rows, arma::uword &columns,
                       std::vector<RecipeValue> &elements)
  {
    const std::string kind = kind_of(expression);
    elements.clear();
    // numbers (diag(3), [[1, 0], [0, 2]], …), folded
    arma::mat value;
    if ((kind != "number") && this->numeric(expression, value))
    {
      rows = value.n_rows;
      columns = value.n_cols;
      for (arma::uword k = 0; k < value.n_elem; ++k)
        elements.push_back((value(k) == 0.0) ? RecipeValue() : number_element(value(k), expression));
      return;
    }
    if ((kind == "call") && expression["namespace"].as_string().empty() && (expression["function"].as_string() == "diag"))
    {
      // (C380) diag([e1, e2, …]): the diagonal matrix of a column of
      // expressions; (C388) diag(v) of a deterministic node v read whole
      const RecipeValue &arguments = expression["arguments"];
      std::vector<RecipeValue> items;
      if ((arguments.size() == 1) && (kind_of(arguments[0]) == "vector"))
      {
        for (size_t i = 0; i < arguments[0]["elements"].size(); ++i)
          items.push_back(arguments[0]["elements"][i]);
      }
      else if ((arguments.size() == 1) && (kind_of(arguments[0]) == "name") && arguments[0]["namespace"].as_string().empty() &&
               this->is_deterministic(arguments[0]["name"].as_string()))
      {
        arma::uword r = 1, c = 1;
        this->node_elements(arguments[0], what, r, c, items);
        if ((r != 1) && (c != 1))
          this->error(expression, what + ": diag(v) needs a vector; " + arguments[0]["name"].as_string() + " is a matrix.");
      }
      else
        this->error(expression, what + ": diag(v) with v a column of expressions [e1, e2, …], a vector parameter by name "
                    "(alone), a deterministic vector node, or diag(n).");
      rows = columns = items.size();
      for (arma::uword c = 0; c < columns; ++c)
        for (arma::uword r = 0; r < rows; ++r)
          elements.push_back((r == c) ? items[(size_t)r] : RecipeValue());
      return;
    }
    if ((kind == "call") && expression["namespace"].as_string().empty() && (expression["function"].as_string() == "t"))
    {
      // (M5a) the transpose: element (i, j) is element (j, i) of A
      if (expression["arguments"].size() != 1)
        this->error(expression, "t(A) takes one argument.");
      std::vector<RecipeValue> inner;
      arma::uword r = 1, c = 1;
      this->matrix_elements(expression["arguments"][0], what, r, c, inner);
      rows = c;
      columns = r;
      for (arma::uword j = 0; j < columns; ++j)
        for (arma::uword i = 0; i < rows; ++i)
          elements.push_back(inner[(size_t)(j + i*r)]);
      return;
    }
    if ((kind == "call") && expression["namespace"].as_string().empty() && (expression["function"].as_string() == "solve"))
      this->error(expression, what + ": solve(…) here only of numbers (folded when compiling): the element-by-element "
                  "form has no linear solve; write the matrix in a factor, or as numbers.");
    if (kind == "vector")
    {
      const RecipeValue &items = expression["elements"];
      bool all_rows = (items.size() > 0);
      for (size_t i = 0; i < items.size(); ++i)
        if (kind_of(items[i]) != "vector" || items[i]["elements"].size() != items[0]["elements"].size())
          all_rows = false;
      if (all_rows)
      {
        rows = items.size();
        columns = items[0]["elements"].size();
        for (arma::uword c = 0; c < columns; ++c)
          for (arma::uword r = 0; r < rows; ++r)
            elements.push_back(items[(size_t)r]["elements"][(size_t)c]);
      }
      else
      {
        rows = items.size();
        columns = 1;
        for (size_t i = 0; i < items.size(); ++i)
        {
          if (kind_of(items[i]) == "vector")
            this->error(expression, what + " is a column [e1, e2] or rows of equal length [[e11, e12], [e21, e22]] of expressions.");
          elements.push_back(items[i]);
        }
      }
      return;
    }
    if ((kind == "name") && expression["namespace"].as_string().empty())
    {
      const std::string name = expression["name"].as_string();
      if (this->is_deterministic(name))
      {
        this->node_elements(expression, what, rows, columns, elements);
        return;
      }
    }
    if (kind == "unary")
    {
      std::vector<RecipeValue> inner;
      this->matrix_elements(expression["operand"], what, rows, columns, inner);
      if (inner.size() == 1)
      {
        elements.push_back(expression);
        return;
      }
      for (const RecipeValue &e : inner)
        elements.push_back(e.is_null() ? RecipeValue() : negated_element(e, expression));
      return;
    }
    if (kind == "binary")
    {
      const std::string op = expression["operator"].as_string();
      std::vector<RecipeValue> left, right;
      arma::uword lr = 1, lc = 1, rr = 1, rc = 1;
      this->matrix_elements(expression["left"], what, lr, lc, left);
      this->matrix_elements(expression["right"], what, rr, rc, right);
      if (op == "%*%")
      {
        // (C407) R's matrix product element by element: (i, j) the sum over
        // k of a(i, k) b(k, j), zeros left out; vectors promoted as in
        // ilike_model_promote
        bool ta = false, tb = false;
        if (lc != rr)
        {
          if ((lc == 1) && (lr == rr))
            ta = true;
          else if ((rc == 1) && (lc == 1))
            tb = true;
          else
            this->error(expression, what + ": the two sides of %*% do not conform (" + std::to_string(lr) + " x " + std::to_string(lc) +
                        " and " + std::to_string(rr) + " x " + std::to_string(rc) + ").");
        }
        const arma::uword n = ta ? 1 : lr, inner = ta ? lr : lc, m = tb ? rr : rc;
        auto a = [&](arma::uword i, arma::uword k) -> const RecipeValue& { return ta ? left[(size_t)k] : left[(size_t)(i + k*lr)]; };
        auto b = [&](arma::uword k, arma::uword j) -> const RecipeValue& { return tb ? right[(size_t)j] : right[(size_t)(k + j*rr)]; };
        rows = n;
        columns = m;
        for (arma::uword j = 0; j < m; ++j)
          for (arma::uword i = 0; i < n; ++i)
          {
            RecipeValue total;
            for (arma::uword k = 0; k < inner; ++k)
            {
              if (a(i, k).is_null() || b(k, j).is_null())
                continue;
              RecipeValue term = binary_element("*", a(i, k), b(k, j), expression);
              total = total.is_null() ? term : binary_element("+", total, term, expression);
            }
            elements.push_back(total);
          }
        return;
      }
      const bool scalar_left = (left.size() == 1), scalar_right = (right.size() == 1);
      if (scalar_left && scalar_right)
      {
        // a scalar expression: as written
        rows = columns = 1;
        elements.push_back(expression);
        return;
      }
      if (op == "*")
      {
        if (!scalar_left && !scalar_right)
          this->error(expression, what + ": \"*\" between two matrices is not available (the matrix product is written %*%).");
      }
      else if (op == "/")
      {
        if (!scalar_right)
          this->error(expression, what + ": a matrix can be divided only by a scalar.");
      }
      else if ((op == "+") || (op == "-"))
      {
        if (!scalar_left && !scalar_right && ((lr != rr) || (lc != rc)))
          this->error(expression, what + ": the two sides of \"" + op + "\" are matrices of different sizes (" +
                      std::to_string(lr) + " x " + std::to_string(lc) + " and " + std::to_string(rr) + " x " +
                      std::to_string(rc) + ").");
      }
      else
        this->error(expression, what + ": \"" + op + "\" is available on scalars only (a matrix may be multiplied or divided "
                    "by a scalar, added to or subtracted from another of its size, negated, or multiplied with %*%).");
      rows = scalar_left ? rr : lr;
      columns = scalar_left ? rc : lc;
      for (arma::uword k = 0; k < rows*columns; ++k)
      {
        const RecipeValue &a = scalar_left ? left[0] : left[(size_t)k];
        const RecipeValue &b = scalar_right ? right[0] : right[(size_t)k];
        if ((op == "/") && b.is_null())
          this->error(expression, what + ": a division by zero.");
        if ((op == "*") || (op == "/"))
          elements.push_back((a.is_null() || b.is_null()) ? RecipeValue() : binary_element(op, a, b, expression));
        else if (a.is_null() && b.is_null())
          elements.push_back(RecipeValue());
        else if (b.is_null())
          elements.push_back(a);
        else if (a.is_null())
          elements.push_back((op == "+") ? b : negated_element(b, expression));
        else
          elements.push_back(binary_element(op, a, b, expression));
      }
      return;
    }
    // a scalar expression
    rows = columns = 1;
    elements.push_back(expression);
  }

  // (C380) a matrix or covariance given whole by name, or diag of a vector so
  // named: its value read whole; the gradient of <adjoint, M> in the variable
  // is the adjoint itself (on the diagonal for diag)
  std::set<std::string> push_whole_matrix(RecipeValue &entry, const RecipeValue &name_node, const std::string &what,
                                          const std::string &role, const std::set<std::string> &state, bool is_diag)
  {
    const std::string name = name_node["name"].as_string();
    std::set<std::string> found;
    this->read_parameters(name_node, found);
    for (const std::string &r : found)
      if (state.count(r) || this->state_names.count(r))
        this->error(name_node, what + " reads the state " + r + ": a linear-Gaussian model's matrix and covariance may "
                    "read only parameters (a mean that depends on the state is nonlinear_gaussian(function = …)).");
    this->gaussian_expressions.push_back(std::make_pair(name_node, found));
    CodeContext context;
    context.prior = true;
    const std::string read = "arma::mat(" + this->variable_matrix(name, name_node, context) + ")";
    std::string w = "ilike_generated_matrix_" + std::to_string(++this->generated_count);
    std::string code = "// " + what + " given by name (C380)\narma::mat " + w + "(const Parameters &parameters)\n{\n  return " +
                       (is_diag ? "arma::mat(arma::diagmat(arma::vectorise(" + read + ")))" : read) + ";\n}\n\n";
    if (!found.empty())
      code += "arma::mat " + w + "_vjp(const std::string &variable, const arma::mat &adjoint, const Parameters &parameters)\n{\n"
              "  arma::mat gradient(arma::size(static_cast<const Parameters&>(parameters)[variable]), arma::fill::zeros);\n"
              "  if (variable == " + quoted(name) + ")\n" +
              (is_diag ? "    for (arma::uword i = 0; i < gradient.n_elem; ++i) gradient(i) = adjoint(i, i);\n"
                       : "    gradient = arma::reshape(adjoint, gradient.n_rows, gradient.n_cols);\n") +
              "  return gradient;\n}\n\n";
    this->deferred_function_code += code;
    entry.push_back(this->placeholder(w, role), role);
    if (found.empty())
      entry.push_back(RecipeValue::logicals(std::vector<int>(1, 1)), role + "_numeric");
    else
      entry.push_back(this->placeholder(w + "_vjp", "gaussian_matrix_vjp"), role + "_vjp");
    return found;
  }

  // (C380) the mean of nonlinear_gaussian(…) written as an expression of the
  // parameters and the state (function = a*x, or a column [e1, e2] for a
  // vector), as the function would be: it reads the previous state (and the
  // new values of the variables in given), and gives the mean of `output`
  // (the transition's variable, or the data model's one data variable). Its
  // value element by element as the model statements' code, and (role +
  // "_vjp") the gradient of <adjoints[output], mean> in a parameter, by their
  // adjoint code.
  void push_expression_function(RecipeValue &entry, const RecipeValue &expression, const std::string &role,
                                const std::string &output)
  {
    if (output.find(';') != std::string::npos)
      this->error(expression, "nonlinear_gaussian: a mean written as an expression gives one variable; with several data "
                  "variables, write the function in C++.");
    if (this->uses_runtime_data(expression))
      this->error(expression, "the mean reads data given at run time, which its function does not receive: "
                  "write the values in the data section, or as a constant.");
    std::vector<RecipeValue> elements;
    if (kind_of(expression) == "vector")
    {
      const RecipeValue &items = expression["elements"];
      for (size_t i = 0; i < items.size(); ++i)
      {
        if (kind_of(items[i]) == "vector")
          this->error(expression, "nonlinear_gaussian: the mean is an expression, or a column [e1, e2] of expressions.");
        elements.push_back(items[i]);
      }
      if (elements.empty())
        this->error(expression, "the mean has no elements.");
    }
    else
      elements.push_back(expression);
    std::set<std::string> found;
    this->read_parameters(expression, found);
    CodeContext context;
    context.prior = true;
    const std::string n = std::to_string(elements.size());
    std::string w = "ilike_generated_function_" + std::to_string(++this->generated_count);
    std::string value = "// the mean written as an expression (C380)\nParameters " + w + "(const Parameters &parameters)\n{\n"
                        "  const arma::mat* ilike_shape = parameters.find_vector(" + quoted(output) + ");\n"
                        "  arma::mat ilike_m = ((ilike_shape != nullptr) && (ilike_shape->n_elem == " + n + ")) ? "
                        "arma::mat(ilike_shape->n_rows, ilike_shape->n_cols) : arma::mat(" + n + ", 1);\n";
    std::string vjp = "arma::mat " + w + "_vjp(const std::string &variable, const Parameters &adjoints, const Parameters &parameters)\n{\n"
                      "  std::vector<std::string> variables(1, variable);\n  std::vector<arma::mat> gradients;\n"
                      "  ilike_model_gradients ilike_G(variables, gradients, parameters);\n"
                      "  const arma::mat &ilike_a = static_cast<const Parameters&>(adjoints)[" + quoted(output) + "];\n";
    for (size_t k = 0; k < elements.size(); ++k)
    {
      value += "  ilike_m(" + std::to_string(k) + ") = " + this->scalar_code(elements[k], context) + ";\n";
      vjp += indented_code(this->gradient_code(elements[k], "ilike_a(" + std::to_string(k) + ")", context));
    }
    value += "  Parameters ilike_out;\n  ilike_out[" + quoted(output) + "] = ilike_m;\n  return ilike_out;\n}\n\n";
    vjp += "  return gradients[0];\n}\n\n";
    this->deferred_function_code += value + vjp;
    this->gaussian_mean_expressions.push_back(std::make_pair(expression, found));
    entry.push_back(this->placeholder(w, role), role);
    entry.push_back(this->placeholder(w + "_vjp", "gaussian_function_vjp"), role + "_vjp");
  }

  // (C375) the mean function of nonlinear_gaussian(…): as before; written as a
  // template, template <class T> ValuesT<T> h(const ParametersT<T> &parameters)
  // (as rj's maps), its double instance and (role + "_vjp") the gradient of
  // sum_v <adjoints[v], h[v]> in a variable it reads
  void push_gaussian_function(RecipeValue &entry, const RecipeValue &expression, const std::string &role,
                              const std::string &output = "")
  {
    // (C380) the mean written as an expression
    if (!this->is_function_value(expression) && !output.empty())
    {
      this->push_expression_function(entry, expression, role, output);
      return;
    }
    if (!this->is_template_log(expression))
    {
      entry.push_back(this->function_placeholder(expression, role, "function"), role);
      return;
    }
    std::string f = this->cpp_function(expression, "function");
    std::string w = "ilike_generated_function_" + std::to_string(++this->generated_count);
    this->generated_code += "Parameters " + w + "(const Parameters &parameters)\n{\n  return values_to_parameters(::" + f +
                            "<double>(ParametersT<double>(parameters)), parameters);\n}\n\n";
    std::string contract = "for (const auto &out : h) { const arma::mat &a = adjoints[out.first]; "
                           "for (arma::uword i = 0; i < a.n_elem; ++i) s += out.second[i]*a(i); }";
    std::string v = this->generated_vjp("const Parameters &adjoints",
                                        "      ValuesT<Dual> h = ::" + f + "<Dual>(p); Dual s(0.0); " + contract,
                                        "    ValuesT<Var> h = ::" + f + "<Var>(p); Var s(0.0); " + contract);
    entry.push_back(this->placeholder(w, role), role);
    entry.push_back(this->placeholder(v, "gaussian_function_vjp"), role + "_vjp");
  }

  RecipeValue matrix_placeholder(const RecipeValue &expression, const std::string &what, bool with_parameters,
                                 const std::string &role)
  {
    if (this->is_function_value(expression))
      return this->function_placeholder(expression, role, what);
    arma::mat value;
    if (!this->numeric(expression, value))
      this->error(expression, what + " is a matrix (numbers) or a function (cpp::f).");
    std::string name = "ilike_generated_matrix_" + std::to_string(++this->generated_count);
    std::string code = "arma::mat " + name + "(" + (with_parameters ? "const Parameters &parameters" : "") + ")\n{\n" +
                       "  arma::mat value(" + std::to_string(value.n_rows) + ", " + std::to_string(value.n_cols) + ");\n";
    for (arma::uword k = 0; k < value.n_elem; ++k)
      code += "  value(" + std::to_string(k) + ") = " + number_text(value(k)) + ";\n";
    code += "  return value;\n}\n\n";
    this->generated_code += code;
    return this->placeholder(name, role);
  }

  // TRUE if a function (cpp::f) among these takes no arguments: the
  // generated matrix functions then take none either, so that the recipe's
  // "type" (with or without parameters) is the same for all of them
  bool functions_take_parameters(const std::vector<RecipeValue> &expressions)
  {
    for (const RecipeValue &e : expressions)
      if (this->is_function_reference(e))
      {
        std::string signature = find_cpp_function_signature(this->user_code, e["name"].as_string());
        size_t open = signature.find('('), close = signature.rfind(')');
        if (open != std::string::npos && close != std::string::npos)
        {
          std::string inside = signature.substr(open + 1, close - open - 1);
          if (inside.find_first_not_of(" \t\r\n") == std::string::npos)
            return false;
        }
      }
    return true;
  }

  // linear_gaussian(data = y, state = x, matrix = …, covariance = …) or
  // nonlinear_gaussian(data = y, function = cpp::h, covariance = …)
  RecipeValue gaussian_data_model(const RecipeValue &call, bool linear)
  {
    Arguments arguments = this->split_arguments(call);
    std::vector<std::string> order = linear ? std::vector<std::string>{"data", "state", "matrix", "covariance"}
                                            : std::vector<std::string>{"data", "function", "covariance"};
    this->allow_only(call, arguments, std::set<std::string>(order.begin(), order.end()), order.size());
    for (size_t k = 0; k < arguments.positional.size(); ++k)
    {
      if (arguments.has(order[k]))
        this->error(call, call["function"].as_string() + ": " + order[k] + " is given twice.");
      arguments.named[order[k]] = arguments.positional[k];
    }
    for (const std::string &a : order)
      if (!arguments.has(a))
        this->error(call, call["function"].as_string() + ": " + a + " is missing.");
    auto variable_name = [&](const std::string &a) {
      const RecipeValue &e = arguments.named[a];
      if (kind_of(e) == "name" && !this->is_function_reference(e))
        return e["name"].as_string();
      if (kind_of(e) == "vector")
      {
        std::string names;
        for (size_t k = 0; k < e["elements"].size(); ++k)
        {
          if (kind_of(e["elements"][k]) != "name")
            this->error(e, call["function"].as_string() + ": " + a + " is a variable name (or a list of names).");
          names = names + (k ? ";" : "") + e["elements"][k]["name"].as_string();
        }
        return names;
      }
      this->error(e, call["function"].as_string() + ": " + a + " is a variable name.");
    };
    std::string data = variable_name("data");
    RecipeValue factor = RecipeValue::list();
    if (linear)
    {
      std::string state = variable_name("state");
      arma::mat a, b;
      if (this->numeric(arguments.named["matrix"], a) && this->numeric(arguments.named["covariance"], b))
      {
        // the one-line built-in
        RecipeValue node = RecipeValue::list();
        node.push_back(RecipeValue("linear_gaussian_data_model"), "type");
        node.push_back(RecipeValue(data), "variables");
        RecipeValue parameters = RecipeValue::list();
        parameters.push_back(RecipeValue(state));
        parameters.push_back(this->value_of(arguments.named["matrix"]));
        parameters.push_back(this->value_of(arguments.named["covariance"]));
        node.push_back(parameters, "parameters");
        factor.push_back(node, "linear_gaussian_data_model");
        return factor;
      }
      bool with_parameters = this->functions_take_parameters({arguments.named["matrix"], arguments.named["covariance"]});
      factor.push_back(this->placeholder(this->generate_string_function(data), "linear_gaussian_data_variable"),
                       "linear_gaussian_data_variable");
      factor.push_back(this->placeholder(this->generate_string_function(state), "linear_gaussian_data_state_variable"),
                       "linear_gaussian_data_state_variable");
      this->push_gaussian_matrix(factor, arguments.named["matrix"], "matrix", with_parameters, "linear_gaussian_data_matrix");
      this->push_gaussian_matrix(factor, arguments.named["covariance"], "covariance", with_parameters, "linear_gaussian_data_covariance");
      return factor;
    }
    bool with_parameters = this->functions_take_parameters({arguments.named["covariance"]});
    factor.push_back(this->placeholder(this->generate_string_function(data), "nonlinear_gaussian_data_variable"),
                     "nonlinear_gaussian_data_variable");
    this->push_gaussian_function(factor, arguments.named["function"], "nonlinear_gaussian_data_function", data);
    this->push_gaussian_matrix(factor, arguments.named["covariance"], "covariance", with_parameters, "nonlinear_gaussian_data_covariance");
    return factor;
  }

  // transition x = linear_gaussian(matrix = …, covariance = …),
  // nonlinear_gaussian(function = cpp::f, covariance = …),
  // density(simulate = cpp::f, log = cpp::g), or a built-in (norm_rw(x, …)).
  // (dev/algorithms/state-space.md ST1) Each statement reads the previous
  // value of every state variable, and the new value of those it names in
  // given = [...] (not for built-ins, which read only their own variable);
  // linear_gaussian(state = [x, v], …): what its matrix multiplies, stacked
  // in that order (default: its own variable). Checked once every statement
  // is read (order_transitions).
  // (C375, dev/algorithms/conditional-smc.md E (b)) a transition's log density
  // written as a template on the number type,
  //   template <class T> T g(const ParametersT<T> &proposed_parameters, const ParametersT<T> &parameters),
  // and its double instance, the function evaluate_log_transition_model takes
  std::string template_transition_log_wrapper(const RecipeValue &log)
  {
    std::string f = this->cpp_function(log, "log");
    std::string key = f + " transition";
    auto found = this->template_log_wrappers.find(key);
    if (found != this->template_log_wrappers.end())
      return found->second;
    std::string w = "ilike_generated_log_" + std::to_string(++this->generated_count);
    this->generated_code += "double " + w + "(const Parameters &proposed_parameters, const Parameters &parameters)\n{\n  return ::" + f +
                            "<double>(ParametersT<double>(proposed_parameters), ParametersT<double>(parameters));\n}\n\n";
    this->template_log_wrappers[key] = w;
    return w;
  }

  // (C375) density(…, gradient = …) on a transition: the gradient of
  // log f(proposed | parameters) in a variable of `parameters` (a parameter
  // the transition reads), the role evaluate_gradient_log_transition_model:
  // the user's function (cpp::h, with h(variable, proposed_parameters,
  // parameters)), or by automatic differentiation of a log density written as
  // a template. Inside a filter the parameter is in both arguments, so both
  // are seeded (the derivative whichever the function reads it from). By
  // finite differences (autodiff(finite_difference), or autodiff of a log
  // density that is not a template), nothing: the filter differences the
  // transition alone, and says so when the model runs.
  RecipeValue transition_gradient(const RecipeValue &where, Arguments &arguments)
  {
    const RecipeValue &gradient = arguments.named["gradient"];
    std::string backend = this->autodiff_backend(gradient);
    if (backend.empty())
      return this->function_placeholder(gradient, "evaluate_gradient_log_transition_model", "gradient");
    if (!arguments.has("log"))
      this->error(where, "gradient = autodiff differentiates the log density, so the log density is needed too: "
                         "density(simulate = …, log = …, gradient = autodiff).");
    const RecipeValue &log = arguments.named["log"];
    bool template_log = this->is_template_log(log);
    if (((backend == "forward") || (backend == "reverse")) && !template_log)
      this->error(where, "autodiff(" + backend + ") needs the transition's log density written in C++ as a template on the number type: "
                         "template <class T> T g(const ParametersT<T> &proposed_parameters, const ParametersT<T> &parameters) "
                         "(see ilike_autodiff.h).");
    if (!template_log || (backend == "finite_difference"))
      return RecipeValue();
    std::string f = this->cpp_function(log, "log");
    if (!this->transition_unseeded_emitted)
    {
      this->generated_code += "static const std::string ilike_unseeded_variable = \"\";\n\n";
      this->transition_unseeded_emitted = true;
    }
    const std::string proposed_name = "(proposed_parameters.find_vector(variable) != NULL ? variable : ilike_unseeded_variable)";
    std::string forward = "  {\n    const arma::mat &x = parameters[variable];\n    arma::mat gradient(x.n_rows, x.n_cols);\n"
                          "    for (arma::uword k = 0; k < x.n_elem; ++k)\n"
                          "      gradient(k) = ::" + f + "<Dual>(ParametersT<Dual>(proposed_parameters, " + proposed_name +
                          ", k), ParametersT<Dual>(parameters, variable, k)).derivative;\n    return gradient;\n  }\n";
    std::string reverse = "  return reverse_gradient([&](const ParametersT<Var> &p) { return ::" + f +
                          "<Var>(ParametersT<Var>(proposed_parameters, " + proposed_name + ", &reverse_tape()), p); }, variable, parameters);\n";
    std::string body;
    if (backend == "forward")
      body = forward;
    else if (backend == "reverse")
      body = reverse;
    else
      body = "  if (parameters[variable].n_elem < 10)\n" + forward + reverse;
    std::string g = "ilike_generated_gradient_" + std::to_string(++this->generated_count);
    this->generated_code += "arma::mat " + g + "(const std::string &variable, const Parameters &proposed_parameters, const Parameters &parameters)\n{\n" +
                            body + "}\n\n";
    return this->placeholder(g, "evaluate_gradient_log_transition_model");
  }

  TransitionStatement transition_model(const std::string &variable, const RecipeValue &value)
  {
    TransitionStatement statement;
    statement.variable = variable;
    statement.node = value;
    RecipeValue entry = RecipeValue::list();
    if (kind_of(value) != "call")
      this->error(value, "a transition is linear_gaussian(…), nonlinear_gaussian(…), density(…) or a built-in (e.g. norm_rw(x, 1)).");
    std::string function = value["function"].as_string();
    Arguments arguments = this->split_arguments(value);
    // given = [s] (ST1): names of other state variables, as a list
    auto names_of = [&](const std::string &argument, const std::string &form) {
      const RecipeValue &list = arguments.named[argument];
      return this->path_names(list, form);
    };
    if (arguments.has("given"))
    {
      statement.given_node = arguments.named["given"];
      statement.given = names_of("given", function + ": given lists the state variables whose new value this transition reads "
                                 "(e.g. given = [s]).");
      for (const std::string &g : statement.given)
        if (g == variable)
          this->error(statement.given_node, function + ": given may not name the transition's own variable (" + variable +
                      "): it reads its previous value.");
    }
    // the variable, given and state in the entry (ST1)
    auto finish = [&](RecipeValue &the_entry) {
      the_entry.push_back(RecipeValue(variable), "transition_variable");
      if (!statement.given.empty())
        the_entry.push_back(RecipeValue(statement.given), "transition_given");
      if (!statement.state.empty())
        the_entry.push_back(RecipeValue(statement.state), "transition_state");
      statement.entry = the_entry;
      return statement;
    };
    if (function == "linear_gaussian" || function == "nonlinear_gaussian")
    {
      bool linear = (function == "linear_gaussian");
      std::vector<std::string> order = linear ? std::vector<std::string>{"matrix", "covariance"}
                                              : std::vector<std::string>{"function", "covariance"};
      std::set<std::string> allowed(order.begin(), order.end());
      allowed.insert("reads"); // (C269: what the matrix and covariance functions read)
      allowed.insert("given"); // (ST1)
      if (linear)
        allowed.insert("state"); // (ST1)
      this->allow_only(value, arguments, allowed, order.size());
      for (size_t k = 0; k < arguments.positional.size(); ++k)
        arguments.named[order[k]] = arguments.positional[k];
      for (const std::string &a : order)
        if (!arguments.has(a))
          this->error(value, function + ": " + a + " is missing.");
      if (arguments.has("state"))
      {
        statement.state_node = arguments.named["state"];
        statement.state = names_of("state", "linear_gaussian: state lists the state variables its matrix multiplies, "
                                   "stacked in that order (e.g. state = [x, v]).");
        // (the default, the own variable alone, is left out of the recipe)
        if ((statement.state.size() == 1) && (statement.state[0] == variable))
          statement.state.clear();
      }
      std::string prefix = linear ? "linear_gaussian_transition_" : "nonlinear_gaussian_transition_";
      // (C269, PMMH P1, owner's "declared reads") reads = [a, b]: the
      // parameters the matrix and covariance functions read (not the state,
      // nor the time index's variables, checked when the model is built);
      // their values are then computed once per filter run
      std::vector<std::string> declared_reads;
      if (arguments.has("reads"))
      {
        const RecipeValue &reads = arguments.named["reads"];
        statement.reads_node = reads;
        if (kind_of(reads) != "vector")
          this->error(reads, function + ": reads is a list of the parameters its functions read: reads = [a, b].");
        const RecipeValue &elements = reads["elements"];
        for (size_t k = 0; k < elements.size(); ++k)
        {
          if ((kind_of(elements[k]) != "name") || this->is_function_reference(elements[k]))
            this->error(elements[k], function + ": reads lists whole parameters by name (e.g. reads = [a, b]).");
          std::string name = elements[k]["name"].as_string();
          if (name == variable)
            this->error(elements[k], function + ": reads may not name the state (" + variable + "): its value changes at every step.");
          declared_reads.push_back(name);
        }
      }
      statement.reads = declared_reads;
      arma::mat a, b;
      if (linear && this->numeric(arguments.named["matrix"], a) && this->numeric(arguments.named["covariance"], b))
      {
        if (!declared_reads.empty())
          this->error(arguments.named["reads"], function + ": reads declares what the matrix and covariance functions read; here both are numbers.");
        RecipeValue node = RecipeValue::list();
        node.push_back(RecipeValue("linear_gaussian_transition_model"), "type");
        node.push_back(RecipeValue(variable), "variables");
        RecipeValue parameters = RecipeValue::list();
        parameters.push_back(this->value_of(arguments.named["matrix"]));
        parameters.push_back(this->value_of(arguments.named["covariance"]));
        node.push_back(parameters, "parameters");
        entry.push_back(node, "linear_gaussian_transition_model");
        return finish(entry);
      }
      bool with_parameters = linear ? this->functions_take_parameters({arguments.named["matrix"], arguments.named["covariance"]})
                                    : this->functions_take_parameters({arguments.named["covariance"]});
      entry.push_back(this->placeholder(this->generate_string_function(variable), prefix + "variable"), prefix + "variable");
      // (C376) expressions of the parameters: what they read is known
      std::set<std::string> own_state = {variable}, expression_reads, covariance_reads;
      bool any_expression = false;
      if (linear)
        any_expression = this->push_gaussian_matrix(entry, arguments.named["matrix"], "matrix", with_parameters, prefix + "matrix",
                                                    own_state, &expression_reads);
      else
        this->push_gaussian_function(entry, arguments.named["function"], prefix + "function", variable);
      bool covariance_expression = this->push_gaussian_matrix(entry, arguments.named["covariance"], "covariance", with_parameters,
                                                              prefix + "covariance", own_state, &covariance_reads);
      any_expression = any_expression || covariance_expression;
      expression_reads.insert(covariance_reads.begin(), covariance_reads.end());
      // (C269, PMMH P1) a constant covariance given beside a function: its
      // Cholesky factor (and inverse, log-determinant) is computed once
      {
        arma::mat constant_covariance;
        if (this->numeric(arguments.named["covariance"], constant_covariance) || (covariance_expression && covariance_reads.empty()))
          entry.push_back(RecipeValue::logicals(std::vector<int>(1, 1)), prefix + "covariance_constant");
      }
      // (C376, owner's decision 1) when what is cached (the matrix and the
      // covariance; the covariance alone for nonlinear_gaussian) is numbers
      // or expressions, its reads are filled in here; with a time index's
      // variable among them there is no cache (decision 2: allowed, checked
      // when the model is built, recipe_factors.cpp)
      bool all_known = any_expression && (!linear || !this->is_function_value(arguments.named["matrix"])) &&
                       !this->is_function_value(arguments.named["covariance"]);
      if (all_known)
      {
        if (arguments.has("reads"))
          this->error(arguments.named["reads"], function + ": reads is not needed here: what the matrix and covariance "
                      "expressions read is known.");
        if (!expression_reads.empty())
        {
          entry.push_back(RecipeValue(std::vector<std::string>(expression_reads.begin(), expression_reads.end())), prefix + "reads");
          entry.push_back(RecipeValue::logicals(std::vector<int>(1, 1)), prefix + "reads_automatic");
        }
      }
      if (!declared_reads.empty())
        entry.push_back(RecipeValue(declared_reads), prefix + "reads");
      return finish(entry);
    }
    if (function == "density")
    {
      this->allow_only(value, arguments, {"simulate", "log", "gradient", "given"}, 0);
      if (!arguments.has("simulate"))
        this->error(value, "a transition written by the user needs density(simulate = cpp::f, log = cpp::g) (log is optional for some algorithms).");
      entry.push_back(this->function_placeholder(arguments.named["simulate"], "simulate_transition_model", "simulate"),
                      "simulate_transition_model");
      if (arguments.has("log"))
      {
        const RecipeValue &log = arguments.named["log"];
        entry.push_back(this->is_template_log(log) ? this->placeholder(this->template_transition_log_wrapper(log), "evaluate_log_transition_model")
                                                   : this->function_placeholder(log, "evaluate_log_transition_model", "log"),
                        "evaluate_log_transition_model");
      }
      if (arguments.has("gradient"))
      {
        RecipeValue gradient = this->transition_gradient(value, arguments);
        if (!gradient.is_null())
          entry.push_back(gradient, "evaluate_gradient_log_transition_model");
      }
      statement.user_written = true;
      return finish(entry);
    }
    std::string type = this->builtin_name(value);
    if (arguments.has("given"))
      this->error(statement.given_node, type + ": a built-in transition reads only its own variable, so it takes no given = [...].");
    if (!role_exists(type, BuiltinRole::TransitionModel))
      find_builtin(type, BuiltinRole::TransitionModel);
    // the variable may be repeated as the first argument (norm_rw(x, 1)) or left out (norm_rw(1))
    bool repeated = !arguments.positional.empty() && kind_of(arguments.positional[0]) == "name" &&
                    !this->is_function_reference(arguments.positional[0]) &&
                    arguments.positional[0]["name"].as_string() == variable;
    entry.push_back(repeated ? this->builtin_node(value, true) : this->builtin_node(value, true, variable), "transition_model");
    return finish(entry);
  }

  // (ST1) once the model section is read: the names in given and state are
  // state variables, no transition's reads names one, given has no cycle; the
  // entries then go into the recipe in an order in which every statement comes
  // after those it reads the new value of (the written order where that
  // leaves a choice): the order the filters draw them in
  void order_transitions()
  {
    const std::vector<TransitionStatement> &all = this->transition_statements;
    for (const TransitionStatement &t : all)
    {
      for (const std::string &g : t.given)
        if (!this->state_names.count(g))
          this->error(t.given_node, "transition " + t.variable + ": given names " + g +
                      ", which is not a state variable (it has no transition statement).");
      for (const std::string &v : t.state)
        if ((v != t.variable) && !this->state_names.count(v))
          this->error(t.state_node, "transition " + t.variable + ": state names " + v +
                      ", which is not a state variable (it has no transition statement).");
      for (const std::string &r : t.reads)
        if (this->state_names.count(r))
          this->error(t.reads_node, "transition " + t.variable + ": reads may not name a state variable (" + r +
                      "): its value changes at every step.");
    }
    // a variable with an initial distribution (v ~ …) and no transition would
    // keep its first draw at every time; known when no transition is written by
    // the user (a density(…) may draw several variables, checked when it runs)
    bool any_user_written = false;
    for (const TransitionStatement &t : all)
      any_user_written = any_user_written || t.user_written;
    if (!all.empty() && !any_user_written)
      for (const auto &p : this->builtin_priors)
        if (!this->state_names.count(p.first))
          this->error(p.second, p.first + " has an initial distribution but no transition statement, so it would keep its first "
                      "draw at every time: give it one (transition " + p.first + " = …), or make it a parameter of the "
                      "model that imports this file.");
    if (!all.empty() && !any_user_written)
      for (const ModelStatement &m : this->model_statements)
        if ((m.op == "~") && !m.observed && !this->data_names.count(m.variable) && !this->state_names.count(m.variable))
          this->error(m.node, m.variable + " has an initial distribution but no transition statement, so it would keep its first "
                      "draw at every time: give it one (transition " + m.variable + " = …), or make it a parameter of the "
                      "model that imports this file.");
    std::vector<bool> placed(all.size(), false);
    std::set<std::string> drawn;
    for (size_t round = 0; round < all.size(); ++round)
    {
      bool found = false;
      for (size_t j = 0; j < all.size(); ++j)
      {
        if (placed[j])
          continue;
        bool ready = true;
        for (const std::string &g : all[j].given)
          if (!drawn.count(g))
            ready = false;
        if (!ready)
          continue;
        placed[j] = true;
        drawn.insert(all[j].variable);
        this->transitions.push_back(all[j].entry);
        found = true;
        break;
      }
      if (!found)
      {
        std::string cycle;
        for (size_t j = 0; j < all.size(); ++j)
          if (!placed[j])
            cycle += (cycle.empty() ? "" : ", ") + all[j].variable;
        for (size_t j = 0; j < all.size(); ++j)
          if (!placed[j])
            this->error(all[j].given_node, "the transitions of " + cycle + " read each other's new values (given = [...] "
                        "makes a cycle), so none of them can be drawn first.");
      }
    }
  }

  // pf(inner, particles = …), kf(inner), enkf(inner, …): a filter on an
  // imported file (the binding compiles it; settings missing here are taken
  // from the inner file's algorithm section, dev/ilike-language.md 4.7)
  RecipeValue algorithmic_likelihood(const RecipeValue &call)
  {
    std::string type = this->builtin_name(call);
    if (type == "is")
      this->error(call, "is(…) as a factor integrates out a variable of the model statements: "
                  "integrate u with is(points = N).");
    const RecipeValue &arguments = call["arguments"];
    std::vector<std::string> keys = arguments.names();
    RecipeValue module;
    std::string algorithm;
    RecipeValue parameters = RecipeValue::list();
    for (size_t k = 0; k < arguments.size(); ++k)
    {
      std::string key = (k < keys.size()) ? keys[k] : "";
      if ((key.empty() && module.is_null()) || key == "model")
      {
        module = arguments[k];
        continue;
      }
      if (key == "algorithm")
      {
        if (kind_of(arguments[k]) != "string" && kind_of(arguments[k]) != "name")
          this->error(arguments[k], type + ": algorithm is the name of the inner file's algorithm.");
        algorithm = kind_of(arguments[k]) == "string" ? arguments[k]["value"].as_string() : arguments[k]["name"].as_string();
        continue;
      }
      if ((key == "correlated") && (kind_of(arguments[k]) == "call"))
      {
        // (dev/plan.md 3.22 U9 R3b, C306) correlated = crank_nicolson(sd = s):
        // lowered to correlated = true and the setting crank_nicolson_sd
        const RecipeValue &cn = arguments[k];
        if (((type != "enkf") && (type != "pf")) || (cn["function"].as_string() != "crank_nicolson"))
          this->error(cn, "correlated = true | false | crank_nicolson(sd = s) is a setting of enkf(…) or pf(…).");
        const RecipeValue &settings = cn["arguments"];
        std::vector<std::string> names = settings.names();
        double sd = 0.1;
        for (size_t j = 0; j < settings.size(); ++j)
        {
          std::string name = (j < names.size()) ? names[j] : "";
          arma::mat number;
          if ((name != "sd") || !this->numeric(settings[j], number) || (number.n_elem != 1) || !(number(0) > 0.0) || !(number(0) < 1.0))
            this->error(settings[j], "crank_nicolson(sd = s): s, between 0 and 1, is the size of the step on the filter's standard normals (0.1 by default).");
          sd = number(0);
        }
        parameters.push_back(RecipeValue(true), "correlated");
        parameters.push_back(RecipeValue(sd), "crank_nicolson_sd");
        continue;
      }
      if (((type == "ssm") || (type == "pf")) && (key == "path"))
      {
        // (dev/algorithms/conditional-smc.md CS2) the outer variable holding
        // the latent path (named as the inner file's state)
        // (B3) or [x, v]: one variable per state variable of the inner file
        const RecipeValue &path = arguments[k];
        std::vector<std::string> names = this->path_names(path, type + "(inner, path = x): x, the parameter holding the latent path (named as the "
                                                                "inner file's state), is a name; with several state variables, [x, v] (each named as one).");
        parameters.push_back(RecipeValue(joined_names(names)), "path");
        // (dev/algorithms/conditional-smc.md E; C375) the complete-data
        // density's gradient is exact or partly by finite differences
        // depending on the inner model, compiled when the model is run: an
        // unadjusted move refuses a partly differenced one then
        // (exact_gradient_required.h), not here
        continue;
      }
      if ((type == "ssm") && (key == "gradient"))
      {
        this->check_block_differences(arguments[k], "ssm(inner, path = x, gradient = …)");
        parameters.push_back(RecipeValue(true), "block_differences");
        continue;
      }
      if (key == "increase")
      {
        // (dev/plan.md 3.21 (c2''), F2) SMC^2's exchange step: increase =
        // exchange(below = b, multiply = m, max = M), lowered to the filter's
        // settings exchange_below, exchange_multiply and exchange_max
        const RecipeValue &increase = arguments[k];
        if ((type != "pf" && type != "enkf") || kind_of(increase) != "call" || increase["function"].as_string() != "exchange")
          this->error(increase, "increase = exchange(below = …, multiply = …, max = …) is a setting of pf(…) or enkf(…) (SMC^2).");
        const RecipeValue &settings = increase["arguments"];
        std::vector<std::string> names = settings.names();
        for (size_t j = 0; j < settings.size(); ++j)
        {
          std::string name = (j < names.size()) ? names[j] : "";
          if (name != "below" && name != "multiply" && name != "max")
            this->error(settings[j], "exchange(…) takes below, multiply and max, named (e.g. exchange(below = 0.2)).");
          parameters.push_back(this->value_of(settings[j]), "exchange_" + name);
        }
        if (std::find(names.begin(), names.end(), "below") == names.end())
          this->error(increase, "exchange(below = …): the acceptance rate below which the filters get more particles.");
        continue;
      }
      parameters.push_back(this->value_of(arguments[k]), key);
    }
    if (module.is_null() || kind_of(module) != "name" || this->is_function_reference(module))
      this->error(call, type + ": the first argument is an imported file (import \"inner.ilike\" as inner).");
    std::string alias = module["name"].as_string();
    auto found = this->modules.find(alias);
    if (found == this->modules.end())
      this->error(module, type + ": " + alias + " is not imported (import \"file.ilike\" as " + alias + ").");
    RecipeValue placeholder = RecipeValue::list();
    placeholder.push_back(RecipeValue(alias), "ilike_module");
    placeholder.push_back(RecipeValue(found->second.first), "path");
    placeholder.push_back(RecipeValue(found->second.second), "importer");
    placeholder.push_back(RecipeValue(algorithm), "algorithm");
    RecipeValue node = RecipeValue::list();
    node.push_back(RecipeValue(type), "type");
    node.push_back(RecipeValue(found->second.first), "model_file");
    node.push_back(placeholder, "model");
    node.push_back(parameters, "parameters");
    RecipeValue factor = RecipeValue::list();
    factor.push_back(node, "algorithmic_likelihood");
    return factor;
  }

  // sbi(method(…), simulate = cpp::f, data = y, summaries = cpp::g)
  RecipeValue sbi_factor(const RecipeValue &call)
  {
    Arguments arguments = this->split_arguments(call);
    this->allow_only(call, arguments, {"method", "simulate", "data", "summaries"}, 1);
    RecipeValue method = arguments.positional.empty() ? (arguments.has("method") ? arguments.named["method"] : RecipeValue())
                                                      : arguments.positional[0];
    // (without a method the factor is a simulator alone, used by MFDS)
    if (!method.is_null() && !role_exists(this->builtin_name(method), BuiltinRole::SBILikelihood))
      find_builtin(this->builtin_name(method), BuiltinRole::SBILikelihood); // (the registry's message)
    if (!arguments.has("simulate"))
      this->error(call, "sbi: the simulator is missing (simulate = cpp::f).");
    if (!arguments.has("data"))
      this->error(call, "sbi: the data variable is missing (data = y).");
    RecipeValue factor = RecipeValue::list();
    factor.push_back(this->function_placeholder(arguments.named["simulate"], "simulate_data_model", "simulate"),
                     "simulate_data_model");
    if (!method.is_null())
      factor.push_back(this->builtin_node(method, false), "sbi_likelihood");
    const RecipeValue &data_variable = arguments.named["data"];
    std::string variables;
    if (kind_of(data_variable) == "name")
      variables = data_variable["name"].as_string();
    else if (kind_of(data_variable) == "vector")
    {
      const RecipeValue &elements = data_variable["elements"];
      for (size_t i = 0; i < elements.size(); ++i)
        variables = variables + (i ? ";" : "") + elements[i]["name"].as_string();
    }
    else
      this->error(data_variable, "sbi: data is the name of the data variable (or a list of names).");
    factor.push_back(this->placeholder(this->generate_string_function(variables), "data_variable"), "data_variable");
    if (arguments.has("summaries"))
      factor.push_back(this->function_placeholder(arguments.named["summaries"], "summary_statistics", "summaries"),
                       "summary_statistics");
    return factor;
  }

  // --- algorithms ----------------------------------------------------------------------

  struct Move
  {
    std::string name;
    std::string prefix;  // m, mh, imh, unadjusted
    int code;            // in order_of_mcmc: mh 1, imh 2, m 3, unadjusted 4
    RecipeValue entry;
    // (dev/plan.md 3.22 U5a) an annealed move: its settings (bridges, sweeps)
    // and its kernel's moves by name, made into cycle positions by
    // build_algorithm
    RecipeValue annealed;
    std::vector<std::string> kernel_names;
    // (stage A) the variables the move changes, where known (the parameters
    // of an annealed move's proposal, for the check that its kernel leaves them alone)
    std::set<std::string> moved;
    // (stage B) the key of the entry under which the path's settings, its
    // kernel's algorithm and positions go: "annealed", or "path" for a jump
    std::string path_key = "annealed";
    // (stage B) a jump move's factors (numbered from 1): those reading the
    // indicator or the jump's variables
    std::vector<size_t> factor_numbers;
    // (CS2b-4b) conditional_smc(u, …, sequence = parameter(e, …)): e, which no move may change
    std::string sequence_variable;
  };

  // a copy of an expression with the loop indices replaced by their values
  static RecipeValue substitute(const RecipeValue &expression, const std::map<std::string, double> &values)
  {
    if (!expression.is_list())
      return expression;
    if (kind_of(expression) == "name" && expression["namespace"].as_string().empty())
    {
      auto found = values.find(expression["name"].as_string());
      if (found != values.end())
      {
        RecipeValue number = RecipeValue::list();
        number.push_back(RecipeValue("number"), "expression");
        number.push_back(RecipeValue(found->second), "value");
        if (expression.contains("line")) number.push_back(expression["line"], "line");
        if (expression.contains("column")) number.push_back(expression["column"], "column");
        return number;
      }
    }
    RecipeValue copy = RecipeValue::list();
    std::vector<std::string> names = expression.names();
    for (size_t k = 0; k < expression.size(); ++k)
      copy.push_back(substitute(expression[k], values), (k < names.size()) ? names[k] : std::string());
    return copy;
  }

  // for (j in a:b) move name = metropolis(norm_rw(theta[j], s)) (I4c): a scan
  // over the elements, in the loops' order (the last loop fastest), as one
  // move whose entry lists the elements (rows, columns, scales; 0-based)
  // the constants named anywhere in an expression or statement
  void constants_named(const RecipeValue &node, std::set<std::string> &found) const
  {
    if (!node.is_list())
      return;
    if (kind_of(node) == "name" && node["namespace"].as_string().empty() &&
        this->constant_names.count(node["name"].as_string()))
      found.insert(node["name"].as_string());
    for (size_t k = 0; k < node.size(); ++k)
      this->constants_named(node[k], found);
  }

  // --- Gibbs updates from normal full conditionals (C206) ---------------------

  bool reads_name(const RecipeValue &expression, const std::string &x) const
  {
    std::set<std::string> found;
    this->read_parameters(expression, found);
    return found.count(x) > 0;
  }

  // whether an expression is affine in x (a + b x, with a and b not depending
  // on x), looking through deterministic nodes; `why` says why not
  bool affine_in(const RecipeValue &expression, const std::string &x, std::string &why) const
  {
    if (!this->reads_name(expression, x))
      return true;
    std::string kind = kind_of(expression);
    if (kind == "name" || kind == "index")
    {
      std::string name = (kind == "name") ? expression["name"].as_string() : expression["target"]["name"].as_string();
      if (kind == "index")
        for (size_t k = 0; k < expression["indices"].size(); ++k)
          if (this->reads_name(expression["indices"][k], x))
          {
            why = "an index depends on " + x;
            return false;
          }
      if ((name != x) && this->is_deterministic(name))
        return this->affine_in(this->deterministic_statement(name).value, x, why);
      return true;
    }
    if (kind == "unary")
      return this->affine_in(expression["operand"], x, why);
    if (kind == "sum")
      return this->affine_in(expression["body"], x, why); // (C233: a sum of affine terms; its range reads no parameters)
    if (kind == "binary")
    {
      std::string op = expression["operator"].as_string();
      const RecipeValue &left = expression["left"], &right = expression["right"];
      if ((op == "+") || (op == "-"))
        return this->affine_in(left, x, why) && this->affine_in(right, x, why);
      if (op == "*")
      {
        if (!this->reads_name(left, x))
          return this->affine_in(right, x, why);
        if (!this->reads_name(right, x))
          return this->affine_in(left, x, why);
        why = "two factors of a product depend on " + x;
        return false;
      }
      if (op == "/")
      {
        if (this->reads_name(right, x))
        {
          why = "it divides by an expression depending on " + x;
          return false;
        }
        return this->affine_in(left, x, why);
      }
      if (op == "%*%") // (M5d: it was reported as a power)
        why = x + " is in a matrix product (%*%), through which gibbs is not available";
      else
        why = x + " is in a power (^)";
      return false;
    }
    if (kind == "call")
    {
      why = x + " is inside " + expression["function"].as_string() + "(…)";
      return false;
    }
    why = "it is not a sum of multiples of " + x;
    return false;
  }

  // Whether x's full conditional is normal by the model statements: x's own
  // distribution is norm or mvnorm with arguments not depending on x, and
  // every other term depending on x is a norm whose mean is affine in x and
  // whose sd, target and loops do not depend on x. Then its log density is
  // exactly quadratic in each element of x. The answer: "" when it is, or why
  // not (with the statement at fault, if any).
  std::pair<const ModelStatement*, std::string> normal_conditional_problem(const std::string &x) const
  {
    bool own = false;
    for (const ModelStatement &st : this->model_statements)
    {
      if (st.op == "<-")
        continue;
      if (!this->statements_read(std::vector<const ModelStatement*>(1, &st)).count(x))
        continue;
      if (st.op == "+=")
        return {&st, "the term of factor " + st.variable + " depends on " + x};
      std::string f = st.value["function"].as_string();
      const RecipeValue &arguments = st.value["arguments"];
      for (const ModelLoop &loop : st.loops)
        if (this->reads_name(loop.from, x) || this->reads_name(loop.to, x))
          return {&st, "a loop's range depends on " + x};
      for (size_t k = 0; k < st.indices.size(); ++k)
        if (this->reads_name(st.indices[k], x))
          return {&st, "an index depends on " + x};
      if (!st.observed && (st.variable == x))
      {
        own = true;
        if ((f != "norm") && (f != "mvnorm"))
          return {&st, x + "'s distribution is " + f + " (gibbs on a continuous variable needs norm or mvnorm, for a normal full conditional, or gamma, invgamma or beta, for a conjugate one)"};
        for (size_t k = 0; k < arguments.size(); ++k)
          if (this->reads_name(arguments[k], x))
            return {&st, "the arguments of " + x + "'s distribution depend on " + x};
        continue;
      }
      if (f != "norm")
        return {&st, "this term's distribution is " + f + " (a normal full conditional needs norm terms)"};
      if (this->reads_name(arguments[1], x))
        return {&st, x + " is in the standard deviation"};
      std::string why;
      if (!this->affine_in(arguments[0], x, why))
        return {&st, x + " enters the mean nonlinearly: " + why};
    }
    if (!own)
      return {NULL, x + " has no distribution in the model statements"};
    return {NULL, ""};
  }

  // Whether an expression is c x^power with c not depending on x (C215):
  // x itself (or an element of it, indices not depending on x) has power 1;
  // products and quotients with x-free expressions keep the power, negation
  // too; 1/e negates it, sqrt(e) halves it, pow(e, k) and e^k with k a number
  // known when compiling multiply it; through deterministic nodes. `why` says
  // why not.
  bool power_of(const RecipeValue &expression, const std::string &x, double &power, std::string &why)
  {
    if (!this->reads_name(expression, x))
    {
      power = 0.0;
      return true;
    }
    std::string kind = kind_of(expression);
    if (kind == "name" || kind == "index")
    {
      std::string name = (kind == "name") ? expression["name"].as_string() : expression["target"]["name"].as_string();
      if (kind == "index")
        for (size_t k = 0; k < expression["indices"].size(); ++k)
          if (this->reads_name(expression["indices"][k], x))
          {
            why = "an index depends on " + x;
            return false;
          }
      if ((name != x) && this->is_deterministic(name))
        return this->power_of(this->deterministic_statement(name).value, x, power, why);
      power = 1.0;
      return true;
    }
    if (kind == "unary")
      return this->power_of(expression["operand"], x, power, why);
    double k;
    if (kind == "binary")
    {
      std::string op = expression["operator"].as_string();
      const RecipeValue &left = expression["left"], &right = expression["right"];
      bool l = this->reads_name(left, x), r = this->reads_name(right, x);
      if ((op == "*") || (op == "/"))
      {
        if (l && r)
        {
          why = "both sides of a " + std::string(op == "*" ? "product" : "quotient") + " depend on " + x;
          return false;
        }
        if (!this->power_of(l ? left : right, x, power, why))
          return false;
        if ((op == "/") && r)
          power = -power;
        return true;
      }
      if ((op == "^") && !r && this->compile_time_number(right, k))
      {
        if (!this->power_of(left, x, power, why))
          return false;
        power = power*k;
        return true;
      }
      why = (op == "^") ? "the power of " + x + " is not a number known when compiling"
                        : x + " is in a sum or difference";
      return false;
    }
    if (kind == "call")
    {
      std::string f = expression["function"].as_string();
      const RecipeValue &arguments = expression["arguments"];
      if ((f == "sqrt") && (arguments.size() == 1) && this->power_of(arguments[0], x, power, why))
      {
        power = power/2.0;
        return true;
      }
      if ((f == "pow") && (arguments.size() == 2) && !this->reads_name(arguments[1], x) &&
          this->compile_time_number(arguments[1], k) && this->power_of(arguments[0], x, power, why))
      {
        power = power*k;
        return true;
      }
      why = x + " is inside " + f + "(…)";
      return false;
    }
    why = "it is not a multiple of a power of " + x;
    return false;
  }

  // The conjugate families of gibbs on a positive or (0, 1) variable (C215):
  // x's own distribution gamma, invgamma or beta (arguments not depending on
  // x), and every other term depending on x one whose log density in x is in
  // the family's span, so that log p(x | rest) = a phi1(x) + b phi2(x) + c
  // exactly:
  //   gamma (log x, x): norm/lnorm(m, s) with s = c x^(-1/2) (a precision);
  //     pois(c x); exp(c x); gamma(k, c x) (a rate);
  //   invgamma (log x, 1/x): norm/lnorm(m, s) with s = c x^(1/2) (a
  //     variance); pois(c/x); exp(c/x); gamma(k, c/x);
  //   beta (log x, log(1 - x)): bern(x), binom(n, x).
  // Targets, loops, indices and the other arguments must not depend on x.
  // `family` is gamma, invgamma or beta (or empty: x's distribution is none of
  // these); the answer "" or why not.
  std::pair<const ModelStatement*, std::string> conjugate_problem(const std::string &x, std::string &family)
  {
    family.clear();
    for (const ModelStatement &st : this->model_statements)
      if ((st.op == "~") && !st.observed && (st.variable == x))
      {
        std::string f = st.value["function"].as_string();
        if ((f == "gamma") || (f == "invgamma") || (f == "beta"))
          family = f;
        break;
      }
    if (family.empty())
      return {NULL, ""};
    for (const ModelStatement &st : this->model_statements)
    {
      if (st.op == "<-")
        continue;
      if (!this->statements_read(std::vector<const ModelStatement*>(1, &st)).count(x))
        continue;
      if (st.op == "+=")
        return {&st, "the term of factor " + st.variable + " depends on " + x};
      std::string f = st.value["function"].as_string();
      const RecipeValue &arguments = st.value["arguments"];
      for (const ModelLoop &loop : st.loops)
        if (this->reads_name(loop.from, x) || this->reads_name(loop.to, x))
          return {&st, "a loop's range depends on " + x};
      for (size_t k = 0; k < st.indices.size(); ++k)
        if (this->reads_name(st.indices[k], x))
          return {&st, "an index depends on " + x};
      if (!st.observed && (st.variable == x))
      {
        for (size_t k = 0; k < arguments.size(); ++k)
          if (this->reads_name(arguments[k], x))
            return {&st, "the arguments of " + x + "'s distribution depend on " + x};
        continue;
      }
      // the argument through which x enters, and the power it must have
      int which = -1;
      double wanted = 0.0;
      std::string role;
      if (family == "beta")
      {
        if (f == "bern")
          which = 0;
        else if (f == "binom")
          which = 1;
        else
          return {&st, "this term's distribution is " + f + " (with a beta distribution, " + x +
                       " is conjugate for bern(" + x + ") and binom(n, " + x + ") terms)"};
        if (kind_of(arguments[which]) != "name" || arguments[which]["name"].as_string() != x)
        {
          const RecipeValue &a = arguments[which];
          bool element = (kind_of(a) == "index") && (kind_of(a["target"]) == "name") && (a["target"]["name"].as_string() == x);
          if (!element)
            return {&st, "the probability must be " + x + " itself for a beta full conditional"};
        }
      }
      else
      {
        bool gamma = (family == "gamma");
        if ((f == "norm") || (f == "lnorm"))
        {
          which = 1;
          wanted = gamma ? -0.5 : 0.5;
          role = gamma ? "the standard deviation must be c/sqrt(" + x + ") (" + x + " a precision)"
                       : "the standard deviation must be c*sqrt(" + x + ") (" + x + " a variance)";
          if (this->reads_name(arguments[0], x))
            return {&st, x + " is in the mean"};
        }
        else if ((f == "pois") || (f == "exp"))
        {
          which = 0;
          wanted = gamma ? 1.0 : -1.0;
          role = gamma ? "the rate must be c*" + x : "the rate must be c/" + x;
        }
        else if (f == "gamma")
        {
          which = 1;
          wanted = gamma ? 1.0 : -1.0;
          role = gamma ? "the rate must be c*" + x : "the rate must be c/" + x;
          if (this->reads_name(arguments[0], x))
            return {&st, x + " is in the shape"};
        }
        else
          return {&st, "this term's distribution is " + f + " (with a" + std::string(gamma ? " gamma" : "n invgamma") +
                       " distribution, " + x + " is conjugate for norm and lnorm terms through the standard deviation, "
                       "and pois, exp and gamma terms through the rate)"};
        double power;
        std::string why;
        if (!this->power_of(arguments[which], x, power, why))
          return {&st, role + ": " + why};
        if (power != wanted)
          return {&st, role};
      }
    }
    return {NULL, ""};
  }

  // (C228) the Dirichlet full conditional of a probability vector x: x's own
  // distribution dirichlet (arguments free of x), and every other term
  // reading x categorical(x) or multinom(n, x), with x itself as the
  // probabilities and the target, loops and indices free of x
  std::pair<const ModelStatement*, std::string> dirichlet_problem(const std::string &x)
  {
    for (const ModelStatement &st : this->model_statements)
    {
      if (st.op == "<-")
        continue;
      if (!this->statements_read(std::vector<const ModelStatement*>(1, &st)).count(x))
        continue;
      if (st.op == "+=")
        return {&st, "the term of factor " + st.variable + " depends on " + x};
      std::string f = st.value["function"].as_string();
      const RecipeValue &arguments = st.value["arguments"];
      for (const ModelLoop &loop : st.loops)
        if (this->reads_name(loop.from, x) || this->reads_name(loop.to, x))
          return {&st, "a loop's range depends on " + x};
      for (size_t k = 0; k < st.indices.size(); ++k)
        if (this->reads_name(st.indices[k], x))
          return {&st, "an index depends on " + x};
      if (!st.observed && (st.variable == x))
      {
        for (size_t k = 0; k < arguments.size(); ++k)
          if (this->reads_name(arguments[k], x))
            return {&st, "the arguments of " + x + "'s distribution depend on " + x};
        continue;
      }
      int which = (f == "categorical") ? 0 : ((f == "multinom") ? 1 : -1);
      if (which < 0)
        return {&st, "this term's distribution is " + f + " (with a dirichlet distribution, " + x +
                     " is conjugate for categorical(" + x + ") and multinom(n, " + x + ") terms)"};
      const RecipeValue &probabilities = arguments[which];
      if ((kind_of(probabilities) != "name") || (probabilities["name"].as_string() != x))
        return {&st, "the probabilities must be " + x + " itself for a Dirichlet full conditional"};
      if ((f == "multinom") && this->reads_name(arguments[0], x))
        return {&st, "the number of trials depends on " + x};
    }
    return {NULL, ""};
  }

  // (C228) the normal-inverse-gamma full conditional of a mean mu and a
  // variance v: v ~ invgamma (arguments free of both), mu ~ norm(m0, c
  // sqrt(v)), and every other term reading either norm(a + b mu, c' sqrt(v))
  // (means affine in mu and free of v; standard deviations c x^(1/2) in v
  // and free of mu), targets, loops and indices free of both
  std::pair<const ModelStatement*, std::string> normal_invgamma_problem(const std::string &mu, const std::string &v)
  {
    bool own_mu = false, own_v = false;
    for (const ModelStatement &st : this->model_statements)
    {
      if (st.op == "<-")
        continue;
      std::set<std::string> reads = this->statements_read(std::vector<const ModelStatement*>(1, &st));
      if (!reads.count(mu) && !reads.count(v))
        continue;
      if (st.op == "+=")
        return {&st, "the term of factor " + st.variable + " depends on " + mu + " or " + v};
      std::string f = st.value["function"].as_string();
      const RecipeValue &arguments = st.value["arguments"];
      for (const ModelLoop &loop : st.loops)
        for (const std::string &x : {mu, v})
          if (this->reads_name(loop.from, x) || this->reads_name(loop.to, x))
            return {&st, "a loop's range depends on " + x};
      for (size_t k = 0; k < st.indices.size(); ++k)
        for (const std::string &x : {mu, v})
          if (this->reads_name(st.indices[k], x))
            return {&st, "an index depends on " + x};
      if (!st.observed && (st.variable == v))
      {
        own_v = true;
        if (f != "invgamma")
          return {&st, v + "'s distribution is " + f + " (the variance needs invgamma)"};
        for (size_t k = 0; k < arguments.size(); ++k)
          if (this->reads_name(arguments[k], mu) || this->reads_name(arguments[k], v))
            return {&st, "the arguments of " + v + "'s distribution depend on " + mu + " or " + v};
        continue;
      }
      if (f != "norm")
        return {&st, "this term's distribution is " + f + " (a normal-inverse-gamma full conditional needs norm terms)"};
      if (!st.observed && (st.variable == mu))
      {
        own_mu = true;
        if (this->reads_name(arguments[0], mu) || this->reads_name(arguments[0], v))
          return {&st, "the mean of " + mu + "'s distribution depends on " + mu + " or " + v};
      }
      else
      {
        std::string why;
        if (this->reads_name(arguments[0], v))
          return {&st, v + " is in the mean"};
        if (!this->affine_in(arguments[0], mu, why))
          return {&st, mu + " enters the mean nonlinearly: " + why};
      }
      double power;
      std::string why;
      if (this->reads_name(arguments[1], mu))
        return {&st, mu + " is in the standard deviation"};
      if (!this->power_of(arguments[1], v, power, why) || (power != 0.5))
        return {&st, "the standard deviation must be c*sqrt(" + v + ") (" + v + " a variance)" + (why.empty() ? "" : ": " + why)};
    }
    if (!own_mu || !own_v)
      return {NULL, (own_mu ? v : mu) + " has no distribution in the model statements"};
    return {NULL, ""};
  }

  // every factor reading x is written as model statements (what the others read is unknown)
  void check_factors_known(const RecipeValue &call, const Arguments &arguments, const std::string &x, const std::string &label)
  {
    if (arguments.has("factors"))
      return;
    std::vector<size_t> numbers = this->automatic_factor_index(x);
    size_t total = this->factor_entries.size();
    for (size_t n = 1; n <= total; ++n)
      if ((numbers.empty() || std::find(numbers.begin(), numbers.end(), n) != numbers.end()) &&
          !this->generated_factor_reads.count(n))
        this->error(call, label + ": factor " + std::to_string(n) + " is not written as model statements, so whether the "
                    "full conditional is conjugate is not known; if it does not depend on " + x +
                    ", list the factors the move uses with factors = [...].");
  }

  // a gibbs move lowered as metropolis_hastings(proposal(…), factors, cut_factors)
  Move gibbs_block_move(const RecipeValue &move_statement, const RecipeValue &call, Arguments &arguments,
                        const std::string &proposal, const RecipeValue &target, const RecipeValue *extra, const std::string &extra_name)
  {
    RecipeValue inner = RecipeValue::list();
    inner.push_back(target, "");
    if (extra != NULL)
      inner.push_back(*extra, extra_name);
    RecipeValue outer = RecipeValue::list();
    outer.push_back(call_with(call, proposal, inner), "");
    for (const std::string &key : {"factors", "cut_factors"})
      if (arguments.has(key))
        outer.push_back(arguments.named[key], key);
    this->lowering_gibbs_block = true;
    Move move = this->lower_move(move_statement, move_statement["target"]["name"].as_string(),
                                 call_with(call, "metropolis_hastings", outer));
    this->lowering_gibbs_block = false;
    return move;
  }

  Move element_move_loop(const RecipeValue &statement)
  {
    // (its constants take their values now, when compiling)
    this->constants_named(statement, this->element_constants_used);
    // the loops, down to the one move they hold
    std::vector<ModelLoop> loops;
    const RecipeValue *current = &statement;
    while (current->contains("keyword") && (*current)["keyword"].as_string() == "for")
    {
      const RecipeValue &range = (*current)["range"];
      if (kind_of(range) != "binary" || range["operator"].as_string() != ":")
        this->error(*current, "a loop's range is from:to (e.g. for (j in 1:J)).");
      ModelLoop loop;
      loop.index = (*current)["index"].as_string();
      loop.from = range["left"];
      loop.to = range["right"];
      loops.push_back(loop);
      const RecipeValue &body = (*current)["body"];
      if (body.size() != 1)
        this->error(*current, "a loop in an algorithm holds one move (for (j in 1:J) move m = metropolis(norm_rw(theta[j], s))).");
      current = &body[0];
    }
    const RecipeValue &move_statement = *current;
    if (!(move_statement.contains("keyword") && move_statement["keyword"].as_string() == "move") ||
        move_statement["operator"].as_string() != "=")
      this->error(move_statement, "a loop in an algorithm holds one move (move name = metropolis(…)).");
    std::string name = move_statement["target"]["name"].as_string();
    const RecipeValue &call = move_statement["value"];
    if (kind_of(call) != "call" || (call["function"].as_string() != "metropolis" && call["function"].as_string() != "gibbs"))
      this->error(move_statement, "a move on elements is a metropolis move (norm_rw(theta[j], sd), unif_rw(theta[j], halfwidth) "
                  "or flip(s[j])) or a gibbs move (gibbs(s[j])).");
    bool gibbs = (call["function"].as_string() == "gibbs");
    Arguments arguments = this->split_arguments(call);
    if (arguments.positional.empty())
      this->error(call, call["function"].as_string() + ": the element is missing.");
    std::string type, scale_name;
    RecipeValue element, scale, support;
    if (gibbs)
    {
      if (arguments.has("adapt") || arguments.has("smc_adapt"))
        this->error(call, "gibbs moves have no step to adapt.");
      this->allow_only(call, arguments, {"values", "factors", "cut_factors"}, 1);
      type = "gibbs";
      element = arguments.positional[0];
      if (arguments.has("values"))
        support = arguments.named["values"];
    }
    else
    {
      const RecipeValue &proposal = arguments.positional[0];
      type = (kind_of(proposal) == "call") ? this->builtin_name(proposal) : std::string();
      if (type != "norm_rw" && type != "unif_rw" && type != "flip")
        this->error(proposal, "a metropolis move on elements uses norm_rw(theta[j], sd), unif_rw(theta[j], halfwidth) or flip(s[j]).");
      Arguments proposal_arguments = this->split_arguments(proposal);
      scale_name = (type == "norm_rw") ? "sd" : "halfwidth";
      element = !proposal_arguments.positional.empty() ? proposal_arguments.positional[0]
              : (proposal_arguments.has("variable") ? proposal_arguments.named["variable"] : RecipeValue());
      if (type == "flip")
      {
        if (proposal_arguments.positional.size() > 1 || !proposal_arguments.named.empty())
          this->error(proposal, "flip(s[j]) takes only the element.");
      }
      else
      {
        scale = (proposal_arguments.positional.size() > 1) ? proposal_arguments.positional[1]
              : (proposal_arguments.has(scale_name) ? proposal_arguments.named[scale_name] : RecipeValue());
        if (scale.is_null())
          this->error(proposal, type + ": the " + scale_name + " is missing.");
      }
    }
    if (gibbs && loops.empty() && (kind_of(element) == "vector"))
    {
      // gibbs([mu, v]): a mean and a variance with a normal-inverse-gamma
      // full conditional (C228)
      const RecipeValue &items = element["elements"];
      if ((items.size() != 2) || (kind_of(items[0]) != "name") || (kind_of(items[1]) != "name"))
        this->error(call, "gibbs on a list takes a mean and a variance: gibbs([mu, v]).");
      std::string a = items[0]["name"].as_string(), b = items[1]["name"].as_string();
      std::string fa, fb;
      for (const ModelStatement &st : this->model_statements)
        if ((st.op == "~") && !st.observed)
        {
          if (st.variable == a) fa = st.value["function"].as_string();
          if (st.variable == b) fb = st.value["function"].as_string();
        }
      bool mean_first = (fb == "invgamma");
      std::string mu = mean_first ? a : b, v = mean_first ? b : a;
      if (!mean_first && (fa != "invgamma"))
        this->error(call, "gibbs([mu, v]): one of the two needs an invgamma distribution (the variance).");
      std::pair<const ModelStatement*, std::string> problem = this->normal_invgamma_problem(mu, v);
      if (!problem.second.empty())
      {
        std::string message = "gibbs([" + a + ", " + b + "]): the full conditional is not normal-inverse-gamma: " + problem.second +
                              ". Use separate gibbs or metropolis moves.";
        if (problem.first != NULL)
          this->error(problem.first->node, message);
        this->error(call, message);
      }
      this->check_factors_known(call, arguments, mu, "gibbs([" + a + ", " + b + "])");
      this->check_factors_known(call, arguments, v, "gibbs([" + a + ", " + b + "])");
      RecipeValue flag = RecipeValue::list();
      flag.push_back(RecipeValue("logical"), "expression");
      flag.push_back(RecipeValue(mean_first), "value");
      return this->gibbs_block_move(move_statement, call, arguments, "normal_invgamma_block", element, &flag, "mean_first");
    }
    // (step 2b) a variable written by rows, x[e, ] ~ …: no gibbs draw for it yet
    if (gibbs && ((kind_of(element) == "name") || ((kind_of(element) == "index") && (kind_of(element["target"]) == "name"))))
    {
      const std::string name = (kind_of(element) == "name") ? element["name"].as_string() : element["target"]["name"].as_string();
      for (const ModelStatement &st : this->model_statements)
        if ((st.variable == name) && !st.observed && row_target(st))
          this->error(call, "gibbs(" + name + "): " + name + " is written by rows (" + name + "[e, ] ~ …), for which gibbs draws are not "
                      "available yet; use metropolis or metropolis_hastings moves, or integrate it out (integrate " + name + " with conjugate).");
    }
    if (gibbs && (kind_of(element) != "name") && (kind_of(element) != "index"))
      this->error(call, "gibbs takes a scalar parameter (move m = gibbs(mu)) or an element in a loop "
                  "(for (j in 1:J) move m = gibbs(theta[j])); a proposal such as norm_rw(…) goes in metropolis(…).");
    bool whole_scalar = gibbs && loops.empty() && (kind_of(element) == "name");
    if (whole_scalar)
    {
      // gibbs(mu) on a whole variable: a scalar, as its element mu[1] (C206)
      std::string name = element["name"].as_string();
      bool vector = false, discrete = false;
      for (const ModelStatement &st : this->model_statements)
        if ((st.op == "~") && !st.observed && (st.variable == name))
        {
          std::string f = st.value["function"].as_string();
          if ((st.indices.size() > 0) || whole_target(f))
            vector = true;
          if ((f == "bern") || (f == "binom") || (f == "pois") || (f == "negbinom") || (f == "geom") || (f == "categorical") ||
              (f == "multinom"))
            discrete = true;
        }
      bool dirichlet = false;
      for (const ModelStatement &st : this->model_statements)
        if ((st.op == "~") && !st.observed && (st.variable == name) && (st.value["function"].as_string() == "dirichlet"))
          dirichlet = true;
      if (dirichlet && support.is_null())
      {
        // gibbs(p) on a Dirichlet-distributed probability vector (C228)
        std::pair<const ModelStatement*, std::string> problem = this->dirichlet_problem(name);
        if (!problem.second.empty())
        {
          std::string message = "gibbs(" + name + "): the full conditional of " + name + " is not Dirichlet: " + problem.second +
                                ". Use independent_mh, or a move that keeps it on the simplex.";
          if (problem.first != NULL)
            this->error(problem.first->node, message);
          this->error(call, message);
        }
        this->check_factors_known(call, arguments, name, "gibbs(" + name + ")");
        return this->gibbs_block_move(move_statement, call, arguments, "dirichlet_block", element, NULL, "");
      }
      if (vector)
      {
        // gibbs(beta) on a whole vector (C216): a draw from the block's
        // normal full conditional, if the model statements make it one,
        // lowered as metropolis_hastings(normal_block(beta), …)
        if (discrete || !support.is_null())
          this->error(call, "gibbs(" + name + ") on a whole vector is for a normal full conditional; for the elements of a "
                      "discrete " + name + ", write for (j in 1:J) move m = gibbs(" + name + "[j]).");
        std::pair<const ModelStatement*, std::string> problem = this->normal_conditional_problem(name);
        if (!problem.second.empty())
        {
          std::string message = "gibbs(" + name + "): the full conditional of the vector " + name + " is not normal: " +
                                problem.second + ". Use gibbs on its elements in a loop, if each element's conditional "
                                "is conjugate, or a metropolis move.";
          if (problem.first != NULL)
            this->error(problem.first->node, message);
          this->error(call, message);
        }
        if (!arguments.has("factors"))
        {
          std::vector<size_t> numbers = this->automatic_factor_index(name);
          size_t total = this->factor_entries.size();
          for (size_t n = 1; n <= total; ++n)
            if ((numbers.empty() || std::find(numbers.begin(), numbers.end(), n) != numbers.end()) &&
                !this->generated_factor_reads.count(n))
              this->error(call, "gibbs(" + name + "): factor " + std::to_string(n) + " is not written as model "
                          "statements, so whether its full conditional is normal is not known; if it does not "
                          "depend on " + name + ", list the factors the move uses with factors = [...].");
        }
        RecipeValue inner = RecipeValue::list();
        inner.push_back(element, "");
        RecipeValue proposal_call = call_with(call, "normal_block", inner);
        RecipeValue outer = RecipeValue::list();
        outer.push_back(proposal_call, "");
        for (const std::string &key : {"factors", "cut_factors"})
          if (arguments.has(key))
            outer.push_back(arguments.named[key], key);
        this->lowering_gibbs_block = true;
        Move move = this->lower_move(move_statement, move_statement["target"]["name"].as_string(),
                                     call_with(call, "metropolis_hastings", outer));
        this->lowering_gibbs_block = false;
        return move;
      }
      RecipeValue one = RecipeValue::list();
      one.push_back(RecipeValue("number"), "expression");
      one.push_back(RecipeValue(1.0), "value");
      RecipeValue indices = RecipeValue::list();
      indices.push_back(one, "");
      RecipeValue indexed = RecipeValue::list();
      indexed.push_back(RecipeValue("index"), "expression");
      indexed.push_back(element, "target");
      indexed.push_back(indices, "indices");
      element = indexed;
    }
    if (element.is_null() || kind_of(element) != "index" || kind_of(element["target"]) != "name")
      this->error(call, type + ": the element is written theta[j] (or x[i, j]) with the loop's indices.");
    std::string variable = element["target"]["name"].as_string();
    const RecipeValue &indices = element["indices"];
    if (indices.size() > 2)
      this->error(element, "at most two indices.");
    if (this->data_names.count(variable) || this->constant_names.count(variable))
      this->error(element, variable + " is not a parameter.");

    // every combination of the loops' values (each range evaluated with the
    // outer loops' values, so a range may depend on an outer index)
    std::vector<double> rows, columns, scales;
    // (scalar constants by their values when compiling)
    std::map<std::string, double> values;
    for (const std::string &constant : this->constant_names)
    {
      double number;
      if (this->constant_number(constant, number))
        values[constant] = number;
    }
    std::function<void(size_t)> enumerate = [&](size_t depth) {
      if (depth == loops.size())
      {
        arma::mat number;
        double index[2] = {1.0, 1.0};
        for (size_t k = 0; k < indices.size(); ++k)
        {
          if (!this->numeric(substitute(indices[k], values), number) || number.n_elem != 1)
            this->error(indices[k], "an element's index must be a number given the loops' indices.");
          index[k] = number(0);
        }
        if (index[0] < 1 || index[1] < 1 || index[0] != std::floor(index[0]) || index[1] != std::floor(index[1]))
          this->error(element, "an element's indices are whole numbers from 1.");
        double step = 0.0;
        if (!scale.is_null())
        {
          if (!this->numeric(substitute(scale, values), number) || number.n_elem != 1)
            this->error(scale, "the " + scale_name + " must be a number (it may use the loops' indices and constants).");
          step = number(0);
        }
        rows.push_back(index[0] - 1);
        columns.push_back(index[1] - 1);
        scales.push_back(step);
        return;
      }
      const ModelLoop &loop = loops[depth];
      arma::mat from, to;
      if (!this->numeric(substitute(loop.from, values), from) || !this->numeric(substitute(loop.to, values), to) ||
          from.n_elem != 1 || to.n_elem != 1)
        this->error(statement, "a loop's range in an algorithm must be numbers (constants allowed).");
      for (double v = from(0); v <= to(0); v += 1.0)
      {
        values[loop.index] = v;
        enumerate(depth + 1);
      }
      values.erase(loop.index);
    };
    enumerate(0);
    if (rows.empty())
      this->error(statement, "the loop has no elements.");

    // gibbs: the element's states (values = [...], or from the variable's
    // prior: bern, or binom with its n known when compiling)
    std::vector<double> states;
    if (gibbs)
    {
      arma::mat number;
      std::map<std::string, double> constants;
      for (const std::string &constant : this->constant_names)
      {
        double value;
        if (this->constant_number(constant, value))
          constants[constant] = value;
      }
      if (!support.is_null())
      {
        if (!this->numeric(substitute(support, constants), number) || number.n_elem == 0)
          this->error(support, "gibbs: values = [...] lists the element's possible values (numbers).");
        states.assign(number.begin(), number.end());
      }
      else
      {
        for (const ModelStatement &st : this->model_statements)
          if (st.op == "~" && !st.observed && st.variable == variable)
          {
            std::string f = st.value["function"].as_string();
            if (f == "bern")
              states = {0.0, 1.0};
            else if (f == "binom" && this->numeric(substitute(st.value["arguments"][0], constants), number) &&
                     number.n_elem == 1)
              for (double v = 0.0; v <= number(0); v += 1.0)
                states.push_back(v);
            else if (f == "categorical")
            {
              // (C227) 1, ..., K: K from the probabilities, or from the
              // concentrations of a dirichlet-distributed probability vector
              const RecipeValue &probabilities = st.value["arguments"][0];
              size_t K = 0;
              if (this->numeric(substitute(probabilities, constants), number))
                K = number.n_elem;
              else if (kind_of(probabilities) == "name")
                for (const ModelStatement &other : this->model_statements)
                  if ((other.op == "~") && !other.observed && (other.variable == probabilities["name"].as_string()) &&
                      (other.value["function"].as_string() == "dirichlet"))
                  {
                    const RecipeValue &alpha = other.value["arguments"][0];
                    if (this->numeric(substitute(alpha, constants), number))
                      K = number.n_elem;
                    else if ((kind_of(alpha) == "name") && alpha["namespace"].as_string().empty())
                      // (C390) concentrations that are a parameter vector,
                      // alpha[k] ~ … in a loop over k = 1, ..., K with K a number
                      for (const ModelStatement &a : this->model_statements)
                        if ((a.op == "~") && !a.observed && (a.variable == alpha["name"].as_string()) && (a.indices.size() == 1) &&
                            (a.loops.size() == 1) && is_name_node(a.indices[0], a.loops[0].index) &&
                            this->numeric(substitute(a.loops[0].to, constants), number) && (number.n_elem == 1))
                          K = std::max(K, (size_t)number(0));
                  }
              for (size_t v = 1; v <= K; ++v)
                states.push_back(double(v));
            }
            else if ((f == "dirichlet_process") || (f == "pitman_yor"))
            {
              // (T1 stage d) the labels 1, ..., n of a partition prior
              const RecipeValue &size = st.value["arguments"][st.value["arguments"].size() - 1];
              if (this->numeric(substitute(size, constants), number) && (number.n_elem == 1))
                for (double v = 1.0; v <= number(0); v += 1.0)
                  states.push_back(v);
            }
            break;
          }
        if (states.empty())
        {
          // not discrete: a normal full conditional (C206), or a gamma,
          // inverse gamma or beta one (C215), if the model statements make it one
          std::string family;
          std::pair<const ModelStatement*, std::string> problem = this->conjugate_problem(variable, family);
          if (family.empty())
            problem = this->normal_conditional_problem(variable);
          if (!problem.second.empty())
          {
            std::string message = "gibbs(" + variable + (whole_scalar ? "" : "[…]") + "): " + variable + " is not discrete (bern, binom, or values = [...]), "
                                  "and its full conditional is not " + (family.empty() ? std::string("normal") : family) + ": " + problem.second +
                                  ". Use a metropolis move instead.";
            if (problem.first != NULL)
              this->error(problem.first->node, message);
            this->error(call, message);
          }
          // every factor reading it is known (what other factors read is not)
          if (!arguments.has("factors"))
          {
            std::vector<size_t> numbers = this->automatic_factor_index(variable);
            size_t total = this->factor_entries.size();
            for (size_t n = 1; n <= total; ++n)
              if ((numbers.empty() || std::find(numbers.begin(), numbers.end(), n) != numbers.end()) &&
                  !this->generated_factor_reads.count(n))
                this->error(call, "gibbs(" + variable + (whole_scalar ? "" : "[…]") + "): factor " + std::to_string(n) + " is not written as model "
                            "statements, so whether its full conditional is conjugate is not known; if it does not "
                            "depend on " + variable + ", list the factors the move uses with factors = [...].");
          }
          type = family.empty() ? "gibbs_normal" : "gibbs_" + family;
        }
      }
    }

    // the move's entry: as a metropolis move on the whole variable (which
    // gives its factors, from what the factors read, or from factors = [...]),
    // with the elements listed for the engine
    auto number_node = [](double value) {
      RecipeValue node = RecipeValue::list();
      node.push_back(RecipeValue("number"), "expression");
      node.push_back(RecipeValue(value), "value");
      return node;
    };
    auto call_node = [&](const std::string &function, const RecipeValue &call_arguments) {
      RecipeValue node = RecipeValue::list();
      node.push_back(RecipeValue("call"), "expression");
      node.push_back(RecipeValue(function), "function");
      node.push_back(RecipeValue(""), "namespace");
      node.push_back(call_arguments, "arguments");
      if (call.contains("line")) node.push_back(call["line"], "line");
      if (call.contains("column")) node.push_back(call["column"], "column");
      return node;
    };
    RecipeValue walk_arguments = RecipeValue::list();
    walk_arguments.push_back(element["target"], "");
    walk_arguments.push_back(number_node(scale.is_null() ? 1.0 : scales[0]), "");
    RecipeValue move_arguments = RecipeValue::list();
    move_arguments.push_back(call_node("norm_rw", walk_arguments), "");
    for (const auto &named : arguments.named)
      if (named.first == "factors" || named.first == "cut_factors")
        move_arguments.push_back(named.second, named.first);
    RecipeValue whole_call = call_node("metropolis", move_arguments);
    Move move = this->lower_move(move_statement, name, whole_call);
    RecipeValue elements = RecipeValue::list();
    elements.push_back(RecipeValue(variable), "variable");
    elements.push_back(RecipeValue(type), "type");
    elements.push_back(RecipeValue(rows), "rows");
    elements.push_back(RecipeValue(columns), "columns");
    elements.push_back(RecipeValue(scales), "scales");
    if (gibbs && (type == "gibbs"))
    {
      elements.push_back(RecipeValue(states), "values");
      // (T1 stage d) labels 1..K of a target symmetric in them: the labels no
      // other point uses are interchangeable, so one stands for all (Neal's
      // Algorithm 3); otherwise every state is evaluated
      bool consecutive = !states.empty();
      for (size_t k = 0; k < states.size(); ++k)
        if (states[k] != double(k + 1))
          consecutive = false;
      if (consecutive)
      {
        LabelSymmetry symmetry = this->label_symmetry(variable);
        if (symmetry.problem.empty() && (symmetry.labels == double(states.size())))
          elements.push_back(RecipeValue(true), "free_labels");
      }
    }
    // adaptation of each element's step (dev/plan.md, "adaptation of element moves")
    if (arguments.has("adapt") || arguments.has("smc_adapt"))
    {
      if (type == "flip")
        this->error(call, "flip moves have no step to adapt.");
      if (arguments.has("adapt"))
      {
        const RecipeValue &adaptor = arguments.named["adapt"];
        if (kind_of(adaptor) != "call" || this->builtin_name(adaptor) != "scale")
          this->error(adaptor, "moves on elements adapt each element's step with adapt = scale(target, kappa, C, averaged).");
        RecipeValue until;
        RecipeValue scale_adaptor = this->without_until(adaptor, until);
        elements.push_back(this->builtin_node(scale_adaptor, true, variable), "adapt");
        if (!until.is_null())
          elements.push_back(until, "adapt_until");
      }
      if (arguments.has("smc_adapt"))
      {
        const RecipeValue &adaptor = arguments.named["smc_adapt"];
        if (kind_of(adaptor) != "call" || ((this->builtin_name(adaptor) != "gaussian") && (this->builtin_name(adaptor) != "esjd")))
          this->error(adaptor, "moves on elements are set from SMC particles with smc_adapt = gaussian(c) or esjd(scale = [lower, upper]).");
        if ((this->builtin_name(adaptor) == "esjd") && (type == "flip"))
          this->error(adaptor, "esjd tunes the step of norm_rw and unif_rw on elements; flip has none.");
        elements.push_back(this->builtin_node(adaptor, true, variable), "smc_adapt");
      }
    }
    move.entry.push_back(elements, "m_elements");
    return move;
  }

  // --- transforms of moved variables (dev/plan.md 3.18 H2, C209) ---------------

  // a number known when compiling (constants by their values), or FALSE
  bool compile_time_number(const RecipeValue &expression, double &value)
  {
    std::map<std::string, double> constants;
    for (const std::string &constant : this->constant_names)
    {
      double c;
      if (this->constant_number(constant, c))
        constants[constant] = c;
    }
    arma::mat number;
    if (!this->numeric(substitute(expression, constants), number) || (number.n_elem != 1))
      return false;
    value = number(0);
    return true;
  }

  static RecipeValue transform_item(const std::string &variable, const std::string &kind, double lower, double upper)
  {
    RecipeValue item = RecipeValue::list();
    item.push_back(RecipeValue(variable), "variable");
    item.push_back(RecipeValue(kind), "kind");
    item.push_back(RecipeValue(lower), "lower");
    item.push_back(RecipeValue(upper), "upper");
    return item;
  }

  // the distribution of a parameter in the model section: its call
  // (f(arguments)), from the model statements, or from a simple prior
  // (theta ~ gamma(2, 1) with constant arguments, which stays the registry's
  // prior when no statement needs generated code); NULL if none
  RecipeValue distribution_of(const std::string &variable) const
  {
    for (const ModelStatement &st : this->model_statements)
      if ((st.op == "~") && !st.observed && (st.variable == variable))
        return st.value;
    for (const std::string &name : this->model_parameter_names())
      if (name == variable)
        for (size_t t = 0; t < this->trees.size(); ++t)
        {
          const RecipeValue &sections = this->trees[t]["sections"];
          for (size_t s = 0; s < sections.size(); ++s)
          {
            if (sections[s]["section"].as_string() != "model")
              continue;
            const RecipeValue &statements = sections[s]["statements"];
            for (size_t i = 0; i < statements.size(); ++i)
            {
              const RecipeValue &st = statements[i];
              if (st["keyword"].as_string().empty() && st.contains("operator") && (st["operator"].as_string() == "~") &&
                  (kind_of(st["target"]) == "name") && (st["target"]["name"].as_string() == variable) &&
                  (kind_of(st["value"]) == "call"))
                return st["value"];
            }
          }
        }
    return RecipeValue();
  }

  // the parameters given a distribution in the model section (statements,
  // and simple priors written "theta ~ f(…)")
  std::vector<std::string> model_parameter_names() const
  {
    std::vector<std::string> names;
    auto add = [&](const std::string &name) {
      if (!this->data_names.count(name) && (std::find(names.begin(), names.end(), name) == names.end()))
        names.push_back(name);
    };
    for (const ModelStatement &st : this->model_statements)
      if ((st.op == "~") && !st.observed)
        add(st.variable);
    for (size_t t = 0; t < this->trees.size(); ++t)
    {
      const RecipeValue &sections = this->trees[t]["sections"];
      for (size_t s = 0; s < sections.size(); ++s)
      {
        if (sections[s]["section"].as_string() != "model")
          continue;
        const RecipeValue &statements = sections[s]["statements"];
        for (size_t i = 0; i < statements.size(); ++i)
        {
          const RecipeValue &st = statements[i];
          if (st["keyword"].as_string().empty() && st.contains("operator") && (st["operator"].as_string() == "~") &&
              (kind_of(st["target"]) == "name"))
            add(st["target"]["name"].as_string());
        }
      }
    }
    return names;
  }

  // the transform of a variable from its support in the model section
  // (transform = auto): NULL when it needs none (or the support is not known)
  RecipeValue automatic_transform(const std::string &variable)
  {
    // (step 2b) a variable written by rows: the transforms of a whole
    // variable (a simplex, a covariance) do not apply, and none per row is
    // written yet
    for (const ModelStatement &st : this->model_statements)
      if ((st.variable == variable) && !st.observed && row_target(st) && (st.value["function"].as_string() == "dirichlet"))
        this->error(st.node, variable + " is written by rows of Dirichlet draws (" + variable + "[e, ] ~ dirichlet(…)); the automatic "
                    "transforms (transform = auto) have none for it yet (a simplex per row): move it with metropolis or "
                    "metropolis_hastings moves, or integrate it out.");
    RecipeValue call = this->distribution_of(variable);
    if (!call.is_null())
    {
      std::string f = call["function"].as_string();
      const RecipeValue &arguments = call["arguments"];
      if ((f == "gamma") || (f == "lnorm") || (f == "exp") || (f == "invgamma") || (f == "halfnorm") ||
          (f == "halfcauchy") || (f == "halft") || (f == "chisq") || (f == "weibull"))
        return transform_item(variable, "log", 0.0, 0.0);
      if (f == "beta")
        return transform_item(variable, "logit", 0.0, 1.0);
      // (C232) whole variables
      if (f == "dirichlet")
        return transform_item(variable, "simplex", 0.0, 0.0);
      if ((f == "wishart") || (f == "invwishart"))
        return transform_item(variable, "cov", 0.0, 0.0);
      if (f == "lkj")
        return transform_item(variable, "corr", 0.0, 0.0);
      double a, b;
      if ((f == "unif") && this->compile_time_number(arguments[0], a) && this->compile_time_number(arguments[1], b))
        return transform_item(variable, "logit", a, b);
      if ((f == "tnorm") && (arguments.size() == 4) && this->compile_time_number(arguments[2], a) &&
          this->compile_time_number(arguments[3], b))
      {
        if (std::isfinite(a) && std::isfinite(b))
          return transform_item(variable, "logit", a, b);
        if (std::isfinite(a))
          return transform_item(variable, "lower", a, 0.0);
        if (std::isfinite(b))
          return transform_item(variable, "upper", 0.0, b);
      }
    }
    return RecipeValue();
  }

  // transform = auto | none | [log(x), logit(p), logit(p, a, b), lower(x, a), upper(x, b)]
  // for the moved variables (a stacked name's parts); NULL for none
  RecipeValue move_transform(const RecipeValue *argument, const std::string &variables, bool automatic_by_default)
  {
    // (the stacked name's parts, "a;b;c")
    std::vector<std::string> moved;
    std::stringstream parts(variables);
    for (std::string part; std::getline(parts, part, ';');)
      moved.push_back(part);
    bool automatic = automatic_by_default;
    RecipeValue list = RecipeValue::list();
    if (argument != NULL)
    {
      const RecipeValue &given = *argument;
      if ((kind_of(given) == "name") && (given["name"].as_string() == "none"))
        return RecipeValue();
      else if ((kind_of(given) == "name") && (given["name"].as_string() == "auto"))
        automatic = true;
      else
      {
        std::vector<RecipeValue> items;
        if (kind_of(given) == "vector")
          for (size_t k = 0; k < given["elements"].size(); ++k)
            items.push_back(given["elements"][k]);
        else
          items.push_back(given);
        for (const RecipeValue &item : items)
        {
          static const std::string forms = "transform is auto, none, or a list of log(x), logit(x), logit(x, a, b), lower(x, a), upper(x, b), simplex(p), cov(S), corr(R)";
          if (kind_of(item) != "call")
            this->error(item, forms + ".");
          std::string f = item["function"].as_string();
          const RecipeValue &arguments = item["arguments"];
          if (((f != "log") && (f != "logit") && (f != "lower") && (f != "upper") && (f != "simplex") && (f != "cov") && (f != "corr")) ||
              (arguments.size() < 1) || (kind_of(arguments[0]) != "name"))
            this->error(item, forms + ".");
          std::string x = arguments[0]["name"].as_string();
          if (std::find(moved.begin(), moved.end(), x) == moved.end())
            this->error(arguments[0], "transform: " + x + " is not moved by this move.");
          if ((f == "simplex") || (f == "cov") || (f == "corr"))
          {
            if (arguments.size() != 1)
              this->error(item, f + "(" + x + ") takes only the variable.");
            list.push_back(transform_item(x, f, 0.0, 0.0));
            continue;
          }
          size_t expected = (f == "log") ? 1 : (f == "logit") ? ((arguments.size() == 1) ? 1 : 3) : 2;
          if (arguments.size() != expected)
            this->error(item, f + ": " + ((f == "log") ? "log(x)" : (f == "logit") ? "logit(x) or logit(x, a, b)" :
                                          (f == "lower") ? "lower(x, a)" : "upper(x, b)") + ".");
          double a = 0.0, b = (f == "logit") ? 1.0 : 0.0;
          if ((f == "logit") && (arguments.size() == 3))
          {
            if (!this->compile_time_number(arguments[1], a) || !this->compile_time_number(arguments[2], b))
              this->error(item, "logit(x, a, b): the bounds are numbers (or constants).");
            if (!(a < b))
              this->error(item, "logit(x, a, b): a must be below b.");
          }
          if ((f == "lower") && !this->compile_time_number(arguments[1], a))
            this->error(item, "lower(x, a): the bound is a number (or a constant).");
          if ((f == "upper") && !this->compile_time_number(arguments[1], b))
            this->error(item, "upper(x, b): the bound is a number (or a constant).");
          list.push_back(transform_item(x, f, a, b));
        }
        return list;
      }
    }
    if (!automatic)
      return RecipeValue();
    for (const std::string &x : moved)
    {
      RecipeValue item = this->automatic_transform(x);
      if (!item.is_null())
        list.push_back(item);
    }
    return (list.size() > 0) ? list : RecipeValue();
  }

  // a call node like `call`, with another function and arguments (a new node:
  // values share their nodes, so the original is not changed)
  static RecipeValue call_with(const RecipeValue &call, const std::string &function, const RecipeValue &arguments)
  {
    RecipeValue output = RecipeValue::list();
    std::vector<std::string> fields = call.names();
    for (size_t i = 0; i < call.size(); ++i)
    {
      if (fields[i] == "arguments")
        output.push_back(arguments, fields[i]);
      else if (fields[i] == "function")
        output.push_back(RecipeValue(function), fields[i]);
      else
        output.push_back(call[i], fields[i]);
    }
    return output;
  }

  bool lowering_nuts = false;
  size_t sum_temporaries = 0;
  bool lowering_gibbs_block = false;

  // the variables a move changes: the first argument of its proposal (a
  // name, an element or a list), through metropolis(…), choose([…]), …
  void moved_variables(const RecipeValue &call, std::set<std::string> &found) const
  {
    if (kind_of(call) != "call")
      return;
    static const std::set<std::string> wrappers = {"metropolis", "metropolis_hastings", "independent_mh", "unadjusted"};
    std::string f = call["function"].as_string();
    const RecipeValue &arguments = call["arguments"];
    if (arguments.size() == 0)
      return;
    std::vector<std::string> keys = arguments.names();
    if (wrappers.count(f) && call["namespace"].as_string().empty())
    {
      for (size_t k = 0; k < arguments.size(); ++k)
        if ((k < keys.size()) && (keys[k] == "proposal"))
          return this->moved_variables(arguments[k], found);
      return this->moved_variables(arguments[0], found);
    }
    if ((f == "choose") && (kind_of(arguments[0]) == "vector"))
    {
      const RecipeValue &choices = arguments[0]["elements"];
      for (size_t k = 0; k < choices.size(); ++k)
        this->moved_variables(choices[k], found);
      return;
    }
    if (!call["namespace"].as_string().empty() && (call["namespace"].as_string() != "ilike"))
      return; // (a proposal written by the user: what it moves is not known)
    std::function<void(const RecipeValue &)> names = [&](const RecipeValue &e) {
      std::string kind = kind_of(e);
      if (kind == "name")
        found.insert(e["name"].as_string());
      else if (kind == "index")
        names(e["target"]);
      else if (kind == "vector")
        for (size_t k = 0; k < e["elements"].size(); ++k)
          names(e["elements"][k]);
    };
    names(arguments[0]);
  }

  // move b = exchange(norm_rw(beta, 0.2), simulate = exact | sweeps(m))
  // (dev/plan.md 3.22 U1): the exchange algorithm of Murray, Ghahramani &
  // MacKay (2006). Lowered as metropolis(proposal, …) with, in its entry, the
  // unnormalised distributions whose normalising constants the proposal
  // changes (their generated potential, sweep and exact draw); the recipe makes
  // it an ExchangeMCMC.
  Move lower_exchange(const RecipeValue &statement, const std::string &name, const RecipeValue &call)
  {
    Arguments arguments = this->split_arguments(call);
    this->allow_only(call, arguments, {"proposal", "simulate", "points", "noisy", "parallel", "bridges", "bridge_sweeps", "factors", "cut_factors", "adapt", "transform"}, 1);
    RecipeValue proposal = !arguments.positional.empty() ? arguments.positional[0]
                         : (arguments.has("proposal") ? arguments.named["proposal"] : RecipeValue());
    if (proposal.is_null())
      this->error(call, "exchange(proposal, simulate = …): the proposal is missing.");
    RecipeValue outer = RecipeValue::list();
    outer.push_back(proposal, "");
    for (const char *key : {"factors", "cut_factors", "adapt", "transform"})
      if (arguments.has(key))
        outer.push_back(arguments.named[key], key);
    std::set<std::string> moved;
    this->moved_variables(proposal, moved);
    std::vector<const UnnormalisedStatement*> changed;
    for (const UnnormalisedStatement &record : this->unnormalised)
      for (const std::string &parameter : record.normaliser)
        if (moved.count(parameter))
        {
          changed.push_back(&record);
          break;
        }
    if (changed.empty())
      this->error(call, "exchange(…): its proposal changes no parameter of the normalising constant of an unnormalised distribution "
                        "(x ~ ising(…) or potts(…)), so a metropolis move does the same.");
    // (the draws, per distribution: draw_method below; exact where there is
    // an exact draw, sweeps(m) otherwise, approximate: Everitt 2012 describes
    // the approximation from simulating by MCMC)
    // a symmetric proposal: a Metropolis move; otherwise (e.g. langevin: the
    // MALA-exchange of Alquier et al. 2016) a Metropolis-Hastings move, whose
    // gradient-based proposals need the estimated gradient of log 1/Z
    std::string proposal_type = ((kind_of(proposal) == "call") && !this->is_function_value(proposal)) ? this->builtin_name(proposal) : "";
    bool symmetric = !proposal_type.empty() && role_exists(proposal_type, BuiltinRole::MProposal);
    static const std::set<std::string> gradient_proposals = {"langevin", "hmc", "barker", "pcn_mala"};
    if (gradient_proposals.count(proposal_type))
      for (const UnnormalisedStatement *record : changed)
        if (!record->gradient_estimated)
          this->error(proposal, "exchange(" + proposal_type + "(…)): the proposal uses the gradient in " + joined(record->normaliser, ", ") +
                                ", which includes that of log 1/Z; ask for its estimate in " + record->variable + "'s statement, " +
                                record->variable + " ~ " + record->kind + "(…, gradient = estimate(points = N)).");
    double bridges = 0.0, bridge_sweeps = 1.0;
    for (const char *setting : {"bridges", "bridge_sweeps"})
      if (arguments.has(setting))
      {
        arma::mat number;
        double lowest = (std::string(setting) == "bridges") ? 0.0 : 1.0;
        if (!this->numeric(arguments.named[setting], number) || (number.n_elem != 1) || (number(0) < lowest) || (number(0) != std::floor(number(0))))
          this->error(arguments.named[setting], std::string("exchange(…): ") + setting + " is a whole number of at least " + number_text(lowest) + ".");
        (std::string(setting) == "bridges" ? bridges : bridge_sweeps) = number(0);
      }
    if (arguments.has("bridge_sweeps") && (bridges == 0.0))
      this->error(arguments.named["bridge_sweeps"], "exchange(…): bridge_sweeps is the number of sweeps at each bridge, so it goes with bridges = K (K ≥ 1).");
    this->lowering_exchange = true;
    Move move = this->lower_move(statement, name, call_with(call, symmetric ? "metropolis" : "metropolis_hastings", outer));
    this->lowering_exchange = false;
    RecipeValue fields = RecipeValue::list();
    for (const UnnormalisedStatement *record : changed)
    {
      DrawMethod draws = this->draw_method(arguments.has("simulate") ? &arguments.named["simulate"] : NULL, *record, call);
      bool use_exact = draws.exact;
      double sweeps = draws.sweeps;
      // (a block's path runs its moves as a symmetric scan, which is
      // reversible: stage C)
      if ((bridges > 0.0) && (record->kind != "block") && (record->sweep.empty() || record->reverse_sweep.empty()))
        this->error(call, "exchange(…, bridges = …) moves " + record->variable + " by a sweep and a reverse sweep at each bridge (give simulate = sweeps(cpp::sweep, m) and reverse = cpp::reverse_sweep in its statement).");
      if (!use_exact)
        this->notes.push_back("The exchange move " + name + " draws " + record->variable + " by " + number_text(sweeps) +
                              (record->kind == "unnormalised" ? " sweeps (cpp::" + record->sweep + ")"
                               : (record->kind == "block" ? std::string(" sweeps of gibbs moves") : std::string(" heat-bath sweeps"))) +
                              ", so the draws are approximate, and so is the posterior of " + joined(record->normaliser, ", ") +
                              " (more sweeps make it closer).");
      RecipeValue field = RecipeValue::list();
      field.push_back(RecipeValue(record->variable), "variable");
      if (!record->potential.empty())
        field.push_back(this->placeholder(record->potential, "unnormalised_potential"), "potential");
      if (record->kind == "block")
        field.push_back(RecipeValue(record->variable), "engine");
      if (!record->sweep.empty())
        field.push_back(this->placeholder(record->sweep, "unnormalised_sweep"), "sweep");
      if (use_exact)
        field.push_back(this->placeholder(record->exact, "unnormalised_exact"), "exact");
      field.push_back(RecipeValue(sweeps), "sweeps");
      field.push_back(RecipeValue(record->replicates), "replicates");
      // bridges = K (dev/plan.md 3.22 U3): Murray, Ghahramani & MacKay's
      // annealed exchange, through K distributions on the path from the
      // proposed to the current parameters, with bridge_sweeps reversible
      // (forward then reverse) sweeps at each
      if (bridges > 0.0)
      {
        field.push_back(RecipeValue(bridges), "bridges");
        field.push_back(RecipeValue(bridge_sweeps), "bridge_sweeps");
        if (!record->reverse_sweep.empty())
          field.push_back(this->placeholder(record->reverse_sweep, "unnormalised_sweep"), "reverse_sweep");
      }
      field.push_back(RecipeValue(record->normaliser), "normaliser");
      fields.push_back(field, "");
    }
    move.entry.push_back(fields, "exchange");
    // (dev/plan.md 3.22 U3b) with normaliser = sav(…) on a statement, its
    // estimate is not part of this move's ratio (exchange cancels Z itself):
    // under data tempering the estimate is a random weight, not a density.
    // The move's factor index leaves it out, and other moves on the same
    // parameters are refused (their ratios would read an estimate made at a
    // value this move has since changed).
    std::set<size_t> left_out;
    for (const UnnormalisedStatement *record : changed)
      if (record->estimated)
      {
        left_out.insert(this->factor_numbers.at(record->variable + "_normaliser"));
        for (const std::string &parameter : record->normaliser)
          this->exchange_estimated_parameters.insert(parameter);
      }
    if (!left_out.empty())
    {
      if (arguments.has("factors"))
        this->error(arguments.named["factors"], "exchange(…): with normaliser = sav(…), the move's factors are chosen for it (its estimate is left out).");
      std::set<std::string> moved_set(moved.begin(), moved.end());
      std::string joined_names;
      for (const std::string &v : moved_set)
        joined_names += (joined_names.empty() ? "" : ";") + v;
      std::vector<size_t> numbers;
      for (size_t n : this->automatic_factor_index(joined_names))
        if (!left_out.count(n))
          numbers.push_back(n);
      RecipeValue replaced = RecipeValue::list();
      std::vector<std::string> keys = move.entry.names();
      for (size_t k = 0; k < move.entry.size(); ++k)
        if ((k >= keys.size()) || (keys[k] != move.prefix + "_factor_index"))
          replaced.push_back(move.entry[k], (k < keys.size()) ? keys[k] : "");
      replaced.push_back(this->placeholder(this->generate_factor_index_numbers(numbers), move.prefix + "_factor_index"), move.prefix + "_factor_index");
      move.entry = replaced;
      for (const std::string &v : moved_set)
        if (this->estimated_parameters_moved_otherwise.count(v))
          this->error(call, "exchange(…) changes " + v + ", which another move also changes with the normalising constant's estimate in its ratio; "
                            "with an exchange move on " + v + ", use exchange moves only.");
    }
    // points = N (dev/plan.md 3.22 U2): the averaged acceptance ratio (MHAAR)
    if (arguments.has("points"))
    {
      arma::mat number;
      if (!this->numeric(arguments.named["points"], number) || (number.n_elem != 1) || (number(0) < 1.0) || (number(0) != std::floor(number(0))))
        this->error(arguments.named["points"], "exchange(…): points is a whole number of at least 1.");
      if (number(0) > 1.0)
        move.entry.push_back(RecipeValue(number(0)), "exchange_points");
    }
    // noisy = true: the plain average of the N draws (Alquier et al. 2016's
    // noisy exchange; approximate)
    if (arguments.has("noisy"))
    {
      const RecipeValue &value = arguments.named["noisy"];
      if (kind_of(value) != "logical")
        this->error(value, "exchange(…): noisy is true or false.");
      if (value["value"].as_bool())
      {
        if (!move.entry.contains("exchange_points"))
          this->error(value, "exchange(…, noisy = true) averages the draws of points = N (N > 1) without the averaged ratio's correction; with one draw it is the exchange move.");
        move.entry.push_back(RecipeValue(true), "exchange_noisy");
        this->notes.push_back("The move " + name + " uses the noisy exchange algorithm (Alquier et al. 2016): the plain average of " +
                              "its draws, which makes it approximate (the error falls as points grows); without noisy = true, points = N is exact.");
      }
    }
    // parallel = true: the N draws in parallel threads (the same results)
    if (arguments.has("parallel"))
    {
      const RecipeValue &value = arguments.named["parallel"];
      if (kind_of(value) != "logical")
        this->error(value, "exchange(…): parallel is true or false.");
      if (value["value"].as_bool())
      {
        if (!move.entry.contains("exchange_points"))
          this->error(value, "exchange(…, parallel = true) runs the draws of points = N (N > 1) in parallel; with one draw there is nothing to share out.");
        move.entry.push_back(RecipeValue(true), "exchange_parallel");
      }
    }
    return move;
  }

  // move m = involution(x, auxiliary = cpp::q_draw, log_auxiliary = cpp::q_log,
  // map = cpp::phi, log_jacobian = cpp::log_jacobian, check = k) (dev/plan.md
  // 3.22 E2): a move written as an involution by the user, lowered as a
  // Metropolis-Hastings entry holding its functions; the recipe makes it an
  // InvolutiveMCMC
  Move lower_involution(const RecipeValue &statement, const std::string &name, const RecipeValue &call)
  {
    Arguments arguments = this->split_arguments(call);
    this->allow_only(call, arguments, {"variables", "auxiliary", "log_auxiliary", "map", "log_jacobian", "check", "factors", "cut_factors"}, 1);
    RecipeValue variables = !arguments.positional.empty() ? arguments.positional[0]
                          : (arguments.has("variables") ? arguments.named["variables"] : RecipeValue());
    if (variables.is_null())
      this->error(call, "involution(x, auxiliary = …, log_auxiliary = …, map = …): the state variables it changes are missing.");
    std::vector<std::string> names;
    std::vector<RecipeValue> items;
    if (kind_of(variables) == "vector")
      for (size_t k = 0; k < variables["elements"].size(); ++k)
        items.push_back(variables["elements"][k]);
    else
      items.push_back(variables);
    for (const RecipeValue &item : items)
    {
      if (kind_of(item) != "name")
        this->error(item, "involution(…): its state variables are names (x, or [x, y]).");
      std::string v = item["name"].as_string();
      if (this->data_names.count(v) || this->constant_names.count(v))
        this->error(item, "involution(…): " + v + " is not a parameter of the model.");
      if (this->normaliser_parameters.count(v))
        this->error(item, "involution(…) changes " + v + ", a parameter of the normalising constant of " + this->normaliser_parameters.at(v) +
                          "'s distribution, which is not known: the acceptance ratio would need it.");
      if (this->integrated_variables.count(v) && !this->lowering_inner_algorithm)
        this->error(item, "involution(…) changes " + v + ", which is integrated out, so it is not a parameter here.");
      names.push_back(v);
    }
    RecipeValue settings = RecipeValue::list();
    settings.push_back(RecipeValue(names), "variables");
    static const std::vector<std::pair<std::string, std::string>> functions = {
      {"auxiliary", "involution_auxiliary"}, {"log_auxiliary", "involution_log_auxiliary"},
      {"map", "involution_map"}, {"log_jacobian", "involution_log_jacobian"}};
    for (const auto &f : functions)
    {
      if (!arguments.has(f.first))
      {
        if (f.first == "log_jacobian")
          continue; // (volume-preserving, or discrete)
        this->error(call, "involution(…): " + f.first + " = cpp::… is needed (the auxiliary variables' draw and log density, and the map).");
      }
      const RecipeValue &value = arguments.named[f.first];
      if (!this->is_function_reference(value) || this->is_foreign(value))
        this->error(value, "involution(…): " + f.first + " is a function written in C++ (cpp::name).");
      settings.push_back(this->function_placeholder(value, f.second, f.first), f.first);
    }
    double check = 10.0;
    if (arguments.has("check"))
    {
      arma::mat number;
      if (!this->numeric(arguments.named["check"], number) || (number.n_elem != 1) || (number(0) < 0.0) || (number(0) != std::floor(number(0))))
        this->error(arguments.named["check"], "involution(…): check is a whole number (the proposals on which the map is checked to be an involution).");
      check = number(0);
    }
    settings.push_back(RecipeValue(check), "check");
    Move move;
    move.name = name;
    move.prefix = "mh";
    move.code = 1;
    RecipeValue entry = RecipeValue::list();
    entry.push_back(settings, "involution");
    if (arguments.has("factors"))
      entry.push_back(this->placeholder(this->generate_factor_index(arguments.named["factors"]), "mh_factor_index"), "mh_factor_index");
    else
    {
      std::string joined_names;
      for (const std::string &v : names)
        joined_names += (joined_names.empty() ? "" : ";") + v;
      std::vector<size_t> numbers = this->automatic_factor_index(joined_names);
      if (!numbers.empty())
        entry.push_back(this->placeholder(this->generate_factor_index_numbers(numbers), "mh_factor_index"), "mh_factor_index");
    }
    if (arguments.has("cut_factors"))
      entry.push_back(this->placeholder(this->generate_factor_index(arguments.named["cut_factors"]), "mh_cut_factor_index"), "mh_cut_factor_index");
    move.entry = entry;
    return move;
  }

  // (dev/plan.md 3.22 U5b) a function drawing the latent z from its own
  // statements, given the other parameters (MHAAR-RB's candidates): the
  // statements of z in the file's order, as the prior's simulation writes
  // them. (dev/algorithms/conditional-smc.md B4a) With it, z's own log
  // density given the other parameters, element by element
  // (ilike_latent_log_own_z: a matrix of z's size, entry t the terms of
  // z's statements targeting element t; a statement targeting all of z
  // puts its term in entry 0): the candidates' weights are the factors
  // reading z less this density's change. (Before B4a the weights took
  // the change in the prior factor, which also holds the statements of
  // other variables reading z: models with one were refused, C324.)
  // self_reading: z's statements may read z (block moves: the simulator
  // draws in loop order, the density is the product of its terms); moves
  // on one element at a time need z's elements independent given the rest.
  std::set<std::string> latent_simulators;
  // (who: the move as the messages name it.) Shared by averaged(…),
  // conditional_is(…) (dev/algorithms/conditional-smc.md CS1) and
  // conditional_smc(u) on u in the model (CS2b-4).
  std::string latent_simulator(const RecipeValue &where, const std::string &z, const std::string &who, bool self_reading = false,
                               bool rows_allowed = false)
  {
    std::string name = "ilike_latent_simulate_" + z;
    // (R2c) a variable written by rows: only for prior(u), which sums its own
    // log density (each row's term in the row's first entry); other callers
    // read it element by element
    if (!rows_allowed)
      for (const ModelStatement &st : this->model_statements)
        if ((st.variable == z) && !st.observed && (st.op == "~") && !whole_statement(st) && row_target(st))
          this->error(st.node, z + " is written by rows (" + z + "[e, ] ~ …): drawing it in a move (its own prior per element) is not "
                      "available yet for a variable written by rows.");
    bool any = false;
    for (const ModelStatement &st : this->model_statements)
    {
      if ((st.variable != z) || st.observed || (st.op != "~"))
        continue;
      any = true;
      // (what the distribution reads, not its target)
      std::set<std::string> found;
      this->read_parameters(st.value, found);
      for (const ModelLoop &loop : st.loops)
        found.erase(loop.index);
      if (found.count(z) && !self_reading)
        this->error(where, who + ": the distribution of " + z + " reads " + z +
                           " itself, so its elements are not independent given the other variables.");
    }
    if (!any)
      this->error(where, who + ": " + z + " has no distribution in the model statements (" + z + " ~ …).");
    if (this->latent_simulators.count(z))
      return name;
    std::string body = "Parameters parameters = ilike_given;\n";
    std::string own_body;
    bool allocated = false;
    for (const ModelStatement &st : this->model_statements)
    {
      if ((st.variable != z) || st.observed || (st.op != "~"))
        continue;
      CodeContext loop_context;
      loop_context.prior = true;
      for (const ModelLoop &loop : st.loops)
        loop_context.indices.insert(loop.index);
      const bool whole = whole_statement(st);
      if (!allocated && !whole)
      {
        std::string rows, cols;
        this->variable_extent(st.variable, rows, cols);
        body += "parameters[" + quoted(z) + "] = arma::mat(" + rows + ", " + cols + ", arma::fill::zeros);\n";
      }
      allocated = true;
      std::string assign = whole ? "parameters[" + quoted(z) + "] = " + this->random_code(st, loop_context) + ";\n"
                                 : this->target_code(st, loop_context, true) + " = " + this->random_code(st, loop_context) + ";\n";
      CodeContext fresh;
      fresh.prior = true;
      body += this->loops_code(st, fresh, assign, "");
      // the statement's terms, each into the entry of the element it targets
      Hoist hoist;
      CodeContext log_context = loop_context;
      log_context.hoist = &hoist;
      std::string x = this->target_code(st, log_context, false);
      std::string entry = "0";
      if (!whole && (st.indices.size() == 1))
        entry = this->index_code(st.indices[0], loop_context);
      else if (!whole && row_target(st))
        entry = this->index_code(st.indices[0], loop_context) + ", 0"; // (R2c: the row's term, for prior(u)'s sum)
      else if (!whole && (st.indices.size() == 2))
        entry = this->index_code(st.indices[0], loop_context) + ", " + this->index_code(st.indices[1], loop_context);
      std::string term = "ilike_own_log(" + entry + ") += " + this->density_code(st, x, log_context) + ";\n";
      CodeContext fresh_log;
      fresh_log.prior = true;
      own_body += "{\n" + hoist.declarations + this->loops_code(st, fresh_log, term, "") + "}\n";
    }
    body += "Parameters ilike_own;\nilike_own[" + quoted(z) + "] = parameters[" + quoted(z) + "];\nreturn ilike_own;\n";
    this->deferred_function_code += "Parameters " + name + "(RandomNumberGenerator &rng, const Parameters &ilike_given)\n{\n" + body + "}\n\n";
    this->deferred_function_code += "arma::mat ilike_latent_log_own_" + z + "(const Parameters &parameters)\n{\n"
                                    "  const arma::mat &ilike_z = parameters[" + quoted(z) + "];\n"
                                    "  arma::mat ilike_own_log(ilike_z.n_rows, ilike_z.n_cols, arma::fill::zeros);\n"
                                    "  try\n  {\n" + indented_code(indented_code(own_body)) + "  }\n"
                                    "  catch (const ilike_model_outside &)\n  {\n"
                                    "    ilike_own_log.fill(arma::datum::nan); // (an index that reads parameters is outside its variable)\n  }\n"
                                    "  return ilike_own_log;\n}\n\n";
    this->latent_simulators.insert(z);
    return name;
  }

  std::set<std::string> latent_own_sums; // (B4c: the sums made, ilike_latent_log_own_sum_z)
  std::set<std::string> prior_proposals; // (AS2b: the variables with prior(u)'s functions made)

  // the placeholder of z's own log density, element by element (B4a): made with its simulator
  RecipeValue latent_own_log(const std::string &z)
  {
    return this->placeholder("ilike_latent_log_own_" + z, "latent_log_own");
  }

  // (dev/plan.md 3.22 U6) the Metropolis-Hastings move of a reversible jump on
  // the indicator k: the proposal dimension_jump(k, 1, K), and the factors
  // reading k or the listed variables
  Move jump_move(const RecipeValue &statement, const std::string &name, const RecipeValue &call, const RecipeValue &k_node,
                 const std::string &k, size_t maximum, const std::vector<std::string> &variables)
  {
    // the move: dimension_jump(k, 1, K) in the Metropolis-Hastings form
    auto number = [](double value) {
      RecipeValue node = RecipeValue::list();
      node.push_back(RecipeValue("number"), "expression");
      node.push_back(RecipeValue(value), "value");
      return node;
    };
    RecipeValue jump_arguments = RecipeValue::list();
    jump_arguments.push_back(k_node, "");
    jump_arguments.push_back(number(1.0), "minimum");
    jump_arguments.push_back(number(double(maximum)), "maximum");
    RecipeValue outer = RecipeValue::list();
    outer.push_back(call_with(call, "dimension_jump", jump_arguments), "");
    Move move = this->lower_move(statement, name, call_with(call, "metropolis_hastings", outer));
    // the factors reading k or the variables
    std::vector<size_t> numbers;
    {
      size_t total = this->factor_entries.size();
      for (size_t n = 1; n <= total; ++n)
      {
        auto found = this->generated_factor_reads.find(n);
        bool include = (found == this->generated_factor_reads.end()) || found->second.count(k);
        for (const std::string &v : variables)
          if ((found != this->generated_factor_reads.end()) && found->second.count(v))
            include = true;
        if (include)
          numbers.push_back(n);
      }
    }
    move.entry.set("mh_factor_index", this->placeholder(this->generate_factor_index_numbers(numbers), "mh_factor_index"));
    move.factor_numbers = numbers;
    // (stage B) a path's kernel may move the jump's variables, not the indicator
    move.moved.clear();
    move.moved.insert(k);
    return move;
  }

  // (dev/plan.md 3.22 U6, C315) move s = rj(k, [mu, tau], auxiliary = cpp::f,
  // log_auxiliary = cpp::g, map = cpp::h, log_jacobian = cpp::j, check = 10,
  // points = N): reversible jump with the user's dimension-matching map; the
  // functions see the parameters with the proposed indicator as <k>_proposed
  // (C322) whether a C++ function is written as a template on the number
  // type (it takes ParametersT)
  bool is_template_cpp(const std::string &f)
  {
    return find_cpp_function_signature(this->user_code, f).find("ParametersT") != std::string::npos;
  }

  // the double instance of an involution function written as a template:
  // the map (ValuesT<double> to Parameters, shaped like the parameters) or a
  // log density
  std::string involution_template_wrapper(const std::string &f, bool map)
  {
    std::string key = f + (map ? " map" : " log");
    auto found = this->template_log_wrappers.find(key);
    if (found != this->template_log_wrappers.end())
      return found->second;
    std::string w = "ilike_generated_involution_" + std::to_string(++this->generated_count);
    if (map)
      this->generated_code += "Parameters " + w + "(const Parameters &parameters, const Data &data)\n{\n"
                              "  return values_to_parameters(::" + f + "<double>(ParametersT<double>(parameters), data), parameters);\n}\n\n";
    else
      this->generated_code += "double " + w + "(const Parameters &parameters, const Data &data)\n{\n"
                              "  return ::" + f + "<double>(ParametersT<double>(parameters), data);\n}\n\n";
    this->template_log_wrappers[key] = w;
    return w;
  }

  // (C322) rj(…, gradient = …): the derivatives that gradient-based moves in
  // an annealed jump's kernel need through the user's map, as for a user's
  // density (density(log = …, gradient = …)):
  //   gradient = autodiff | autodiff(finite_difference | forward | reverse)
  //   gradient = derivatives(map = cpp::J, log_auxiliary = cpp::g[, log_jacobian = cpp::h])
  // (each entry of derivatives(…) may itself be autodiff(…)). The map enters
  // through its vector-Jacobian product, the gradient of the scalar
  // sum_n <G_n, map(xi)_n> (G: the gradients at the image), so finite
  // differences and automatic differentiation are those of scalar functions,
  // as for densities; the user's Jacobian J(output, input, parameters, data)
  // gives the product as sum_n J(n, variable)^T G_n
  void involution_gradients(Arguments &arguments, RecipeValue &functions)
  {
    const RecipeValue &value = arguments.named["gradient"];
    const bool has_jacobian = arguments.has("log_jacobian");
    std::map<std::string, RecipeValue> entries;
    if (!this->autodiff_backend(value).empty())
    {
      entries["map"] = value;
      entries["log_auxiliary"] = value;
      if (has_jacobian)
        entries["log_jacobian"] = value;
    }
    else
    {
      if ((kind_of(value) != "call") || !value["namespace"].as_string().empty() || (value["function"].as_string() != "derivatives"))
        this->error(value, "rj(…, gradient = …) is autodiff, autodiff(finite_difference | forward | reverse), or "
                           "derivatives(map = cpp::…, log_auxiliary = cpp::…, log_jacobian = cpp::…).");
      Arguments given = this->split_arguments(value);
      this->allow_only(value, given, {"map", "log_auxiliary", "log_jacobian"}, 0);
      for (const char *key : {"map", "log_auxiliary", "log_jacobian"})
      {
        if (given.has(key))
          entries[key] = given.named[key];
        else if ((std::string(key) != "log_jacobian") || has_jacobian)
          this->error(value, std::string("rj(…, gradient = derivatives(…)): ") + key + " = cpp::… (or autodiff) is needed" +
                             (std::string(key) == "map" ? " (the map's Jacobian, J(output, input, parameters, data))." : " (its gradient)."));
      }
      if (given.has("log_jacobian") && !has_jacobian)
        this->error(given.named["log_jacobian"], "rj(…, gradient = derivatives(…, log_jacobian = …)): the move has no log_jacobian.");
    }
    auto user_function = [&](const std::string &key) { return this->cpp_function(arguments.named[key], key); };
    bool approximate = false;
    // the map's vector-Jacobian product
    {
      const RecipeValue &entry = entries["map"];
      std::string backend = this->autodiff_backend(entry);
      std::string f = user_function("map");
      bool templated = this->is_template_cpp(f);
      std::string g = "ilike_generated_vjp_" + std::to_string(++this->generated_count);
      std::string head = "arma::mat " + g + "(const std::string &variable, const Parameters &gradients, const Parameters &parameters, const Data &data)\n{\n";
      std::string body;
      if (backend.empty())
      {
        std::string J = this->cpp_function(entry, "map");
        body = "  const arma::mat &ilike_x = parameters[variable];\n"
               "  arma::colvec ilike_g(ilike_x.n_elem, arma::fill::zeros);\n"
               "  for (auto ilike_v = gradients.vector_begin(); ilike_v != gradients.vector_end(); ++ilike_v)\n  {\n"
               "    arma::mat ilike_J = ::" + J + "(ilike_v->first, variable, parameters, data);\n"
               "    if (ilike_J.n_elem == 0) continue;\n"
               "    const arma::mat &ilike_G = *ilike_v->second.first;\n"
               "    if ((ilike_J.n_rows != ilike_G.n_elem) || (ilike_J.n_cols != ilike_x.n_elem))\n"
               "      Rcpp::stop(\"rj(…): cpp::" + J + "(\" + ilike_v->first + \", \" + variable + \") is \" + std::to_string(ilike_J.n_rows) + \" x \" + "
               "std::to_string(ilike_J.n_cols) + \", but \" + ilike_v->first + \" has \" + std::to_string(ilike_G.n_elem) + \" elements and \" + variable + \" has \" + "
               "std::to_string(ilike_x.n_elem) + \".\");\n"
               "    ilike_g += ilike_J.t() * arma::vectorise(ilike_G);\n  }\n"
               "  return arma::reshape(ilike_g, ilike_x.n_rows, ilike_x.n_cols);\n";
      }
      else
      {
        if (((backend == "forward") || (backend == "reverse")) && !templated)
          this->error(entry, "autodiff(" + backend + ") needs the map written in C++ as a template on the number type: "
                             "template <class T> ValuesT<T> " + f + "(const ParametersT<T> &parameters, const Data &data) (see ilike_autodiff.h).");
        if (templated && (backend != "finite_difference"))
        {
          auto call = [&](const std::string &number) {
            return std::string(number == "Dual" ? "forward_gradient" : "reverse_gradient") + "([&](const ParametersT<" + number + "> &p) {\n"
                   "    ValuesT<" + number + "> ilike_out = ::" + f + "<" + number + ">(p, data);\n"
                   "    " + number + " ilike_s = 0.0;\n"
                   "    for (const auto &ilike_v : ilike_out)\n    {\n"
                   "      const arma::mat* ilike_G = gradients.find_vector(ilike_v.first);\n"
                   "      if (ilike_G == nullptr) continue;\n"
                   "      for (size_t ilike_i = 0; (ilike_i < ilike_v.second.size()) && (ilike_i < ilike_G->n_elem); ++ilike_i)\n"
                   "        ilike_s = ilike_s + (*ilike_G)(ilike_i) * ilike_v.second[ilike_i];\n    }\n"
                   "    return ilike_s; }, variable, parameters)";
          };
          if (backend == "forward")
            body = "  return " + call("Dual") + ";\n";
          else if (backend == "reverse")
            body = "  return " + call("Var") + ";\n";
          else
            body = "  if (parameters[variable].n_elem < 10)\n    return " + call("Dual") + ";\n  return " + call("Var") + ";\n";
        }
        else
        {
          approximate = true;
          this->emit_finite_difference_helper();
          std::string m = templated ? this->involution_template_wrapper(f, true) : f;
          body = "  return ilike_finite_difference_gradient([&](const Parameters &p) {\n"
                 "    Parameters ilike_out = ::" + m + "(p, data);\n"
                 "    double ilike_s = 0.0;\n"
                 "    for (auto ilike_v = gradients.vector_begin(); ilike_v != gradients.vector_end(); ++ilike_v)\n    {\n"
                 "      const arma::mat* ilike_o = static_cast<const Parameters&>(ilike_out).find_vector(ilike_v->first);\n"
                 "      if (ilike_o != nullptr) ilike_s += arma::accu(arma::vectorise(*ilike_o) % arma::vectorise(*ilike_v->second.first));\n    }\n"
                 "    return ilike_s; }, variable, parameters);\n";
        }
      }
      this->generated_code += head + body + "}\n\n";
      functions.push_back(this->placeholder(g, "involution_vjp"), "vjp");
    }
    // the gradients of the log densities
    for (const char *key : {"log_auxiliary", "log_jacobian"})
    {
      if (entries.find(key) == entries.end())
        continue;
      const RecipeValue &entry = entries[key];
      std::string backend = this->autodiff_backend(entry);
      std::string setting = std::string("gradient_") + key;
      if (backend.empty())
      {
        functions.push_back(this->function_placeholder(entry, "involution_gradient", setting), setting);
        continue;
      }
      std::string f = user_function(key);
      bool templated = this->is_template_cpp(f);
      if (((backend == "forward") || (backend == "reverse")) && !templated)
        this->error(entry, "autodiff(" + backend + ") needs " + key + " written in C++ as a template on the number type: "
                           "template <class T> T " + f + "(const ParametersT<T> &parameters, const Data &data) (see ilike_autodiff.h).");
      std::string g = "ilike_generated_gradient_" + std::to_string(++this->generated_count);
      std::string body;
      if (templated && (backend != "finite_difference"))
      {
        auto call = [&](const std::string &number) {
          return std::string(number == "Dual" ? "forward_gradient" : "reverse_gradient") + "([&](const ParametersT<" + number +
                 "> &p) { return ::" + f + "<" + number + ">(p, data); }, variable, parameters)";
        };
        if (backend == "forward")
          body = "  return " + call("Dual") + ";\n";
        else if (backend == "reverse")
          body = "  return " + call("Var") + ";\n";
        else
          body = "  if (parameters[variable].n_elem < 10)\n    return " + call("Dual") + ";\n  return " + call("Var") + ";\n";
      }
      else
      {
        approximate = true;
        this->emit_finite_difference_helper();
        std::string d = templated ? this->involution_template_wrapper(f, false) : f;
        body = "  return ilike_finite_difference_gradient([&](const Parameters &p) { return (double)::" + d + "(p, data); }, variable, parameters);\n";
      }
      this->generated_code += "arma::mat " + g + "(const std::string &variable, const Parameters &parameters, const Data &data)\n{\n" + body + "}\n\n";
      functions.push_back(this->placeholder(g, "involution_gradient"), setting);
    }
    if (approximate)
      this->notes.push_back("The gradients through rj(…)'s map are computed by finite differences, so they are approximate: "
                            "metropolis_hastings moves using them stay exact (functions written in C++ as templates on the number type get exact gradients).");
  }

  Move lower_rj(const RecipeValue &statement, const std::string &name, const RecipeValue &call)
  {
    Arguments arguments = this->split_arguments(call);
    this->allow_only(call, arguments, {"auxiliary", "log_auxiliary", "map", "log_jacobian", "check", "points", "bridges", "kernel", "sweeps", "gradient", "streams"}, 2);
    if ((arguments.positional.size() != 2) || (kind_of(arguments.positional[0]) != "name"))
      this->error(call, "rj(k, [x, y], auxiliary = cpp::…, log_auxiliary = cpp::…, map = cpp::…): the model indicator, and the variables the map changes.");
    const RecipeValue &k_node = arguments.positional[0];
    const std::string k = k_node["name"].as_string();
    const size_t maximum = this->dimension_maximum(k);
    if (maximum < 2)
      this->error(k_node, "rj(" + k + ", …): " + k + " is a model indicator with a distribution k ~ categorical([p1, …, pK]) (K ≥ 2) in the model statements.");
    std::vector<std::string> variables;
    const RecipeValue &list = arguments.positional[1];
    std::vector<RecipeValue> items;
    if (kind_of(list) == "vector")
      for (size_t j = 0; j < list["elements"].size(); ++j)
        items.push_back(list["elements"][j]);
    else
      items.push_back(list);
    for (const RecipeValue &item : items)
    {
      if ((kind_of(item) != "name") || !item["namespace"].as_string().empty())
        this->error(item, "rj(k, [x, y]): the variables are names of the model's variables.");
      variables.push_back(item["name"].as_string());
    }
    RecipeValue functions = RecipeValue::list();
    static const std::vector<std::pair<std::string, std::string>> roles = {
      {"auxiliary", "involution_auxiliary"}, {"log_auxiliary", "involution_log_auxiliary"},
      {"map", "involution_map"}, {"log_jacobian", "involution_log_jacobian"}};
    for (const auto &f : roles)
    {
      if (!arguments.has(f.first))
      {
        if (f.first == "log_jacobian")
          continue; // (a map with Jacobian 1)
        this->error(call, "rj(…): " + f.first + " = cpp::… is needed (the auxiliary variables' draw and log density, and the map).");
      }
      const RecipeValue &value = arguments.named[f.first];
      if (!this->is_function_reference(value) || this->is_foreign(value))
        this->error(value, "rj(…): " + f.first + " is a function written in C++ (cpp::name).");
      // (C322) a map or log density written as a template on the number
      // type (for gradient = autodiff): its double instance
      if ((f.first != "auxiliary") && this->is_template_cpp(this->cpp_function(value, f.first)))
        functions.push_back(this->placeholder(this->involution_template_wrapper(this->cpp_function(value, f.first), f.first == "map"), f.second), f.first);
      else
        functions.push_back(this->function_placeholder(value, f.second, f.first), f.first);
    }
    if (arguments.has("gradient"))
      this->involution_gradients(arguments, functions);
    double check = 10.0, points = 1.0;
    for (const char *setting : {"check", "points"})
      if (arguments.has(setting))
      {
        arma::mat number;
        double lowest = (std::string(setting) == "check") ? 0.0 : 1.0;
        if (!this->numeric(arguments.named[setting], number) || (number.n_elem != 1) || (number(0) < lowest) || (number(0) != std::floor(number(0))))
          this->error(arguments.named[setting], std::string("rj(…): ") + setting + " is a whole number of at least " + number_text(lowest) + ".");
        (std::string(setting) == "check" ? check : points) = number(0);
      }
    Move move = this->jump_move(statement, name, call, k_node, k, maximum, variables);
    RecipeValue settings = RecipeValue::list();
    settings.push_back(RecipeValue(k), "indicator");
    settings.push_back(RecipeValue(variables), "variables");
    settings.push_back(RecipeValue(check), "check");
    settings.push_back(RecipeValue(points), "points");
    std::vector<std::string> names = functions.names();
    for (size_t j = 0; j < functions.size(); ++j)
      settings.push_back(functions[j], names[j]);
    if (this->shared_streams_argument(arguments, "rj"))
      settings.push_back(RecipeValue(true), "shared_streams");
    move.entry.push_back(settings, "rj");
    this->jump_path(call, arguments, move, "rj");
    return move;
  }

  // (C387, dev/algorithms/conditional-smc.md C4) streams = fresh | shared:
  // whether the estimates of the move's factors draw fresh random numbers at
  // the new model (fresh, the default, C373) or keep the chain's (shared)
  bool shared_streams_argument(Arguments &arguments, const std::string &kind)
  {
    if (!arguments.has("streams"))
      return false;
    const RecipeValue &value = arguments.named["streams"];
    const std::string word = ((kind_of(value) == "name") && value["namespace"].as_string().empty()) ? value["name"].as_string() : "";
    if ((word != "fresh") && (word != "shared"))
      this->error(value, kind + "(…, streams = fresh | shared): whether estimated factors draw fresh random numbers at the new model "
                  "(the default) or keep the chain's, so that the two models' estimates are correlated.");
    // (with bridges the path's kernel would have to keep the stream too: its
    // proposals draw fresh estimates (C368's redraw mode follows the path's
    // schedule, not the kernel), which with the mapped-back factor on the old
    // stream is not valid (a check gave p(k = 3) 0.249 against 0.2))
    if ((word == "shared") && arguments.has("bridges"))
    {
      arma::mat bridges;
      if (!this->numeric(arguments.named["bridges"], bridges) || (bridges.n_elem != 1) || (bridges(0) != 0.0))
        this->error(value, kind + "(…, streams = shared) is for jumps without bridges, for now (along a path the kernel's moves would "
                    "have to keep the stream too).");
    }
    return word == "shared";
  }

  // (dev/plan.md 3.22 U6) move bd = birth_death(k, [mu, tau], points = N):
  // reversible jump on the model indicator k (k ~ categorical(…)), whose
  // variables mu, tau (loops running to k) gain or lose an entry; the new
  // entries drawn from their statements (generated functions)
  Move lower_birth_death(const RecipeValue &statement, const std::string &name, const RecipeValue &call)
  {
    Arguments arguments = this->split_arguments(call);
    this->allow_only(call, arguments, {"points", "bridges", "kernel", "sweeps", "streams"}, 2);
    if ((arguments.positional.size() != 2) || (kind_of(arguments.positional[0]) != "name"))
      this->error(call, "birth_death(k, [x, y], points = N): the model indicator, and the variables whose loops run to it.");
    const RecipeValue &k_node = arguments.positional[0];
    const std::string k = k_node["name"].as_string();
    const size_t maximum = this->dimension_maximum(k);
    if (maximum < 2)
      this->error(k_node, "birth_death(" + k + ", …): " + k + " is a model indicator with a distribution k ~ categorical([p1, …, pK]) (K ≥ 2) in the model statements.");
    std::vector<std::string> variables;
    const RecipeValue &list = arguments.positional[1];
    auto add_variable = [&](const RecipeValue &item) {
      if ((kind_of(item) != "name") || !item["namespace"].as_string().empty())
        this->error(item, "birth_death(k, [x, y]): the variables are names of the model's variables.");
      variables.push_back(item["name"].as_string());
    };
    if (kind_of(list) == "vector")
    {
      const RecipeValue &elements = list["elements"];
      for (size_t j = 0; j < elements.size(); ++j)
        add_variable(elements[j]);
    }
    else
      add_variable(list);
    double points = 1.0;
    if (arguments.has("points"))
    {
      arma::mat number;
      if (!this->numeric(arguments.named["points"], number) || (number.n_elem != 1) || (number(0) < 1.0) || (number(0) != std::floor(number(0))))
        this->error(arguments.named["points"], "birth_death(…, points = N): N, the number of births averaged over (RmJ-MCMC), is a whole number of at least 1.");
      points = number(0);
    }
    // the new entries' draws and their log density, from each variable's
    // statement for (j in 1:k) x[j] ~ dist(…), whose distribution must not
    // read the entry's position or the variable itself
    std::string simulate = "Parameters ilike_birth_simulate_" + k + "(RandomNumberGenerator &rng, const Parameters &parameters)\n{\n  Parameters ilike_values;\n";
    std::string log_density = "double ilike_birth_log_" + k + "(const Parameters &ilike_values, const Parameters &parameters)\n{\n  double ilike_log = 0.0;\n";
    std::vector<const ModelStatement*> statements;
    for (const std::string &v : variables)
    {
      const ModelStatement* found = NULL;
      for (const ModelStatement &st : this->model_statements)
        if ((st.variable == v) && (st.op == "~") && !st.observed)
        {
          if (found != NULL)
            this->error(call, "birth_death(…): " + v + " has more than one statement; its entries need one statement for (j in 1:" + k + ") " + v + "[j] ~ ….");
          found = &st;
        }
      if ((found == NULL) || (found->loops.size() != 1) || (kind_of(found->loops[0].to) != "name") || (found->loops[0].to["name"].as_string() != k))
        this->error(call, "birth_death(…): " + v + " needs one statement for (j in 1:" + k + ") " + v + "[j] ~ … (a loop running to " + k + ").");
      std::set<std::string> reads;
      this->read_parameters(found->value, reads);
      if (reads.count(v) || reads.count(found->loops[0].index))
        this->error(found->node, "birth_death(…): the distribution of " + v + "'s entries reads " +
                                 (reads.count(v) ? v : "the entry's position") + ", so a new entry cannot be drawn on its own (its entries must be exchangeable).");
      CodeContext context;
      context.prior = true;
      context.indices.insert(found->loops[0].index);
      statements.push_back(found);
      simulate += "  ilike_values[" + quoted(v) + "] = arma::mat(1, 1, arma::fill::value(" + this->random_code(*found, context) + "));\n";
      log_density += "  ilike_log += " + this->density_code(*found, "ilike_values[" + quoted(v) + "](0)", context) + ";\n";
    }
    simulate += "  return ilike_values;\n}\n\n";
    log_density += "  return ilike_log;\n}\n\n";
    this->deferred_function_code += simulate + log_density;
    Move move = this->jump_move(statement, name, call, k_node, k, maximum, variables);
    RecipeValue settings = RecipeValue::list();
    settings.push_back(RecipeValue(k), "indicator");
    settings.push_back(RecipeValue(double(maximum)), "maximum");
    settings.push_back(RecipeValue(variables), "variables");
    settings.push_back(RecipeValue(points), "points");
    settings.push_back(this->placeholder("ilike_birth_simulate_" + k, "birth_simulate"), "simulate");
    settings.push_back(this->placeholder("ilike_birth_log_" + k, "birth_log"), "log");
    // (stage C) the gradient of the variables' statements, which at a state
    // with k = 1 and each variable the new entry is the gradient of the new
    // entries' log density (for gradient-based moves in an annealed jump's
    // kernel); none if they cannot be differentiated
    if (arguments.has("bridges"))
    {
      std::string gradient = this->generate_gradient("birth_" + k, statements, true);
      if (!gradient.empty())
        settings.push_back(this->placeholder(gradient, "birth_gradient"), "gradient");
    }
    if (this->shared_streams_argument(arguments, "birth_death"))
      settings.push_back(RecipeValue(true), "shared_streams");
    move.entry.push_back(settings, "birth_death");
    this->jump_path(call, arguments, move, "birth_death");
    return move;
  }

  // (dev/plan.md 3.22 U5b) move m = averaged(proposal, latent = z, points = M,
  // refresh = true): MHAAR-RB-0, a move on the proposal's variables that takes
  // the latent z along, choosing each new z_t among z_t and M - 1 draws from
  // its own distribution
  Move lower_averaged(const RecipeValue &statement, const std::string &name, const RecipeValue &call)
  {
    Arguments arguments = this->split_arguments(call);
    this->allow_only(call, arguments, {"proposal", "latent", "points", "refresh", "paths", "at", "factors", "cut_factors", "adapt", "transform"}, 1);
    RecipeValue proposal = !arguments.positional.empty() ? arguments.positional[0]
                         : (arguments.has("proposal") ? arguments.named["proposal"] : RecipeValue());
    if (proposal.is_null())
      this->error(call, "averaged(proposal, latent = z, points = M): the proposal is missing.");
    if (!arguments.has("latent") || (kind_of(arguments.named["latent"]) != "name") || !arguments.named["latent"]["namespace"].as_string().empty())
      this->error(call, "averaged(…, latent = z): the latent variable whose elements the move chooses among candidates.");
    const std::string z = arguments.named["latent"]["name"].as_string();
    std::set<std::string> moved;
    this->moved_variables(proposal, moved);
    if (moved.count(z))
      this->error(proposal, "averaged(…, latent = " + z + "): the proposal changes " + z + ", which the move takes along itself; propose the other parameters.");
    // (C381, a fault found on the way) averaged(…) is lowered before the
    // general refusal of moves that change a parameter of an unknown
    // normalising constant, so it missed it: its ratio and its candidates'
    // weights read the unnormalised density, which lacks Z (a latent beta of
    // an ising field gave beta's posterior without Z: mean 0.900 against 0.365)
    {
      std::set<std::string> changed = moved;
      changed.insert(z);
      for (const std::string &v : changed)
        if (this->normaliser_parameters.count(v))
          this->error(call, "averaged(…) changes " + v + ", a parameter of the normalising constant of " + this->normaliser_parameters.at(v) +
                      "'s distribution, which is not known: its acceptance ratio and its candidates' weights would need it. To infer " +
                      v + ", use move … = exchange(proposal), or normaliser = sav(…) in " + this->normaliser_parameters.at(v) + "'s statement.");
    }
    // (U8, 2101.01253 §4) z the path of a factor ssm(inner, path = z):
    // MHAAR-RB for state-space models, averaging over a conditional SMC's paths
    size_t path_factor = 0;
    for (size_t n = 0; n < this->factor_entries.size(); ++n)
    {
      const RecipeValue &entry = this->factor_entries[n];
      if (!entry.is_list() || !entry.contains("algorithmic_likelihood"))
        continue;
      const RecipeValue &node = entry["algorithmic_likelihood"];
      if (node.contains("type") && (node["type"].as_string() == "ssm") && node.contains("parameters") &&
          node["parameters"].contains("path") && (node["parameters"]["path"].as_string() == z))
        path_factor = n + 1;
      // (B3) not yet for a path of several state variables
      if (node.contains("type") && node.contains("parameters") && node["parameters"].contains("path"))
      {
        std::vector<std::string> held = split_names(node["parameters"]["path"].as_string());
        if ((held.size() > 1) && (std::find(held.begin(), held.end(), z) != held.end()))
          this->error(arguments.named["latent"], "averaged(…, latent = " + z + "): " + z + " is part of the path " + listed_names(held) +
                                                 " of several state variables, which averaged(…) does not take yet (its per-time densities are for one state variable).");
      }
    }
    double points = 2.0;
    if (arguments.has("points"))
    {
      arma::mat number;
      if (!this->numeric(arguments.named["points"], number) || (number.n_elem != 1) || (number(0) < 2.0) ||
          (number(0) != std::floor(number(0))))
        this->error(arguments.named["points"], (path_factor != 0)
                    ? "averaged(…, points = M): M, the number of particles of the conditional SMC (the current path and M - 1 others), is a whole number of at least 2."
                    : "averaged(…, points = M): M, the number of candidates for each element (the current one and M - 1 draws), is a whole number of at least 2.");
      points = number(0);
    }
    // (C378, 2101.01253 §4) at = current | midpoint: where the conditional
    // run is made (current: at theta, or at vartheta in the other direction;
    // midpoint: at (theta + vartheta)/2 in both); (C379, §3.2) for
    // independent latents, the intermediate distribution likewise (RB-1)
    bool midpoint = false;
    if (arguments.has("at"))
    {
      const RecipeValue &a = arguments.named["at"];
      const std::string word = ((kind_of(a) == "name") && a["namespace"].as_string().empty()) ? a["name"].as_string() : "";
      if ((word != "current") && (word != "midpoint"))
        this->error(a, "averaged(…, at = current | midpoint): where the conditional SMC is run (or, for independent latents, the "
                    "intermediate distribution is taken), at the current parameters (and at the proposed ones in the other "
                    "direction), or at their midpoint in both.");
      midpoint = (word == "midpoint");
    }
    bool refresh = !midpoint;
    if (arguments.has("refresh"))
    {
      const RecipeValue &r = arguments.named["refresh"];
      if (kind_of(r) != "logical")
        this->error(r, "averaged(…, refresh = true | false): whether a rejection refreshes the latent variable among the candidates.");
      refresh = r["value"].as_bool();
      if (midpoint && refresh)
        this->error(r, (path_factor != 0)
                    ? "averaged(…, at = midpoint): a rejection cannot refresh the path, which needs the conditional run at the "
                      "current parameters (at = current)."
                    : "averaged(…, at = midpoint): a rejection cannot refresh the latent variable, which needs the intermediate "
                      "distribution at the current parameters (at = current).");
    }
    if (path_factor != 0)
    {
      std::string proposal_type = ((kind_of(proposal) == "call") && !this->is_function_value(proposal)) ? this->builtin_name(proposal) : "";
      bool symmetric = !proposal_type.empty() && role_exists(proposal_type, BuiltinRole::MProposal);
      RecipeValue outer = RecipeValue::list();
      outer.push_back(proposal, "");
      for (const char *key : {"factors", "cut_factors", "adapt", "transform"})
        if (arguments.has(key))
          outer.push_back(arguments.named[key], key);
      Move move = this->lower_move(statement, name, call_with(call, symmetric ? "metropolis" : "metropolis_hastings", outer));
      RecipeValue settings = RecipeValue::list();
      settings.push_back(RecipeValue(z), "variable");
      settings.push_back(RecipeValue(points), "points");
      settings.push_back(RecipeValue(refresh), "refresh");
      settings.push_back(RecipeValue(double(path_factor)), "path_factor");
      if (midpoint)
        settings.push_back(RecipeValue(true), "midpoint");
      if (arguments.has("paths"))
      {
        arma::mat number;
        if (!this->numeric(arguments.named["paths"], number) || (number.n_elem != 1) || (number(0) < 1.0) || (number(0) != std::floor(number(0))))
          this->error(arguments.named["paths"], "averaged(…, paths = N): N, the number of paths drawn by backward sampling (MHAAR-S), is a whole number of at least 1.");
        settings.push_back(RecipeValue(number(0)), "paths");
      }
      move.entry.push_back(settings, "averaged");
      return move;
    }
    if (arguments.has("paths"))
      this->error(arguments.named["paths"], "averaged(…, paths = N) is for a latent path held by ssm(inner, path = " + z + ") (MHAAR-S).");
    // the factors reading z (its own density, from its statements: B4a)
    std::vector<double> latent_factors;
    {
      size_t total = this->factor_entries.size();
      for (size_t n = 1; n <= total; ++n)
      {
        auto found = this->generated_factor_reads.find(n);
        if ((found == this->generated_factor_reads.end()) || found->second.count(z))
          latent_factors.push_back(double(n));
      }
    }
    std::string simulator = this->latent_simulator(call, z, "averaged(…, latent = " + z + ")");
    std::string proposal_type = ((kind_of(proposal) == "call") && !this->is_function_value(proposal)) ? this->builtin_name(proposal) : "";
    bool symmetric = !proposal_type.empty() && role_exists(proposal_type, BuiltinRole::MProposal);
    RecipeValue outer = RecipeValue::list();
    outer.push_back(proposal, "");
    for (const char *key : {"factors", "cut_factors", "adapt", "transform"})
      if (arguments.has(key))
        outer.push_back(arguments.named[key], key);
    Move move = this->lower_move(statement, name, call_with(call, symmetric ? "metropolis" : "metropolis_hastings", outer));
    RecipeValue settings = RecipeValue::list();
    settings.push_back(RecipeValue(z), "variable");
    settings.push_back(RecipeValue(points), "points");
    settings.push_back(RecipeValue(refresh), "refresh");
    if (midpoint)
      settings.push_back(RecipeValue(true), "midpoint");
    settings.push_back(RecipeValue(latent_factors), "latent_factors");
    settings.push_back(this->latent_own_log(z), "own_log");
    settings.push_back(this->placeholder(simulator, "simulate_prior_given"), "simulate");
    move.entry.push_back(settings, "averaged");
    return move;
  }

  // (dev/algorithms/conditional-smc.md CS1) move m = conditional_is(u,
  // points = N, by = block | element): conditional importance sampling on the
  // latent u, the x-step of Gibbs GIMH: u kept as one of N candidates, the
  // others drawn from u's statements given the other parameters, u set to one
  // drawn by the weights (the factors reading u, less u's statement). Always
  // accepted. by = element: the same for each element of u in turn.
  Move lower_conditional_is(const RecipeValue &statement, const std::string &name, const RecipeValue &call)
  {
    Arguments arguments = this->split_arguments(call);
    this->allow_only(call, arguments, {"variable", "points", "by"}, 1);
    RecipeValue variable = !arguments.positional.empty() ? arguments.positional[0]
                         : (arguments.has("variable") ? arguments.named["variable"] : RecipeValue());
    if (variable.is_null() || (kind_of(variable) != "name") || !variable["namespace"].as_string().empty())
      this->error(call, "conditional_is(u, points = N): u, the latent variable the move draws again, is missing (a name).");
    const std::string z = variable["name"].as_string();
    const std::string who = "conditional_is(" + z + ", …)";
    if (this->data_names.count(z) || this->constant_names.count(z))
      this->error(variable, who + ": " + z + " is not a parameter of the model.");
    if (this->normaliser_parameters.count(z))
      this->error(variable, who + ": " + z + " is a parameter of the normalising constant of " + this->normaliser_parameters.at(z) +
                            "'s distribution, which is not known.");
    if (!arguments.has("points"))
      this->error(call, who + ": points = N, the number of candidates (the current " + z + " and N - 1 draws), is needed.");
    double points = 2.0;
    {
      arma::mat number;
      if (!this->numeric(arguments.named["points"], number) || (number.n_elem != 1) || (number(0) < 2.0) || (number(0) != std::floor(number(0))))
        this->error(arguments.named["points"], who + ": points = N, the number of candidates (the current " + z +
                                               " and N - 1 draws), is a whole number of at least 2.");
      points = number(0);
    }
    bool by_element = false;
    if (arguments.has("by"))
    {
      const RecipeValue &by = arguments.named["by"];
      const std::string value = ((kind_of(by) == "name") && by["namespace"].as_string().empty()) ? by["name"].as_string()
                              : ((kind_of(by) == "string") ? by["value"].as_string() : std::string());
      if ((value != "block") && (value != "element"))
        this->error(by, who + ": by = block (" + z + " drawn again as a whole) or by = element (each element in turn).");
      by_element = (value == "element");
    }
    // the factors reading z (its own density, from its statements: B4a)
    std::vector<double> latent_factors;
    std::vector<size_t> index_numbers;
    {
      size_t total = this->factor_entries.size();
      for (size_t n = 1; n <= total; ++n)
      {
        auto found = this->generated_factor_reads.find(n);
        if ((found == this->generated_factor_reads.end()) || found->second.count(z))
        {
          latent_factors.push_back(double(n));
          index_numbers.push_back(n);
        }
      }
    }
    // (B4b) by = block: z's statements may read z (e.g. an AR(1) latent)
    std::string simulator = this->latent_simulator(call, z, who, !by_element);
    RecipeValue settings = RecipeValue::list();
    settings.push_back(RecipeValue(z), "variable");
    settings.push_back(RecipeValue(points), "points");
    settings.push_back(RecipeValue(by_element), "by_element");
    settings.push_back(RecipeValue(latent_factors), "latent_factors");
    settings.push_back(this->latent_own_log(z), "own_log");
    settings.push_back(this->placeholder(simulator, "simulate_prior_given"), "simulate");
    Move move;
    move.name = name;
    move.prefix = "mh";
    move.code = 1;
    RecipeValue entry = RecipeValue::list();
    entry.push_back(settings, "conditional_is");
    entry.push_back(this->placeholder(this->generate_factor_index_numbers(index_numbers), "mh_factor_index"), "mh_factor_index");
    move.entry = entry;
    return move;
  }

  // (dev/algorithms/conditional-smc.md CS2) move m = conditional_smc(x,
  // particles = N, path = ancestral | backward): conditional SMC on the
  // latent path x of a factor ssm(inner, path = x): the x-step of particle
  // Gibbs. Always accepted.
  // (CS2b-2) conditional_smc(u) on integrate u with smc(…, keep = true):
  // the sampler's settings that would make the run depend on its population
  // (the reference is fixed before the run) are refused
  void check_conditional_smc_sampler(const RecipeValue &where, const std::string &x, const std::string &who)
  {
    const Integration* found = NULL;
    for (const Integration &integration : this->integrations)
      if (integration.variable == x)
        found = &integration;
    if (found == NULL)
      this->error(where, who + ": " + x + " is integrated out, but its integrate statement was not found.");
    const std::string function = found->method["function"].as_string();
    if ((function != "smc") && (function != "rare_event_abc"))
      this->error(where, who + ": " + x + " is integrated out with " + function + "(…); conditional_smc needs integrate " + x +
                         " with smc(particles = N, …, keep = true) (for importance sampling, sample_path(" + x + ") or conditional_is).");
    const RecipeValue &settings = found->method["arguments"];
    std::vector<std::string> keys = settings.names();
    bool keep = false;
    for (size_t k = 0; k < settings.size(); ++k)
    {
      const std::string key = (k < keys.size()) ? keys[k] : std::string();
      if ((key == "keep") && (kind_of(settings[k]) == "logical"))
        keep = settings[k]["value"].as_bool();
      if (key == "target")
        this->error(settings[k], who + ": an adaptive sequence (target = …) depends on the whole population, so the sampler cannot "
                                 "be run conditionally: give a fixed sequence.");
      if ((key == "termination") && !((kind_of(settings[k]) == "call") && (settings[k]["function"].as_string() == "iterations")))
        this->error(settings[k], who + ": the sampler's moves need a fixed number of iterations (termination = iterations(n)) to "
                                 "be run conditionally.");
      if ((key == "move") && (kind_of(settings[k]) == "call"))
      {
        Arguments move = this->split_arguments(settings[k]);
        if (move.has("smc_adapt") || move.has("adapt"))
          this->error(settings[k], who + ": moves tuned from the population (smc_adapt) or adapted (adapt) cannot be used in a "
                                   "conditional run (the reference is fixed before it): give the moves fixed settings.");
      }
    }
    if (!keep)
      this->error(where, who + ": the sampler's runs must be kept: integrate " + x + " with smc(particles = N, …, keep = true).");
  }

  // (dev/algorithms/conditional-smc.md CS2b-4) move m = conditional_smc(u,
  // particles = N, bridges = K, kernel = g, sweeps = 1) with u in the model:
  // the Gibbs update of u given the other parameters by a conditional SMC
  // sampler from u's statement to its full conditional (the move's factors,
  // those reading u less its statement, raised to k/(K + 1)), its kernel at
  // each step the moves named g (moves of the algorithm on u, run forward
  // and then in reverse order, as annealed(…)'s), its reference made
  // backwards from the current u. Always accepted.
  Move lower_conditional_sampler(const RecipeValue &call, const std::string &name, Arguments &arguments,
                                 const RecipeValue &variable, const std::string &x, const std::string &who)
  {
    if (this->data_names.count(x) || this->constant_names.count(x))
      this->error(variable, who + ": " + x + " is not a parameter of the model.");
    if (this->normaliser_parameters.count(x))
      this->error(variable, who + ": " + x + " is a parameter of the normalising constant of " + this->normaliser_parameters.at(x) +
                            "'s distribution, which is not known.");
    if (!arguments.has("particles"))
      this->error(call, who + ": particles = N, the number of particles of the conditional sampler, is needed.");
    double particles = 2.0;
    {
      arma::mat number;
      if (!this->numeric(arguments.named["particles"], number) || (number.n_elem != 1) || (number(0) < 2.0) || (number(0) != std::floor(number(0))))
        this->error(arguments.named["particles"], who + ": particles = N is a whole number of at least 2 (the reference and N - 1 others).");
      particles = number(0);
    }
    if (arguments.has("path"))
    {
      const RecipeValue &path = arguments.named["path"];
      const std::string value = ((kind_of(path) == "name") && path["namespace"].as_string().empty()) ? path["name"].as_string()
                              : ((kind_of(path) == "string") ? path["value"].as_string() : std::string());
      if (value != "ancestral")
        this->error(path, who + ": with " + x + " in the model the new value is the sampler's last point drawn by the final weights "
                          "(path = ancestral); backward and ancestor sampling are for the path of a state-space model.");
    }
    double bridges = 0.0, sweeps = 1.0;
    for (const char *setting : {"bridges", "sweeps"})
      if (arguments.has(setting))
      {
        arma::mat number;
        double lowest = (std::string(setting) == "bridges") ? 0.0 : 1.0;
        if (!this->numeric(arguments.named[setting], number) || (number.n_elem != 1) || (number(0) < lowest) || (number(0) != std::floor(number(0))))
          this->error(arguments.named[setting], who + ": " + setting + " is a whole number of at least " + number_text(lowest) + ".");
        (std::string(setting) == "bridges" ? bridges : sweeps) = number(0);
      }
    if (!arguments.has("kernel"))
      this->error(call, who + ": kernel = g, the moves on " + x + " run at each of the sampler's targets, by name (moves of the "
                        "algorithm, which also run on their own), is needed. (With bridges = 0 the kernel never runs and the move is "
                        "conditional_is(" + x + ", points = N).)");
    // (CS2b-4b) sequence = parameter(epsilon, [Inf, 2, 1, 0.5]): the targets
    // are the model with the parameter at each value in turn (rare-event ABC
    // with u in the model); the last value is the chain's own (checked at run)
    std::string sequence_variable;
    std::vector<double> schedule, sequence_factors, power_schedule;
    const bool by_powers = arguments.has("sequence") && (kind_of(arguments.named["sequence"]) == "call") &&
                           (arguments.named["sequence"]["function"].as_string() == "annealing");
    if (by_powers)
    {
      // (B1) sequence = annealing([0, b1, …, 1]): the powers of the terms
      // reading x at the given points, in place of bridges = K's equal steps
      if (arguments.has("bridges"))
        this->error(arguments.named["sequence"], who + ": give bridges = K (equal steps) or sequence = annealing([…]) (the powers), not both.");
      power_schedule = this->annealing_schedule(arguments.named["sequence"], who, false);
      bridges = double(power_schedule.size() - 2);
    }
    else if (arguments.has("sequence"))
    {
      const RecipeValue &sequence = arguments.named["sequence"];
      if (arguments.has("bridges"))
        this->error(sequence, who + ": give bridges = K (powers of the terms reading " + x + ") or sequence = parameter(…, […]), not both.");
      const std::string form = who + ": sequence = parameter(epsilon, [v1, …, vT]), a parameter the terms reading " + x +
                               " read and the values it takes, the last its value in the chain.";
      if ((kind_of(sequence) != "call") || (sequence["function"].as_string() != "parameter") || !sequence["namespace"].as_string().empty())
        this->error(sequence, form);
      Arguments parts = this->split_arguments(sequence);
      if ((parts.positional.size() != 2) || (kind_of(parts.positional[0]) != "name") || !parts.positional[0]["namespace"].as_string().empty())
        this->error(sequence, form);
      sequence_variable = parts.positional[0]["name"].as_string();
      arma::mat values;
      if (!this->numeric(parts.positional[1], values) || (values.n_elem < 2))
        this->error(parts.positional[1], form + " (at least two values)");
      for (size_t k = 0; k < values.n_elem; ++k)
        schedule.push_back(values(k));
      const std::string &e = sequence_variable;
      if ((e == x) || this->data_names.count(e) || this->constant_names.count(e))
        this->error(parts.positional[0], who + ": " + e + " is data or a constant, whose value is fixed when the file is compiled; the "
                                         "sequence's parameter is one the model reads as a parameter, fixed in the chain at its last "
                                         "value (give it in initial_values, with no statement and no move).");
      for (const ModelStatement &st : this->model_statements)
        if ((st.variable == e) && !st.observed)
          this->error(parts.positional[0], who + ": " + e + " has a statement in the model; the sequence's parameter is fixed in the chain "
                                           "at its last value (give it in initial_values, with no statement).");
      for (size_t n = 1; n <= this->factor_entries.size(); ++n)
      {
        auto found = this->generated_factor_reads.find(n);
        if ((found == this->generated_factor_reads.end()) || !found->second.count(e))
          continue;
        if (this->factor_numbers.count("model_prior") && (n == this->factor_numbers.at("model_prior")))
          this->error(parts.positional[0], who + ": the distributions in the model statements read " + e + "; the sampler's first "
                                           "generation is drawn from " + x + "'s distribution at the chain's values, so " + e +
                                           " may only be read by the other terms (e.g. y ~ abc_uniform(s, " + e + ")).");
        auto reads_x = this->generated_factor_reads.find(n);
        if ((reads_x != this->generated_factor_reads.end()) && !reads_x->second.count(x))
          this->error(parts.positional[0], who + ": factor " + std::to_string(n) + " reads " + e + " but not " + x +
                                           ": the sequence may change only the terms reading " + x + ".");
        sequence_factors.push_back(double(n));
      }
      if (sequence_factors.empty())
        this->error(parts.positional[0], who + ": no term reading " + x + " reads " + e + ".");
      bridges = double(schedule.size() - 2);
    }
    // the factors reading x (as conditional_is). (B4c) The sampler anneals
    // them all with power t and x's own density (from its statements) with
    // power 1 - t, so that its first target is x's distribution given the
    // rest, from which its first generation is drawn, even when another
    // statement reads x. With sequence = parameter(…) the sequence's factors
    // change and the rest stays whole, so another statement reading x would
    // be in the first target: refused there.
    std::vector<double> latent_factors;
    std::vector<size_t> index_numbers;
    for (size_t n = 1; n <= this->factor_entries.size(); ++n)
    {
      auto found = this->generated_factor_reads.find(n);
      if ((found == this->generated_factor_reads.end()) || found->second.count(x))
      {
        latent_factors.push_back(double(n));
        index_numbers.push_back(n);
      }
    }
    if (!sequence_variable.empty())
      for (const ModelStatement &st : this->model_statements)
      {
        // (a variable integrated out belongs to its integrated factor, which
        // the sequence may change: not part of the prior kept whole; C3)
        if ((st.variable == x) || st.observed || (st.op != "~") || this->integrated_variables.count(st.variable))
          continue;
        std::set<std::string> found;
        this->read_parameters(st.value, found);
        for (size_t i = 0; i < st.indices.size(); ++i)
          this->read_parameters(st.indices[i], found);
        for (const ModelLoop &loop : st.loops)
          found.erase(loop.index);
        if (found.count(x))
          this->error(call, who + ": the distribution of " + st.variable + " reads " + x + "; with sequence = parameter(…) the "
                            "sampler's first target keeps it whole while its first generation is drawn from " + x +
                            "'s distribution alone. Use bridges = K or sequence = annealing([…]).");
      }
    // (its statements may read x: the sampler moves x as a whole)
    std::string simulator = this->latent_simulator(call, x, who, true);
    RecipeValue settings = RecipeValue::list();
    settings.push_back(RecipeValue(x), "variable");
    settings.push_back(RecipeValue(true), "model_variable");
    settings.push_back(RecipeValue(particles), "particles");
    settings.push_back(RecipeValue(latent_factors), "latent_factors");
    // (B4c) x's own log density, the factor appended to the model's (conditional_own)
    {
      const std::string sum = "ilike_latent_log_own_sum_" + x;
      if (!this->latent_own_sums.count(x))
      {
        this->deferred_function_code += "double " + sum + "(const Parameters &parameters)\n{\n  return arma::accu(ilike_latent_log_own_" +
                                        x + "(parameters));\n}\n\n";
        this->latent_own_sums.insert(x);
      }
      settings.push_back(this->placeholder(sum, "evaluate_log_prior"), "log_own");
    }
    settings.push_back(this->placeholder(simulator, "simulate_prior_given"), "simulate");
    // (CS2b-3) waste_free = M: M chains of N/M states each generation, one
    // kernel iteration per state (Dau & Chopin's waste-free SMC, run conditionally)
    if (arguments.has("waste_free"))
    {
      arma::mat number;
      if (!this->numeric(arguments.named["waste_free"], number) || (number.n_elem != 1) || (number(0) < 1.0) ||
          (number(0) != std::floor(number(0))) || (number(0) >= particles) || (std::fmod(particles, number(0)) != 0.0))
        this->error(arguments.named["waste_free"], who + ": waste_free = M, the number of chains, is a whole number that divides "
                                                   "particles = N and is less than it (each chain has N/M states, at least two).");
      if (sweeps != 1.0)
        this->error(arguments.named["sweeps"], who + ": with waste_free each state of a chain is one iteration of the kernel; leave sweeps out.");
      settings.push_back(RecipeValue(number(0)), "waste_free");
    }
    if (arguments.has("resampling_scheme"))
    {
      // ((C385) with waste_free, the other chains' ancestors by the scheme's
      // conditional version around the reference's row)
      const std::string scheme = this->resampling_scheme_argument(arguments.named["resampling_scheme"], who);
      settings.push_back(RecipeValue(scheme), "resampling_scheme");
    }
    if (!sequence_variable.empty())
    {
      settings.push_back(RecipeValue(sequence_variable), "sequence_variable");
      settings.push_back(RecipeValue(schedule), "schedule");
      settings.push_back(RecipeValue(sequence_factors), "sequence_factors");
    }
    if (!power_schedule.empty())
      settings.push_back(RecipeValue(power_schedule), "power_schedule");
    Move move;
    move.name = name;
    move.prefix = "mh";
    move.code = 1;
    RecipeValue entry = RecipeValue::list();
    entry.push_back(settings, "conditional_smc");
    entry.push_back(this->placeholder(this->generate_factor_index_numbers(index_numbers), "mh_factor_index"), "mh_factor_index");
    move.entry = entry;
    move.sequence_variable = sequence_variable;
    RecipeValue sampler = RecipeValue::list();
    sampler.push_back(RecipeValue(bridges), "bridges");
    sampler.push_back(RecipeValue(sweeps), "sweeps");
    move.annealed = sampler;
    move.kernel_names = this->kernel_names_of(arguments.named["kernel"], "conditional_smc");
    move.path_key = "conditional_path";
    move.moved.clear();
    move.moved.insert(x);
    return move;
  }

  // (T1 stages b, d) whether the target is symmetric in x's labels, so that
  // a move may act on the partition (split–merge) and labels no point uses
  // are interchangeable (gibbs's free-label rule): x's statements are the
  // categorical allocations of a Dirichlet closed form with equal numeric
  // concentrations (K their number), or a partition prior x ~
  // dirichlet_process / pitman_yor (K = n); every factor reading x is a
  // closed form; normal components are one per label and their priors do not
  // read the label. The problem (empty if none), where, K, the factors
  // reading x (1-based) and the prior factor's number.
  struct LabelSymmetry
  {
    std::string problem;
    RecipeValue where;
    double labels = 0.0;
    std::vector<double> factors;
    std::vector<size_t> index_numbers;
    size_t prior_factor = 0;
  };
  LabelSymmetry label_symmetry(const std::string &x)
  {
    LabelSymmetry result;
    auto fail = [&](const RecipeValue &where, const std::string &problem) {
      if (result.problem.empty())
      {
        result.problem = problem;
        result.where = where;
      }
    };
    if (this->data_names.count(x) || this->constant_names.count(x))
    {
      fail(RecipeValue(), x + " is not a parameter of the model.");
      return result;
    }
    std::string weights;
    bool any = false, partition = false;
    for (const ModelStatement &st : this->model_statements)
      if ((st.variable == x) && !st.observed)
      {
        any = true;
        const std::string f = st.value["function"].as_string();
        if (((f == "dirichlet_process") || (f == "pitman_yor")) && (st.conjugate == x))
        {
          partition = true;
          double n = 0.0;
          if (this->compile_time_number(st.value["arguments"][st.value["arguments"].size() - 1], n))
            result.labels = n;
          result.prior_factor = this->factor_numbers.at(x);
          continue;
        }
        bool ok = (st.op == "~") && (f == "categorical") && !st.conjugate.empty();
        if (ok)
          for (const ConjugateIntegration &c : this->conjugate_integrations)
            if ((c.variable == st.conjugate) && (c.family != "dirichlet"))
              ok = false;
        if (!ok || (!weights.empty() && (weights != st.conjugate)))
        {
          fail(st.node, x + "'s statements are allocations " + x + "[i] ~ categorical(p) with p ~ dirichlet(alpha) "
                        "integrated out (integrate p with conjugate), or a partition prior " + x + " ~ dirichlet_process(alpha, n) "
                        "or pitman_yor(alpha, discount, n), so that the target depends on the labels only through the partition.");
          return result;
        }
        weights = st.conjugate;
      }
    if (!any)
    {
      fail(RecipeValue(), x + " has no statements in the model.");
      return result;
    }
    if (!partition)
    {
      // K and symmetry: the concentrations numbers, all equal
      for (const ModelStatement &st : this->model_statements)
        if ((st.variable == weights) && (st.conjugate == weights))
        {
          arma::mat alpha;
          if (!this->numeric(st.value["arguments"][0], alpha) || (alpha.n_elem < 2))
          {
            fail(st.node, "the concentrations of " + weights + " are numbers (equal ones: the move needs a target "
                          "symmetric in the labels).");
            return result;
          }
          for (arma::uword k = 1; k < alpha.n_elem; ++k)
            if (alpha(k) != alpha(0))
            {
              fail(st.node, "the concentrations of " + weights + " differ, so the target is not symmetric in the labels, "
                            "which the move (on the partition) needs.");
              return result;
            }
          result.labels = double(alpha.n_elem);
        }
      result.prior_factor = this->factor_numbers.at(weights);
    }
    // the factors reading x: the closed forms only
    std::set<size_t> closed;
    for (const ConjugateIntegration &c : this->conjugate_integrations)
      if (!c.nig_mean())
        closed.insert(this->factor_numbers.at(c.variable));
    for (size_t n = 1; n <= this->factor_entries.size(); ++n)
    {
      auto found = this->generated_factor_reads.find(n);
      if ((found != this->generated_factor_reads.end()) && !found->second.count(x))
        continue;
      if (!closed.count(n))
      {
        fail(RecipeValue(), "factor " + std::to_string(n) + " reads " + x + " and is not a closed form (integrate … with "
                            "conjugate); its terms would read labels whose components are not interchangeable (for split–merge: "
                            "its terms for the points the sampler has not entered yet would read their old allocations).");
        return result;
      }
      result.factors.push_back(double(n));
      result.index_numbers.push_back(n);
    }
    // the components' priors (every closed form but the allocations' own):
    // one per label, not reading the label (a normal–inverse-gamma mean's
    // standard deviation reads its variance's element, set aside)
    for (const ConjugateIntegration &c : this->conjugate_integrations)
    {
      if ((c.family == "dirichlet") || c.partition() || c.nig_mean() ||
          !std::count(result.factors.begin(), result.factors.end(), double(this->factor_numbers.at(c.variable))))
        continue;
      for (const ModelStatement &st : this->model_statements)
      {
        if (((st.variable != c.variable) && (st.variable != c.partner)) || (st.conjugate != c.variable) || st.observed)
          continue;
        // (the label's loop: of the first index; step 2b: u[k, d] has a row per label)
        arma::mat upper;
        const ModelLoop* label = NULL;
        if (st.indices.size() >= 1)
          for (const ModelLoop &loop : st.loops)
            if (is_name_node(st.indices[0], loop.index))
              label = &loop;
        if ((label == NULL) || !this->numeric(label->to, upper) || (upper.n_elem != 1) || (upper(0) != result.labels))
        {
          fail(st.node, st.variable + " has one element per label, " + st.variable + "[k] ~ … for k in 1:" +
                        number_text(result.labels) + " (or one row, " + st.variable + "[k, d] or " + st.variable + "[k, ]).");
          return result;
        }
        if (this->reads_name((st.variable == c.partner) ? with_one(st.value, c.variable) : st.value, label->index))
        {
          fail(st.node, "the distribution of " + st.variable + "[" + label->index + (st.indices.size() == 2 ? ", …" : "") + "] reads " + label->index +
                        ", so the target is not symmetric in the labels, which the move (on the partition) needs.");
          return result;
        }
      }
    }
    return result;
  }

  // (T1 stage b, dev/algorithms/conditional-smc.md) move m = conditional_smc(z,
  // particles = N, sequence = split_merge()): particle Gibbs split–merge
  // (Bouchard-Côté, Doucet & Roth 2017) on allocations z of a Dirichlet
  // closed form (integrate p with conjugate), every factor reading z a closed
  // form over groups, the target symmetric in the labels (equal concentrations,
  // and the components' priors not reading their label)
  Move lower_split_merge(const RecipeValue &call, const std::string &name, Arguments &arguments,
                         const RecipeValue &variable, const std::string &x)
  {
    const std::string who = "conditional_smc(" + x + ", …, sequence = split_merge())";
    const RecipeValue &sequence = arguments.named["sequence"];
    // (T1 stage c) split_merge(anchors = A, anneal = false | true)
    double anchors = 2.0;
    bool anneal = false;
    {
      Arguments inner = this->split_arguments(sequence);
      if (!inner.positional.empty())
        this->error(sequence, who + ": split_merge()'s settings are named: split_merge(anchors = 2, anneal = false).");
      for (const auto &setting : inner.named)
        if ((setting.first != "anchors") && (setting.first != "anneal"))
          this->error(setting.second, who + ": " + setting.first + " is not a setting of split_merge(), whose settings are anchors (a whole number, "
                                      "2 by default) and anneal (true or false, false by default).");
      if (inner.has("anchors"))
      {
        arma::mat number;
        if (!this->numeric(inner.named["anchors"], number) || (number.n_elem != 1) || (number(0) < 2.0) || (number(0) != std::floor(number(0))))
          this->error(inner.named["anchors"], who + ": anchors = A is a whole number of at least 2.");
        anchors = number(0);
      }
      if (inner.has("anneal"))
      {
        if (kind_of(inner.named["anneal"]) != "logical")
          this->error(inner.named["anneal"], who + ": anneal is true or false.");
        anneal = inner.named["anneal"]["value"].as_bool();
      }
    }
    for (const char *key : {"bridges", "kernel", "sweeps", "waste_free", "path"})
      if (arguments.has(key))
        this->error(arguments.named[key], who + ": " + key + " is not a setting of split–merge, whose sampler proposes each point's "
                                          "allocation by restricted Gibbs, entering the points one at a time.");
    if (!arguments.has("particles"))
      this->error(call, who + ": particles = N, the number of particles of the conditional sampler, is needed.");
    double particles = 2.0;
    {
      arma::mat number;
      if (!this->numeric(arguments.named["particles"], number) || (number.n_elem != 1) || (number(0) < 2.0) || (number(0) != std::floor(number(0))))
        this->error(arguments.named["particles"], who + ": particles = N is a whole number of at least 2 (the reference and N - 1 others).");
      particles = number(0);
    }
    if (this->data_names.count(x) || this->constant_names.count(x))
      this->error(variable, who + ": " + x + " is not a parameter of the model.");
    // (T1 stage d) the labels interchangeable: the same check as gibbs's
    // free-label rule
    LabelSymmetry symmetry = this->label_symmetry(x);
    if (!symmetry.problem.empty())
      this->error(symmetry.where.is_null() ? call : symmetry.where, who + ": " + symmetry.problem);
    const double labels = symmetry.labels;
    const std::vector<double> &factors = symmetry.factors;
    const std::vector<size_t> &index_numbers = symmetry.index_numbers;
    // (T1 stage c) no more anchors than points, when the number of points is known
    for (const ModelStatement &st : this->model_statements)
      if ((st.variable == x) && !st.observed)
      {
        double points = 0.0;
        arma::mat upper;
        if (st.loops.size() == 1)
        {
          if (this->numeric(st.loops[0].to, upper) && (upper.n_elem == 1))
            points = upper(0);
        }
        else if (st.conjugate == x)
          points = labels; // (a partition prior on n points: n labels)
        if ((points > 0.0) && (anchors > points))
          this->error(sequence, who + ": anchors = " + number_text(anchors) + ", but " + x + " has " + number_text(points) + " points.");
      }
    RecipeValue settings = RecipeValue::list();
    settings.push_back(RecipeValue(x), "variable");
    settings.push_back(RecipeValue(particles), "particles");
    settings.push_back(RecipeValue(labels), "labels");
    settings.push_back(RecipeValue(factors), "factors");
    settings.push_back(RecipeValue(double(symmetry.prior_factor)), "prior_factor");
    settings.push_back(RecipeValue(anchors), "anchors");
    settings.push_back(RecipeValue(anneal), "anneal");
    if (arguments.has("resampling_scheme"))
      settings.push_back(RecipeValue(this->resampling_scheme_argument(arguments.named["resampling_scheme"], who)), "resampling_scheme");
    Move move;
    move.name = name;
    move.prefix = "mh";
    move.code = 1;
    RecipeValue entry = RecipeValue::list();
    entry.push_back(settings, "split_merge");
    entry.push_back(this->placeholder(this->generate_factor_index_numbers(index_numbers), "mh_factor_index"), "mh_factor_index");
    move.entry = entry;
    move.moved.clear();
    move.moved.insert(x);
    return move;
  }

  // (C366) resampling_scheme = multinomial | stratified | systematic | residual
  std::string resampling_scheme_argument(const RecipeValue &value, const std::string &who)
  {
    const std::string text = ((kind_of(value) == "name") && value["namespace"].as_string().empty()) ? value["name"].as_string()
                           : ((kind_of(value) == "string") ? value["value"].as_string() : std::string());
    if ((text != "multinomial") && (text != "stratified") && (text != "systematic") && (text != "residual"))
      this->error(value, who + ": resampling_scheme = multinomial, stratified (the default), systematic or residual.");
    return text;
  }

  Move lower_conditional_smc(const RecipeValue &statement, const std::string &name, const RecipeValue &call)
  {
    Arguments arguments = this->split_arguments(call);
    this->allow_only(call, arguments, {"variable", "particles", "path", "bridges", "kernel", "sweeps", "sequence", "waste_free", "resampling_scheme", "gradient"}, 1);
    RecipeValue variable = !arguments.positional.empty() ? arguments.positional[0]
                         : (arguments.has("variable") ? arguments.named["variable"] : RecipeValue());
    if (variable.is_null() || (((kind_of(variable) != "name") || !variable["namespace"].as_string().empty()) && (kind_of(variable) != "vector")))
      this->error(call, "conditional_smc(x, particles = N): x, the latent path the move draws again, is missing (a name, or [x, v] for a path of several state variables).");
    // (B3) [x, v]: the path of an ssm(…) or pf(…) factor with several state variables
    const std::vector<std::string> names = this->path_names(variable, "conditional_smc(x, …): x is a name, or [x, v] for a path of several state variables.");
    std::string x = joined_names(names);
    const std::string who = "conditional_smc(" + listed_names(names) + ", …)";
    // (C403) gradient = … only on a path model written as model statements
    // (Route B, where no factor is written); an inner file's factor takes it
    if (arguments.has("gradient"))
    {
      bool route_b = false;
      for (const PathModel &m : this->path_models)
        if (m.x == x)
          route_b = true;
      if (!route_b)
        this->error(arguments.named["gradient"], who + ": gradient = … is a setting of a path written as model statements; for a "
                    "path held by ssm(inner, path = " + x + "), set it on the factor (ssm(inner, path = " + x +
                    ", gradient = autodiff(finite_difference))).");
    }
    // (T1 stage b) particle Gibbs split–merge on allocations x
    if (arguments.has("sequence") && (kind_of(arguments.named["sequence"]) == "call") &&
        (arguments.named["sequence"]["function"].as_string() == "split_merge"))
    {
      if (names.size() != 1)
        this->error(variable, "conditional_smc(z, …, sequence = split_merge()): z is one vector of allocations.");
      return this->lower_split_merge(call, name, arguments, variable, x);
    }
    // (CS2b-4) x in the model: neither integrated out nor the path of a factor
    if ((names.size() == 1) && !this->integrated_variables.count(x))
    {
      bool held = false;
      for (size_t n = 0; (n < this->factor_entries.size()) && !held; ++n)
      {
        const RecipeValue &entry = this->factor_entries[n];
        if (!entry.is_list() || !entry.contains("algorithmic_likelihood"))
          continue;
        const RecipeValue &node = entry["algorithmic_likelihood"];
        held = node.contains("parameters") && node["parameters"].contains("path") && (node["parameters"]["path"].as_string() == x);
      }
      bool parameter = false;
      for (const ModelStatement &st : this->model_statements)
        parameter = parameter || ((st.variable == x) && !st.observed && (st.op == "~"));
      if (!held && parameter)
        return this->lower_conditional_sampler(call, name, arguments, variable, x, who);
    }
    for (const char *key : {"bridges", "kernel", "sweeps", "sequence", "waste_free"})
      if (arguments.has(key))
        this->error(arguments.named[key], who + ": " + key + " is for a variable in the model (its own conditional sampler); here the "
                                          "conditional run is that of the factor holding " + x + ".");
    // the factor ssm(inner, path = x), or (CS5) pf(inner, …, path = x), or
    // (CS2b-2) integrate x with smc(…, keep = true)
    size_t factor = 0;
    bool estimated = false;
    if ((names.size() == 1) && this->integrated_variables.count(x))
    {
      this->check_conditional_smc_sampler(variable, x, who);
      factor = this->factor_numbers.at(x);
      estimated = true;
    }
    for (size_t n = 0; (n < this->factor_entries.size()) && (factor == 0); ++n)
    {
      const RecipeValue &entry = this->factor_entries[n];
      if (!entry.is_list() || !entry.contains("algorithmic_likelihood"))
        continue;
      const RecipeValue &node = entry["algorithmic_likelihood"];
      const std::string type = node.contains("type") ? node["type"].as_string() : std::string();
      if (((type == "ssm") || (type == "pf")) && node.contains("parameters") &&
          node["parameters"].contains("path") && same_path(node["parameters"]["path"].as_string(), names))
      {
        if (factor != 0)
          this->error(call, who + ": two factors hold the path " + listed_names(names) + ".");
        factor = n + 1;
        estimated = (type == "pf");
        x = node["parameters"]["path"].as_string(); // (the factor's order of the names)
      }
      // (B3) a path of several state variables is drawn as a whole: all its names
      else if (((type == "ssm") || (type == "pf")) && node.contains("parameters") && node["parameters"].contains("path"))
      {
        std::vector<std::string> held = split_names(node["parameters"]["path"].as_string());
        for (const std::string &v : names)
          if ((held.size() > 1) && (std::find(held.begin(), held.end(), v) != held.end()))
            this->error(variable, who + ": " + v + " is part of the path " + listed_names(held) + " of factor " + std::to_string(n + 1) +
                                  ", whose state variables are drawn together: name them all, conditional_smc(" + listed_names(held) + ", …).");
      }
    }
    if (factor == 0)
    {
      const std::string l = listed_names(names);
      this->error(variable, who + ": no factor ssm(inner, path = " + l + ") or pf(inner, …, path = " + l + ") holds the latent path " + l +
                            ((names.size() == 1) ? ", " + l + " is not integrated out with smc(…, keep = true), and it is not a parameter of the model (" + l + " ~ …)." : "."));
    }
    if (!arguments.has("particles") && !estimated)
      this->error(call, who + ": particles = N, the number of particles of the conditional filter, is needed.");
    double particles = 0.0;
    if (arguments.has("particles"))
    {
      arma::mat number;
      if (!this->numeric(arguments.named["particles"], number) || (number.n_elem != 1) || (number(0) < 2.0) || (number(0) != std::floor(number(0))))
        this->error(arguments.named["particles"], who + ": particles = N is a whole number of at least 2 (the reference path and N - 1 others).");
      particles = number(0);
    }
    bool backward = false, ancestor_sampling = false;
    if (arguments.has("path"))
    {
      const RecipeValue &path = arguments.named["path"];
      const std::string value = ((kind_of(path) == "name") && path["namespace"].as_string().empty()) ? path["name"].as_string()
                              : ((kind_of(path) == "string") ? path["value"].as_string() : std::string());
      if ((value != "ancestral") && (value != "backward") && (value != "ancestor_sampling"))
        this->error(path, who + ": path = ancestral (the chosen particle's ancestors), path = backward (backward sampling) or "
                          "path = ancestor_sampling (PGAS).");
      backward = (value == "backward");
      ancestor_sampling = (value == "ancestor_sampling");
      if (ancestor_sampling && estimated)
        this->error(path, who + ": path = ancestor_sampling is not available on pf(…, path = " + x + ") (ancestor sampling is a partially "
                          "collapsed step, whose order with the PMMH moves is not settled): use path = ancestral or backward.");
    }
    RecipeValue settings = RecipeValue::list();
    settings.push_back(RecipeValue(x), "variable");
    settings.push_back(RecipeValue(double(factor)), "factor");
    settings.push_back(RecipeValue(particles), "particles");
    settings.push_back(RecipeValue(backward), "backward");
    settings.push_back(RecipeValue(ancestor_sampling), "ancestor_sampling");
    if (arguments.has("resampling_scheme"))
    {
      const std::string scheme = this->resampling_scheme_argument(arguments.named["resampling_scheme"], who);
      if (ancestor_sampling && (scheme != "multinomial"))
        this->error(arguments.named["resampling_scheme"], who + ": path = ancestor_sampling needs resampling_scheme = multinomial "
                                                          "(it redraws the reference's ancestor given the others, valid only when "
                                                          "they were drawn independently of it).");
      settings.push_back(RecipeValue(scheme), "resampling_scheme");
    }
    Move move;
    move.name = name;
    move.prefix = "mh";
    move.code = 1;
    RecipeValue entry = RecipeValue::list();
    entry.push_back(settings, "conditional_smc");
    if (estimated)
    {
      // (the factor's run is replaced by the move, not evaluated again: only
      // other factors reading x are)
      std::vector<size_t> numbers;
      for (size_t n = 1; n <= this->factor_entries.size(); ++n)
      {
        auto found = this->generated_factor_reads.find(n);
        bool reads = false;
        for (const std::string &v : names)
          reads = reads || ((found != this->generated_factor_reads.end()) && found->second.count(v));
        if ((n != factor) && reads)
          numbers.push_back(n);
      }
      entry.push_back(this->placeholder(this->generate_factor_index_numbers(numbers), "mh_factor_index"), "mh_factor_index");
    }
    else
    {
      // ((B3) x may be several names joined by commas, which this reads as they are)
      std::vector<size_t> numbers = this->automatic_factor_index(x);
      if (!numbers.empty())
        entry.push_back(this->placeholder(this->generate_factor_index_numbers(numbers), "mh_factor_index"), "mh_factor_index");
    }
    move.entry = entry;
    return move;
  }

  // (dev/algorithms/conditional-smc.md CS4) move m = sample_path(x, path =
  // ancestral | backward): x drawn from the current run of the factor that
  // keeps it — pf(inner, …, path = x) (a path: one row per time) or integrate
  // x with is(…, keep = true) (one of the points) — by the run's final
  // weights, and back through the ancestors or by backward sampling: the
  // Gibbs draw of the index k on the extended target of PMMH or GIMH
  // (property 4). Always accepted; placed after the moves on the parameters.
  Move lower_sample_path(const RecipeValue &statement, const std::string &name, const RecipeValue &call)
  {
    Arguments arguments = this->split_arguments(call);
    this->allow_only(call, arguments, {"variable", "path"}, 1);
    RecipeValue variable = !arguments.positional.empty() ? arguments.positional[0]
                         : (arguments.has("variable") ? arguments.named["variable"] : RecipeValue());
    if (variable.is_null() || (((kind_of(variable) != "name") || !variable["namespace"].as_string().empty()) && (kind_of(variable) != "vector")))
      this->error(call, "sample_path(x): x, the variable drawn from a factor's current run, is missing (a name, or [x, v] for a path of several state variables).");
    // (B3) [x, v]: the path of a pf(…) factor with several state variables
    const std::vector<std::string> names = this->path_names(variable, "sample_path(x): x is a name, or [x, v] for a path of several state variables.");
    std::string x = joined_names(names);
    const std::string who = "sample_path(" + listed_names(names) + ", …)";
    size_t factor = 0;
    if ((names.size() == 1) && this->integrated_variables.count(x))
    {
      const RecipeValue &method = this->integrations[0].method;
      bool keep = false;
      const RecipeValue &settings = method["arguments"];
      std::vector<std::string> keys = settings.names();
      for (size_t k = 0; k < settings.size(); ++k)
        if ((k < keys.size()) && (keys[k] == "keep") && (kind_of(settings[k]) == "logical"))
          keep = settings[k]["value"].as_bool();
      const std::string function = method["function"].as_string();
      if (!keep)
        this->error(variable, who + ": " + x + " is integrated out without its points kept: integrate " + x + " with is(points = N, keep = true) "
                              "or smc(particles = N, …, keep = true).");
      factor = this->factor_numbers.at(x);
    }
    else
    {
      for (size_t n = 0; n < this->factor_entries.size(); ++n)
      {
        const RecipeValue &entry = this->factor_entries[n];
        if (!entry.is_list() || !entry.contains("algorithmic_likelihood"))
          continue;
        const RecipeValue &node = entry["algorithmic_likelihood"];
        if (node.contains("type") && (node["type"].as_string() == "pf") && node.contains("parameters") &&
            node["parameters"].contains("path") && same_path(node["parameters"]["path"].as_string(), names))
        {
          if (factor != 0)
            this->error(call, who + ": two factors pf(…, path = " + listed_names(names) + ").");
          factor = n + 1;
          x = node["parameters"]["path"].as_string(); // (the factor's order of the names)
        }
      }
      if (factor == 0)
        this->error(variable, who + ": no factor keeps a run to draw " + listed_names(names) + " from: pf(inner, particles = N, path = " +
                              listed_names(names) + ")" + ((names.size() == 1) ? ", or integrate " + x + " with is(points = N, keep = true)." : "."));
    }
    bool backward = false;
    if (arguments.has("path"))
    {
      const RecipeValue &path = arguments.named["path"];
      const std::string value = ((kind_of(path) == "name") && path["namespace"].as_string().empty()) ? path["name"].as_string()
                              : ((kind_of(path) == "string") ? path["value"].as_string() : std::string());
      if ((value != "ancestral") && (value != "backward"))
        this->error(path, who + ": path = ancestral (the chosen particle's ancestors) or path = backward (backward sampling).");
      backward = (value == "backward");
    }
    RecipeValue settings = RecipeValue::list();
    settings.push_back(RecipeValue(x), "variable");
    settings.push_back(RecipeValue(double(factor)), "factor");
    settings.push_back(RecipeValue(backward), "backward");
    // the factors reading x (any of its variables) other than the one it comes
    // from (none, usually): never the source, whose estimate the move must not draw again
    std::vector<size_t> numbers;
    for (size_t n = 1; n <= this->factor_entries.size(); ++n)
    {
      auto found = this->generated_factor_reads.find(n);
      bool reads = false;
      for (const std::string &v : names)
        reads = reads || ((found != this->generated_factor_reads.end()) && found->second.count(v));
      if ((n != factor) && reads)
        numbers.push_back(n);
    }
    Move move;
    move.name = name;
    move.prefix = "mh";
    move.code = 1;
    RecipeValue entry = RecipeValue::list();
    entry.push_back(settings, "sample_path");
    entry.push_back(this->placeholder(this->generate_factor_index_numbers(numbers), "mh_factor_index"), "mh_factor_index");
    move.entry = entry;
    return move;
  }

  // (dev/plan.md 3.22 U5a) move m = annealed(proposal, bridges = K, kernel = g,
  // sweeps = 1): AIS MCMC, a Metropolis move on the proposal's variables that
  // takes the latent variables along by the moves named g (which also run as
  // moves of their own) at K values between the current and proposed ones
  // a path's kernel, kernel = g or [g, h]: the names of moves of the algorithm
  std::vector<std::string> kernel_names_of(const RecipeValue &kernel, const std::string &function)
  {
    std::vector<std::string> kernel_names;
    auto add_name = [&](const RecipeValue &item) {
      if ((kind_of(item) != "name") || !item["namespace"].as_string().empty())
        this->error(item, function + "(…, kernel = g or [g, h]): the names of moves of the algorithm.");
      kernel_names.push_back(item["name"].as_string());
    };
    if (kind_of(kernel) == "vector")
    {
      const RecipeValue &elements = kernel["elements"];
      for (size_t j = 0; j < elements.size(); ++j)
        add_name(elements[j]);
    }
    else
      add_name(kernel);
    return kernel_names;
  }

  // (stage B) annealed reversible jump: bridges = K, kernel = g, sweeps = 1
  // on rj(…) and birth_death(…), a path between the two models' extended
  // targets with the named moves as its kernel (as annealed(…)'s)
  void jump_path(const RecipeValue &call, Arguments &arguments, Move &move, const std::string &function)
  {
    double bridges = 0.0, sweeps = 1.0;
    for (const char *setting : {"bridges", "sweeps"})
      if (arguments.has(setting))
      {
        arma::mat number;
        double lowest = (std::string(setting) == "bridges") ? 0.0 : 1.0;
        if (!this->numeric(arguments.named[setting], number) || (number.n_elem != 1) || (number(0) < lowest) || (number(0) != std::floor(number(0))))
          this->error(arguments.named[setting], function + "(…): " + setting + " is a whole number of at least " + number_text(lowest) + ".");
        (std::string(setting) == "bridges" ? bridges : sweeps) = number(0);
      }
    if (bridges == 0.0)
      return;
    if (!arguments.has("kernel"))
      this->error(call, function + "(…, bridges = K, kernel = g): the moves run at each bridge, by name (moves of the algorithm, which also run on their own).");
    RecipeValue settings = RecipeValue::list();
    settings.push_back(RecipeValue(bridges), "bridges");
    settings.push_back(RecipeValue(sweeps), "sweeps");
    move.annealed = settings;
    move.kernel_names = this->kernel_names_of(arguments.named["kernel"], function);
    move.path_key = "path";
  }

  Move lower_annealed(const RecipeValue &statement, const std::string &name, const RecipeValue &call)
  {
    Arguments arguments = this->split_arguments(call);
    this->allow_only(call, arguments, {"proposal", "bridges", "sequence", "kernel", "sweeps", "factors", "cut_factors", "adapt", "transform"}, 1);
    RecipeValue proposal = !arguments.positional.empty() ? arguments.positional[0]
                         : (arguments.has("proposal") ? arguments.named["proposal"] : RecipeValue());
    if (proposal.is_null())
      this->error(call, "annealed(proposal, bridges = K, kernel = moves): the proposal is missing.");
    // a symmetric proposal: the Metropolis form; otherwise (e.g. langevin)
    // the Metropolis-Hastings form, the reverse density read at the new state
    // (C311)
    std::string proposal_type = ((kind_of(proposal) == "call") && !this->is_function_value(proposal)) ? this->builtin_name(proposal) : "";
    bool symmetric = !proposal_type.empty() && role_exists(proposal_type, BuiltinRole::MProposal);
    if (!arguments.has("kernel"))
      this->error(call, "annealed(…, kernel = g): the moves on the latent variables, by name (moves of the algorithm, which also run on their own).");
    std::vector<std::string> kernel_names = this->kernel_names_of(arguments.named["kernel"], "annealed");
    double bridges = 0.0, sweeps = 1.0;
    for (const char *setting : {"bridges", "sweeps"})
      if (arguments.has(setting))
      {
        arma::mat number;
        double lowest = (std::string(setting) == "bridges") ? 0.0 : 1.0;
        if (!this->numeric(arguments.named[setting], number) || (number.n_elem != 1) || (number(0) < lowest) || (number(0) != std::floor(number(0))))
          this->error(arguments.named[setting], std::string("annealed(…): ") + setting + " is a whole number of at least " + number_text(lowest) + ".");
        (std::string(setting) == "bridges" ? bridges : sweeps) = number(0);
      }
    // (dev/algorithms/conditional-smc.md B1) sequence = annealing([0, t1, …, 1]):
    // the bridges' positions along the path from theta to theta', symmetric about 1/2
    std::vector<double> schedule;
    if (arguments.has("sequence"))
    {
      if (arguments.has("bridges"))
        this->error(arguments.named["sequence"], "annealed(…): give bridges = K (equal steps) or sequence = annealing([…]) (the bridges' positions), not both.");
      schedule = this->annealing_schedule(arguments.named["sequence"], "annealed(…)", true);
      bridges = double(schedule.size() - 2);
    }
    RecipeValue outer = RecipeValue::list();
    outer.push_back(proposal, "");
    for (const char *key : {"factors", "cut_factors", "adapt", "transform"})
      if (arguments.has(key))
        outer.push_back(arguments.named[key], key);
    Move move = this->lower_move(statement, name, call_with(call, symmetric ? "metropolis" : "metropolis_hastings", outer));
    RecipeValue settings = RecipeValue::list();
    settings.push_back(RecipeValue(bridges), "bridges");
    settings.push_back(RecipeValue(sweeps), "sweeps");
    if (!schedule.empty())
      settings.push_back(RecipeValue(schedule), "schedule");
    move.annealed = settings;
    move.kernel_names = kernel_names;
    move.moved.clear();
    this->moved_variables(proposal, move.moved);
    return move;
  }

  // (dev/algorithms/active-subspaces.md R2a) the subspaces declared in the
  // algorithm section being lowered: subspace s = active_subspace(theta, …)
  struct SubspaceDeclaration
  {
    std::string variable;
    bool gaussian = false; // theta's prior is a Gaussian known when compiling
    bool points = false;   // (AS7) the variable is the points T of an integrate
  };
  std::map<std::string, SubspaceDeclaration> section_subspaces;

  // the proposal's variable when it moves a block of a subspace: a variable
  // that exists only on the proposal's scale
  static std::string subspace_variable(const std::string &subspace, const std::string &block)
  {
    return "ilike_subspace_" + subspace + "_" + block;
  }

  // subspace s = active_subspace(theta, k = 0.9 | k = 3 | k = [k_1, …, k_T],
  // estimate = adaptive | prior, draws = n): its recipe entry
  RecipeValue lower_subspace(const RecipeValue &statement, const std::string &name, const RecipeValue &value)
  {
    const std::string who = "subspace " + name;
    if ((kind_of(value) != "call") || (value["function"].as_string() != "active_subspace") || !value["namespace"].as_string().empty())
      this->error(statement, who + ": a subspace is active_subspace(theta, k = …, estimate = adaptive | prior).");
    if (this->section_subspaces.count(name))
      this->error(statement, who + " is defined more than once.");
    Arguments arguments = this->split_arguments(value);
    this->allow_only(value, arguments, {"k", "estimate", "draws"}, 1);
    if ((arguments.positional.size() != 1) || (kind_of(arguments.positional[0]) != "name"))
      this->error(value, who + ": active_subspace(theta, …) names the variable whose subspace it is.");
    const std::string variable = arguments.positional[0]["name"].as_string();
    RecipeValue entry = RecipeValue::list();
    entry.push_back(RecipeValue(name), "name");
    entry.push_back(RecipeValue(variable), "variable");
    // k: the eigenvalue rule (a number in (0, 1)), a whole number, or a schedule
    std::vector<double> k{0.9};
    // (AS9) or k = ess(floor, particles = 50, draws = 100, grid = […],
    // from = previous | 1): the SMC paper's inactive-ESS rule (the search
    // from the last target's k by default, owner 2026-12-05)
    const bool k_by_ess = arguments.has("k") && (kind_of(arguments.named["k"]) == "call") &&
                          (arguments.named["k"]["function"].as_string() == "ess") && arguments.named["k"]["namespace"].as_string().empty();
    if (k_by_ess)
    {
      const RecipeValue &call = arguments.named["k"];
      const std::string how = who + ": k = ess(floor, particles = M, draws = R, grid = [k_1, k_2, …], from = previous | 1)";
      Arguments rule = this->split_arguments(call);
      this->allow_only(call, rule, {"particles", "draws", "grid", "from"}, 1);
      arma::mat value_floor;
      if ((rule.positional.size() != 1) || !this->compile_time_matrix(rule.positional[0], value_floor) || (value_floor.n_elem != 1) ||
          !((value_floor[0] > 0.0) && (value_floor[0] < 1.0)))
        this->error(call, how + ": the floor is a number in (0, 1), the share of the draws the median ESS must reach (the SMC paper uses 0.2).");
      RecipeValue ess = RecipeValue::list();
      ess.push_back(RecipeValue(value_floor[0]), "floor");
      for (const char* whole : {"particles", "draws"})
      {
        double v = (std::string(whole) == "particles") ? 50.0 : 100.0;
        if (rule.has(whole))
        {
          arma::mat value_n;
          if (!this->compile_time_matrix(rule.named[whole], value_n) || (value_n.n_elem != 1) || (value_n[0] < 2.0) || (value_n[0] != std::floor(value_n[0])))
            this->error(rule.named[whole], how + ": " + whole + " is a whole number, at least 2.");
          v = value_n[0];
        }
        ess.push_back(RecipeValue(v), whole);
      }
      // the paper's grid: 1, …, 10, 12, 15, 20, 25, 30, 40, 50, 60, 80, then
      // the same steps times 10, 100, …
      std::vector<double> grid;
      if (rule.has("grid"))
      {
        arma::mat value_grid;
        if (!this->compile_time_matrix(rule.named["grid"], value_grid) || (value_grid.n_elem == 0))
          this->error(rule.named["grid"], how + ": grid is a list of increasing whole numbers, at least 1.");
        grid.assign(value_grid.begin(), value_grid.end());
        for (size_t j = 0; j < grid.size(); ++j)
          if ((grid[j] < 1.0) || (grid[j] != std::floor(grid[j])) || ((j > 0) && (grid[j] <= grid[j - 1])))
            this->error(rule.named["grid"], how + ": grid is a list of increasing whole numbers, at least 1.");
      }
      else
      {
        for (double j = 1.0; j <= 9.0; ++j)
          grid.push_back(j);
        const double steps[] = {10.0, 12.0, 15.0, 20.0, 25.0, 30.0, 40.0, 50.0, 60.0, 80.0};
        for (double scale = 1.0; scale <= 1.0e6; scale *= 10.0)
          for (double step : steps)
            grid.push_back(step*scale);
      }
      ess.push_back(RecipeValue(grid), "grid");
      std::string from = "previous";
      if (rule.has("from"))
      {
        const RecipeValue &f = rule.named["from"];
        arma::mat value_from;
        if ((kind_of(f) == "name") && (f["name"].as_string() == "previous"))
          from = "previous";
        else if (this->compile_time_matrix(f, value_from) && (value_from.n_elem == 1) && (value_from[0] == 1.0))
          from = "1";
        else
          this->error(f, how + ": from = previous (the default: the search starts at the last target's k, down while the floor holds, "
                             "else up) or from = 1 (at k = 1 at every target, as the paper's pilot).");
      }
      ess.push_back(RecipeValue(from), "from");
      entry.push_back(ess, "k_ess");
    }
    else if (arguments.has("k"))
    {
      arma::mat value_k;
      if (!this->compile_time_matrix(arguments.named["k"], value_k) || (value_k.n_elem == 0))
        this->error(arguments.named["k"], who + ": k is a number in (0, 1) (the share of the eigenvalues), a whole number, or a schedule [k_1, …, k_T].");
      k.assign(value_k.begin(), value_k.end());
    }
    for (double x : k)
      if (!((x > 0.0) && (x < 1.0)) && !((x >= 1.0) && (x == std::floor(x))))
        this->error(arguments.named["k"], who + ": k is a number in (0, 1) (the share of the eigenvalues), a whole number, or a schedule [k_1, …, k_T] of whole numbers.");
    if ((k.size() > 1) && (std::find_if(k.begin(), k.end(), [](double x) { return x < 1.0; }) != k.end()))
      this->error(arguments.named["k"], who + ": a schedule of k holds whole numbers.");
    entry.push_back(RecipeValue(k), "k");
    std::string estimate = "adaptive";
    if (arguments.has("estimate"))
    {
      const RecipeValue &e = arguments.named["estimate"];
      if ((kind_of(e) != "name") || ((e["name"].as_string() != "adaptive") && (e["name"].as_string() != "prior")))
        this->error(e, who + ": estimate is adaptive (again after each reweighting) or prior (once, at the start).");
      estimate = e["name"].as_string();
    }
    entry.push_back(RecipeValue(estimate), "estimate");
    double draws = 0.0;
    if (arguments.has("draws"))
    {
      arma::mat d;
      if ((estimate != "prior") || !this->compile_time_matrix(arguments.named["draws"], d) || (d.n_elem != 1) || (d[0] < 1.0) || (d[0] != std::floor(d[0])))
        this->error(arguments.named["draws"], who + ": draws = n (a whole number) goes with estimate = prior: the subspace from n draws "
                                                   "from the prior instead of the initial particles.");
      draws = d[0];
    }
    entry.push_back(RecipeValue(draws), "draws");
    // theta's prior, if a Gaussian known when compiling (pCN and prior moves
    // on a block take their mean and covariance from it)
    SubspaceDeclaration declaration;
    declaration.variable = variable;
    // (AS7) the points T of integrate theta with is(points = N, as = T): a
    // subspace of theta's space, each row of T a point; theta's prior
    std::string prior_variable = variable;
    for (const Integration &integration : this->integrations)
    {
      Arguments settings = this->split_arguments(integration.method);
      if (settings.has("as") && (kind_of(settings.named["as"]) == "name") && (settings.named["as"]["name"].as_string() == variable))
      {
        arma::mat n_points;
        if (settings.has("points") && this->compile_time_matrix(settings.named["points"], n_points) && (n_points.n_elem == 1))
          entry.push_back(RecipeValue(n_points[0]), "points");
        prior_variable = integration.variable;
        declaration.points = true;
      }
    }
    for (size_t t = 0; (t < this->trees.size()) && !declaration.gaussian; ++t)
    {
      const RecipeValue &sections = this->trees[t]["sections"];
      for (size_t c = 0; (c < sections.size()) && !declaration.gaussian; ++c)
      {
        if (sections[c]["section"].as_string() != "model")
          continue;
        const RecipeValue &statements = sections[c]["statements"];
        for (size_t j = 0; j < statements.size(); ++j)
        {
          arma::colvec mu;
          arma::mat sigma;
          this->gaussian_prior_quiet = true;
          bool found = this->gaussian_prior_of(statements[j], prior_variable, mu, sigma);
          this->gaussian_prior_quiet = false;
          if (found)
          {
            entry.push_back(RecipeValue(std::vector<double>(mu.begin(), mu.end())), "prior_mean");
            entry.push_back(RecipeValue(std::vector<double>(sigma.begin(), sigma.end())), "prior_covariance");
            declaration.gaussian = true;
            break;
          }
        }
      }
    }
    if (k_by_ess && !declaration.gaussian)
      this->error(arguments.named["k"], who + ": k = ess(…) draws the inactive directions from " + prior_variable +
                                       "'s prior given the active ones, so " + prior_variable + " needs a Gaussian prior (mvnorm or norm) known when compiling.");
    this->section_subspaces[name] = declaration;
    return entry;
  }

  // a built-in proposal's subspace = s.active | s.inactive: taken out of the
  // call (false if there is none); the call is changed to move the block's
  // variable on the proposal's scale
  bool take_subspace_argument(RecipeValue &call, std::string &subspace, std::string &block, const std::string &who)
  {
    if (!call.contains("arguments"))
      return false;
    const RecipeValue &arguments = call["arguments"];
    std::vector<std::string> keys = arguments.names();
    RecipeValue kept = RecipeValue::list();
    bool found = false;
    for (size_t i = 0; i < arguments.size(); ++i)
    {
      std::string key = (i < keys.size()) ? keys[i] : "";
      if (key == "subspace")
      {
        const RecipeValue &v = arguments[i];
        std::string text = (kind_of(v) == "name") ? v["name"].as_string() : "";
        size_t dot = text.find('.');
        if (dot != std::string::npos)
        {
          subspace = text.substr(0, dot);
          block = text.substr(dot + 1);
        }
        if ((dot == std::string::npos) || ((block != "active") && (block != "inactive")))
          this->error(v, who + ": subspace = s.active or s.inactive, for a subspace s = active_subspace(…) of the algorithm.");
        if (!this->section_subspaces.count(subspace))
          this->error(v, who + ": no subspace " + subspace + " in this algorithm (subspace " + subspace + " = active_subspace(…)).");
        found = true;
        continue;
      }
      kept.push_back(arguments[i], key);
    }
    if (found)
      call.set("arguments", kept);
    return found;
  }

  // a call with its argument at position index replaced
  static void replace_argument(RecipeValue &call, size_t index, const RecipeValue &value)
  {
    const RecipeValue &arguments = call["arguments"];
    std::vector<std::string> keys = arguments.names();
    RecipeValue out = RecipeValue::list();
    for (size_t i = 0; i < arguments.size(); ++i)
      out.push_back((i == index) ? value : arguments[i], (i < keys.size()) ? keys[i] : "");
    call.set("arguments", out);
  }

  // a call parsed from text (generated proposals)
  RecipeValue parsed_call(const std::string &text)
  {
    RecipeValue tree = parse_ilike_language("ilike 1.0\nmodel {\n  ilike_generated <- " + text + "\n}\n", this->file + " (generated)");
    return tree["sections"][0]["statements"][0]["value"];
  }

  Move lower_move(const RecipeValue &statement, const std::string &name, const RecipeValue &call)
  {
    // (dev/algorithms/conditional-smc.md CS4) sample_path(u) draws a variable
    // integrated out (with keep = true) from the inner sampler's points
    if ((kind_of(call) == "call") && (call["function"].as_string() == "sample_path") && call["namespace"].as_string().empty())
      return this->lower_sample_path(statement, name, call);
    // (CS2b-2: conditional_smc(u) may draw a variable integrated out with smc(…, keep = true))
    if ((kind_of(call) == "call") && (call["function"].as_string() == "conditional_smc") && call["namespace"].as_string().empty())
      return this->lower_conditional_smc(statement, name, call);
    // (dev/plan.md 3.21, step (b)) a variable integrated out is not a
    // parameter of the outer algorithm
    if (!this->integrated_variables.empty() && !this->lowering_inner_algorithm)
    {
      std::set<std::string> moved;
      this->moved_variables(call, moved);
      for (const std::string &v : moved)
        if (this->integrated_variables.count(v))
          this->error(statement, "move " + name + " changes " + v + ", which is integrated out (integrate " + v +
                      " with …), so it is not a parameter here. Remove the integrate statement for inference on " + v + " too.");
    }
    // (C390) nor is a variable integrated out in closed form
    if (!this->conjugate_integrations.empty())
    {
      std::set<std::string> moved;
      this->moved_variables(call, moved);
      for (const ConjugateIntegration &c : this->conjugate_integrations)
        if (moved.count(c.variable) && !c.partition())
          this->error(statement, "move " + name + " changes " + c.variable + ", which is integrated out in closed form (integrate " +
                      c.variable + " with conjugate), so it is not a parameter here.");
    }
    if ((kind_of(call) == "call") && (call["function"].as_string() == "exchange") && call["namespace"].as_string().empty())
      return this->lower_exchange(statement, name, call);
    if ((kind_of(call) == "call") && (call["function"].as_string() == "involution") && call["namespace"].as_string().empty())
      return this->lower_involution(statement, name, call);
    if ((kind_of(call) == "call") && (call["function"].as_string() == "annealed") && call["namespace"].as_string().empty())
      return this->lower_annealed(statement, name, call);
    if ((kind_of(call) == "call") && (call["function"].as_string() == "averaged") && call["namespace"].as_string().empty())
      return this->lower_averaged(statement, name, call);
    if ((kind_of(call) == "call") && (call["function"].as_string() == "conditional_is") && call["namespace"].as_string().empty())
      return this->lower_conditional_is(statement, name, call);
    if ((kind_of(call) == "call") && (call["function"].as_string() == "birth_death") && call["namespace"].as_string().empty())
      return this->lower_birth_death(statement, name, call);
    if ((kind_of(call) == "call") && (call["function"].as_string() == "rj") && call["namespace"].as_string().empty())
      return this->lower_rj(statement, name, call);
    // (dev/plan.md 3.20, S3) a move that changes a parameter of an
    // unnormalised distribution's normaliser would need Z at the proposed value
    if (!this->normaliser_parameters.empty() && !this->lowering_exchange)
    {
      std::set<std::string> moved;
      this->moved_variables(call, moved);
      for (const std::string &v : moved)
      {
        auto found = this->normaliser_parameters.find(v);
        // (dev/plan.md 3.22 U1b) an unadjusted move never evaluates factors:
        // with the estimated gradient of log 1/Z it is the noisy Langevin
        // algorithm of Alquier et al. (2016), approximate
        bool noisy_langevin = false;
        if ((found != this->normaliser_parameters.end()) && (kind_of(call) == "call") && (call["function"].as_string() == "unadjusted"))
          for (const UnnormalisedStatement &record : this->unnormalised)
            if ((record.variable == found->second) && record.gradient_estimated)
              noisy_langevin = true;
        if (noisy_langevin)
        {
          this->notes.push_back("The move " + name + " is unadjusted, with the gradient of log 1/Z estimated by simulation: the noisy "
                                "Langevin algorithm (Alquier et al. 2016), approximate (through its step and the estimate's noise).");
          continue;
        }
        if (found != this->normaliser_parameters.end())
          this->error(statement, "move " + name + " changes " + v + ", a parameter of the normalising constant of " + found->second +
                      "'s distribution, which is not known: the acceptance ratio would need it. Moves on " + found->second +
                      " (with " + v + " fixed) are possible; to infer " + v + ", use move … = exchange(proposal) (the exchange "
                      "algorithm), or normaliser = sav(…) in " + found->second + "'s statement.");
      }
    }
    if (!this->lowering_exchange)
    {
      std::set<std::string> moved;
      this->moved_variables(call, moved);
      for (const UnnormalisedStatement &record : this->unnormalised)
        if (record.estimated)
          for (const std::string &parameter : record.normaliser)
            if (moved.count(parameter))
            {
              if (this->exchange_estimated_parameters.count(parameter))
                this->error(statement, "move " + name + " changes " + parameter + ", which an exchange move also changes; with an exchange move on " +
                                       parameter + ", use exchange moves only (this move's ratio would read the normalising constant's estimate, "
                                       "made at a value the exchange move has since changed).");
              this->estimated_parameters_moved_otherwise.insert(parameter);
            }
    }
    if ((kind_of(call) == "call") && ((call["function"].as_string() == "nuts") || (call["function"].as_string() == "slice")) &&
        call["namespace"].as_string().empty())
    {
      // (slice, dev/plan.md 3.21 (c3): lowered in the same way, its
      // settings in a proposal slice(…); the recipe makes it a SliceMCMC)
      const std::string own = call["function"].as_string();
      // move m = nuts(x, step = …) (C210): a move of its own, lowered as a
      // Metropolis-Hastings move whose proposal is nuts(…) (its Hamiltonian
      // system); the recipe makes it a NoUTurnMCMC. The move's own arguments
      // stay with the move.
      static const std::set<std::string> move_level = {"factors", "cut_factors", "adapt", "smc_adapt", "transform"};
      const RecipeValue &arguments = call["arguments"];
      std::vector<std::string> keys = arguments.names();
      RecipeValue inner = RecipeValue::list(), outer = RecipeValue::list();
      for (size_t i = 0; i < arguments.size(); ++i)
      {
        std::string key = (i < keys.size()) ? keys[i] : "";
        if (move_level.count(key))
          continue;
        inner.push_back(arguments[i], key);
      }
      outer.push_back(call_with(call, own, inner), "");
      for (size_t i = 0; i < arguments.size(); ++i)
      {
        std::string key = (i < keys.size()) ? keys[i] : "";
        if (move_level.count(key))
          outer.push_back(arguments[i], key);
      }
      this->lowering_nuts = true;
      Move move = this->lower_move(statement, name, call_with(call, "metropolis_hastings", outer));
      this->lowering_nuts = false;
      return move;
    }
    static const std::map<std::string, std::pair<std::string, int>> kinds = {
      {"metropolis", {"m", 3}}, {"metropolis_hastings", {"mh", 1}},
      {"independent_mh", {"imh", 2}}, {"unadjusted", {"unadjusted", 4}}};
    if (kind_of(call) != "call" || !kinds.count(call["function"].as_string()))
      this->error(statement["value"], "a move is metropolis(…), metropolis_hastings(…), independent_mh(…), unadjusted(…), "
                  "nuts(…), slice(…), exchange(…), involution(…), conditional_is(…), conditional_smc(…), sample_path(…) or gibbs(…).");
    std::string kind = call["function"].as_string();
    Move move;
    move.name = name;
    move.prefix = kinds.at(kind).first;
    move.code = kinds.at(kind).second;
    const std::string &p = move.prefix;
    // an unadjusted move is biased by any error in the gradient, so it refuses
    // gradients by finite differences (dev/plan.md 3.10; the model section is
    // lowered before the algorithm sections)
    if ((p == "unadjusted") && !this->finite_difference_gradients.empty())
      this->error(call, "unadjusted moves need exact gradients, but the gradient of " + this->finite_difference_gradients[0] +
                        " is computed by finite differences (gradient = autodiff); write the gradient, or use metropolis_hastings.");

    Arguments arguments = this->split_arguments(call);
    this->allow_only(call, arguments, {"proposal", "log", "factors", "cut_factors", "adapt", "smc_adapt", "transform"}, 1);
    RecipeValue proposal = !arguments.positional.empty() ? arguments.positional[0]
                         : (arguments.has("proposal") ? arguments.named["proposal"] : RecipeValue());
    if (proposal.is_null())
      this->error(call, kind + ": the proposal is missing.");

    RecipeValue entry = RecipeValue::list();
    std::string variable;
    // (R2a) the proposal's own variable, which its adaptors tune, when it is
    // not the moved model variable (a subspace's coordinates)
    std::string tuned_variable;
    BuiltinRole role = (p == "m") ? BuiltinRole::MProposal : (p == "mh") ? BuiltinRole::MHProposal
                     : (p == "imh") ? BuiltinRole::IMHProposal : BuiltinRole::UnadjustedProposal;
    if ((kind_of(proposal) == "call") && (proposal["function"].as_string() == "choose") && proposal["namespace"].as_string().empty())
    {
      // choose([q_1, ..., q_K], cost = [...], change = 0.1, smc_adapt = [...])
      // (dev/plan.md 3.19 stage S4, C224): each particle in SMC moves with one
      // of the proposals, the choice tuned from the particles' jumps
      if (p != "mh")
        this->error(proposal, "choose([...]) goes in metropolis_hastings(…).");
      if (arguments.has("smc_adapt"))
        this->error(arguments.named["smc_adapt"], "with choose, give each proposal's smc_adapt inside it: "
                    "choose([...], smc_adapt = [esjd(…), none, …]).");
      if (arguments.has("adapt"))
        this->error(arguments.named["adapt"], "choose's proposals are tuned from the SMC particles (smc_adapt inside choose), not along the chain.");
      Arguments choice = this->split_arguments(proposal);
      this->allow_only(proposal, choice, {"cost", "change", "smc_adapt"}, 1);
      if (choice.positional.empty() || (kind_of(choice.positional[0]) != "vector"))
        this->error(proposal, "choose takes a list of proposals: choose([norm_rw(theta, 1), hmc(theta, step = 0.1, steps = 10)]).");
      const RecipeValue &items = choice.positional[0]["elements"];
      if (items.size() < 2)
        this->error(proposal, "choose needs at least two proposals.");
      RecipeValue components = RecipeValue::list();
      for (size_t k = 0; k < items.size(); ++k)
      {
        const RecipeValue &item = items[k];
        if ((kind_of(item) != "call") || this->is_function_value(item))
          this->error(item, "choose's proposals are built-in proposals (norm_rw, langevin, hmc, …).");
        std::string type = this->builtin_name(item);
        if ((type == "choose") || (type == "nuts") || (type == "slice") || (type == "normal_block"))
          this->error(item, "choose's proposals are built-in proposals of metropolis_hastings (norm_rw, langevin, hmc, …).");
        if (!role_exists(type, BuiltinRole::MHProposal))
          find_builtin(type, BuiltinRole::MHProposal);
        RecipeValue node = this->builtin_node(item, true, "", true);
        std::string moved = node["variables"].as_string();
        if (variable.empty())
          variable = moved;
        else if (moved != variable)
          this->error(item, "choose's proposals move the same variables.");
        components.push_back(node, "");
      }
      RecipeValue node = RecipeValue::list();
      node.push_back(RecipeValue("choose"), "type");
      node.push_back(RecipeValue(variable), "variables");
      node.push_back(components, "components");
      if (choice.has("smc_adapt"))
      {
        const RecipeValue &list = choice.named["smc_adapt"];
        if ((kind_of(list) != "vector") || (list["elements"].size() != items.size()))
          this->error(list, "choose's smc_adapt lists one adaptor per proposal (none for a proposal without one).");
        RecipeValue adaptors = RecipeValue::list();
        for (size_t k = 0; k < list["elements"].size(); ++k)
        {
          const RecipeValue &item = list["elements"][k];
          if ((kind_of(item) == "name") && (item["name"].as_string() == "none"))
            adaptors.push_back(RecipeValue::list(), "");
          else
            adaptors.push_back(this->builtin_node(item, true, variable), "");
        }
        node.push_back(adaptors, "component_smc_adaptors");
      }
      if (choice.has("cost"))
      {
        arma::mat cost;
        if (!this->numeric(choice.named["cost"], cost) || (cost.n_elem != items.size()) || !(cost.min() > 0.0))
          this->error(choice.named["cost"], "choose's cost lists a positive number per proposal.");
        node.push_back(RecipeValue(std::vector<double>(cost.begin(), cost.end())), "cost");
      }
      if (choice.has("change"))
      {
        double change;
        if (!this->compile_time_number(choice.named["change"], change) || !(change >= 0.0) || !(change <= 1.0))
          this->error(choice.named["change"], "choose's change is a probability.");
        node.push_back(RecipeValue(change), "change");
      }
      entry.push_back(node, p + "_proposal");
      RecipeValue transform = this->move_transform(arguments.has("transform") ? &arguments.named["transform"] : NULL,
                                                   variable, false);
      if (!transform.is_null())
        entry.push_back(transform, "transform");
    }
    else if ((kind_of(proposal) == "call") && (proposal["function"].as_string() == "prior") &&
             proposal["namespace"].as_string().empty() && this->split_arguments(proposal).has("subspace"))
    {
      // (R2a) prior(theta, subspace = s.inactive): the block drawn from
      // theta's prior given the other block: pCN with rho = 0
      if (p != "mh")
        this->error(proposal, "prior(theta, subspace = …) goes in metropolis_hastings(…): it draws the block given the other one.");
      RecipeValue moved_call = proposal;
      std::string subspace, block;
      if (this->take_subspace_argument(moved_call, subspace, block, kind + ": prior"))
      {
        Arguments inner = this->split_arguments(moved_call);
        this->allow_only(moved_call, inner, {}, 1);
        if ((inner.positional.size() != 1) || (kind_of(inner.positional[0]) != "name") ||
            (inner.positional[0]["name"].as_string() != this->section_subspaces[subspace].variable))
          this->error(proposal, kind + ": prior(theta, subspace = " + subspace + "." + block + ") draws a block of " +
                                this->section_subspaces[subspace].variable + ", the variable of subspace " + subspace + ".");
        if (!this->section_subspaces[subspace].gaussian)
          this->error(proposal, kind + ": prior(theta, subspace = …) needs theta's prior to be a Gaussian known when compiling (theta ~ mvnorm(m, S), "
                                "or for (j in 1:d) theta[j] ~ norm(m, s)).");
        if (arguments.has("transform") || arguments.has("log"))
          this->error(proposal, kind + ": prior(theta, subspace = …) has no transform or log.");
        RecipeValue node = this->builtin_node(this->parsed_call("pcn(" + subspace_variable(subspace, block) + ", 0, 1, 0)"), true, "", true);
        variable = this->section_subspaces[subspace].variable;
        tuned_variable = node["variables"].as_string();
        entry.push_back(node, p + "_proposal");
        RecipeValue on = RecipeValue::list();
        on.push_back(RecipeValue(subspace), "name");
        on.push_back(RecipeValue(block), "block");
        on.push_back(RecipeValue(true), "prior_moments");
        entry.push_back(on, "subspace");
      }
    }
    else if ((kind_of(proposal) == "call") && (proposal["function"].as_string() == "prior") &&
             proposal["namespace"].as_string().empty())
    {
      // prior(u) (dev/algorithms/active-subspaces.md AS2b): u drawn from its
      // own statements given the other variables (the latent simulator of
      // C324/C356), its own log density the proposal's. The ratio is then
      // that of the other factors reading u: for the inactive variables of an
      // active subspace, the likelihood ratio (AS-MwG's independence move).
      if (p != "mh")
        this->error(proposal, "prior(u) goes in metropolis_hastings(…): it is not symmetric, and it draws u given the other variables.");
      Arguments prior_arguments = this->split_arguments(proposal);
      this->allow_only(proposal, prior_arguments, {}, 1);
      if ((prior_arguments.positional.size() != 1) || (kind_of(prior_arguments.positional[0]) != "name"))
        this->error(proposal, "prior(u) names the variable it draws: prior(i).");
      if (arguments.has("transform"))
        this->error(arguments.named["transform"], kind + ": prior(u) draws u from its distribution, on its own scale.");
      if (arguments.has("log"))
        this->error(arguments.named["log"], kind + ": prior(u) has its log density already (u's statements).");
      variable = prior_arguments.positional[0]["name"].as_string();
      const std::string who = "prior(" + variable + ")";
      std::string simulator = this->latent_simulator(proposal, variable, who, true, true);
      const std::string simulate_name = "ilike_prior_proposal_simulate_" + variable;
      const std::string log_name = "ilike_prior_proposal_log_" + variable;
      if (!this->prior_proposals.count(variable))
      {
        this->deferred_function_code +=
          // (the simulator writes u into its copy of the parameters, and copies
          // share their matrices: given leaves u out, as LatentCandidates does,
          // so that the draw does not overwrite the current state's u)
          "Parameters " + simulate_name + "(RandomNumberGenerator &rng, const Parameters &parameters)\n{\n"
          "  Parameters given;\n"
          "  for (auto v = parameters.vector_begin(); v != parameters.vector_end(); ++v)\n"
          "    if (v->first != \"" + variable + "\")\n"
          "      given.overwrite_variable(v->first, *v->second.first);\n"
          "  for (auto v = parameters.any_begin(); v != parameters.any_end(); ++v)\n"
          "    if (v->first != \"" + variable + "\")\n"
          "      given(v->first) = *v->second.first;\n"
          "  return " + simulator + "(rng, given);\n}\n\n"
          "double " + log_name + "(const Parameters &proposed_parameters, const Parameters &parameters)\n{\n"
          "  return arma::accu(ilike_latent_log_own_" + variable + "(proposed_parameters));\n}\n\n";
        this->prior_proposals.insert(variable);
      }
      entry.push_back(this->placeholder(simulate_name, "simulate_mh_proposal"), "simulate_mh_proposal");
      entry.push_back(this->placeholder(log_name, "evaluate_log_mh_proposal"), "evaluate_log_mh_proposal");
    }
    else if (kind_of(proposal) == "call" && proposal["function"].as_string() != "density" && !this->is_function_value(proposal))
    {
      std::string type = this->builtin_name(proposal);
      if ((type == "nuts") && !this->lowering_nuts)
        this->error(proposal, "nuts is a move of its own, not a proposal: move m = nuts(x, step = …).");
      if ((type == "slice") && !this->lowering_nuts)
        this->error(proposal, "slice is a move of its own, not a proposal: move m = slice(x, lower = …, upper = …).");
      if (((type == "normal_block") || (type == "dirichlet_block") || (type == "normal_invgamma_block")) && !this->lowering_gibbs_block)
        this->error(proposal, type + " is not a proposal to write: write move m = gibbs(…).");
      if (!role_exists(type, role))
        // the registry's message: what it is, and where it may be used
        find_builtin(type, role);
      // (R2a) subspace = s.active | s.inactive: the proposal moves the
      // block's coordinates, a variable on its scale
      RecipeValue moved_call = proposal;
      std::string subspace, block;
      bool on_subspace = this->take_subspace_argument(moved_call, subspace, block, kind + ": " + type);
      if (on_subspace)
      {
        Arguments inner = this->split_arguments(moved_call);
        if (inner.positional.empty() || (kind_of(inner.positional[0]) != "name") ||
            (inner.positional[0]["name"].as_string() != this->section_subspaces[subspace].variable))
          this->error(proposal, kind + ": " + type + "(…, subspace = " + subspace + "." + block + ") moves " +
                                this->section_subspaces[subspace].variable + ", the variable of subspace " + subspace + ".");
        if (arguments.has("transform"))
          this->error(arguments.named["transform"], kind + ": a move on a subspace moves on the subspace's coordinates; transform is not available.");
        if (p == "imh")
          this->error(proposal, kind + ": an independent proposal does not move on a subspace.");
        const std::string coordinates = subspace_variable(subspace, block);
        if (type == "pcn")
        {
          // its mean and covariance: theta's prior given the other block
          if (inner.positional.size() > 2 || inner.has("mean") || inner.has("cov"))
            this->error(proposal, kind + ": pcn(theta, rho = r, subspace = …) takes its mean and covariance from theta's prior given the other block.");
          if (!this->section_subspaces[subspace].gaussian)
            this->error(proposal, kind + ": pcn on a subspace needs theta's prior to be a Gaussian known when compiling (theta ~ mvnorm(m, S), "
                                  "or for (j in 1:d) theta[j] ~ norm(m, s)).");
          std::string rho = "0.5";
          if (inner.positional.size() == 2)
            this->error(proposal, kind + ": pcn(theta, rho = r, subspace = …): give rho by name.");
          RecipeValue rho_value = inner.has("rho") ? inner.named["rho"] : RecipeValue();
          moved_call = this->parsed_call("pcn(" + coordinates + ", 0, 1, 0.5)");
          if (!rho_value.is_null())
            replace_argument(moved_call, 3, rho_value);
        }
        else
        {
          // the block's variable in place of theta
          RecipeValue first = moved_call["arguments"][0];
          first.set("name", RecipeValue(coordinates));
          replace_argument(moved_call, 0, first);
        }
      }
      RecipeValue node = this->builtin_node(moved_call, true, "", true);
      variable = on_subspace ? this->section_subspaces[subspace].variable : node["variables"].as_string();
      if (on_subspace)
        tuned_variable = node["variables"].as_string();
      entry.push_back(node, p + "_proposal");
      if (on_subspace)
      {
        RecipeValue on = RecipeValue::list();
        on.push_back(RecipeValue(subspace), "name");
        on.push_back(RecipeValue(block), "block");
        on.push_back(RecipeValue(type == "pcn"), "prior_moments");
        entry.push_back(on, "subspace");
      }
      // the scale it moves on (C209): auto by default for hmc
      if (on_subspace) {}
      else if (p != "imh")
      {
        RecipeValue transform = this->move_transform(arguments.has("transform") ? &arguments.named["transform"] : NULL,
                                                     variable, (type == "hmc") || (type == "nuts"));
        if (!transform.is_null())
          entry.push_back(transform, "transform");
      }
      else if (arguments.has("transform"))
        this->error(arguments.named["transform"], kind + ": an independent proposal does not move on a transformed scale.");
      if (arguments.has("log"))
        this->error(arguments.named["log"], kind + ": log goes with a proposal written by the user.");
    }
    else
    {
      if (arguments.has("transform"))
        this->error(arguments.named["transform"], kind + ": transform goes with a built-in proposal "
                    "(a proposal written by the user moves on the scale it chooses).");
      RecipeValue simulate, log;
      if (this->is_function_value(proposal))
      {
        simulate = proposal;
        if (arguments.has("log")) log = arguments.named["log"];
      }
      else if (kind_of(proposal) == "call")
      {
        Arguments density = this->split_arguments(proposal);
        this->allow_only(proposal, density, {"simulate", "log"}, 0);
        if (density.has("simulate")) simulate = density.named["simulate"];
        if (density.has("log")) log = density.named["log"];
      }
      if (simulate.is_null())
        this->error(proposal, kind + ": the proposal is a built-in (e.g. norm_rw(theta, 1)) or a function (cpp::f).");
      entry.push_back(this->function_placeholder(simulate, "simulate_" + p + "_proposal", "the proposal"),
                      "simulate_" + p + "_proposal");
      bool needs_log = (p == "mh" || p == "imh");
      if (needs_log && log.is_null())
        this->error(call, kind + ": a proposal written by the user needs its log density (log = cpp::g).");
      if (!needs_log && !log.is_null())
        this->error(log, kind + ": no log density is needed (the proposal is " + (p == "m" ? "symmetric" : "not corrected") + ").");
      if (!log.is_null())
        entry.push_back(this->function_placeholder(log, "evaluate_log_" + p + "_proposal", "log"),
                        "evaluate_log_" + p + "_proposal");
    }

    if (arguments.has("factors"))
      entry.push_back(this->placeholder(this->generate_factor_index(arguments.named["factors"]), p + "_factor_index"),
                      p + "_factor_index");
    else
    {
      // (I4b) a move on known variables evaluates only the factors that may
      // read them: those from model statements reading one of them, and every
      // other factor (what it reads is not known)
      std::vector<size_t> numbers = this->automatic_factor_index(variable);
      if (!numbers.empty())
        entry.push_back(this->placeholder(this->generate_factor_index_numbers(numbers), p + "_factor_index"),
                        p + "_factor_index");
    }
    if (arguments.has("cut_factors"))
      entry.push_back(this->placeholder(this->generate_factor_index(arguments.named["cut_factors"]), p + "_cut_factor_index"),
                      p + "_cut_factor_index");
    if (arguments.has("adapt"))
    {
      if (p != "m" && p != "mh")
        this->error(arguments.named["adapt"], kind + ": adaptation is available for metropolis and metropolis_hastings moves.");
      this->lower_adaptor(arguments.named["adapt"], p, tuned_variable.empty() ? variable : tuned_variable, entry);
    }
    if (arguments.has("smc_adapt"))
    {
      const RecipeValue &adaptor = arguments.named["smc_adapt"];
      const std::string adaptor_variable = tuned_variable.empty() ? variable : tuned_variable;
      if (adaptor_variable.empty())
        this->error(adaptor, kind + ": smc_adapt needs a built-in proposal (it sets its covariance).");
      if (this->lowering_nuts)
      {
        // (pretune chooses a number of leapfrog steps, which nuts does not have, C223)
        std::vector<RecipeValue> items;
        if (kind_of(adaptor) == "vector")
          for (size_t k = 0; k < adaptor["elements"].size(); ++k)
            items.push_back(adaptor["elements"][k]);
        else
          items.push_back(adaptor);
        for (const RecipeValue &item : items)
          if ((kind_of(item) == "call") && (this->builtin_name(item) == "pretune"))
            this->error(item, "pretune tunes hmc's step and number of steps; for nuts, use smc_adapt = esjd(step = [lower, upper]).");
      }
      if (kind_of(adaptor) == "vector")
      {
        // several, applied in order: smc_adapt = [gaussian(2.38), esjd(…)] (C211)
        RecipeValue list = RecipeValue::list();
        for (size_t k = 0; k < adaptor["elements"].size(); ++k)
          list.push_back(this->builtin_node(adaptor["elements"][k], true, adaptor_variable));
        entry.push_back(list, "smc_adaptor");
      }
      else
        entry.push_back(this->builtin_node(adaptor, true, adaptor_variable), "smc_adaptor");
    }
    move.entry = entry;
    return move;
  }

  // adapt = scaled_am(…) (its variable defaults to the proposal's),
  // acceptance_rate(parameter, …), cpp::f, or averaged(cpp::f)
  // --- when to stop adapting (until = …, dev/plan.md 3.18 item 10) ------------

  // a number in a criterion (constants by their values when compiling)
  double criterion_number(const RecipeValue &expression, const std::string &what)
  {
    std::map<std::string, double> constants;
    for (const std::string &constant : this->constant_names)
    {
      double value;
      if (this->constant_number(constant, value))
        constants[constant] = value;
    }
    arma::mat number;
    if (!this->numeric(substitute(expression, constants), number) || (number.n_elem != 1))
      this->error(expression, what + " is a number.");
    return number(0);
  }

  // until = criterion, as the recipe's node
  RecipeValue adaptation_criterion(const RecipeValue &expression)
  {
    static const std::string forms = "iterations(n), stable(tolerance, window, watch, change), acceptance(tolerance, window), "
                                     "all(…) or any(…)";
    if (kind_of(expression) != "call")
      this->error(expression, "until is a criterion: " + forms + ".");
    std::string f = expression["function"].as_string();
    Arguments arguments = this->split_arguments(expression);
    RecipeValue node = RecipeValue::list();
    node.push_back(RecipeValue(f), "criterion");
    auto argument = [&](size_t position, const std::string &name) -> RecipeValue {
      if (arguments.has(name))
        return arguments.named[name];
      return (position < arguments.positional.size()) ? arguments.positional[position] : RecipeValue();
    };
    if (f == "iterations")
    {
      this->allow_only(expression, arguments, {"n"}, 1);
      RecipeValue n = argument(0, "n");
      if (n.is_null())
        this->error(expression, "iterations(n): the number of adaptation steps is missing.");
      double value = this->criterion_number(n, "iterations(n): n");
      if ((value < 1) || (value != std::floor(value)))
        this->error(n, "iterations(n): n is a whole number from 1.");
      node.push_back(RecipeValue(value), "n");
      return node;
    }
    if ((f == "stable") || (f == "acceptance"))
    {
      bool stable = (f == "stable");
      if (stable)
        this->allow_only(expression, arguments, {"tolerance", "window", "watch", "change"}, 2);
      else
        this->allow_only(expression, arguments, {"tolerance", "window"}, 2);
      // defaults: placeholders to be set from tests (dev/plan.md 3.18)
      RecipeValue tolerance = argument(0, "tolerance"), window = argument(1, "window");
      double tolerance_value = tolerance.is_null() ? (stable ? 0.01 : 0.05) : this->criterion_number(tolerance, f + ": tolerance");
      double window_value = window.is_null() ? 100.0 : this->criterion_number(window, f + ": window");
      if (!(tolerance_value >= 0.0))
        this->error(tolerance, f + ": the tolerance is at least 0.");
      if ((window_value < 1) || (window_value != std::floor(window_value)))
        this->error(window.is_null() ? expression : window, f + ": the window is a whole number from 1.");
      node.push_back(RecipeValue(tolerance_value), "tolerance");
      node.push_back(RecipeValue(window_value), "window");
      if (stable && arguments.has("watch"))
      {
        static const std::set<std::string> watchable = {"default", "scale", "covariance", "covariance_elements", "mean",
                                                        "component_scales"};
        const RecipeValue &watch = arguments.named["watch"];
        std::vector<std::string> names;
        auto one = [&](const RecipeValue &e) {
          if ((kind_of(e) != "name") || !watchable.count(e["name"].as_string()))
            this->error(e, "stable: watch is default, scale, covariance, covariance_elements, mean or component_scales, "
                        "or a list of these.");
          names.push_back(e["name"].as_string());
        };
        if (kind_of(watch) == "vector")
          for (size_t k = 0; k < watch["elements"].size(); ++k)
            one(watch["elements"][k]);
        else
          one(watch);
        node.push_back(RecipeValue(names), "watch");
      }
      if (stable && arguments.has("change"))
      {
        const RecipeValue &change = arguments.named["change"];
        if ((kind_of(change) != "name") || ((change["name"].as_string() != "relative") && (change["name"].as_string() != "absolute")))
          this->error(change, "stable: change is relative or absolute.");
        node.push_back(RecipeValue(change["name"].as_string()), "change");
      }
      return node;
    }
    if ((f == "all") || (f == "any"))
    {
      this->allow_only(expression, arguments, {}, 1000);
      if (arguments.positional.empty())
        this->error(expression, f + "(…) holds one or more criteria.");
      RecipeValue items = RecipeValue::list();
      for (const RecipeValue &item : arguments.positional)
        items.push_back(this->adaptation_criterion(item));
      node.push_back(items, "items");
      return node;
    }
    this->error(expression, "until is a criterion: " + forms + ".");
  }

  // the adaptor's call without until = (lowered separately into `until`)
  RecipeValue without_until(const RecipeValue &adaptor, RecipeValue &until)
  {
    if ((kind_of(adaptor) != "call") || !adaptor.contains("arguments"))
      return adaptor;
    const RecipeValue &arguments = adaptor["arguments"];
    std::vector<std::string> keys = arguments.names();
    RecipeValue kept = RecipeValue::list();
    for (size_t i = 0; i < arguments.size(); ++i)
    {
      std::string key = (i < keys.size()) ? keys[i] : "";
      if (key == "until")
        until = this->adaptation_criterion(arguments[i]);
      else
        kept.push_back(arguments[i], key);
    }
    if (until.is_null())
      return adaptor;
    // a new node (values share their nodes: the original is not changed)
    RecipeValue call = RecipeValue::list();
    std::vector<std::string> fields = adaptor.names();
    for (size_t i = 0; i < adaptor.size(); ++i)
      call.push_back((fields[i] == "arguments") ? kept : adaptor[i], fields[i]);
    return call;
  }

  void lower_adaptor(const RecipeValue &adaptor_with_until, const std::string &p, const std::string &variable, RecipeValue &entry)
  {
    RecipeValue until;
    RecipeValue adaptor = this->without_until(adaptor_with_until, until);
    if (until.is_null() && (kind_of(adaptor) == "call") && (this->builtin_name(adaptor) == "dual_averaging"))
      this->error(adaptor_with_until, "dual_averaging needs until = criterion (e.g. dual_averaging(until = iterations(1000))): "
                  "its iterates do not settle, so the step is fixed at their average when adaptation stops; "
                  "to adapt throughout the run, use scale().");
    if (!until.is_null())
    {
      if (this->builtin_name(adaptor) == "averaged")
        this->error(adaptor_with_until, "until goes with a built-in adaptor (e.g. scaled_am(until = iterations(1000))).");
      entry.push_back(until, p + "_adaptor_until");
    }
    if (this->is_function_reference(adaptor))
    {
      entry.push_back(this->function_placeholder(adaptor, "adapt_" + p + "_proposal", "the adaptation"),
                      "adapt_" + p + "_proposal");
      return;
    }
    if (kind_of(adaptor) != "call")
      this->error(adaptor, "adapt is a built-in adaptor (e.g. scaled_am()) or a function (cpp::f).");
    std::string type = this->builtin_name(adaptor);
    if (type == "averaged" && adaptor["arguments"].size() == 0)
    {
      // averaged() alone: refused by the engine, which says it goes with a
      // user's adaptation function (as the old format)
      RecipeValue node = RecipeValue::list();
      node.push_back(RecipeValue("averaged"), "type");
      node.push_back(RecipeValue(""), "variables");
      node.push_back(RecipeValue::list(), "parameters");
      entry.push_back(node, p + "_adaptor");
      return;
    }
    if (type == "averaged")
    {
      Arguments arguments = this->split_arguments(adaptor);
      if (arguments.positional.size() != 1 || !arguments.named.empty() || !this->is_function_reference(arguments.positional[0]))
        this->error(adaptor, "averaged(cpp::f): averaging of a user's adaptation function.");
      entry.push_back(this->function_placeholder(arguments.positional[0], "adapt_" + p + "_proposal", "the adaptation"),
                      "adapt_" + p + "_proposal");
      RecipeValue node = RecipeValue::list();
      node.push_back(RecipeValue("averaged"), "type");
      node.push_back(RecipeValue(""), "variables");
      node.push_back(RecipeValue::list(), "parameters");
      entry.push_back(node, p + "_adaptor");
      return;
    }
    const Builtin &builtin = find_builtin(type, BuiltinRole::MCMCAdaptor);
    bool first_is_variable = !builtin.arguments.empty() && builtin.arguments[0].name == "variable";
    Arguments arguments = this->split_arguments(adaptor);
    if (first_is_variable && !arguments.has("variable"))
    {
      if (variable.empty())
        this->error(adaptor, type + ": give the variable (variable = …), since the proposal is written by the user.");
      entry.push_back(this->builtin_node(adaptor, true, variable), p + "_adaptor");
    }
    else
      entry.push_back(this->builtin_node(adaptor, true), p + "_adaptor");
  }

  void algorithm_section(const RecipeValue &section)
  {
    this->exchange_estimated_parameters.clear();
    this->estimated_parameters_moved_otherwise.clear();
    std::string name = section["name"].as_string();
    if (name.empty())
      name = "main";
    if (this->algorithms.contains(name))
      this->error(section, "algorithm " + name + " is defined more than once.");
    this->algorithms.push_back(this->build_algorithm(section), name);
  }

  // an algorithm section's entry (its moves, methods and run-time settings);
  // also the inner algorithm of integrate u with smc(…) (dev/plan.md 3.21, (c1))
  RecipeValue build_algorithm(const RecipeValue &section)
  {
    std::vector<Move> moves;
    std::vector<std::string> sweep;
    bool has_sweep = false;
    RecipeValue methods = RecipeValue::list();
    RecipeValue is_proposals = RecipeValue::list();
    RecipeValue transition_proposals = RecipeValue::list();
    RecipeValue settings = RecipeValue::list();
    RecipeValue mfds_transform;
    RecipeValue algorithm_transform;

    auto method = [&](const std::string &key, const RecipeValue &node) {
      RecipeValue item = RecipeValue::list();
      item.push_back(node, key);
      methods.push_back(item);
    };

    const RecipeValue &statements = section["statements"];
    // (dev/algorithms/active-subspaces.md R2a) the section's subspaces first:
    // the moves read them, wherever they are declared
    this->section_subspaces.clear();
    RecipeValue subspaces = RecipeValue::list();
    RecipeValue transformations = RecipeValue::list();
    for (size_t i = 0; i < statements.size(); ++i)
      if (statements[i].contains("keyword") && (statements[i]["keyword"].as_string() == "subspace"))
      {
        if (statements[i]["operator"].as_string() != "=")
          this->error(statements[i], "subspace s = active_subspace(theta, …).");
        subspaces.push_back(this->lower_subspace(statements[i], statements[i]["target"]["name"].as_string(), statements[i]["value"]));
      }
    for (size_t i = 0; i < statements.size(); ++i)
    {
      const RecipeValue &statement = statements[i];
      if (statement.contains("keyword") && (statement["keyword"].as_string() == "subspace"))
        continue;
      if (statement.contains("keyword") && statement["keyword"].as_string() == "for")
      {
        // a scan of moves on elements (I4c)
        Move move = this->element_move_loop(statement);
        for (const Move &m : moves)
          if (m.name == move.name)
            this->error(statement, "move " + move.name + " is defined more than once.");
        {
          // (the one move the loops hold)
          const RecipeValue *inside = &statement;
          while (inside->contains("keyword") && ((*inside)["keyword"].as_string() == "for") && ((*inside)["body"].size() == 1))
            inside = &(*inside)["body"][0];
          if (inside->contains("value"))
            this->moved_variables((*inside)["value"], move.moved);
        }
        moves.push_back(move);
        continue;
      }
      std::string keyword = statement["keyword"].as_string();
      std::string target = statement["target"]["name"].as_string();
      const RecipeValue &value = statement["value"];
      if (statement["operator"].as_string() != "=")
        this->error(statement, "an algorithm holds settings (name = …) and moves (move name = …).");

      if (keyword == "move" || (keyword.empty() && target == "move"))
      {
        std::string move_name = (keyword == "move") ? target : "move" + std::to_string(moves.size() + 1);
        for (const Move &m : moves)
          if (m.name == move_name)
            this->error(statement, "move " + move_name + " is defined more than once.");
        if ((kind_of(value) == "call") && (value["function"].as_string() == "gibbs"))
          // gibbs(mu) on a scalar, as a move on its one element (C206)
          moves.push_back(this->element_move_loop(statement));
        else
          moves.push_back(this->lower_move(statement, move_name, value));
        if (moves.back().moved.empty())
          this->moved_variables(value, moves.back().moved);
        continue;
      }
      if (!keyword.empty())
        this->error(statement, "unknown kind of statement \"" + keyword + "\" in an algorithm (moves are \"move name = …\").");

      if (target == "sweep")
      {
        if (kind_of(value) != "call" || value["function"].as_string() != "deterministic")
          this->error(value, "sweep = deterministic(m1, m2, …): the moves in order.");
        const RecipeValue &arguments = value["arguments"];
        for (size_t k = 0; k < arguments.size(); ++k)
        {
          if (kind_of(arguments[k]) != "name")
            this->error(arguments[k], "sweep: the names of moves are needed.");
          sweep.push_back(arguments[k]["name"].as_string());
        }
        has_sweep = true;
      }
      else if (target == "termination")
      {
        std::string type = this->builtin_name(value);
        if (role_exists(type, BuiltinRole::MCMCTermination))
          method("mcmc_termination", this->builtin_node(value, false));
        else if (role_exists(type, BuiltinRole::SMCTermination))
          method("smc_termination", this->builtin_node(value, false));
        else
          find_builtin(type, BuiltinRole::MCMCTermination);
      }
      else if (target == "sequence")
      {
        // factors = [names]: the factors' numbers, as the engine reads them
        RecipeValue call = value;
        RecipeValue factor_numbers_value;
        if (kind_of(call) == "call")
        {
          const RecipeValue &arguments = call["arguments"];
          std::vector<std::string> keys = arguments.names();
          RecipeValue kept = RecipeValue::list();
          for (size_t k = 0; k < arguments.size(); ++k)
          {
            if (k < keys.size() && keys[k] == "factors")
              factor_numbers_value = this->factor_numbers_of(arguments[k]);
            else
              kept.push_back(arguments[k], k < keys.size() ? keys[k] : "");
          }
          call.set("arguments", kept);
        }
        RecipeValue node = this->builtin_node(call, true);
        if (!factor_numbers_value.is_null())
        {
          RecipeValue parameters = node["parameters"];
          parameters.push_back(factor_numbers_value, "factors");
          node.set("parameters", parameters);
        }
        // as the SMC sequence and as the EnK sequence (EnKI refuses the types
        // it cannot use when it reads it)
        method("smc_sequence", node);
        method("enk_sequence", node);
      }
      else if (target == "target")
        method("adaptive_target", this->builtin_node(value, false));
      else if (target == "resampling")
        method("adaptive_resampling", this->builtin_node(value, false));
      else if (target == "resampling_scheme")
        method("resampling_scheme", RecipeValue(this->resampling_scheme_argument(value, "resampling_scheme")));
      else if (target == "shifter")
        method("enk_shifter", this->builtin_node(value, false));
      else if (target == "weights")
      {
        // the probabilities of choosing each move: a function, or numbers
        arma::mat numbers;
        if (!this->is_function_value(value) && this->numeric(value, numbers))
        {
          std::string list;
          for (arma::uword k = 0; k < numbers.n_elem; ++k)
            list = list + (k ? ", " : "") + number_text(numbers(k));
          std::string function = "ilike_generated_weights_" + std::to_string(++this->generated_count);
          this->generated_code += "NumericVector " + function + "()\n{\n  return NumericVector::create(" + list + ");\n}\n\n";
          method("mcmc_weights", this->placeholder(function, "mcmc_weights"));
        }
        else
          method("mcmc_weights", this->function_placeholder(value, "mcmc_weights", "weights"));
      }
      else if ((target == "transform") && !this->is_function_reference(value))
      {
        // the built-in transforms for the whole algorithm (IENKI, C209):
        // auto (every parameter with a support in the model statements), none,
        // or a list [log(x), logit(p, a, b), …] of any parameters
        if (!algorithm_transform.is_null() || !mfds_transform.is_null())
          this->error(statement, "\"transform\" is set more than once.");
        std::string parameters;
        for (const std::string &name : this->model_parameter_names())
          parameters = parameters + (parameters.empty() ? "" : ";") + name;
        algorithm_transform = this->move_transform(&value, parameters, false);
        if (algorithm_transform.is_null())
          algorithm_transform = RecipeValue::list(); // (none, or nothing to transform)
      }
      else if (target == "transform")
      {
        // MFDS: the map from the Gaussian scale the ensemble moves on to the
        // model's parameters, under the same names (dev/plan.md 3.16); the
        // variables it does not give keep their values
        if (value["namespace"].as_string() != "cpp")
          this->error(value, "transform is a C++ function (cpp::f) giving the model's parameters from the Gaussian scale.");
        std::string f = this->cpp_function(value, "transform");
        std::string wrapper = "ilike_mfds_transform_" + std::to_string(++this->generated_count);
        this->generated_code += "Parameters " + wrapper + "(const Parameters &u)\n{\n  Parameters theta = " + f +
                                "(u);\n  return theta.merge(u);\n}\n\n";
        mfds_transform = this->placeholder(wrapper, "mfds_transform");
      }
      else if (target == "transformation")
      {
        // (dev/algorithms/active-subspaces.md AS7) transformation =
        // reproject(T, s): adaptive AS-SMC's change of basis, a TSMC
        // transformation run at the start of each move stage and after the
        // initial particles
        if ((kind_of(value) != "call") || (value["function"].as_string() != "reproject") || !value["namespace"].as_string().empty())
          this->error(value, "transformation = reproject(T, s): the reprojection of the points T of integrate theta with is(…, as = T) "
                             "to the subspace s (the only transformation for now).");
        Arguments args = this->split_arguments(value);
        this->allow_only(value, args, {"order"}, 2);
        if ((args.positional.size() != 2) || (kind_of(args.positional[0]) != "name") || (kind_of(args.positional[1]) != "name"))
          this->error(value, "transformation = reproject(T, s): T the points variable, s a subspace of the algorithm.");
        // (AS10) order = before_weighting (the default: the SMC paper's
        // order, the reprojection on the previous target's particles before
        // the new weights, which use the new points) or after_weighting
        std::string order = "before_weighting";
        if (args.has("order"))
        {
          const RecipeValue &o = args.named["order"];
          if ((kind_of(o) != "name") || ((o["name"].as_string() != "before_weighting") && (o["name"].as_string() != "after_weighting")))
            this->error(o, "transformation = reproject(T, s, order = before_weighting | after_weighting): before_weighting (the default, the SMC "
                           "paper's order: the particles reprojected before the new target's weights, which then use the new points) or "
                           "after_weighting (the weights first, then the reprojection).");
          order = o["name"].as_string();
        }
        const std::string T = args.positional[0]["name"].as_string();
        const std::string sub = args.positional[1]["name"].as_string();
        if (!this->section_subspaces.count(sub))
          this->error(value, "transformation = reproject(" + T + ", " + sub + "): no subspace " + sub + " in this algorithm.");
        if ((this->section_subspaces[sub].variable != T) || !this->section_subspaces[sub].points)
          this->error(value, "transformation = reproject(" + T + ", " + sub + "): " + sub + " must be a subspace of " + T + ", the points of an "
                             "integrate theta with is(…, as = " + T + ") (subspace " + sub + " = active_subspace(" + T + ", …)).");
        if (!this->section_subspaces[sub].gaussian)
          this->error(value, "transformation = reproject(" + T + ", " + sub + "): theta's prior must be a Gaussian known when compiling.");
        RecipeValue item = RecipeValue::list();
        item.push_back(RecipeValue("reproject"), "type");
        item.push_back(RecipeValue(T), "variable");
        item.push_back(RecipeValue(sub), "subspace");
        item.push_back(RecipeValue(order), "order");
        transformations.push_back(item);
      }
      else if (target == "proposal")
        is_proposals.push_back(this->is_proposal(value));
      else if (target == "transition_proposal")
        transition_proposals.push_back(this->transition_proposal(value));
      else if (target == "likelihood")
      {
        // (IF5 (c), C422) likelihood = [obs1, obs2]: the factors whose
        // likelihood the ensemble Kalman update uses (EnKF and IENKI; the
        // engine's enk_likelihood_index, which the old format's block gave)
        std::vector<size_t> indices;
        for (double n : this->factor_numbers_of(value).as_doubles())
          indices.push_back(size_t(n));
        if (indices.empty())
          this->error(value, "likelihood = [obs1, obs2]: the factors whose likelihood the ensemble Kalman update uses.");
        method("enk_likelihood_index", this->placeholder(this->generate_factor_index_numbers(indices), "enk_likelihood_index"));
      }
      else if (target == "store")
      {
        // (IF4, C421) store = [theta, beta]: the variables written, by name
        std::vector<std::string> names;
        auto add = [&](const RecipeValue &e) {
          if ((kind_of(e) != "name") || !e["namespace"].as_string().empty())
            this->error(e, "store is a variable or a list of variables, e.g. store = [theta, beta].");
          names.push_back(e["name"].as_string());
        };
        if (kind_of(value) == "vector")
          for (size_t k = 0; k < value["elements"].size(); ++k)
            add(value["elements"][k]);
        else
          add(value);
        if (settings.contains(target))
          this->error(statement, "\"store\" is set more than once.");
        settings.push_back(RecipeValue(names), target);
      }
      else
      {
        // a run-time setting (particles = 1000, …), read by the R function
        // that runs the algorithm (dev/ilike-language.md 4.7)
        if (settings.contains(target))
          this->error(statement, "\"" + target + "\" is set more than once.");
        settings.push_back(this->value_of(value), target);
      }
    }

    // the order of the moves
    std::vector<const Move*> ordered;
    std::set<std::string> kernel_only;
    if (has_sweep)
    {
      std::set<std::string> used;
      for (const std::string &n : sweep)
      {
        const Move *found = nullptr;
        for (const Move &m : moves)
          if (m.name == n) found = &m;
        if (found == nullptr)
          this->error(section, "sweep: there is no move called " + n + ".");
        ordered.push_back(found);
        used.insert(n);
      }
      // (kernel-only moves, dev/algorithms/active-subspaces.md) a move named
      // in another's kernel may be left out of the sweep: it then runs only
      // as that kernel (it stays in the list, after the sweep's moves, since
      // the paths find their kernels by position)
      for (const Move &m : moves)
        if (!used.count(m.name))
        {
          bool kernel = false;
          for (const Move &other : moves)
            if (std::find(other.kernel_names.begin(), other.kernel_names.end(), m.name) != other.kernel_names.end())
              kernel = true;
          if (!kernel)
            this->error(section, "move " + m.name + " is not in the sweep (only a move named in another's kernel may be left out: "
                                 "it then runs only as that kernel).");
          if (m.entry.is_list() && (m.entry.contains("m_adaptor") || m.entry.contains("mh_adaptor") || m.entry.contains("adapt_m_proposal") ||
                                    m.entry.contains("adapt_mh_proposal")))
            this->error(section, "move " + m.name + " is left out of the sweep, so it runs only as a kernel, where moves do not adapt: "
                                 "remove its adapt = …, or put it in the sweep.");
          kernel_only.insert(m.name);
        }
      for (const Move &m : moves)
        if (kernel_only.count(m.name))
          ordered.push_back(&m);
    }
    else
      for (const Move &m : moves)
        ordered.push_back(&m);

    // (CS2b-4b) a conditional sampler's sequence parameter is fixed in the chain
    for (const Move *m : ordered)
      if (!m->sequence_variable.empty())
        for (const Move *other : ordered)
          if (other->moved.count(m->sequence_variable))
            this->error(section, "conditional_smc(…, sequence = parameter(" + m->sequence_variable + ", …)): move " + other->name +
                                 " changes " + m->sequence_variable + ", which must stay at the sequence's last value in the chain.");
    RecipeValue algorithm = RecipeValue::list();
    std::vector<double> order;
    std::map<std::string, RecipeValue> by_kind;
    // (U5a, stage A) a move's path settings: its kernel's moves as positions in
    // the cycle, and the kernel's own algorithm for the path's SMC
    std::function<RecipeValue(const Move*)> path_settings = [&](const Move *m) -> RecipeValue
    {
      // (U5a) the kernel's moves as positions in the cycle
      std::vector<double> positions;
      for (const std::string &kernel_name : m->kernel_names)
      {
        size_t position = ordered.size();
        for (size_t j = 0; j < ordered.size(); ++j)
          if (ordered[j]->name == kernel_name)
            position = j;
        const std::string function = (m->path_key == "conditional_path") ? "conditional_smc" : "annealed";
        if (position == ordered.size())
          this->error(section, function + "(…, kernel = " + kernel_name + "): there is no move called " + kernel_name + " in the algorithm.");
        if (kernel_name == m->name)
          this->error(section, function + "(…, kernel = " + kernel_name + "): the kernel is made of other moves (on the latent variables).");
        // (A2) a conditional sampler (conditional_smc(u, …, kernel = g) with u in the
        // model) is a reversible kernel, so it may be an annealed move's; other
        // moves with a path or sampler of their own may not be part of a kernel
        const bool conditional_in_annealed = (m->path_key == "annealed") && (ordered[position]->path_key == "conditional_path");
        if (!ordered[position]->annealed.is_null() && !conditional_in_annealed)
          this->error(section, function + "(…, kernel = " + kernel_name + "): a move with a path or sampler of its own (annealed, "
                               "a jump with bridges, or conditional_smc with a kernel other than in an annealed move's kernel) "
                               "cannot be part of another's kernel.");
        positions.push_back(double(position));
      }
      // (stage A) the kernel's own algorithm, for the path's SMC: its moves'
      // entries, in order (the SMC runs them as a symmetric scan); a kernel
      // move may not change the parameters the path moves
      std::vector<double> inner_order;
      std::map<std::string, RecipeValue> inner_by_kind;
      for (double position : positions)
      {
        const Move *k = ordered[size_t(position)];
        for (const std::string &v : k->moved)
          if (m->path_key == "conditional_path")
          {
            // (CS2b-4) the sampler's kernel moves only the move's variable
            if (!m->moved.count(v))
              this->error(section, "conditional_smc(" + *m->moved.begin() + ", …, kernel = " + k->name + "): move " + k->name +
                                   " changes " + v + "; the kernel's moves must change only " + *m->moved.begin() + ".");
          }
          else if (m->moved.count(v))
            this->error(section, (m->path_key == "path")
              ? "kernel = " + k->name + ": move " + k->name + " changes " + v + ", the model indicator the jump changes; "
                "the kernel's moves must be on other variables (the jump's variables, or others)."
              : "annealed(…, kernel = " + k->name + "): move " + k->name + " changes " + v +
                ", which the annealed move's proposal changes; the kernel's moves must be on other variables (the latent ones).");
        inner_order.push_back(k->code);
        std::string inner_key = k->prefix + "_proposal";
        if (!inner_by_kind.count(inner_key))
          inner_by_kind[inner_key] = RecipeValue::list();
        // (A2) a conditional sampler in an annealed move's kernel takes its own
        // sampler's settings with it (the path's SMC builds the move from them)
        if (k->annealed.is_null())
          inner_by_kind[inner_key].push_back(k->entry);
        else
        {
          RecipeValue with_path = k->entry;
          with_path.push_back(path_settings(k), k->path_key);
          inner_by_kind[inner_key].push_back(with_path);
        }
      }
      RecipeValue inner = RecipeValue::list();
      inner.push_back(RecipeValue(inner_order), "order_of_mcmc");
      for (const auto &kv : inner_by_kind)
        inner.push_back(kv.second, kv.first);
      RecipeValue annealed = m->annealed;
      annealed.push_back(inner, "inner");
      // (A2) and their positions in the cycle: the path runs the cycle's own moves
      annealed.push_back(RecipeValue(positions), "kernel");
      return annealed;
    };
    // (stage B) the algorithm's annealed jumps: the bridges' factors of each
    // are appended after the model's, in this order, both in the model and in
    // each jump's path (so the factors are numbered alike in both)
    RecipeValue jump_paths = RecipeValue::list();
    // (dev/algorithms/conditional-smc.md B4c) and each conditional_smc(u) on
    // u in the model: u's own density, appended after the jumps' factors
    RecipeValue conditional_own = RecipeValue::list();
    std::set<std::string> conditional_own_variables;
    // (C3) and the factors a conditional_smc(u, sequence = parameter(…))
    // weights again along its sequence: an estimate by importance sampling
    // among them keeps its points whole in the chain as in the sampler, so
    // that both draw its random numbers the same way (a replay from its seed
    // gives the same points on either side)
    std::set<double> rich_factors;
    for (const Move *m : ordered)
    {
      if (m->entry.is_list() && m->entry.contains("conditional_smc") && m->entry["conditional_smc"].contains("sequence_factors"))
        for (double n : static_cast<std::vector<double>>(m->entry["conditional_smc"]["sequence_factors"]))
          rich_factors.insert(n);
      // (C368, case B) and those an annealed move's path draws again at each
      // bridge: the factors reading the variables the move changes (an
      // estimate among them is replayed between the chain and the path)
      if (!m->annealed.is_null() && !m->moved.empty())
        for (size_t n = 1; n <= this->factor_entries.size(); ++n)
        {
          auto found = this->generated_factor_reads.find(n);
          if (found == this->generated_factor_reads.end())
            continue;
          for (const std::string &v : m->moved)
            if (found->second.count(v))
            {
              rich_factors.insert(double(n));
              break;
            }
        }
      if (m->entry.is_list() && m->entry.contains("conditional_smc") && m->entry["conditional_smc"].contains("log_own"))
      {
        const RecipeValue &settings = m->entry["conditional_smc"];
        const std::string u = settings["variable"].as_string();
        if (!conditional_own_variables.count(u))
        {
          conditional_own_variables.insert(u);
          RecipeValue own = RecipeValue::list();
          own.push_back(RecipeValue(u), "variable");
          own.push_back(settings["log_own"], "log_own");
          conditional_own.push_back(own);
        }
      }
    }
    for (const Move *m : ordered)
    {
      order.push_back(m->code);
      std::string key = m->prefix + "_proposal";
      if (!by_kind.count(key))
        by_kind[key] = RecipeValue::list();
      RecipeValue entry = m->entry;
      if (!m->annealed.is_null())
      {
        RecipeValue annealed = path_settings(m);
        if (m->path_key == "path")
        {
          const std::string kind = m->entry.contains("rj") ? "rj" : "birth_death";
          std::vector<double> numbers;
          for (size_t n : m->factor_numbers)
            numbers.push_back(double(n));
          RecipeValue spec = RecipeValue::list();
          spec.push_back(RecipeValue(kind), "kind");
          spec.push_back(m->entry[kind], "settings");
          spec.push_back(RecipeValue(numbers), "factors");
          annealed.push_back(RecipeValue(double(jump_paths.size())), "jump");
          jump_paths.push_back(spec);
        }
        entry.push_back(annealed, m->path_key);
      }
      by_kind[key].push_back(entry);
    }
    algorithm.push_back(order.empty() ? RecipeValue() : RecipeValue(order), "order_of_mcmc");
    if (!kernel_only.empty())
    {
      std::vector<double> positions;
      for (size_t k = 0; k < ordered.size(); ++k)
        if (kernel_only.count(ordered[k]->name))
          positions.push_back(double(k));
      algorithm.push_back(RecipeValue(positions), "kernel_only_moves");
    }
    if (jump_paths.size() > 0)
      algorithm.push_back(jump_paths, "jump_paths");
    if (conditional_own.size() > 0)
      algorithm.push_back(conditional_own, "conditional_own");
    if (!rich_factors.empty())
      algorithm.push_back(RecipeValue(std::vector<double>(rich_factors.begin(), rich_factors.end())), "ilike_rich_factors");
    for (const auto &kv : by_kind)
      algorithm.push_back(kv.second, kv.first);
    if (is_proposals.size() > 0)
      algorithm.push_back(is_proposals, "is_proposal");
    if (transition_proposals.size() > 0)
      algorithm.push_back(transition_proposals, "transition_proposal");
    if (methods.size() > 0)
      algorithm.push_back(methods, "method");
    if (!mfds_transform.is_null())
      algorithm.push_back(mfds_transform, "mfds_transform");
    if (!algorithm_transform.is_null() && (algorithm_transform.size() > 0))
      algorithm.push_back(algorithm_transform, "algorithm_transform");
    if (subspaces.size() > 0)
      algorithm.push_back(subspaces, "subspaces");
    // (AS7) the transformations, and the prior corrections of their points
    if (transformations.size() > 0)
    {
      algorithm.push_back(transformations, "transformations");
      algorithm.push_back(transformations, "subspace_points");
    }
    algorithm.push_back(settings, "settings");
    return algorithm;
  }

  // transition_proposal = density(simulate = cpp::f, log = cpp::g), or a
  // built-in random walk on a state variable
  RecipeValue transition_proposal(const RecipeValue &value)
  {
    RecipeValue entry = RecipeValue::list();
    if (kind_of(value) == "call" && value["function"].as_string() == "density")
    {
      Arguments arguments = this->split_arguments(value);
      this->allow_only(value, arguments, {"simulate", "log"}, 0);
      if (!arguments.has("simulate") || !arguments.has("log"))
        this->error(value, "a transition proposal needs density(simulate = cpp::f, log = cpp::g).");
      entry.push_back(this->function_placeholder(arguments.named["simulate"], "simulate_transition_proposal", "simulate"),
                      "simulate_transition_proposal");
      entry.push_back(this->function_placeholder(arguments.named["log"], "evaluate_log_transition_proposal", "log"),
                      "evaluate_log_transition_proposal");
      return entry;
    }
    if (kind_of(value) != "call")
      this->error(value, "a transition proposal is density(simulate = cpp::f, log = cpp::g) or a built-in random walk.");
    std::string type = this->builtin_name(value);
    if (!role_exists(type, BuiltinRole::TransitionProposal))
      find_builtin(type, BuiltinRole::TransitionProposal);
    entry.push_back(this->builtin_node(value, true), "transition_proposal");
    return entry;
  }

  // proposal = norm(theta, 0, 3), or density(simulate = cpp::f, log = cpp::g)
  RecipeValue is_proposal(const RecipeValue &value)
  {
    RecipeValue entry = RecipeValue::list();
    if (kind_of(value) == "call" && value["function"].as_string() == "density")
    {
      Arguments arguments = this->split_arguments(value);
      this->allow_only(value, arguments, {"simulate", "log"}, 0);
      if (!arguments.has("simulate") || !arguments.has("log"))
        this->error(value, "an importance proposal written by the user needs density(simulate = cpp::f, log = cpp::g).");
      entry.push_back(this->function_placeholder(arguments.named["simulate"], "simulate_is_proposal", "simulate"),
                      "simulate_is_proposal");
      entry.push_back(this->function_placeholder(arguments.named["log"], "evaluate_log_is_proposal", "log"),
                      "evaluate_log_is_proposal");
      return entry;
    }
    if (kind_of(value) != "call" || !role_exists(this->builtin_name(value), BuiltinRole::ISProposal))
      this->error(value, "proposal is a built-in distribution (e.g. norm(theta, 0, 3)) or density(simulate = cpp::f, log = cpp::g).");
    entry.push_back(this->builtin_node(value, true), "is_proposal");
    return entry;
  }

};

}

RecipeValue lower_ilike_language(const RecipeValue &trees, const RecipeValue &constant_values)
{
  Lowering lowering(trees);
  lowering.set_constant_values(constant_values);
  return lowering.run();
}

// The signature "type name(arguments)" of the definition of a C++ function
// in code (comments and strings skipped), or "" if there is none.
std::string find_cpp_function_signature(const std::string &code, const std::string &name)
{
  size_t n = code.size();
  size_t i = 0;
  size_t statement_start = 0;
  while (i < n)
  {
    char c = code[i];
    if (c == '/' && i + 1 < n && code[i + 1] == '/')
    {
      while (i < n && code[i] != '\n') ++i;
      statement_start = i;
      continue;
    }
    if (c == '/' && i + 1 < n && code[i + 1] == '*')
    {
      size_t end = code.find("*/", i + 2);
      i = (end == std::string::npos) ? n : end + 2;
      statement_start = i;
      continue;
    }
    if (c == '"' || c == '\'')
    {
      ++i;
      while (i < n && code[i] != c)
      {
        if (code[i] == '\\') ++i;
        ++i;
      }
      ++i;
      continue;
    }
    if (c == '#')
    {
      // a preprocessor line
      while (i < n && code[i] != '\n') ++i;
      statement_start = i;
      continue;
    }
    if (c == ';' || c == '{' || c == '}')
    {
      ++i;
      statement_start = i;
      continue;
    }
    if (std::isalpha((unsigned char)c) || c == '_')
    {
      size_t start = i;
      while (i < n && (std::isalnum((unsigned char)code[i]) || code[i] == '_')) ++i;
      bool preceded_by_member = start > 0 && (code[start - 1] == '.' || code[start - 1] == ':' ||
                                              (code[start - 1] == '>' && start > 1 && code[start - 2] == '-'));
      if (code.compare(start, i - start, name) == 0 && i - start == name.size() && !preceded_by_member)
      {
        size_t j = i;
        while (j < n && std::isspace((unsigned char)code[j])) ++j;
        if (j < n && code[j] == '(')
        {
          // the matching parenthesis, then "{" for a definition
          int depth = 0;
          size_t k = j;
          for (; k < n; ++k)
          {
            if (code[k] == '(') ++depth;
            else if (code[k] == ')' && --depth == 0) break;
          }
          size_t m = k + 1;
          while (m < n && std::isspace((unsigned char)code[m])) ++m;
          // something before the name (its return type) is needed
          std::string before = code.substr(statement_start, start - statement_start);
          bool has_type = before.find_first_not_of(" \t\r\n") != std::string::npos;
          if (k < n && m < n && code[m] == '{' && has_type)
          {
            std::string signature = code.substr(statement_start, k + 1 - statement_start);
            size_t first = signature.find_first_not_of(" \t\r\n");
            return signature.substr(first);
          }
        }
      }
      continue;
    }
    ++i;
  }
  return "";
}

}
