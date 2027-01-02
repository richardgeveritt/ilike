// See compiled_recipe.h.

#include "compiled_recipe.h"
#include "builtin_registry.h"
#include "core_functions.h"
#include "entry_points.h"
#include "ilike_language.h"
#include "model_source.h"
#include <algorithm>
#include <filesystem>
#include <fstream>
#include <set>
#include <sstream>

namespace ilike
{

namespace
{

// (a name that is not there gives a null)
RecipeValue entry(const RecipeValue &list, const std::string &name)
{
  return (list.is_list() && list.contains(name)) ? list[name] : RecipeValue();
}

std::vector<std::string> strings(const RecipeValue &list, const std::string &name)
{
  const RecipeValue value = entry(list, name);
  return value.is_string() ? value.as_strings() : std::vector<std::string>();
}

bool is_in(const std::string &name, const std::vector<std::string> &names)
{
  return std::find(names.begin(), names.end(), name) != names.end();
}
void add_once(std::vector<std::string> &names, const std::string &name)
{
  if (!is_in(name, names))
    names.push_back(name);
}
std::vector<std::string> in_both(const std::vector<std::string> &some, const std::vector<std::string> &others)
{
  std::vector<std::string> both;
  for (const std::string &name : some)
    if (is_in(name, others))
      add_once(both, name);
  return both;
}
std::string joined(const std::vector<std::string> &names, const std::string &between = ", ")
{
  std::string text;
  for (size_t i = 0; i < names.size(); ++i)
    text += (i > 0 ? between : "") + names[i];
  return text;
}
// "n is", "n, m are"
std::string names_are(const std::vector<std::string> &names)
{
  return joined(names) + ((names.size() == 1) ? " is" : " are");
}

// whether a recipe, or one inside it, has this note
bool has_note(const RecipeValue &recipe, const std::string &note)
{
  if (!recipe.is_list())
    return false;
  const RecipeValue own = entry(recipe, note);
  if ((own.kind() == RecipeValue::Kind::Logical) && (own.size() == 1) && own.as_bool())
    return true;
  for (size_t i = 0; i < recipe.size(); ++i)
    if (has_note(recipe[i], note))
      return true;
  return false;
}

// a file that another names, where it is looked for: beside the file that names it
std::string beside(const std::string &path, const std::string &file)
{
  const bool whole = !path.empty() && ((path[0] == '/') || ((path.size() > 1) && std::isalpha((unsigned char)path[0]) && (path[1] == ':')));
  if (whole)
    return path;
  const size_t slash = file.find_last_of("/\\");
  return ((slash == std::string::npos) ? "." : (slash == 0) ? "/" : file.substr(0, slash)) + "/" + path;
}

// The functions of a recipe, which the lowering leaves as placeholders, put in: a C++ function by
// its name and role, one in another language by its number. Where a role has several forms, "type"
// of the list that holds the function is the number of its form.
class Binding
{
public:
  Binding(const BuiltModel &model, const RecipeValue &types_in) : types(types_in)
  {
    for (const auto &function : model.functions)
      this->functions[function.first] = function.second;
  }

  RecipeValue bound(const RecipeValue &value) const
  {
    if (!value.is_list())
      return value;
    RecipeValue result = value;
    double type = 0.0;
    for (size_t i = 0; i < value.size(); ++i)
    {
      const RecipeValue &item = value[i];
      if (!item.is_list())
        continue;
      const std::string name = name_of(item);
      if (name.empty())
      {
        const RecipeValue inner = this->bound(item);
        if (inner.identity() != item.identity()) // (what has no function in it is left as it is)
          result.replace(i, inner);
        continue;
      }
      const auto found = this->functions.find(name);
      if (found == this->functions.end())
        ilike::stop("The compiled model has no function " + name + ".");
      result.replace(i, found->second);
      if (this->types[name].as_double() != 0.0)
        type = this->types[name].as_double();
    }
    if (type != 0.0)
      result.set("type", RecipeValue(type));
    return result;
  }

private:
  const RecipeValue types;
  std::map<std::string, RecipeValue> functions;

  static std::string name_of(const RecipeValue &item)
  {
    if ((item.size() == 2) && item.contains("ilike_function") && item.contains("role"))
      return handed_over_as(item["ilike_function"].as_string(), item["role"].as_string());
    if (item.contains("ilike_foreign") || item.contains("ilike_finite_difference"))
      return foreign_function_name(item);
    return "";
  }
};

// The names of the files that import the one being compiled, and how. A constant of an imported file
// with the name of a variable of those takes its value from it. The names that their C++ mentions
// may be variables too (a prior written as a function), or not: used for a file only where it
// compiles with them.
struct Around
{
  std::vector<std::string> variables, mentioned;
  bool importing = false, quiet = false;
};

class Compilation
{
public:
  explicit Compilation(const CompileHost &host_in) : host(host_in) {}

  RecipeValue compile(const std::vector<std::string> &texts, const std::vector<std::string> &names, const RecipeValue &given, const Around &around,
                      const RecipeValue &subspace = RecipeValue())
  {
    // the values given: for this file's constants, and for those of the files it imports
    RecipeValue own = RecipeValue::list(), for_imports = RecipeValue::list(), for_lowering = RecipeValue::list();
    for (size_t i = 0; given.is_list() && (i < given.size()); ++i)
    {
      (given[i].is_list() ? for_imports : own).push_back(given[i], given.name_of(i));
      if (!given[i].is_list() && !given.name_of(i).empty())
        for_lowering.push_back(given[i], given.name_of(i));
    }
    if (!subspace.is_null())
    {
      for_lowering.push_back(subspace["A"], "ilike_active_subspace_A");
      for_lowering.push_back(subspace["B"], "ilike_active_subspace_B");
    }
    if (!around.variables.empty())
      for_lowering.push_back(RecipeValue(around.variables), "ilike_importing_variables");
    RecipeValue lowered = ilike_language_lower(texts, names, (for_lowering.size() > 0) ? for_lowering : RecipeValue());

    for (const std::string &note : strings(lowered, "notes"))
      this->message(note, around);
    if (!around.importing) // (an imported file's names may be the importing file's)
      for (const std::string &note : strings(lowered, "undefined"))
        this->message(note, around);
    for (const std::string &warning : strings(lowered, "warnings"))
      if (this->host.warning)
        this->host.warning(warning);
    RecipeValue recipe = lowered["recipe"];
    if (this->host.whole_factors && entry(recipe, "factor").is_list())
    {
      RecipeValue factors = recipe["factor"];
      for (size_t k = 0; k < factors.size(); ++k)
        if (factors[k].is_list() && factors[k].contains("plate"))
        {
          RecipeValue factor = factors[k];
          factor.erase("plate");
          factors.replace(k, factor);
        }
      recipe.set("factor", factors);
    }
    if (!this->host.moves_in_place)
      recipe.set("in_place_moves", false);

    this->load_foreign_code(lowered, names, around);

    // the constants' values now: the file's defaults, and those given (in files converted from the old
    // format, whose constants are p1, p2, ..., they may be given by their places)
    const std::vector<std::string> declared = strings(lowered, "declared_constants");
    if ((own.size() > 0) && !declared.empty() && given_by_place(own, declared))
    {
      RecipeValue placed = RecipeValue::list();
      for (size_t i = 0; i < own.size(); ++i)
        placed.push_back(own[i], "p" + std::to_string(i + 1));
      own = placed;
    }
    const RecipeValue defaults = entry(lowered, "constants").is_null() ? RecipeValue::list() : lowered["constants"];
    RecipeValue values = defaults, file_constants = defaults;
    for (size_t i = 0; i < own.size(); ++i)
      if (!own.name_of(i).empty())
      {
        set_or_erase(values, own.name_of(i), own[i]);
        if (is_in(own.name_of(i), declared))
          set_or_erase(file_constants, own.name_of(i), own[i]);
      }

    // those that are fixed now: written into the model, or what settles its moves. They are kept, so
    // that a run with another value compiles the model again, or refuses
    std::vector<std::string> fixed_names = strings(lowered, "model_constants");
    for (const std::string &name : strings(lowered, "element_constants"))
      add_once(fixed_names, name);
    lowered.set("foreign", this->with_values(lowered["foreign"], values, fixed_names));
    RecipeValue fixed = RecipeValue::list();
    for (const std::string &name : fixed_names)
      if (values.contains(name))
        fixed.push_back(values[name], name);

    const RecipeValue source = model_source(lowered, values);
    const std::vector<std::string> told = source["constants"].as_strings();
    BuiltModel model;
    const bool has_model = source["types"].size() > 0;
    if (has_model)
    {
      const bool named = lowered["names_its_file"].as_bool();
      model = this->host.build({source["text"].as_string(), names, lowered["functions"], source["foreign"], lowered["user_code"].as_string(),
                                named ? lowered["element_file"].as_string() : std::string(), lowered["solves_odes"].as_bool(), !told.empty()}, around.quiet);
    }
    const Binding binding(model, source["types"]);
    recipe = binding.bound(recipe);

    // the files that it imports, compiled with the variables of this one
    Around inside = around;
    for (const std::string &name : strings(lowered, "variables"))
      add_once(inside.variables, name);
    for (const std::string &name : strings(lowered, "mentioned"))
      if (!is_in(name, declared))
        add_once(inside.mentioned, name);
    bool imports = false;
    recipe = this->with_imports(recipe, for_imports, inside, imports);

    recipe.set("algorithms", binding.bound(lowered["algorithms"]));
    recipe.set("constants", file_constants);
    for (const char *name : {"declared_constants", "outer_constants"})
      if (lowered.contains(name))
        recipe.set(name, lowered[name]);
    recipe.set("compiled_constants", fixed);
    if (has_model && !told.empty())
    {
      RecipeValue reads = RecipeValue::list();
      reads.push_back(model.key, "setter");
      reads.push_back(RecipeValue(told), "names");
      reads.push_back(RecipeValue(in_both(told, declared)), "declared");
      recipe.set("cpp_constants", reads);
    }
    if (has_model && lowered["solves_odes"].as_bool())
      recipe.set("ode_setter", model.key);
    for (const char *name : {"declarations", "factor_names", "power_is_a_variable", "fixed_sizes", "loop_sizes", "flat_priors", "intrinsic_priors",
                             "variable_supports", "constant_types"})
      if (lowered.contains(name))
        recipe.set(name, lowered[name]);
    recipe.set("language", "ilike");
    recipe.set("uses_r_functions", lowered["uses_foreign"].as_bool());
    recipe = with_inner_algorithms(recipe);

    // reparameterise theta = active_subspace(...): this recipe is the model in theta as it is written;
    // the subspace is found from it, and the file compiled again with it
    if (subspace.is_null() && lowered.contains("active_subspace_request"))
    {
      if (!this->host.find_subspace)
        ilike::stop(names.at(0) + ": active_subspace(...) can only be used from R yet.");
      const RecipeValue found = this->host.find_subspace(recipe, lowered["active_subspace_request"], own);
      recipe = this->compile(texts, names, given, around, found);
      recipe.set("active_subspace", found);
      return recipe;
    }

    bool draws = lowered["uses_foreign"].as_bool() || (imports && has_note(recipe, "uses_r_functions"));
    if (this->host.notes_on_code)
    {
      const RecipeValue notes = this->host.notes_on_code(lowered["user_code"].as_string());
      for (size_t i = 0; i < notes.size(); ++i)
      {
        const bool noted = notes[i].as_bool() || (imports && has_note(recipe, notes.name_of(i)));
        recipe.set(notes.name_of(i), noted);
        draws = draws || noted;
      }
    }
    recipe.set("draws_in_r", draws);
    RecipeValue made_from = RecipeValue::list();
    made_from.push_back(RecipeValue(names), "filenames");
    made_from.push_back(RecipeValue(texts), "texts");
    made_from.push_back(given.is_null() ? RecipeValue::list() : given, "given");
    for (size_t i = 0; this->host.source.is_list() && (i < this->host.source.size()); ++i)
      made_from.push_back(this->host.source[i], this->host.source.name_of(i));
    if (recipe["algorithms"].size() > 0)
      made_from.push_back(RecipeValue(recipe["algorithms"].names()), "algorithms");
    recipe.set("source", made_from);
    return recipe;
  }

  bool exists(const std::string &path) const
  {
    std::error_code error;
    return this->host.exists ? this->host.exists(path) : std::filesystem::is_regular_file(path, error);
  }
  std::string read(const std::string &path) const
  {
    if (this->host.read_import)
      return this->host.read_import(path);
    std::ifstream in(path, std::ios::binary);
    std::ostringstream text;
    text << in.rdbuf();
    if (!is_ilike_language(text.str()))
      ilike::stop("The file " + path + " is not in the ilike language.");
    return text.str();
  }
  void message(const std::string &text, const Around &around) const
  {
    if (!around.quiet && this->host.message)
      this->host.message(text);
  }

private:
  const CompileHost &host;

  static void set_or_erase(RecipeValue &list, const std::string &name, const RecipeValue &value)
  {
    if (value.is_null())
      list.erase(name);
    else
      list.set(name, value);
  }

  static bool given_by_place(const RecipeValue &given, const std::vector<std::string> &declared)
  {
    for (size_t i = 0; i < given.size(); ++i)
      if (!given.name_of(i).empty())
        return false;
    for (const std::string &name : declared)
      if ((name.size() < 2) || (name[0] != 'p') || (name.find_first_not_of("0123456789", 1) != std::string::npos))
        return false;
    return true;
  }

  // the code of functions in other languages: files that are imported, and sections of the file
  void load_foreign_code(const RecipeValue &lowered, const std::vector<std::string> &names, const Around &around) const
  {
    const RecipeValue files = entry(lowered, "foreign_files"), sections = entry(lowered, "foreign_code");
    const size_t number = (files.is_list() ? files.size() : 0) + (sections.is_list() ? sections.size() : 0);
    if (((number > 0) || (lowered["foreign"].size() > 0)) && (!this->host.load_code || !this->host.with_values))
      ilike::stop(names.at(0) + ": functions in R, Python or Julia cannot be called from here.");
    for (size_t i = 0; files.is_list() && (i < files.size()); ++i)
    {
      const std::string path = beside(files[i]["path"].as_string(), files[i]["importer"].as_string());
      if (!this->exists(path))
        ilike::stop(files[i]["importer"].as_string() + ": the imported file " + files[i]["path"].as_string() + " was not found (looked for " + path + ").");
      this->host.load_code(files[i]["language"].as_string(), path, "", around.quiet);
    }
    for (size_t i = 0; sections.is_list() && (i < sections.size()); ++i)
      this->host.load_code(sections[i]["language"].as_string(), "", sections[i]["code"].as_string(), around.quiet);
  }

  // the calls in other languages, with the values of the constants in them, which are fixed by that
  RecipeValue with_values(const RecipeValue &calls, const RecipeValue &values, std::vector<std::string> &fixed) const
  {
    RecipeValue output = RecipeValue::list();
    for (size_t i = 0; i < calls.size(); ++i)
    {
      const bool gradient = calls[i].contains("ilike_finite_difference");
      RecipeValue call = gradient ? calls[i]["log"] : calls[i];
      const std::vector<std::string> used = strings(call, "constants");
      if (!used.empty())
      {
        std::vector<std::string> missing;
        for (const std::string &name : used)
          if (!values.contains(name))
            missing.push_back(name);
        const std::string expression = call["expression"].as_string();
        if (!missing.empty())
          ilike::stop("The constant(s) " + joined(missing) + " are used in a call to another language (" + expression + "), so their values are needed when "
                      "compiling: give them defaults in the constants section or pass them to compile(constants = list(...)).");
        call.set("expression", this->host.with_values(call["ilike_foreign"].as_string(), expression, used, values));
        for (const std::string &name : used)
          add_once(fixed, name);
      }
      if (gradient)
      {
        RecipeValue whole = calls[i];
        whole.set("log", call);
        call = whole;
      }
      output.push_back(call, calls.name_of(i));
    }
    return output;
  }

  // --- imported files

  // pf(inner, ...) and the like: each imported file is compiled, its algorithm chosen, and the
  // arguments that the call leaves out are taken from that algorithm's settings
  RecipeValue with_imports(const RecipeValue &x, const RecipeValue &given, const Around &around, bool &any) const
  {
    if (!x.is_list())
      return x;
    RecipeValue result = x;
    for (size_t i = 0; i < x.size(); ++i)
    {
      if (!x[i].is_list())
        continue;
      const bool here = entry(x[i], "model").is_list() && x[i]["model"].contains("ilike_module");
      any = any || here;
      const RecipeValue changed = here ? this->import(x[i], given, around) : this->with_imports(x[i], given, around, any);
      if (changed.identity() != x[i].identity())
        result.replace(i, changed);
    }
    return result;
  }

  RecipeValue import(RecipeValue node, const RecipeValue &all_given, const Around &around) const
  {
    const RecipeValue placeholder = node["model"];
    const std::string importer = placeholder["importer"].as_string(), named = placeholder["path"].as_string(), alias = placeholder["ilike_module"].as_string();
    const std::string path = beside(named, importer), type = node["type"].as_string();
    if (!this->exists(path))
      ilike::stop(importer + ": the imported file " + named + " was not found (looked for " + path + ").");
    const RecipeValue given = entry(all_given, alias).is_null() ? RecipeValue::list() : all_given[alias];
    const std::string text = this->read(path);
    RecipeValue inner = this->compile_import(text, path, given, alias, around);

    const RecipeValue chosen = entry(placeholder, "algorithm");
    std::vector<std::string> section;
    if (chosen.is_string() && (chosen.size() > 0) && !chosen.as_string().empty())
      section = {chosen.as_string()};
    PreparationOptions options;
    options.imports_complete = false;
    options.can_compile_again = false; // (it was compiled with these values)
    const PreparedRecipe prepared = this->prepared(inner, section, given, options);
    refuse_varying_uses(prepared, type, alias);
    // the imported file's own constants: its defaults, which those given for a run under the import's
    // name replace
    node.set("import_name", alias);
    node.set("import_path", path);
    node.set("import_key", text_key(text));
    node.set("constants", prepared.constants);
    node.set("model", prepared.recipe);

    if (prepared.settings.is_list() && (prepared.settings.size() > 0))
    {
      const RecipeValue &settings = prepared.settings;
      std::vector<std::string> arguments = builtin_table()[type]["arguments"].names();
      arguments.erase(arguments.begin()); // (the model)
      RecipeValue parameters = entry(node, "parameters").is_null() ? RecipeValue::list() : node["parameters"];
      std::vector<std::string> taken, from_settings = strings(node, "inner_settings");
      size_t without_name = 0;
      for (size_t i = 0; i < parameters.size(); ++i)
        if (parameters.name_of(i).empty())
          ++without_name;
        else
          taken.push_back(parameters.name_of(i));
      taken.insert(taken.end(), arguments.begin(), arguments.begin() + std::min(without_name, arguments.size()));
      for (const std::string &argument : arguments)
        for (size_t i = 0; !is_in(argument, taken) && (i < settings.size()); ++i)
          if ((settings.name_of(i) == argument) || is_in(argument, setting_aliases(settings.name_of(i))))
          {
            parameters.set(argument, settings[i]);
            from_settings.push_back(argument); // (it may name the imported file's constants)
          }
      if (!from_settings.empty())
        node.set("inner_settings", RecipeValue(from_settings));
      node.set("parameters", parameters);
    }
    return node;
  }

  RecipeValue compile_import(const std::string &text, const std::string &path, const RecipeValue &given, const std::string &alias, const Around &around_it) const
  {
    Around around = around_it;
    around.importing = true;
    Compilation compilation(this->host);
    std::vector<std::string> perhaps;
    for (const std::string &name : around.mentioned)
      if (!is_in(name, around.variables))
        perhaps.push_back(name);
    if (!perhaps.empty())
    {
      Around trial = around;
      trial.quiet = true;
      trial.variables.insert(trial.variables.end(), perhaps.begin(), perhaps.end());
      try
      {
        const RecipeValue inner = compilation.compile({text}, {path}, given, trial);
        if (!in_both(strings(inner, "outer_constants"), perhaps).empty())
          return inner;
      }
      catch (const std::exception &)
      {
      }
    }
    RecipeValue inner;
    try
    {
      inner = compilation.compile({text}, {path}, given, around);
    }
    catch (const std::exception &error)
    {
      // (does it compile by itself? then what failed is a use that cannot vary)
      std::vector<std::string> taken;
      Around alone = around;
      alone.quiet = true;
      alone.variables.clear();
      try
      {
        taken = in_both(strings(compilation.compile({text}, {path}, given, alone), "declared_constants"), around.variables);
      }
      catch (const std::exception &)
      {
      }
      if (taken.empty())
        throw;
      ilike::stop(std::string(error.what()) + "\n(" + names_are(taken) + " both a constant of the imported file " + alias + " and a variable of the file that "
                  "imports it, so the variable's current value is used. A value that changes during the run cannot be used everywhere a "
                  "constant can: to keep the constant's own value, give it another name.)");
    }
    const std::vector<std::string> outer = strings(inner, "outer_constants");
    if (!outer.empty())
      this->message("In the imported file " + alias + ", " + names_are(outer) + " the variable of the file that imports it, not the constant's value.", around);
    return inner;
  }

  PreparedRecipe prepared(const RecipeValue &recipe, const std::vector<std::string> &section, const RecipeValue &given, const PreparationOptions &options) const
  {
    std::vector<std::string> warnings;
    auto tell = [&]() { for (const std::string &warning : warnings) if (this->host.warning) this->host.warning(warning); };
    try
    {
      const PreparedRecipe prepared = prepare_recipe(recipe, section, given, options, warnings);
      tell();
      return prepared;
    }
    catch (const std::exception &)
    {
      tell();
      throw;
    }
  }

  static void find_texts(const RecipeValue &value, std::set<std::string> &texts)
  {
    if (value.is_string())
      for (const std::string &text : value.strings())
        texts.insert(text);
    for (size_t i = 0; value.is_list() && (i < value.size()); ++i)
      find_texts(value[i], texts);
  }

  // What of an imported file cannot take a value that changes during the run: its algorithm's
  // settings and built-ins' arguments, read once when the run is set up, and the Kalman filter's
  // initial state
  static void refuse_varying_uses(const PreparedRecipe &prepared, const std::string &type, const std::string &alias)
  {
    const RecipeValue &inner = prepared.recipe;
    const std::vector<std::string> names = strings(inner, "outer_constants");
    if (names.empty())
      return;
    auto refuse = [&](const std::string &name, const std::string &use) {
      ilike::stop("In the imported file " + alias + ", " + name + " is the variable of the file that imports it, whose value changes during the run, but " + use +
                  ". To keep the constant's own value there, give the constant another name."); };
    std::set<std::string> settings, arguments;
    find_texts(prepared.settings, settings);
    const RecipeValue methods = entry(inner, "method");
    for (size_t i = 0; methods.is_list() && (i < methods.size()); ++i)
      for (size_t k = 0; methods[i].is_list() && (k < methods[i].size()); ++k)
        for (const char *part : {"parameters", "values"})
          find_texts(entry(methods[i][k], part), arguments);
    for (const std::string &name : names)
    {
      if (settings.count(name))
        refuse(name, "a setting of its algorithm uses it, and the settings are read once");
      if (arguments.count(name))
        refuse(name, "an argument of a built-in function of its algorithm or time index uses it, and these are read once");
    }
    const RecipeValue factors = entry(inner, "factor");
    if ((type == "kf") || (type == "ilike::kf"))
      for (size_t i = 0; factors.is_list() && (i < factors.size()); ++i)
      {
        const RecipeValue reads = entry(factors[i], "prior_reads_sequence");
        if ((reads.kind() == RecipeValue::Kind::Logical) && reads.as_bool())
          refuse(names[0], "the prior of the initial state reads it, and the Kalman filter's initial mean and covariance are numbers (pf(...) can)");
      }
  }

  // --- algorithms written inside a model

  // an inner algorithm's model, with the constants of the file, its section chosen
  PreparedRecipe prepared_inside(RecipeValue inner, const RecipeValue &recipe, const std::string &section) const
  {
    for (const char *name : {"constants", "declared_constants", "compiled_constants"})
      if (recipe.contains(name))
        inner.set(name, recipe[name]);
    inner.set("language", "ilike");
    PreparationOptions options;
    options.sets_constants = false;
    PreparedRecipe prepared = this->prepared(inner, {section}, RecipeValue::list(), options);
    prepared.recipe.erase("language");
    return prepared;
  }

  // The inner models of distributions written as blocks (x ~ unnormalised(...) { ... }), and the inner
  // algorithms of integrate u with smc(...), each with its section as the engine reads it
  RecipeValue with_inner_algorithms(RecipeValue recipe) const
  {
    auto or_none = [](const RecipeValue &method) { return method.is_null() ? RecipeValue::list() : method; };
    const RecipeValue engines = entry(recipe, "unnormalised_engines");
    if (engines.is_list())
    {
      RecipeValue made = engines;
      for (size_t i = 0; i < engines.size(); ++i)
      {
        if (!engines[i].is_list() || entry(engines[i], "inner").is_null())
          continue;
        const PreparedRecipe prepared = this->prepared_inside(engines[i]["inner"], recipe, "main");
        RecipeValue engine = RecipeValue::list();
        engine.push_back(prepared.recipe, "model");
        engine.push_back(or_none(section_method(prepared.recipe, "mcmc_weights")), "mcmc_weights");
        engine.push_back(entry(engines[i], "normaliser"), "normaliser");
        made.replace(i, engine);
      }
      recipe.set("unnormalised_engines", made);
    }
    RecipeValue factors = entry(recipe, "factor");
    bool any = false;
    for (size_t k = 0; factors.is_list() && (k < factors.size()); ++k)
    {
      RecipeValue node = entry(factors[k], "algorithmic_likelihood");
      if (!node.is_list() || !entry(node, "type").is_string() || (node["type"].as_string() != "smc") || entry(entry(node, "model"), "algorithms").is_null())
        continue;
      const RecipeValue &inner = node["model"];
      const PreparedRecipe prepared = this->prepared_inside(inner, recipe, inner["algorithms"].name_of(0));
      RecipeValue model = prepared.recipe;
      RecipeValue once = RecipeValue::list(), positive = RecipeValue::list();
      once.push_back("iterations", "method");
      once.push_back(RecipeValue::list({"1"}), "values");
      positive.push_back("positive", "method");
      auto or_else = [&](const char *name, const RecipeValue &otherwise) {
        const RecipeValue method = section_method(model, name);
        return method.is_null() ? otherwise : method; };
      // (without a weighting: a kernel means marginal SMC, and moves SMC with MCMC moves, as in SMC())
      RecipeValue weighting = entry(prepared.settings, "weighting"), methods = RecipeValue::list();
      if (weighting.is_null())
        weighting = entry(model, "smc_kernel").is_null() ? "invariant" : "marginal";
      methods.push_back(weighting, "weighting");
      methods.push_back(or_else("mcmc_termination", once), "mcmc_termination");
      methods.push_back(or_none(section_method(model, "mcmc_weights")), "mcmc_weights");
      // (none: the inner SMC follows an outer sequence, or the engine refuses it)
      methods.push_back(or_none(section_sequences(model, prepared.constants, "smc_sequence")), "smc_sequence");
      methods.push_back(or_else("adaptive_target", positive), "adaptive_target");
      methods.push_back(or_none(section_method(model, "smc_termination")), "smc_termination");
      node.set("methods", methods);
      const RecipeValue section = entry(model, "method");
      for (size_t i = 0; section.is_list() && (i < section.size()); ++i) // (tree = ...: divide and conquer)
        if (!entry(section[i], "dc_tree").is_null())
        {
          model.set("dc_tree", section[i]["dc_tree"]);
          break;
        }
      node.set("model", model);
      RecipeValue factor = factors[k];
      factor.set("algorithmic_likelihood", node);
      factors.replace(k, factor);
      any = true;
    }
    if (any)
      recipe.set("factor", factors);
    return recipe;
  }
};

// The files that a recipe imports, as (path, key of the text)
void find_imports(const RecipeValue &x, std::vector<std::pair<std::string, std::string>> &imports)
{
  if (!x.is_list())
    return;
  if (x.contains("import_path"))
    imports.emplace_back(x["import_path"].as_string(), x["import_key"].as_string());
  for (size_t i = 0; i < x.size(); ++i)
    find_imports(x[i], imports);
}

// "n = 3", or "inner's n = 3" for a constant of an imported file
std::string constant_text(const std::vector<std::string> &path, const RecipeValue &given)
{
  RecipeValue value = given;
  for (const std::string &name : path)
    value = value[name];
  const size_t k = path.size();
  std::string text = "(" + std::to_string(value.size()) + " values)";
  if (value.size() == 1)
  {
    const bool logical = value.kind() == RecipeValue::Kind::Logical;
    text = value.is_string() ? value.as_string() : logical ? (value.as_bool() ? "TRUE" : "FALSE") : value.is_numeric() ? number_text(value.as_double(), 7) : text;
  }
  return ((k > 1) ? path[k - 2] + "'s " : "") + path[k - 1] + " = " + text;
}

}

RecipeValue compile_recipe(const std::vector<std::string> &texts, const std::vector<std::string> &names, const RecipeValue &constants, const CompileHost &host)
{
  return Compilation(host).compile(texts, names, constants, Around());
}

RecipeValue compile_again(const RecipeValue &recipe, const RecipeValue &given, const std::vector<std::vector<std::string>> &changed, const CompileHost &host)
{
  const RecipeValue source = entry(recipe, "source"), algorithms = entry(recipe, "algorithms");
  if (source.is_null() || (strings(source, "algorithms") != (algorithms.is_list() ? algorithms.names() : std::vector<std::string>())))
    return RecipeValue();
  std::vector<std::string> constants;
  for (const std::vector<std::string> &path : changed)
    constants.push_back(constant_text(path, given));
  const std::string what = joined(constants, " and ");
  const Compilation compilation(host);
  std::vector<std::pair<std::string, std::string>> imports;
  find_imports(recipe, imports);
  for (const auto &file : imports)
    if (!compilation.exists(file.first) || (text_key(compilation.read(file.first)) != file.second))
      ilike::stop("The imported file " + file.first + " has changed (or gone) since the recipe was compiled, so the recipe cannot be compiled again with " +
                  what + ": call compile() again.");
  compilation.message("Compiling the model again with " + what + " (used where a value is fixed when compiling).", Around());
  RecipeValue all = source["given"];
  for (size_t i = 0; i < given.size(); ++i)
  {
    const std::string &name = given.name_of(i);
    if (name.empty())
      continue;
    RecipeValue value = given[i];
    if (value.is_list() && entry(all, name).is_list()) // (an import's: the others stay)
    {
      RecipeValue merged = all[name];
      for (size_t k = 0; k < value.size(); ++k)
        merged.set(value.name_of(k), value[k]);
      value = merged;
    }
    all.set(name, value);
  }
  RecipeValue again = compile_recipe(source["texts"].as_strings(), source["filenames"].as_strings(), all, host);
  for (size_t i = 0; i < recipe.size(); ++i)
    if (!again.contains(recipe.name_of(i)))
      again.push_back(recipe[i], recipe.name_of(i));
  return again;
}

RecipeValue describe_model(const std::vector<std::string> &texts, const std::vector<std::string> &names)
{
  const RecipeValue lowered = ilike_language_lower(texts, names, RecipeValue());
  RecipeValue sections = RecipeValue::list(), constants = RecipeValue::list(), description = RecipeValue::list();
  const std::string whole = joined(texts, "\n");
  for (size_t t = 0; t < texts.size(); ++t)
  {
    const RecipeValue tree = parse_ilike_language(texts[t], names[t]);
    std::vector<size_t> lines = {0};
    for (size_t i = texts[t].find('\n'); i != std::string::npos; i = texts[t].find('\n', i + 1))
      lines.push_back(i + 1);
    auto place = [&](const RecipeValue &section) { return lines.at(section["line"].as_size_t() - 1) + section["column"].as_size_t() - 1; };
    const RecipeValue &all = tree["sections"];
    for (size_t i = 0; i < all.size(); ++i)
    {
      if (all[i]["section"].as_string() != "algorithm")
        continue;
      const size_t start = place(all[i]), end = (i + 1 < all.size()) ? place(all[i + 1]) : texts[t].size();
      const size_t open = std::min(texts[t].find('{', start), end);
      RecipeValue section = RecipeValue::list();
      section.push_back(entry(all[i], "name").is_string() ? all[i]["name"] : RecipeValue(""), "name");
      section.push_back(likely_entry_point(texts[t].substr(open, end - open), whole), "entry");
      sections.push_back(section);
    }
  }
  for (const std::string &name : strings(lowered, "declared_constants"))
  {
    RecipeValue constant = RecipeValue::list();
    constant.push_back(name, "name");
    constant.push_back(entry(entry(lowered, "constant_types"), name), "type");
    constant.push_back(entry(entry(lowered, "constants"), name), "value");
    constants.push_back(constant);
  }
  std::vector<std::string> languages;
  for (size_t i = 0; i < lowered["foreign"].size(); ++i)
  {
    const RecipeValue &call = lowered["foreign"][i];
    add_once(languages, (call.contains("log") ? call["log"] : call)["ilike_foreign"].as_string());
  }
  description.push_back(sections, "sections");
  description.push_back(constants, "constants");
  description.push_back(RecipeValue(strings(lowered, "variables")), "variables");
  description.push_back(RecipeValue(languages), "languages");
  return description;
}

CompileHost CompiledModels::host()
{
  CompileHost host;
  host.message = [](const std::string &text) { ilike::message(text); };
  host.warning = [](const std::string &text) { ilike::warning(text); };
  host.build = [this](const ModelToBuild &model, bool) {
    std::vector<std::string> folders;
    for (const std::string &name : model.names)
      add_once(folders, std::filesystem::absolute(name).parent_path().string());
    std::shared_ptr<void> context;
    if (model.foreign.size() > 0)
    {
      if ((this->foreign == NULL) || !this->foreign_context)
        ilike::stop("Functions in R, Python or Julia cannot be called from here.");
      context = this->foreign_context(model.foreign);
    }
    const std::shared_ptr<LoadedModel> loaded = compile_model(model.text, this->settings, folders, this->foreign, context);
    if (loaded->library().setters.file != NULL)
      loaded->library().setters.file(model.file);
    BuiltModel built;
    built.key = "model_" + std::to_string(this->models.size() + 1);
    this->models[built.key] = loaded;
    this->files[built.key] = model.file;
    for (const std::pair<std::string, ModelFunction> &function : loaded->library().functions)
    {
      FunctionReference reference;
      reference.language = "cpp";
      reference.name = function.first;
      reference.pointer = &function.second;
      built.functions.emplace_back(function.first, RecipeValue(reference));
    }
    return built; };
  return host;
}

void CompiledModels::tell(const PreparedRecipe &prepared) const
{
  Parameters values;
  for (size_t i = 0; prepared.read_constants.is_list() && (i < prepared.read_constants.size()); ++i)
  {
    const RecipeValue &value = prepared.read_constants[i];
    const std::string &name = prepared.read_constants.name_of(i);
    if (!value.is_matrix() && (value.kind() != RecipeValue::Kind::Real))
    {
      values[name] = value.as_matrix();
      continue;
    }
    // (a matrix that reads the value's own numbers, and keeps it: a model only reads its constants)
    const std::shared_ptr<RecipeValue> held = std::make_shared<RecipeValue>(value);
    double *const numbers = const_cast<double *>(value.is_matrix() ? held->matrix().memptr() : held->reals().data());
    const arma::uword rows = arma::uword(value.is_matrix() ? held->matrix().n_rows : held->size()), columns = value.is_matrix() ? held->matrix().n_cols : (rows > 0);
    values[name];
    for (auto it = values.vector_begin(); it != values.vector_end(); ++it)
      if (it->first == name)
        it->second.first = std::shared_ptr<arma::mat>(new arma::mat(numbers, rows, columns, false, true), [held](arma::mat *matrix) { delete matrix; });
  }
  // (what an earlier run left in a model that this run does not tell anything is taken out)
  for (const auto &model : this->models)
  {
    if (model.second->library().setters.constants != NULL)
      model.second->library().setters.constants(is_in(model.first, prepared.constant_setters) ? values : Parameters());
    if (model.second->library().setters.file != NULL)
      model.second->library().setters.file(this->files.at(model.first));
  }
  for (const OdeSolverChoice &choice : prepared.ode_solvers)
    this->models.at(choice.setter)->library().setters.ode_solver(choice.method, choice.tolerance, choice.absolute_tolerance, choice.max_steps, choice.steps);
}

std::vector<double> CompiledModels::equation_counts(const PreparedRecipe &prepared) const
{
  std::vector<double> total(3, 0.0);
  for (const OdeSolverChoice &choice : prepared.ode_solvers) // (the counts are then 0: a model named twice counts once)
  {
    double counts[3] = {0.0, 0.0, 0.0};
    const ModelSetters &setters = this->models.at(choice.setter)->library().setters;
    if (setters.ode_counts != NULL)
      setters.ode_counts(counts, true);
    for (size_t i = 0; i < 3; ++i)
      total[i] += counts[i];
  }
  return total;
}

}
