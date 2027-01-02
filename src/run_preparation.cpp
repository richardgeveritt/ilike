#include "run_preparation.h"
#include "builtin_registry.h"
#include "hooks.h"
#include <algorithm>
#include <atomic>
#include <cctype>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <sstream>

namespace ilike
{

size_t default_seed()
{
  // (the time since a fixed date, and that since the machine started; and the
  // number of calls, since a coarse clock gives two calls the same time)
  static std::atomic<uint64_t> calls{0};
  const uint64_t date = uint64_t(std::chrono::system_clock::now().time_since_epoch().count());
  const uint64_t running = uint64_t(std::chrono::steady_clock::now().time_since_epoch().count());
  uint64_t z = date + (running << 20) + (++calls) * 0x9e3779b97f4a7c15ULL;
  // splitmix64's last step (Steele, Lea and Flood, 2014): seeds of runs started
  // close together are far apart, so that seed + 1, seed + 2, ... of one, which
  // some methods use, are not those of another
  z = (z ^ (z >> 30)) * 0xbf58476d1ce4e5b9ULL;
  z = (z ^ (z >> 27)) * 0x94d049bb133111ebULL;
  return size_t((z ^ (z >> 31)) >> 11);
}

// ---- numbers and their texts

static const std::string kept = "numbers ";

RecipeValue kept_numbers(size_t length, const std::vector<size_t> &dimensions)
{
  std::string text = kept + std::to_string(length);
  for (size_t d : dimensions)
    text += " " + std::to_string(d);
  return RecipeValue::other(text);
}

// a count with commas: 1,234,567
static std::string with_commas(double count)
{
  char text[64];
  std::snprintf(text, sizeof(text), "%.0f", count);
  std::string output = text;
  for (size_t i = output.size(); i > 3; i -= 3)
    output.insert(i - 3, ",");
  return output;
}

std::string equations_report(double solved, double too_many_steps, double not_finite)
{
  if (too_many_steps + not_finite == 0.0)
    return "";
  return "The differential equations had no solution in " + with_commas(too_many_steps + not_finite) + " of the " + with_commas(solved) + " times they were solved (" +
         ((too_many_steps > 0.0) ? with_commas(too_many_steps) + " with more than max_steps steps" : "") + (((too_many_steps > 0.0) && (not_finite > 0.0)) ? ", " : "") +
         ((not_finite > 0.0) ? with_commas(not_finite) + " where the solution is not finite" : "") + "): the density was taken as 0 at those points. " +
         ((too_many_steps > 0.0) ? "If there are many, the equation may be stiff there: try solver = implicit(...). " : "") +
         "A few are expected at the start of a run, before the moves are adapted.";
}

std::string laplace_report(double gradient_norm, double tolerance)
{
  return "Laplace: Newton's method stopped with gradient norm " + number_text(gradient_norm, 3) + " (tolerance " + number_text(tolerance) + "): the Gaussian is at the point reached.";
}

std::string number_text(double value, int most)
{
  if (std::isnan(value))
    return "NaN";
  if (std::isinf(value))
    return (value > 0) ? "Inf" : "-Inf";
  char text[64];
  std::snprintf(text, sizeof(text), "%.*e", most - 1, value);
  const double rounded = std::strtod(text, NULL);
  int digits = 1;
  for (; digits < most; ++digits)
  {
    std::snprintf(text, sizeof(text), "%.*e", digits - 1, value);
    if (std::strtod(text, NULL) == rounded)
      break;
  }
  std::snprintf(text, sizeof(text), "%.*e", digits - 1, value);
  const std::string scientific = text;
  const int exponent = std::atoi(scientific.substr(scientific.find('e') + 1).c_str());
  char fixed[400];
  std::snprintf(fixed, sizeof(fixed), "%.*f", std::max(0, digits - exponent - 1), value);
  return (std::string(fixed).size() <= scientific.size()) ? fixed : scientific;
}

namespace
{

const RecipeValue nothing;

// the entry of a list, or null
const RecipeValue &entry(const RecipeValue &x, const char *name)
{
  return x.contains(name) ? x[name] : nothing;
}
const RecipeValue &entry(const RecipeValue &x, const std::string &name) { return entry(x, name.c_str()); }

struct Shape
{
  bool numeric = false, kept = false;
  size_t length = 0;
  std::vector<size_t> dimensions; // none for a vector
};

Shape shape_of(const RecipeValue &x)
{
  Shape shape;
  shape.length = x.size();
  if (x.kind() == RecipeValue::Kind::Other)
  {
    const std::string name = x.kind_name(); // "other (...)"
    const std::string start = "other (" + kept;
    if (name.compare(0, start.size(), start) == 0)
    {
      std::istringstream sizes(name.substr(start.size()));
      shape.numeric = shape.kept = true;
      sizes >> shape.length;
      for (size_t d; sizes >> d;)
        shape.dimensions.push_back(d);
    }
    return shape;
  }
  shape.numeric = (x.kind() == RecipeValue::Kind::Real) || (x.kind() == RecipeValue::Kind::Integer) || x.is_matrix();
  if (x.is_matrix())
    shape.dimensions = {size_t(x.matrix().n_rows), size_t(x.matrix().n_cols)};
  return shape;
}

// whether a single number is missing (R's NA), and not the result of a calculation without one (NaN)
bool is_missing(const RecipeValue &x)
{
  if (x.kind() == RecipeValue::Kind::Integer)
    return x.ints()[0] == missing_integer;
  if (!std::isnan(x.as_double()))
    return false;
  const double value = x.as_double();
  std::uint32_t halves[2]; // (a NaN with 1954 in its low half: missing_number())
  std::memcpy(halves, &value, sizeof(value));
  return (halves[0] == 1954) || (halves[1] == 1954);
}

std::string joined(const std::vector<std::string> &x, const std::string &between = ", ")
{
  std::string output;
  for (size_t i = 0; i < x.size(); ++i)
    output += (i == 0 ? "" : between) + x[i];
  return output;
}

std::string sizes_text(const std::vector<size_t> &sizes)
{
  std::vector<std::string> texts;
  for (size_t s : sizes)
    texts.push_back(std::to_string(s));
  return joined(texts, " x ");
}

std::vector<std::string> strings_of(const RecipeValue &x)
{
  return x.is_string() ? x.strings() : std::vector<std::string>();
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

// p1, p2, ...: the names of values given by their place, in converted old files
bool is_place_name(const std::string &name)
{
  return (name.size() > 1) && (name[0] == 'p') &&
         std::all_of(name.begin() + 1, name.end(), [](unsigned char c) { return std::isdigit(c); });
}

// ---- constants

// Whether a constant's value for the run is the one it was compiled with
bool same_value(const RecipeValue &a, const RecipeValue &b, const PreparationOptions &options)
{
  const Shape s = shape_of(a), t = shape_of(b);
  if (s.numeric && t.numeric)
  {
    auto rows = [](const Shape &x) { return x.dimensions.empty() ? x.length : x.dimensions[0]; };
    if ((s.length != t.length) || (rows(s) != rows(t)))
      return false;
    if (s.kept || t.kept)
      return options.same_kept_numbers && options.same_kept_numbers(a, b);
    return a.as_doubles() == b.as_doubles();
  }
  if (a.kind() != b.kind())
    return false;
  if (a.is_string())
    return a.strings() == b.strings();
  if (a.kind() == RecipeValue::Kind::Logical)
    return a.ints() == b.ints();
  return a.identity() == b.identity();
}

// The constants against the types declared in the constants section
// (imported: the name of the imported file whose constants they are)
void check_constant_types(const RecipeValue &constants, const RecipeValue &types, const std::string &imported = "")
{
  for (size_t i = 0; types.is_list() && (i < types.size()); ++i)
  {
    const std::string &name = types.name_of(i);
    if (!constants.contains(name))
      continue;
    const RecipeValue &value = constants[name];
    const std::string type = types[i].is_string() ? types[i].as_string() : "";
    const Shape shape = shape_of(value);
    const bool logical = (value.kind() == RecipeValue::Kind::Logical);
    const size_t n = shape.dimensions.size();
    bool ok = true;
    if (type == "real")
      ok = shape.numeric && (shape.length == 1);
    else if (type == "int")
      ok = shape.numeric && (shape.length == 1) && !shape.kept && (value.as_double() == std::nearbyint(value.as_double()));
    else if (type == "logical")
      ok = logical && (shape.length == 1);
    else if (type == "string")
      ok = value.is_string() && (shape.length == 1);
    else if (type == "vector")
      ok = shape.numeric && ((n == 0) || ((n == 2) && (std::min(shape.dimensions[0], shape.dimensions[1]) == 1)));
    else if (type == "matrix")
      ok = shape.numeric && ((n == 0) || (n == 2));
    if (ok)
      continue;
    std::string found;
    if (value.is_string())
      found = "a string";
    else if (logical)
      found = "logical";
    else if (!shape.numeric)
    {
      found = value.kind_name(); // (of another kind: "other (its class)")
      if (value.kind() == RecipeValue::Kind::Other)
        found = found.substr(7, found.size() - 8);
    }
    else if ((shape.length == 1) && !shape.kept)
      found = is_missing(value) ? "NA" : number_text(value.as_double());
    else if (n == 0)
      found = std::to_string(shape.length) + " numbers";
    else
      found = "a " + sizes_text(shape.dimensions) + " matrix";
    ilike::stop("The constant " + name + (imported.empty() ? "" : " of the imported file " + imported) + " is declared " + type +
                ", but its value is " + found + ".");
  }
}

// Whether a name is a word of some text in a recipe (e.g. an argument of a
// built-in function, kept as text until the run)
bool mentioned_in(const std::string &name, const RecipeValue &x)
{
  if (x.is_list())
  {
    for (size_t i = 0; i < x.size(); ++i)
      if (mentioned_in(name, x[i]))
        return true;
    return false;
  }
  if (!x.is_string())
    return false;
  auto in_a_name = [](unsigned char c) { return std::isalnum(c) || (c == '_') || (c == '.'); };
  for (const std::string &text : x.strings())
    for (size_t at = text.find(name); at != std::string::npos; at = text.find(name, at + 1))
      if (((at == 0) || !in_a_name(text[at - 1])) &&
          ((at + name.size() == text.size()) || !in_a_name(text[at + name.size()])))
        return true;
  return false;
}

// ---- imported files: a part of a recipe with an entry import_name, whose model is
// the imported file's recipe and whose constants are that file's

bool is_import(const RecipeValue &x)
{
  return x.contains("import_name");
}

// the names of the files that a recipe imports, as pf(inner), kf(inner), ... (not those that they import)
void find_import_names(const RecipeValue &x, std::vector<std::string> &names)
{
  if (!x.is_list())
    return;
  if (is_import(x))
  {
    add_once(names, x["import_name"].as_string());
    return;
  }
  for (size_t i = 0; i < x.size(); ++i)
    find_import_names(x[i], names);
}

// The constants given for imported files that were compiled with another value
void find_changed_imports(const RecipeValue &x, const RecipeValue &given, const PreparationOptions &options,
                          const std::vector<std::string> &path, std::vector<std::vector<std::string>> &changed)
{
  if (!x.is_list() || !given.is_list() || (given.size() == 0))
    return;
  if (!is_import(x) || !entry(x, "model").is_list())
  {
    for (size_t i = 0; i < x.size(); ++i)
      find_changed_imports(x[i], given, options, path, changed);
    return;
  }
  const std::string alias = x["import_name"].as_string();
  const RecipeValue &mine = entry(given, alias), &fixed = entry(x["model"], "compiled_constants");
  if (!mine.is_list())
    return;
  std::vector<std::string> inside = path;
  inside.push_back(alias);
  RecipeValue lists = RecipeValue::list();
  for (size_t i = 0; i < mine.size(); ++i)
  {
    const std::string &name = mine.name_of(i);
    if (mine[i].is_list())
      lists.push_back(mine[i], name);
    if (name.empty() || !fixed.contains(name) || same_value(fixed[name], mine[name], options))
      continue;
    std::vector<std::string> constant = inside;
    constant.push_back(name);
    if (std::find(changed.begin(), changed.end(), constant) == changed.end())
      changed.push_back(constant);
  }
  find_changed_imports(x["model"], lists, options, inside, changed);
}

// Each imported file runs with its own constants: its defaults, overridden by
// those given for it from the outer run by the import's name (constants =
// list(inner = list(c = 2)); a list within it gives the constants of a file
// the imported file imports). Nothing else passes between the files, so a name
// in both does not clash.
RecipeValue with_import_constants(const RecipeValue &x, const RecipeValue &given, const PreparationOptions &options)
{
  if (!x.is_list())
    return x;
  RecipeValue output = x;
  if (!is_import(x) || !entry(x, "model").is_list())
  {
    for (size_t i = 0; i < x.size(); ++i)
      if (x[i].is_list())
      {
        const RecipeValue changed = with_import_constants(x[i], given, options);
        if (changed.identity() != x[i].identity()) // (what has no import in it stays as it is)
          output.replace(i, changed);
      }
    return output;
  }
  const std::string alias = x["import_name"].as_string();
  const RecipeValue &inner = x["model"];
  RecipeValue constants = entry(x, "constants").is_null() ? RecipeValue::list() : x["constants"];
  const RecipeValue &mine = entry(given, alias);
  const std::vector<std::string> declared = strings_of(entry(inner, "declared_constants")),
                                 read = strings_of(entry(entry(inner, "cpp_constants"), "names"));
  std::vector<std::string> inside;
  find_import_names(inner, inside);
  RecipeValue nested = RecipeValue::list();
  for (size_t i = 0; mine.is_list() && (i < mine.size()); ++i)
  {
    const std::string &name = mine.name_of(i);
    if (is_in(name, inside))
    {
      nested.set(name, mine[i]);
      continue;
    }
    if (!is_in(name, declared) && !is_in(name, read))
      ilike::stop("constants: " + alias + " = list(" + name + " = ...): the imported file " + alias + " has no constant " + name +
                  " (its constants: " + (declared.empty() ? "none" : joined(declared)) + ").");
    const RecipeValue &fixed = entry(entry(inner, "compiled_constants"), name);
    if (!fixed.is_null() && !same_value(fixed, mine[i], options))
      ilike::stop("The constant " + name + " of the imported file " + alias + " was fixed when that file was compiled (it is used in "
                  "model statements, moves on elements or calls to other languages), so it cannot be given another value.");
    if (mine[i].is_null())
      constants.erase(name);
    else
      constants.set(name, mine[i]);
  }
  check_constant_types(constants, entry(inner, "constant_types"), alias);
  std::vector<std::string> missing;
  const std::vector<std::string> outer = strings_of(entry(inner, "outer_constants"));
  for (const std::string &name : declared)
    if (!constants.contains(name) && !is_in(name, outer))
      add_once(missing, name);
  if (options.imports_complete && !missing.empty())
    ilike::stop("The imported file " + alias + " has constants with no default that are not given: " + joined(missing) +
                ". Give them from the run as constants = list(" + alias + " = list(" + missing[0] + " = ...)).");
  output.set("constants", constants);
  // the settings taken from the imported file's algorithm section
  // (particles = n) read its constants (the call's own arguments read the
  // importer's, in the engine); a constant still missing is reported there
  for (const std::string &argument : strings_of(entry(x, "inner_settings")))
  {
    const RecipeValue &value = entry(entry(x, "parameters"), argument);
    if (value.is_string() && (value.size() == 1) && constants.contains(value.as_string()))
    {
      RecipeValue parameters = output["parameters"];
      parameters.set(argument, constants[value.as_string()]);
      output.set("parameters", parameters);
    }
  }
  output.set("model", with_import_constants(inner, nested, options));
  return output;
}

// ---- what the models' compiled code is told before the run

// What the C++ of one file reads, as parameters["name"]
struct ConstantsRead
{
  std::string file; // ("": the file that is run)
  RecipeValue reads, constants;
  std::vector<std::string> outer;
};

void find_constants_read(const RecipeValue &x, std::vector<ConstantsRead> &read)
{
  if (!x.is_list())
    return;
  if (is_import(x) && !entry(entry(x, "model"), "cpp_constants").is_null())
    read.push_back({x["import_name"].as_string(), x["model"]["cpp_constants"], entry(x, "constants"),
                    strings_of(entry(x["model"], "outer_constants"))});
  for (size_t i = 0; i < x.size(); ++i)
    find_constants_read(x[i], read);
}

// The constants that the C++ functions of a recipe, and of the files it
// imports, read: put in the table that Parameters' read-only lookup uses for a
// name the parameters do not have. There is one table for the whole run, so a
// name read in two files needs one value.
void set_read_constants(PreparedRecipe &prepared, const PreparationOptions &options)
{
  std::vector<ConstantsRead> read = {{"", entry(prepared.recipe, "cpp_constants"), prepared.constants, {}}};
  find_constants_read(prepared.recipe, read);
  prepared.read_constants = RecipeValue::list();
  for (const ConstantsRead &r : read)
  {
    if (r.reads.is_null())
      continue;
    add_once(prepared.constant_setters, r.reads["setter"].as_string());
    const std::vector<std::string> declared = strings_of(entry(r.reads, "declared"));
    for (const std::string &name : strings_of(entry(r.reads, "names")))
    {
      const RecipeValue &value = entry(r.constants, name);
      if (value.is_null())
      {
        if (!is_in(name, declared) || is_in(name, r.outer))
          continue; // (a variable, or data)
        ilike::stop("The constant " + name + (r.file.empty() ? "" : " of the imported file " + r.file) + " is read by the file's C++ functions "
                    "and has no value: give it a default in the constants section, or a value for the run.");
      }
      const bool logical = (value.kind() == RecipeValue::Kind::Logical);
      if (!shape_of(value).numeric && !logical)
        continue; // (a string: Parameters holds numbers)
      auto as_numbers = [](const RecipeValue &v) { return (v.kind() == RecipeValue::Kind::Logical) ? RecipeValue(v.as_doubles()) : v; };
      const RecipeValue &already = entry(prepared.read_constants, name);
      if (!already.is_null() && !same_value(as_numbers(already), as_numbers(value), options))
        ilike::stop("The constant " + name + " is read by the C++ functions of two files of this run (the file and one it imports), with "
                    "different values: rename one of them.");
      prepared.read_constants.set(name, value);
    }
  }
}

// How the differential equations of a recipe, and of the files it imports, are
// solved: by the solver = ... of the algorithm chosen, or the default
void find_ode_solvers(const RecipeValue &x, RecipeValue constants, std::vector<OdeSolverChoice> &solvers)
{
  if (!x.is_list())
    return;
  if (!entry(x, "ode_setter").is_null())
  {
    OdeSolverChoice choice = {x["ode_setter"].as_string(), 1, 1e-6, 1e-6, 1e5, 10};
    if (!entry(x, "ode_solver").is_null())
    {
      const RecipeValue solver = bound_builtin(x["ode_solver"]["builtin"], "solver", constants, "", false);
      const std::string name = solver["builtin"].as_string();
      choice.method = (name == "rk4") ? 2 : (name == "implicit") ? 3 : 1;
      const RecipeValue &arguments = solver["arguments"];
      auto take = [&](const char *argument, double &value) { if (!entry(arguments, argument).is_null()) value = arguments[argument].as_double(); };
      double steps = choice.steps;
      take("tolerance", choice.tolerance);
      take("absolute_tolerance", choice.absolute_tolerance);
      take("max_steps", choice.max_steps);
      take("steps", steps);
      choice.steps = int(steps);
    }
    solvers.push_back(choice);
  }
  if (is_import(x))
    constants = entry(x, "constants").is_null() ? RecipeValue::list() : x["constants"];
  for (size_t i = 0; i < x.size(); ++i)
    find_ode_solvers(x[i], constants, solvers);
}

}

int chosen_section(const RecipeValue &recipe, const std::vector<std::string> &section)
{
  const std::vector<std::string> available = entry(recipe, "algorithms").names();
  if (section.empty())
  {
    if (available.size() > 1)
      ilike::stop("The recipe has several algorithms (" + joined(available) + "): choose one with algorithm = \"...\".");
    return available.empty() ? -1 : 0;
  }
  const auto found = std::find(available.begin(), available.end(), section[0]);
  if ((section.size() > 1) || (found == available.end()))
    ilike::stop("The recipe has no algorithm called " + joined(section) + " (algorithms: " +
                (available.empty() ? "none" : joined(available)) + ").");
  return int(found - available.begin());
}

PreparedRecipe prepare_recipe(const RecipeValue &recipe, const std::vector<std::string> &section_given,
                              const RecipeValue &constants_given, const PreparationOptions &options,
                              std::vector<std::string> &warnings)
{
  PreparedRecipe prepared;
  const int number = chosen_section(recipe, section_given);
  prepared.has_section = (number >= 0);
  const RecipeValue &section = prepared.has_section ? recipe["algorithms"][number] : nothing;

  // the section's entries among the recipe's, as the engine reads them
  RecipeValue &output = prepared.recipe;
  output = recipe;
  output.erase("algorithms");
  output.erase("source"); // (what compiling again needs: not the engine's)
  output.set("order_of_mcmc", RecipeValue()); // (the engine expects this entry, empty when there are no moves)
  prepared.settings = entry(section, "settings").is_null() ? RecipeValue::list() : section["settings"];
  if (section.is_list())
  {
    // what the section set, for the check that the algorithm run reads every line of it (check_section_keys)
    std::vector<std::string> keys, methods;
    for (const std::string &key : section.names())
      if ((key != "method") && (key != "settings"))
        add_once(keys, key);
    const RecipeValue &method = entry(section, "method");
    for (size_t i = 0; method.is_list() && (i < method.size()); ++i)
      for (const std::string &key : method[i].names())
        add_once(methods, key);
    output.set("ilike_section_keys", RecipeValue(keys));
    if (!methods.empty())
      output.set("ilike_section_methods", RecipeValue(methods));
    for (size_t i = 0; i < section.size(); ++i)
    {
      const std::string &key = section.name_of(i);
      if (key == "settings")
        continue;
      // the model's settings (the time index of a state-space model) and the
      // algorithm's are both method entries
      if ((key == "method") && entry(output, "method").is_list() && section[i].is_list())
      {
        RecipeValue all = output["method"];
        for (size_t k = 0; k < section[i].size(); ++k)
          all.push_back(section[i][k], section[i].name_of(k));
        output.set("method", all);
      }
      else
        output.set(key, section[i]);
    }
  }

  // the constants given: those of the file, and those of imported files (a list by the import's name)
  std::vector<std::string> imports;
  find_import_names(recipe, imports);
  RecipeValue given = RecipeValue::list(), import_given = RecipeValue::list();
  for (size_t i = 0; constants_given.is_list() && (i < constants_given.size()); ++i)
  {
    const std::string &name = constants_given.name_of(i);
    if (!is_in(name, imports) || import_given.contains(name))
      given.push_back(constants_given[i], name);
    else if (constants_given[i].is_list())
      import_given.push_back(constants_given[i], name);
    else
      ilike::stop("The constants of the imported file " + name + " are given as a list: " + name + " = list(name = value, ...).");
  }
  const std::vector<std::string> declared = strings_of(entry(recipe, "declared_constants"));
  std::vector<std::string> names = given.names();
  if (is_in("", names))
  {
    // a converted old file declares p1, p2, ...: an unnamed list is matched
    // to them in order, as in the old format
    if (!std::all_of(names.begin(), names.end(), [](const std::string &n) { return n.empty(); }) || declared.empty() ||
        !std::all_of(declared.begin(), declared.end(), is_place_name))
      ilike::stop("For a recipe in the ilike language, the run-time constants are given by name (constants = list(name = value, ...)).");
    const RecipeValue unnamed = given;
    given = RecipeValue::list();
    for (size_t i = 0; i < unnamed.size(); ++i)
      given.push_back(unnamed[i], "p" + std::to_string(i + 1));
    names = given.names();
  }

  // a name that nothing uses may be a misspelling, or one list shared by several files
  const std::vector<std::string> read = strings_of(entry(entry(recipe, "cpp_constants"), "names"));
  const RecipeValue &defaults = entry(recipe, "constants");
  std::vector<std::string> unknown;
  for (const std::string &name : names)
    if (!is_in(name, declared) && !is_in(name, read) && !defaults.contains(name) && !is_place_name(name))
    {
      RecipeValue texts = recipe;
      texts.erase("source");
      if (!mentioned_in(name, texts))
        add_once(unknown, name);
    }
  if (!unknown.empty())
    warnings.push_back("constants: " + joined(unknown) + (unknown.size() == 1 ? " is" : " are") + " not used: not declared in the "
                       "file's constants section, nor read by its C++ functions" +
                       (declared.empty() ? "" : " (declared: " + joined(declared) + ")") + ".");

  // constants fixed when compiling, given other values: compiled again
  std::vector<std::vector<std::string>> changed;
  for (const std::string &name : names)
  {
    const RecipeValue &fixed = entry(entry(recipe, "compiled_constants"), name);
    if (!fixed.is_null() && !same_value(fixed, given[name], options))
      changed.push_back({name});
  }
  if (options.can_compile_again)
  {
    find_changed_imports(recipe, import_given, options, {}, changed);
    if (!changed.empty())
    {
      prepared.compile_again = changed;
      prepared.given = given;
      for (size_t i = 0; i < import_given.size(); ++i)
        prepared.given.push_back(import_given[i], import_given.name_of(i));
      return prepared;
    }
  }
  else if (!changed.empty())
    ilike::stop("The constant " + changed[0][0] + " was fixed when the recipe was compiled (it is used in model statements, "
                "moves on elements or calls to other languages), so it cannot be given another value when running: "
                "compile again with compile(..., constants = list(" + changed[0][0] + " = ...)).");

  // the file's defaults, overridden by those given
  prepared.constants = defaults.is_null() ? RecipeValue::list() : defaults;
  for (const std::string &name : names)
    if (given[name].is_null())
      prepared.constants.erase(name);
    else
      prepared.constants.set(name, given[name]);
  check_constant_types(prepared.constants, entry(recipe, "constant_types"));
  if (!imports.empty())
    output = with_import_constants(output, import_given, options);
  if (options.sets_constants && options.imports_complete)
    set_read_constants(prepared, options);
  if (options.sets_constants)
    find_ode_solvers(output, prepared.constants, prepared.ode_solvers);

  // entries that only some algorithms take
  const RecipeValue &method = entry(section, "method");
  for (size_t i = 0; !options.likelihood_allowed && method.is_list() && (i < method.size()); ++i)
    if (method[i].contains("enk_likelihood_index"))
      ilike::stop("likelihood = [...] in an algorithm section (the factors the ensemble Kalman update uses) is for EnKF and IENKI.");
  if (!options.transform_allowed && !entry(output, "algorithm_transform").is_null())
    ilike::stop("transform = ... in an algorithm section is for IENKI; for MCMC and SMC, give it to each move "
                "(e.g. move m = metropolis(norm_rw(sigma, 0.5), transform = auto)).");
  return prepared;
}

// ---- starting values

void check_initial_values(const RecipeValue &initial_values, const RecipeValue &declarations, const RecipeValue &constants)
{
  for (size_t chain = 0; initial_values.is_list() && (chain < initial_values.size()); ++chain)
  {
    const RecipeValue &point = initial_values[chain];
    for (size_t i = 0; declarations.is_list() && (i < declarations.size()); ++i)
    {
      const std::string &name = declarations.name_of(i);
      const RecipeValue &declared = declarations[i];
      const std::string type = declared["type"].as_string();
      if (!point.contains(name) || (type == "any"))
        continue;
      const RecipeValue &value = point[name];
      const std::string where = "initial_values (chain " + std::to_string(chain + 1) + "): " + name;
      const Shape shape = shape_of(value);
      if (!shape.numeric)
        ilike::stop(where + " is not numeric.");
      const std::vector<size_t> sizes = shape.dimensions.empty() ? std::vector<size_t>{shape.length, 1} : shape.dimensions;
      // the sizes declared (not known: a constant that has no value)
      std::vector<double> wanted;
      std::vector<std::string> wanted_texts;
      const RecipeValue &all = declared["sizes"];
      for (size_t k = 0; k < all.size(); ++k)
      {
        const RecipeValue &size = (all.is_list() && all[k].is_string()) ? entry(constants, all[k].as_string()) : all.is_list() ? all[k] : nothing;
        const bool known = shape_of(size).numeric && !shape_of(size).kept && (size.size() > 0);
        wanted.push_back(known ? size.as_double() : -1.0);
        wanted_texts.push_back(known ? number_text(size.as_double()) : (size.is_string() && (size.size() == 1)) ? size.as_string() : "");
      }
      const std::vector<double> numbers = shape.kept ? std::vector<double>() : value.as_doubles();
      if (((type == "real") || (type == "int")) && (shape.length != 1))
        ilike::stop(where + " is declared " + type + ", but has " + std::to_string(shape.length) + " values.");
      if ((type == "int") && std::any_of(numbers.begin(), numbers.end(), [](double v) { return !std::isnan(v) && (v != std::nearbyint(v)); }))
        ilike::stop(where + " is declared int, but is not a whole number.");
      if (type == "vector")
      {
        if (*std::min_element(sizes.begin(), sizes.end()) != 1)
          ilike::stop(where + " is declared a vector, but is a " + sizes_text(sizes) + " matrix.");
        if (!wanted.empty() && (wanted[0] >= 0.0) && (double(shape.length) != wanted[0]))
          ilike::stop(where + " is declared vector[" + wanted_texts[0] + "], but has " + std::to_string(shape.length) + " values.");
      }
      if (type == "matrix")
        for (size_t k = 0; k < wanted.size(); ++k)
          if ((wanted[k] >= 0.0) && (k < sizes.size()) && (double(sizes[k]) != wanted[k]))
            ilike::stop(where + " is declared matrix[" + joined(wanted_texts) + "], but is " + sizes_text(sizes) + ".");
      const double lower = declared["lower"].as_double(), upper = declared["upper"].as_double();
      if (std::any_of(numbers.begin(), numbers.end(), [&](double v) { return (v < lower) || (v > upper); }))
        ilike::stop(where + " is declared on [" + number_text(lower) + ", " + number_text(upper) + "], but has a value outside it.");
    }
  }
}

// ---- what the chosen section says, as the engine takes it

RecipeValue section_method(const RecipeValue &recipe, const std::string &name)
{
  RecipeValue found;
  const RecipeValue &methods = entry(recipe, "method");
  for (size_t i = 0; methods.is_list() && (i < methods.size()); ++i)
  {
    if (!methods[i].contains(name))
      continue;
    const RecipeValue &method = methods[i][name];
    if ((name == "mcmc_weights") || (name == "enk_likelihood_index"))
    {
      found = RecipeValue::list();
      found.push_back(method, "func");
    }
    else if (method.contains("type") && method.contains("parameters"))
    {
      found = RecipeValue::list();
      found.push_back(method["type"], "method");
      found.push_back(method["parameters"], "values");
    }
  }
  return found;
}

RecipeValue section_sequences(const RecipeValue &recipe, const RecipeValue &constants, const std::string &name)
{
  RecipeValue found = RecipeValue::list();
  const RecipeValue &methods = entry(recipe, "method");
  for (size_t i = 0; methods.is_list() && (i < methods.size()); ++i)
  {
    if (!methods[i].contains(name))
      continue;
    const RecipeValue &block = methods[i][name];
    if (!block.contains("type") || !block.contains("variables") || !block.contains("parameters"))
      continue;
    RecipeValue arguments = RecipeValue::list();
    const RecipeValue &variable = block["variables"], &given = block["parameters"];
    if (!variable.is_string() || (variable.size() != 1) || !variable.as_string().empty())
      arguments.push_back(variable);
    for (size_t k = 0; k < given.size(); ++k)
    {
      const std::string &argument = given.name_of(k);
      if (!given[k].is_string() || (given[k].size() != 1))
      {
        arguments.push_back(given[k], argument);
        continue;
      }
      const std::string text = given[k].as_string();
      if (text.empty())
        continue;
      const RecipeValue &constant = entry(constants, text);
      if (constant.is_null() && argument.empty())
        ilike::stop(name + " ilike::" + block["type"].as_string() + ": " + text + " uses " + text + ", which is not a run-time constant (in constants).");
      arguments.push_back(constant.is_null() ? given[k] : constant, argument);
    }
    RecipeValue sequence = RecipeValue::list();
    sequence.push_back(block["type"], "builtin");
    sequence.push_back(arguments, "arguments");
    found.push_back(sequence);
  }
  if (found.size() == 0)
    return RecipeValue();
  RecipeValue output = RecipeValue::list();
  output.push_back(found, "sequences");
  return output;
}

}
