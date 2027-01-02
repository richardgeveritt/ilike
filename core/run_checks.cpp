// Runs the checks stored as data (tests/testthat/checks, whose README.md describes their form)
// without R: each model file is parsed, its C++ written and compiled, loaded, and run.
//
//   run_checks <model_compiler.txt> <folder for compiled models and results> <folder of a check> ...
//
// One line for each run: ok, FAILED, or skipped and why, with the value it returned. Skipped are
// the checks whose model has functions in another language, those of old files, which R converts,
// and the runs of which a part is written in R.
//
// Models are compiled and run by the C interface (ilike_c.h), as another language would. What they
// stored is read by the C++ underneath.

#include "ilike_c.h"

#include "held_table.h"
#include "results_quantities.h"
#include <boost/property_tree/json_parser.hpp>
#include <boost/property_tree/ptree.hpp>
#include <cstdio>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <map>
#include <memory>
#include <sstream>

using namespace ilike;
typedef boost::property_tree::ptree Json; // (numbers are text in it)

static std::string text_of(const Json &json, const std::string &name, const std::string &otherwise = "")
{
  const auto found = json.find(name);
  return (found == json.not_found()) ? otherwise : found->second.data();
}

static bool is_number(const std::string &text, double &value)
{
  char *end = NULL;
  value = std::strtod(text.c_str(), &end);
  return !text.empty() && (*end == '\0');
}

// a number, a list (a vector), a matrix ({"rows", "columns", "by_columns"}) or named values
static RecipeValue value_of(const Json &json)
{
  double number = 0.0;
  if (json.empty())
    return is_number(json.data(), number) ? RecipeValue(number) : RecipeValue(json.data());
  if (json.find("by_columns") != json.not_found())
  {
    const std::vector<double> values = value_of(json.get_child("by_columns")).as_doubles();
    return RecipeValue(arma::mat(values.data(), json.get<size_t>("rows"), json.get<size_t>("columns")));
  }
  if (json.begin()->first.empty())
  {
    std::vector<double> values;
    for (const auto &item : json)
      if (is_number(item.second.data(), number))
        values.push_back(number);
    if (values.size() == json.size())
      return RecipeValue(values);
  }
  RecipeValue list = RecipeValue::list();
  for (const auto &item : json)
    list.push_back(value_of(item.second), item.first);
  return list;
}

static RecipeValue child(const Json &json, const std::string &name)
{
  const auto found = json.find(name);
  // (an empty object, {}, is read as an empty text)
  return ((found == json.not_found()) || (found->second.empty() && found->second.data().empty())) ? RecipeValue::list() : value_of(found->second);
}

struct Skip
{
  std::string why;
};

// ---- the C interface: a value for each of its own, released when it goes

struct Owned
{
  ilike_value *value;
  explicit Owned(ilike_value *given = NULL) : value(given) {}
  ~Owned() { ilike_value_release(this->value); }
  Owned(const Owned &) = delete;
  Owned &operator=(const Owned &) = delete;
};

static void refuse(const std::string &why)
{
  // (a method, or a part of one, that R alone has)
  if (why.find("can only be used from R in this version") != std::string::npos)
    throw Skip{why};
  throw std::runtime_error(why);
}

static void good(ilike_status status)
{
  if (status != ILIKE_OK)
    refuse(ilike_last_error());
}

static ilike_value *to_c(const RecipeValue &x)
{
  ilike_value *output = NULL;
  if (x.is_list())
  {
    output = ilike_value_list();
    for (size_t i = 0; i < x.size(); ++i)
    {
      const Owned entry(to_c(x[i]));
      good(ilike_list_add(output, x.name_of(i).c_str(), entry.value));
    }
  }
  else if (x.is_string())
  {
    std::vector<const char *> texts;
    for (const std::string &text : x.strings())
      texts.push_back(text.c_str());
    output = ilike_value_texts(texts.data(), texts.size());
  }
  else if (x.is_matrix())
    output = ilike_value_matrix(x.matrix().memptr(), x.matrix().n_rows, x.matrix().n_cols);
  else if (x.is_real())
    output = ilike_value_reals(x.reals().data(), x.size());
  else
    output = ilike_value_logicals(x.ints().data(), x.size());
  if (output == NULL)
    good(ILIKE_ERROR);
  return output;
}

static RecipeValue from_c(const ilike_value *x)
{
  const size_t n = ilike_value_length(x);
  switch (ilike_value_kind(x))
  {
    case ILIKE_LOGICALS: return RecipeValue::logicals(std::vector<int>(ilike_value_get_integers(x), ilike_value_get_integers(x) + n));
    case ILIKE_INTEGERS: return RecipeValue::integers(std::vector<int>(ilike_value_get_integers(x), ilike_value_get_integers(x) + n));
    case ILIKE_REALS: return RecipeValue(std::vector<double>(ilike_value_get_reals(x), ilike_value_get_reals(x) + n));
    case ILIKE_MATRIX: return RecipeValue(arma::mat(ilike_value_get_reals(x), ilike_value_rows(x), ilike_value_columns(x)));
    case ILIKE_TEXTS:
    {
      std::vector<std::string> texts;
      for (size_t i = 0; i < n; ++i)
        texts.push_back(ilike_value_get_text(x, i));
      return RecipeValue(texts);
    }
    case ILIKE_LIST:
    {
      RecipeValue list = RecipeValue::list();
      for (size_t i = 0; i < n; ++i)
        list.push_back(from_c(ilike_list_entry(x, i)), ilike_list_name(x, i));
      return list;
    }
    default: return RecipeValue();
  }
}

// what the interface tells the program, and the room that it asks for
static std::string notes;
static arma::mat smoothed;

static void note(void *, const char *text)
{
  notes += std::string(text) + "\n";
}

// (an ensemble smoother's members: one row for each, and the times and then the variables side by side)
static double *make_array(void *, const char *, const size_t *sizes, size_t, const char *const *, size_t)
{
  smoothed.set_size(sizes[0], sizes[1] * sizes[2]);
  return smoothed.memptr();
}

static RecipeValue run_entry(ilike_model model, const Json &run, const std::filesystem::path &results)
{
  RecipeValue options = RecipeValue::list();
  double seed = 0.0;
  if (is_number(text_of(run, "seed"), seed))
    options.push_back(seed, "seed");
  options.push_back(results.filename().string(), "results_name");
  options.push_back(results.parent_path().string(), "results_path");
  if (child(run, "initial_values").size() > 0)
    options.push_back(child(run, "initial_values"), "initial_values");
  const Owned constants(to_c(child(run, "constants"))), given(to_c(options));
  const std::string section = text_of(run, "algorithm");
  smoothed.reset();
  ilike_run prepared = 0;
  good(ilike_prepare(model, text_of(run, "function").c_str(), section.empty() ? NULL : section.c_str(), constants.value, given.value, &prepared));
  Owned found;
  const ilike_status status = ilike_run_start(prepared, &found.value);
  const std::string why = ilike_last_error();
  good(ilike_run_release(prepared));
  if (status != ILIKE_OK)
    refuse(why);
  RecipeValue output = from_c(found.value);
  if (!smoothed.is_empty())
    output.push_back(smoothed, "smoothed");
  return output;
}

static std::vector<std::string> texts_of(const Json &json)
{
  std::vector<std::string> output;
  for (const auto &item : json)
    output.push_back(item.second.data());
  return output;
}

static RecipeValue evaluate(ilike_model model, const Json &run)
{
  RecipeValue inputs = RecipeValue::list();
  for (const auto &item : run)
    for (const char *name : {"parameters", "seed", "factors", "variable", "points", "draws", "log_weights", "data", "time"})
      if (item.first == name)
        inputs.push_back(child(run, name), name);
  if (run.find("variables") != run.not_found())
    inputs.push_back(texts_of(run.get_child("variables")), "variables");
  if (run.find("parameters_list") != run.not_found())
  {
    RecipeValue list = RecipeValue::list();
    for (const auto &item : run.get_child("parameters_list"))
      list.push_back(value_of(item.second));
    inputs.push_back(list, "parameters_list");
  }
  const Owned constants(to_c(child(run, "constants"))), given(to_c(inputs));
  const std::string section = text_of(run, "algorithm"), what = text_of(run, "function").substr(std::string("evaluate_").size());
  Owned found;
  good(ilike_evaluate(model, what.c_str(), section.empty() ? NULL : section.c_str(), constants.value, given.value, &found.value));
  return from_c(found.value);
}

// "0.5", or "2 x 3: 0.5 ..." with all digits
static std::string digits(const arma::mat &value)
{
  std::string text;
  if (value.n_elem != 1)
    text = std::to_string(value.n_rows) + " x " + std::to_string(value.n_cols) + ":";
  for (double x : value)
  {
    char number[40];
    std::snprintf(number, sizeof(number), "%.17g", x);
    text += (text.empty() ? "" : " ") + std::string(number);
  }
  return text;
}

static RecipeValue help(const Json &run)
{
  const Owned inputs(to_c(child(run, "arguments")));
  Owned found;
  good(ilike_helper(text_of(run, "function").substr(std::string("helper_").size()).c_str(), inputs.value, &found.value));
  return from_c(found.value);
}

// the part of a returned list that name picks: a name, or a path of them
static RecipeValue part_of(RecipeValue value, const Json &name)
{
  for (const std::string &key : name.empty() ? std::vector<std::string>{name.data()} : texts_of(name))
  {
    if (!value.is_list() || !value.contains(key))
      ilike::stop("the value has no part " + key);
    const RecipeValue part = value[key];
    value = part;
  }
  return value;
}

static TablePlace place_of(const std::string &folder, const Json &expected)
{
  return {folder, text_of(expected, "table"), expected.get<int>("nesting_level", 0), expected.get<int>("factor", 1)};
}

// What is wrong with the results, by the expectations of the run ("": nothing). found: all that was
// returned, and its value, if it is a number with details beside it.
static std::string compare(const RecipeValue &found, const RecipeValue &value, const std::string &folder, const Json &expectations)
{
  std::string wrong;
  for (const auto &item : expectations)
  {
    const Json &expected = item.second;
    const std::string quantity = text_of(expected, "quantity");
    const bool named = expected.find("name") != expected.not_found();
    if (quantity == "table")
    {
      const TableShape shape = shape_of_table(place_of(folder, expected));
      if (shape.columns != texts_of(expected.get_child("columns")))
        wrong += " the table " + text_of(expected, "table") + " has other columns;";
      if (shape.rows != expected.get<size_t>("rows", shape.rows) || (shape.rows == 0))
        wrong += " the table " + text_of(expected, "table") + " has " + std::to_string(shape.rows) + " rows;";
      const RecipeValue attributes = child(expected, "attributes"), known = describe_results(folder);
      for (size_t i = 0; i < attributes.size(); ++i)
        if (!known.contains(attributes.name_of(i)) || (known[attributes.name_of(i)].as_double() != attributes[i].as_double()))
          wrong += " " + attributes.name_of(i) + " is not " + digits(attributes[i].as_matrix()) + ";";
      continue;
    }
    RecipeValue got;
    if (quantity == "log_evidence")
      got = value;
    else if (quantity == "value")
      got = named ? part_of(found, expected.get_child("name")) : value;
    else if (quantity == "entry")
      got = entry_of_table(place_of(folder, expected), text_of(expected, "column"), child(expected, "where"));
    else if ((quantity == "mean") || (quantity == "variance"))
    {
      const int element = expected.get<int>("element");
      Moments moments;
      if (expected.find("variable") != expected.not_found())
        moments = moments_in_table(place_of(folder, expected), text_of(expected, "variable"), element);
      else // (of a returned matrix, over its rows)
      {
        const arma::colvec column = (named ? part_of(found, expected.get_child("name")) : value).as_matrix().col(size_t(element - 1));
        moments = moments_of(std::vector<double>(column.begin(), column.end()));
      }
      got = (quantity == "mean") ? moments.mean : moments.variance;
    }
    else
      throw Skip{"the quantity " + quantity + " is not known to this runner"};
    const RecipeValue wanted = value_of(expected.get_child("value"));
    if (wanted.is_string())
    {
      if (!got.is_string() || (got.as_strings() != wanted.as_strings()))
        wrong += " " + quantity + " should be " + wanted.as_string() + ";";
      continue;
    }
    const arma::mat right = wanted.as_matrix(), have = got.as_matrix();
    if ((have.n_elem != right.n_elem) || (wanted.is_matrix() && (have.n_rows != right.n_rows)) ||
        !(arma::abs(arma::vectorise(have) - arma::vectorise(right)).max() <= expected.get<double>("tolerance")))
      wrong += " " + quantity + " " + text_of(expected, "variable") + text_of(expected, "column") + " is " + digits(have) + " and should be " + digits(right) + " to " +
               text_of(expected, "tolerance") + ";";
  }
  return wrong;
}

// What a run returned and stored, to compare with another run: but for the seconds that it took.
struct Stored
{
  RecipeValue value;
  std::shared_ptr<HeldTable> table;
};

static Stored stored_by(const RecipeValue &value, const std::string &folder)
{
  Stored output{value, nullptr};
  if (!std::filesystem::is_directory(folder))
    return output;
  output.table = std::make_shared<HeldTable>();
  read_named_table({folder}, *output.table);
  output.table->real.erase("Time"); // (of pairs of chains, Time counts steps, and is a whole number)
  return output;
}

static bool same(const std::vector<double> &a, const std::vector<double> &b)
{
  return (a.size() == b.size()) && std::equal(a.begin(), a.end(), b.begin(), [](double x, double y) { return (x == y) || (std::isnan(x) && std::isnan(y)); });
}

static bool same(const Stored &a, const Stored &b)
{
  if (a.value.is_numeric() != b.value.is_numeric() || (a.value.is_numeric() && !same(a.value.as_doubles(), b.value.as_doubles())))
    return false;
  if (!a.table || !b.table)
    return !a.table && !b.table;
  if ((a.table->names != b.table->names) || (a.table->integer != b.table->integer) || (a.table->text.size() != b.table->text.size()))
    return false;
  for (const auto &column : a.table->real)
    if ((b.table->real.count(column.first) == 0) || !same(column.second, b.table->real[column.first]))
      return false;
  for (const auto &column : a.table->text)
    if ((b.table->text.count(column.first) == 0) || (column.second.rows != b.table->text[column.first].rows))
      return false;
  return true;
}

int main(int argc, char **argv)
{
  if (argc < 4)
  {
    std::cerr << "usage: run_checks <model_compiler.txt> <folder for compiled models and results> <folder of a check> ..." << std::endl;
    return 2;
  }
  const std::filesystem::path work = std::filesystem::absolute(argv[2]), results = work / "check_results";
  ilike_front_end front_end = {sizeof(ilike_front_end), NULL, note, note, NULL, NULL, NULL, NULL, NULL, NULL, make_array};
  good(ilike_set_front_end(&front_end));
  good(ilike_set_threads(2));
  RecipeValue compiling = RecipeValue::list();
  compiling.push_back(argv[1], "settings");
  compiling.push_back((work / "compiled_models").string(), "cache");
  compiling.push_back(600.0, "time_limit");
  const Owned compile_options(to_c(compiling));
  int failures = 0, ok = 0, skipped = 0;
  for (int i = 3; i < argc; ++i)
  {
    const std::filesystem::path folder(argv[i]);
    Json check;
    boost::property_tree::read_json((folder / "check.json").string(), check);
    ilike_model model = 0;
    std::string why;
    if (check.find("needs") != check.not_found())
    {
      for (const auto &need : check.get_child("needs"))
        why += (why.empty() ? "needs " : ", ") + need.second.data();
    }
    else if (check.find("file") != check.not_found())
    {
      const std::string file = (folder / text_of(check, "file")).string();
      const char *const names[1] = {file.c_str()};
      const ilike_files files = {names, NULL, 1};
      if (ilike_compile(&files, NULL, compile_options.value, &model) != ILIKE_OK)
        why = std::string("not compiled: ") + ilike_last_error();
    }
    std::map<std::string, Stored> by_name; // (for identical_to and differs_from)
    int number = 0;
    for (const auto &item : check.get_child("runs"))
    {
      const Json &run = item.second;
      const std::string name = folder.filename().string() + " " + std::to_string(++number) + " " + text_of(run, "function");
      const std::string refusal = text_of(run, "error");
      std::filesystem::remove_all(results / (folder.filename().string() + "_" + std::to_string(number)));
      std::filesystem::create_directories(results);
      std::string outcome = "ok", said;
      const size_t noted = notes.size();
      try
      {
        if (!why.empty() && (refusal.empty() || (why.find(refusal) == std::string::npos)))
          throw Skip{why};
        if (why.empty())
        {
          const std::string function = text_of(run, "function");
          const std::string stored = (results / (folder.filename().string() + "_" + std::to_string(number))).string();
          const RecipeValue found = (function.compare(0, 9, "evaluate_") == 0) ? evaluate(model, run)
                                    : (function.compare(0, 7, "helper_") == 0) ? help(run) : run_entry(model, run, stored);
          const RecipeValue result = (found.is_list() && found.contains("value")) ? found["value"] : found;
          std::string wrong;
          if (!refusal.empty())
            wrong = " should be refused: " + refusal;
          else
          {
            for (const Json *expectations : {static_cast<const Json *>(&check), &run})
              if (expectations->find("expect") != expectations->not_found())
                wrong += compare(found, result, stored, expectations->get_child("expect"));
            const std::string said_by_it = notes.substr(noted);
            for (const char *kind : {"message", "warning"})
              if (said_by_it.find(text_of(run, kind)) == std::string::npos)
                wrong += std::string(" no ") + kind + " says: " + text_of(run, kind) + ";";
            const std::string name = text_of(run, "name"), like = text_of(run, "identical_to"), unlike = text_of(run, "differs_from");
            if (!name.empty() || !like.empty() || !unlike.empty())
            {
              const Stored here = stored_by(result, stored);
              if (!like.empty() && !same(here, by_name.at(like)))
                wrong += " its results are not those of " + like + ";";
              if (!unlike.empty() && same(here, by_name.at(unlike)))
                wrong += " its results are those of " + unlike + ";";
              if (!name.empty())
                by_name[name] = here;
            }
          }
          if (!wrong.empty())
            outcome = "FAILED";
          said = (result.is_numeric() ? digits(result.as_matrix()) : std::string("(no number)")) + (wrong.empty() ? "" : " |" + wrong);
        }
        else
          said = "refused";
      }
      catch (const Skip &skip)
      {
        outcome = "skipped";
        said = skip.why;
      }
      catch (const std::exception &error)
      {
        const bool wanted = !refusal.empty() && (std::string(error.what()).find(refusal) != std::string::npos);
        outcome = wanted ? "ok" : "FAILED";
        said = wanted ? "refused" : std::string("stopped: ") + error.what();
      }
      (outcome == "ok" ? ok : (outcome == "skipped" ? skipped : failures)) += 1;
      std::cout << outcome << " | " << name << " | " << said << std::endl;
    }
    if (model != 0)
      good(ilike_model_release(model));
  }
  std::cout << ok << " ok, " << failures << " failed, " << skipped << " skipped" << std::endl;
  return ((failures == 0) && (ok > 0)) ? 0 : 1;
}
