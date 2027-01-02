// Runs the checks stored as data (tests/testthat/checks, whose README.md describes their form)
// without R: each model file is parsed, its C++ written and compiled, loaded, and run.
//
//   run_checks <model_compiler.txt> <folder for compiled models and results> <folder of a check> ...
//
// One line for each run: ok, FAILED, or skipped and why, with the value it returned. Skipped are
// the checks whose model has functions in another language, those of old files, which R converts,
// and the runs of which a part is written in R.
//
// It includes the C interface (ilike_c.h) and nothing else of ilike, as a program in another
// language would: that it compiles shows that the interface is enough.

#include "ilike_c.h"

#include <boost/property_tree/json_parser.hpp>
#include <boost/property_tree/ptree.hpp>
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <map>
#include <stdexcept>
#include <string>
#include <vector>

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

// A value as this program holds it: numbers (a vector, or a matrix by columns), texts, or a list
struct Value
{
  enum Kind { Nothing, Numbers, Texts, List } kind = Nothing;
  std::vector<double> numbers;
  bool matrix = false;
  size_t rows = 0, columns = 0; // (of a vector: its length, and 1)
  std::vector<std::string> texts;
  std::vector<std::pair<std::string, Value>> entries; // (by name: "" for none)

  Value() {}
  Value(double x) : Value(std::vector<double>{x}) {}
  Value(const std::vector<double> &x) : kind(Numbers), numbers(x), rows(x.size()), columns(1) {}
  Value(const std::string &x) : Value(std::vector<std::string>{x}) {}
  Value(const std::vector<std::string> &x) : kind(Texts), texts(x) {}
  Value(const std::vector<double> &by_columns, size_t rows_in, size_t columns_in) : kind(Numbers), numbers(by_columns), matrix(true), rows(rows_in), columns(columns_in) {}
  static Value list()
  {
    Value output;
    output.kind = List;
    return output;
  }
  void add(const Value &x, const std::string &name = "") { this->entries.emplace_back(name, x); }
  const Value *find(const std::string &name) const
  {
    for (const auto &entry : this->entries)
      if (entry.first == name)
        return &entry.second;
    return NULL;
  }
};

// a number, a list (a vector), a matrix ({"rows", "columns", "by_columns"}) or named values
static Value value_of(const Json &json)
{
  double number = 0.0;
  if (json.empty())
    return is_number(json.data(), number) ? Value(number) : Value(json.data());
  if (json.find("by_columns") != json.not_found())
  {
    const size_t rows = json.get<size_t>("rows"), columns = json.get<size_t>("columns");
    const std::vector<double> values = value_of(json.get_child("by_columns")).numbers;
    if (values.size() != rows * columns)
      throw std::runtime_error("a matrix of check.json has not as many numbers as its size says");
    return Value(values, rows, columns);
  }
  if (json.begin()->first.empty())
  {
    std::vector<double> values;
    for (const auto &item : json)
      if (is_number(item.second.data(), number))
        values.push_back(number);
    if (values.size() == json.size())
      return Value(values);
  }
  Value list = Value::list();
  for (const auto &item : json)
    list.add(value_of(item.second), item.first);
  return list;
}

static Value child(const Json &json, const std::string &name)
{
  const auto found = json.find(name);
  // (an empty object, {}, is read as an empty text)
  return ((found == json.not_found()) || (found->second.empty() && found->second.data().empty())) ? Value::list() : value_of(found->second);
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

static ilike_value *to_c(const Value &x)
{
  ilike_value *output = NULL;
  if (x.kind == Value::List)
  {
    output = ilike_value_list();
    for (const auto &item : x.entries)
    {
      const Owned entry(to_c(item.second));
      good(ilike_list_add(output, item.first.c_str(), entry.value));
    }
  }
  else if (x.kind == Value::Texts)
  {
    std::vector<const char *> texts;
    for (const std::string &text : x.texts)
      texts.push_back(text.c_str());
    output = ilike_value_texts(texts.data(), texts.size());
  }
  else
    output = x.matrix ? ilike_value_matrix(x.numbers.data(), x.rows, x.columns) : ilike_value_reals(x.numbers.data(), x.numbers.size());
  if (output == NULL)
    good(ILIKE_ERROR);
  return output;
}

static Value from_c(const ilike_value *x)
{
  const size_t n = ilike_value_length(x);
  switch (ilike_value_kind(x))
  {
    case ILIKE_LOGICALS:
    case ILIKE_INTEGERS: return Value(std::vector<double>(ilike_value_get_integers(x), ilike_value_get_integers(x) + n));
    case ILIKE_REALS: return Value(std::vector<double>(ilike_value_get_reals(x), ilike_value_get_reals(x) + n));
    case ILIKE_MATRIX: return Value(std::vector<double>(ilike_value_get_reals(x), ilike_value_get_reals(x) + n), ilike_value_rows(x), ilike_value_columns(x));
    case ILIKE_TEXTS:
    {
      std::vector<std::string> texts;
      for (size_t i = 0; i < n; ++i)
        texts.push_back(ilike_value_get_text(x, i));
      return Value(texts);
    }
    case ILIKE_LIST:
    {
      Value list = Value::list();
      for (size_t i = 0; i < n; ++i)
        list.add(from_c(ilike_list_entry(x, i)), ilike_list_name(x, i));
      return list;
    }
    default: return Value();
  }
}

// what the interface tells the program, and the room that it asks for
static std::string notes;
static Value smoothed;

static void note(void *, const char *text)
{
  notes += std::string(text) + "\n";
}

// (an ensemble smoother's members: one row for each, and the times and then the variables side by side)
static double *make_array(void *, const char *, const size_t *sizes, size_t, const char *const *, size_t)
{
  smoothed = Value(std::vector<double>(sizes[0] * sizes[1] * sizes[2]), sizes[0], sizes[1] * sizes[2]);
  return smoothed.numbers.data();
}

static Value run_entry(ilike_model model, const Json &run, const std::filesystem::path &results)
{
  Value options = Value::list();
  double seed = 0.0;
  if (is_number(text_of(run, "seed"), seed))
    options.add(seed, "seed");
  options.add(results.filename().string(), "results_name");
  options.add(results.parent_path().string(), "results_path");
  if (!child(run, "initial_values").entries.empty())
    options.add(child(run, "initial_values"), "initial_values");
  const Owned constants(to_c(child(run, "constants"))), given(to_c(options));
  const std::string section = text_of(run, "algorithm");
  smoothed = Value();
  ilike_run prepared = 0;
  good(ilike_prepare(model, text_of(run, "function").c_str(), section.empty() ? NULL : section.c_str(), constants.value, given.value, &prepared));
  Owned found;
  const ilike_status status = ilike_run_start(prepared, &found.value);
  const std::string why = ilike_last_error();
  good(ilike_run_release(prepared));
  if (status != ILIKE_OK)
    refuse(why);
  Value output = from_c(found.value);
  if (smoothed.kind == Value::Numbers)
    output.add(smoothed, "smoothed");
  return output;
}

static std::vector<std::string> texts_of(const Json &json)
{
  std::vector<std::string> output;
  for (const auto &item : json)
    output.push_back(item.second.data());
  return output;
}

static Value evaluate(ilike_model model, const Json &run)
{
  Value inputs = Value::list();
  for (const auto &item : run)
    for (const char *name : {"parameters", "seed", "factors", "variable", "points", "draws", "log_weights", "data", "time"})
      if (item.first == name)
        inputs.add(child(run, name), name);
  if (run.find("variables") != run.not_found())
    inputs.add(texts_of(run.get_child("variables")), "variables");
  if (run.find("parameters_list") != run.not_found())
  {
    Value list = Value::list();
    for (const auto &item : run.get_child("parameters_list"))
      list.add(value_of(item.second));
    inputs.add(list, "parameters_list");
  }
  const Owned constants(to_c(child(run, "constants"))), given(to_c(inputs));
  const std::string section = text_of(run, "algorithm"), what = text_of(run, "function").substr(std::string("evaluate_").size());
  Owned found;
  good(ilike_evaluate(model, what.c_str(), section.empty() ? NULL : section.c_str(), constants.value, given.value, &found.value));
  return from_c(found.value);
}

// "0.5", or "2 x 3: 0.5 ..." with all digits
static std::string digits(const Value &value)
{
  std::string text;
  if (value.numbers.size() != 1)
    text = std::to_string(value.rows) + " x " + std::to_string(value.columns) + ":";
  for (double x : value.numbers)
  {
    char number[40];
    std::snprintf(number, sizeof(number), "%.17g", x);
    text += (text.empty() ? "" : " ") + std::string(number);
  }
  return text;
}

static Value help(const Json &run)
{
  const Owned inputs(to_c(child(run, "arguments")));
  Owned found;
  good(ilike_helper(text_of(run, "function").substr(std::string("helper_").size()).c_str(), inputs.value, &found.value));
  return from_c(found.value);
}

// the part of a returned list that name picks: a name, or a path of them
static Value part_of(Value value, const Json &name)
{
  for (const std::string &key : name.empty() ? std::vector<std::string>{name.data()} : texts_of(name))
  {
    const Value *const part = value.find(key);
    if (part == NULL)
      throw std::runtime_error("the value has no part " + key);
    value = Value(*part);
  }
  return value;
}

// what the core works out of a table: the quantity, where the expectation says
static Value quantity_of(const std::string &folder, const std::string &what, const Json &expected)
{
  Value place = Value::list();
  for (const char *name : {"table", "nesting_level", "factor"})
    if (expected.find(name) != expected.not_found())
      place.add(child(expected, name), name);
  for (const char *name : (what == "entry") ? std::vector<const char *>{"column", "where"} : (what == "shape") ? std::vector<const char *>() : std::vector<const char *>{"variable", "element"})
    place.add(child(expected, name), name);
  const Owned given(to_c(place));
  Owned found;
  good(ilike_results_quantity(folder.c_str(), what.c_str(), given.value, &found.value));
  return from_c(found.value);
}

// What is wrong with the results, by the expectations of the run ("": nothing). found: all that was
// returned, and its value, if it is a number with details beside it.
static std::string compare(const Value &found, const Value &value, const std::string &folder, const Json &expectations)
{
  std::string wrong;
  for (const auto &item : expectations)
  {
    const Json &expected = item.second;
    const std::string quantity = text_of(expected, "quantity");
    const bool named = expected.find("name") != expected.not_found();
    if (quantity == "table")
    {
      const Value shape = quantity_of(folder, "shape", expected);
      const size_t rows = size_t(shape.find("rows")->numbers.at(0));
      if (shape.find("columns")->texts != texts_of(expected.get_child("columns")))
        wrong += " the table " + text_of(expected, "table") + " has other columns;";
      if (rows != expected.get<size_t>("rows", rows) || (rows == 0))
        wrong += " the table " + text_of(expected, "table") + " has " + std::to_string(rows) + " rows;";
      Owned description;
      good(ilike_results_describe(folder.c_str(), &description.value));
      const Value known = from_c(description.value);
      for (const auto &attribute : child(expected, "attributes").entries)
      {
        const Value *const found_there = known.find(attribute.first);
        if ((found_there == NULL) || (found_there->numbers != attribute.second.numbers))
          wrong += " " + attribute.first + " is not " + digits(attribute.second) + ";";
      }
      continue;
    }
    Value got;
    if (quantity == "log_evidence")
      got = value;
    else if (quantity == "value")
      got = named ? part_of(found, expected.get_child("name")) : value;
    else if ((quantity == "entry") || (((quantity == "mean") || (quantity == "variance")) && (expected.find("variable") != expected.not_found())))
      got = quantity_of(folder, quantity, expected);
    else if ((quantity == "mean") || (quantity == "variance")) // (of a returned matrix, over its rows)
    {
      const Value whole = named ? part_of(found, expected.get_child("name")) : value;
      const size_t column = expected.get<size_t>("element") - 1;
      if (column >= whole.columns)
        throw std::runtime_error("the value has no column " + std::to_string(column + 1));
      Value inputs = Value::list();
      inputs.add(std::vector<double>(whole.numbers.begin() + long(column * whole.rows), whole.numbers.begin() + long((column + 1) * whole.rows)), "values");
      const Owned given(to_c(inputs));
      Owned moments;
      good(ilike_helper("moments", given.value, &moments.value));
      got = part_of(from_c(moments.value), Json(quantity));
    }
    else
      throw Skip{"the quantity " + quantity + " is not known to this runner"};
    const Value wanted = value_of(expected.get_child("value"));
    if (wanted.kind == Value::Texts)
    {
      if (got.texts != wanted.texts)
        wrong += " " + quantity + " should be " + wanted.texts.at(0) + ";";
      continue;
    }
    const double tolerance = expected.get<double>("tolerance");
    bool close = (got.numbers.size() == wanted.numbers.size()) && (!wanted.matrix || (got.rows == wanted.rows));
    for (size_t i = 0; close && (i < wanted.numbers.size()); ++i)
      close = std::abs(got.numbers[i] - wanted.numbers[i]) <= tolerance; // (not if it is NaN)
    if (!close)
      wrong += " " + quantity + " " + text_of(expected, "variable") + text_of(expected, "column") + " is " + digits(got) + " and should be " + digits(wanted) + " to " +
               text_of(expected, "tolerance") + ";";
  }
  return wrong;
}

// A table in this program's memory
struct Column
{
  std::string name;
  std::vector<double> reals;
  std::vector<int32_t> integers; // and logicals, and the numbers of texts
  std::vector<std::string> texts;
};

struct Table
{
  size_t rows = 0;
  std::vector<Column> columns;
  std::string wrong; // (what the interface did that its header does not say)

  static Table &of(void *context) { return *static_cast<Table *>(context); }
  static int32_t set_rows(void *context, size_t n)
  {
    Table &table = of(context);
    if (!table.columns.empty() || (table.rows != 0))
      table.wrong = "rows was not called first, and once";
    table.rows = n;
    table.columns.reserve(1000); // (the columns stay where they are)
    return 0;
  }
  Column &add(const char *name)
  {
    if (this->columns.size() == this->columns.capacity())
      throw std::runtime_error("more columns than this program expects");
    this->columns.push_back(Column());
    this->columns.back().name = name;
    return this->columns.back();
  }
  static double *reals(void *context, const char *name)
  {
    Column &column = of(context).add(name);
    column.reals.resize(of(context).rows);
    return column.reals.data();
  }
  static int32_t *integers(void *context, const char *name, int32_t)
  {
    Column &column = of(context).add(name);
    column.integers.resize(of(context).rows);
    return column.integers.data();
  }
  static int32_t *codes(void *context, const char *name, const char *const *texts, size_t number, int32_t)
  {
    Column &column = of(context).add(name);
    column.texts.assign(texts, texts + number);
    column.integers.assign(of(context).rows, -2); // (which none may be)
    return column.integers.data();
  }
};

// What a run returned and stored, to compare with another run: but for the seconds that it took.
struct Stored
{
  Value value;
  bool has_table = false;
  Table table;
};

static Stored stored_by(const Value &value, const std::string &folder)
{
  Stored output;
  output.value = value;
  if (!std::filesystem::is_directory(folder))
    return output;
  const ilike_table_maker maker = {sizeof(ilike_table_maker), &output.table, Table::set_rows, Table::reals, Table::integers, Table::codes};
  good(ilike_read_table(folder.c_str(), NULL, NULL, &maker, NULL));
  output.has_table = true;
  for (const Column &column : output.table.columns)
    for (int32_t code : column.integers)
      if (!column.texts.empty() && ((code < -1) || (code >= int32_t(column.texts.size()))))
        output.table.wrong = "a row of " + column.name + " has no text";
  if (!output.table.wrong.empty())
    throw std::runtime_error(output.table.wrong);
  // (of pairs of chains, Time counts steps, and is a whole number)
  std::vector<Column> &columns = output.table.columns;
  columns.erase(std::remove_if(columns.begin(), columns.end(), [](const Column &column) { return (column.name == "Time") && !column.reals.empty(); }), columns.end());
  return output;
}

static bool same(const std::vector<double> &a, const std::vector<double> &b)
{
  return (a.size() == b.size()) && std::equal(a.begin(), a.end(), b.begin(), [](double x, double y) { return (x == y) || (std::isnan(x) && std::isnan(y)); });
}

static bool same(const Stored &a, const Stored &b)
{
  return same(a.value.numbers, b.value.numbers) && (a.has_table == b.has_table) && (a.table.columns.size() == b.table.columns.size()) &&
         std::equal(a.table.columns.begin(), a.table.columns.end(), b.table.columns.begin(), [](const Column &x, const Column &y) {
           return (x.name == y.name) && same(x.reals, y.reals) && (x.integers == y.integers) && (x.texts == y.texts); });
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
  Value compiling = Value::list();
  compiling.add(std::string(argv[1]), "settings");
  compiling.add((work / "compiled_models").string(), "cache");
  compiling.add(600.0, "time_limit");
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
          const Value found = (function.compare(0, 9, "evaluate_") == 0) ? evaluate(model, run)
                                    : (function.compare(0, 7, "helper_") == 0) ? help(run) : run_entry(model, run, stored);
          const Value result = (found.find("value") != NULL) ? Value(*found.find("value")) : found;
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
          said = (result.kind == Value::Numbers ? digits(result) : std::string("(no number)")) + (wrong.empty() ? "" : " |" + wrong);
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
