#include "results_quantities.h"
#include "held_table.h"
#include "hooks.h"
#include "results_record.h"
#include <algorithm>
#include <cmath>
#include <filesystem>

namespace ilike
{

namespace
{

bool in_folder(const std::string &folder, const std::string &file)
{
  std::error_code failed;
  return std::filesystem::exists(folder + "/" + file, failed);
}

// A column as numbers (whole numbers and logicals too); false if it is not one.
bool as_numbers(const HeldTable &table, const std::string &name, std::vector<double> &values)
{
  const auto real = table.real.find(name);
  if (real != table.real.end())
  {
    values = real->second;
    return true;
  }
  const auto integer = table.integer.find(name);
  if (integer == table.integer.end())
    return false;
  values.assign(integer->second.begin(), integer->second.end());
  return true;
}

}

void read_named_table(const TablePlace &place, TableMaker &table, bool only_last, RecipeValue *details)
{
  auto detail = [&](const char *name, const RecipeValue &value) {
    if (details != NULL)
      details->push_back(value, name); };
  auto summary = [&](const OutputSummary &found) {
    detail("chains", double(found.chains));
    detail("longest", double(found.longest));
    detail("burn_in", found.burn_in);
    detail("thin", found.thin); };
  if (details != NULL)
    *details = RecipeValue::list();
  const std::string &folder = place.folder;
  const bool pairs = in_folder(folder, "unbiased_mcmc.h5"), groups = in_folder(folder, "groups.h5");
  const bool ensemble = in_folder(folder, "ilike_enk"), chains = describe_results(folder)["chains"].as_bool();
  std::string name = place.table;
  if (name.empty())
    name = pairs ? "pairs" : (!in_folder(folder, "ilike_smc") && !ensemble && !groups) ? "filter" : "output";

  if (place.nesting_level > 1)
    ilike::stop("The points of an algorithm are found one level inside another (nesting_level = 1), not further.");
  if ((place.nesting_level == 1) && (name == "output"))
  {
    NestedRequest request;
    request.folder = folder;
    request.factor = place.factor;
    request.as_chains = place.outer_as_chains;
    request.every_target = place.every_target;
    request.targets = place.targets;
    request.wide = place.wide;
    read_nested_output(request, table);
    return;
  }
  if (name == "output")
  {
    if (groups)
    {
      if (place.wide)
        ilike::stop("The chains of MFDS on a hierarchical model are not read with a row for each point (wide).");
      summary(read_grouped_chains(folder, RecipeValue(), table));
      return;
    }
    OutputRequest request;
    request.path = folder + (ensemble ? "/ilike_enk" : "/ilike_smc") + "/output.h5";
    request.is_ensemble = ensemble;
    request.as_chains = !ensemble && chains;
    request.every_target = place.every_target;
    request.targets = place.targets;
    request.wide = place.wide;
    if (!std::filesystem::exists(request.path))
      ilike::stop("HDF5 output file not found: " + request.path);
    if (only_last && !request.as_chains)
    {
      int last = 0;
      for (const std::string &target : StoredFile(request.path).names("iteration"))
        last = std::max(last, std::stoi(target));
      request.every_target = false;
      request.targets = {last};
    }
    summary(read_output(request, table));
    return;
  }
  if (name == "pairs")
  {
    PairsRecord record;
    if (!read_pairs_record(folder, record))
      ilike::stop("No unbiased MCMC run was found in " + folder + ".");
    std::string warning; // (there is none: pairs that did not meet are refused)
    read_pairs(folder, record, record.in_rounds ? record.meeting_times : weighting_times(record.meeting_times, 0, false, "pairs", warning), true, table);
    detail("burn_in", record.burn_in);
    detail("length", record.length);
    detail("lag", record.lag);
    detail("meeting_times", record.meeting_times);
    return;
  }
  TableRequest request;
  request.folder = folder;
  request.who = name;
  request.every_target = place.every_target;
  request.targets = place.targets;
  request.variable = place.variable;
  request.table = (name == "diagnostics") ? (chains ? "diagnostics_of_chains" : "diagnostics_of_particles")
                  : (name == "skeleton") ? (chains ? "skeleton_of_chains" : "skeleton_of_particles") : name;
  std::vector<std::pair<int, arma::mat>> covariances;
  read_table(request, table, ((details != NULL) && (name == "filter")) ? &covariances : NULL);
  if (name == "filter")
  {
    RecipeValue matrices = RecipeValue::list();
    for (std::pair<int, arma::mat> &one : covariances)
      matrices.push_back(std::move(one.second), std::to_string(one.first));
    detail("covariances", matrices);
  }
}

TableShape shape_of_table(const TablePlace &place)
{
  HeldTable table;
  read_named_table(place, table);
  return {table.names, table.rows};
}

RecipeValue entry_of_table(const TablePlace &place, const std::string &column, const RecipeValue &where)
{
  HeldTable table;
  read_named_table(place, table);
  std::vector<bool> chosen(table.rows, true);
  std::vector<double> numbers;
  auto missing = [](const std::string &name) { ilike::stop("The table has no column called " + name + "."); };
  for (size_t k = 0; k < where.size(); ++k)
  {
    const std::string &name = where.name_of(k);
    const auto text = table.text.find(name);
    if (text != table.text.end())
    {
      const std::string wanted = where[k].as_string();
      for (size_t i = 0; i < table.rows; ++i)
        chosen[i] = chosen[i] && (text->second.rows[i] == wanted);
    }
    else if (as_numbers(table, name, numbers))
    {
      const double wanted = where[k].as_double();
      for (size_t i = 0; i < table.rows; ++i)
        chosen[i] = chosen[i] && (numbers[i] == wanted);
    }
    else
      missing(name);
  }
  const size_t many = size_t(std::count(chosen.begin(), chosen.end(), true));
  if (many != 1)
    ilike::stop("The columns given pick " + std::to_string(many) + " rows of the table, not one.");
  const size_t row = size_t(std::find(chosen.begin(), chosen.end(), true) - chosen.begin());
  const auto text = table.text.find(column);
  if (text != table.text.end())
    return text->second.rows[row];
  if (!as_numbers(table, column, numbers))
    missing(column);
  return numbers[row];
}

Moments moments_of(const std::vector<double> &values, const std::vector<double> &weights)
{
  if (values.empty() || (!weights.empty() && (weights.size() != values.size())))
    ilike::stop(values.empty() ? "There are no values to average." : "There is not one weight for each value.");
  auto weight = [&](size_t i) { return weights.empty() ? 1.0 : weights[i]; };
  long double total = 0.0, sum = 0.0;
  for (size_t i = 0; i < values.size(); ++i)
  {
    total += weight(i);
    sum += weight(i) * values[i];
  }
  Moments output;
  output.mean = double(sum) / double(total);
  long double squares = 0.0;
  for (size_t i = 0; i < values.size(); ++i)
    squares += weight(i) * ((values[i] - output.mean) * (values[i] - output.mean));
  output.variance = double(squares) / double(total);
  return output;
}

Moments moments_in_table(const TablePlace &place, const std::string &variable, int element)
{
  HeldTable table;
  read_named_table(place, table, true);
  if ((table.text.count("ParameterName") == 0) || (table.real.count("Value") == 0))
    ilike::stop("The table holds no values of variables.");
  std::vector<size_t> rows(table.rows);
  for (size_t i = 0; i < rows.size(); ++i)
    rows[i] = i;
  // the last target; of an algorithm inside another, the last of the outer one and then its own last, whose
  // weights sum to 1 (the runs at the starting points of an MCMC are a target of their own)
  std::vector<double> numbers;
  for (const char *name : {"ExternalTarget", "Target"})
    if (as_numbers(table, name, numbers))
    {
      double last = -std::numeric_limits<double>::infinity();
      for (size_t i : rows)
        last = std::max(last, numbers[i]);
      rows.erase(std::remove_if(rows.begin(), rows.end(), [&](size_t i) { return numbers[i] != last; }), rows.end());
    }
  const std::vector<std::string> &names = table.text["ParameterName"].rows;
  const std::vector<int> &elements = table.integer["Dimension"];
  rows.erase(std::remove_if(rows.begin(), rows.end(), [&](size_t i) { return (names[i] != variable) || (elements[i] != element); }), rows.end());
  if (rows.empty())
    ilike::stop("The table has no element " + std::to_string(element) + " of " + variable + ".");
  auto picked = [&](const std::vector<double> &column) {
    std::vector<double> output;
    output.reserve(rows.size());
    for (size_t i : rows)
      output.push_back(column[i]);
    return output;
  };
  std::vector<double> weights;
  if (table.real.count("Weight") > 0)
    weights = picked(table.real["Weight"]);
  else if (table.real.count("LogWeight") > 0)
  {
    weights = picked(table.real["LogWeight"]);
    const double largest = *std::max_element(weights.begin(), weights.end());
    for (double &weight : weights)
      weight = std::exp(weight - largest);
  }
  return moments_of(picked(table.real["Value"]), weights);
}

}
