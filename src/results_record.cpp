#include "results_record.h"
#include "ilike_hdf5_utils.h"
#include <algorithm>
#include <filesystem>
#include <set>

namespace ilike
{

namespace
{

const int format_of_results = 1; // (raised when a reader has to tell old folders from new ones)

std::string &version_told()
{
#ifdef ILIKE_VERSION // (the core built by itself)
  static std::string version = ILIKE_VERSION;
#else
  static std::string version;
#endif
  return version;
}

template <class T>
void set_attribute(HighFive::Group &group, const std::string &name, const std::vector<T> &values)
{
  if (group.hasAttribute(name))
    group.deleteAttribute(name);
  group.createAttribute(name, values);
}

template <class T>
void write_dataset(HighFive::Group &group, const std::string &name, const T *values, const std::vector<size_t> &sizes)
{
  if (group.exist(name))
    group.unlink(name);
  HighFive::DataSet dataset = group.createDataSet<T>(name, HighFive::DataSpace(sizes));
  if (std::find(sizes.begin(), sizes.end(), size_t(0)) == sizes.end())
    dataset.write_raw(values);
}

std::string output_file(const std::string &prefix)
{
  for (const char *kind : {"_smc", "_enk", "_kf"})
  {
    const std::string path = prefix + kind + "/output.h5";
    std::error_code failed;
    if (std::filesystem::exists(path, failed))
      return path;
  }
  return "";
}

// ---- named values as a group

// The names under which the entries of a list are stored: their own where HDF5 allows them
std::vector<std::string> links_of(const std::vector<std::string> &names)
{
  std::vector<std::string> links;
  std::set<std::string> taken;
  for (size_t i = 0; i < names.size(); ++i)
  {
    const std::string &name = names[i];
    const bool usable = !name.empty() && (name[0] != '#') && (name[0] != '.') && (name.find('/') == std::string::npos) && (taken.count(name) == 0);
    links.push_back(usable ? name : "#" + std::to_string(i + 1));
    taken.insert(links.back());
  }
  return links;
}

void write_list(HighFive::Group &group, const RecipeValue &values);

void write_value(HighFive::Group &group, const std::string &link, const RecipeValue &value)
{
  std::string kind;
  switch (value.kind())
  {
    case RecipeValue::Kind::Null:
      kind = "nothing";
      write_dataset<int>(group, link, NULL, {0});
      break;
    case RecipeValue::Kind::Logical:
    case RecipeValue::Kind::Integer:
      kind = (value.kind() == RecipeValue::Kind::Logical) ? "logical" : "integer";
      write_dataset<int>(group, link, value.ints().data(), {value.size()});
      break;
    case RecipeValue::Kind::Real:
      kind = "real";
      write_dataset<double>(group, link, value.reals().data(), {value.size()});
      break;
    case RecipeValue::Kind::Matrix:
      kind = "matrix";
      write_dataset<double>(group, link, value.matrix().memptr(), {size_t(value.matrix().n_cols), size_t(value.matrix().n_rows)});
      break;
    case RecipeValue::Kind::String:
    {
      kind = "text";
      HighFive::DataSet dataset = group.createDataSet<std::string>(link, HighFive::DataSpace(std::vector<size_t>{value.size()}));
      if (value.size() > 0)
        dataset.write(value.strings());
      break;
    }
    case RecipeValue::Kind::List:
    {
      HighFive::Group inner = group.createGroup(link);
      write_list(inner, value);
      return;
    }
    default:
      ilike::stop("A value of this kind cannot be stored with the results (" + link + ").");
  }
  group.getDataSet(link).createAttribute("kind", kind);
}

void write_list(HighFive::Group &group, const RecipeValue &values)
{
  const std::vector<std::string> names = values.names(), links = links_of(names);
  set_attribute(group, "entries", std::vector<int>{int(values.size())});
  if (!names.empty())
    h5_set_str_attr(group, "#names", names);
  for (size_t i = 0; i < values.size(); ++i)
    write_value(group, links[i], values[i]);
}

RecipeValue read_list(const HighFive::Group &group);

RecipeValue read_value(const HighFive::Group &group, const std::string &link)
{
  if (group.getObjectType(link) == HighFive::ObjectType::Group)
    return read_list(group.getGroup(link));
  const HighFive::DataSet dataset = group.getDataSet(link);
  std::string kind;
  dataset.getAttribute("kind").read(kind);
  const std::vector<size_t> sizes = dataset.getDimensions();
  const size_t n = dataset.getElementCount();
  if (kind == "nothing")
    return RecipeValue();
  if ((kind == "logical") || (kind == "integer"))
  {
    std::vector<int> values(n);
    if (n > 0)
      dataset.read_raw(values.data());
    return (kind == "logical") ? RecipeValue::logicals(std::move(values)) : RecipeValue::integers(std::move(values));
  }
  if (kind == "matrix")
  {
    arma::mat values(sizes.at(1), sizes.at(0));
    if (n > 0)
      dataset.read_raw(values.memptr());
    return RecipeValue(std::move(values));
  }
  if (kind == "text")
  {
    std::vector<std::string> values;
    if (n > 0)
      dataset.read(values);
    return RecipeValue(values);
  }
  if (kind != "real")
    ilike::stop("The results hold a value of a kind that this version of ilike does not know (" + kind + ").");
  std::vector<double> values(n);
  if (n > 0)
    dataset.read_raw(values.data());
  return RecipeValue(std::move(values));
}

RecipeValue read_list(const HighFive::Group &group)
{
  std::vector<int> entries;
  group.getAttribute("entries").read(entries);
  std::vector<std::string> names;
  if (group.hasAttribute("#names"))
    group.getAttribute("#names").read(names);
  else if (group.exist("#names"))
    group.getDataSet("#names").read(names);
  if (entries.empty() || (names.size() != size_t(entries[0])))
    ilike::stop("A record in the results is damaged.");
  const std::vector<std::string> links = links_of(names);
  RecipeValue output = RecipeValue::list();
  for (size_t i = 0; i < links.size(); ++i)
    output.push_back(read_value(group, links[i]), names[i]);
  return output;
}

void write_group(HighFive::File &file, const std::string &group, const RecipeValue &values)
{
  if (!values.is_list())
    ilike::stop("Only named values can be stored with the results.");
  if (file.exist(group))
    file.unlink(group);
  HighFive::Group made = file.createGroup(group);
  write_list(made, values);
}

}

void set_ilike_version(const std::string &version) { version_told() = version; }
const std::string &ilike_version() { return version_told(); }

void write_values(const std::string &path, const std::string &group, const RecipeValue &values)
{
  const std::shared_ptr<HighFive::File> file = h5_open_or_create(path);
  write_group(*file, group, values);
}

RecipeValue read_values(const std::string &path, const std::string &group)
{
  std::error_code failed;
  if (!std::filesystem::exists(path, failed))
    return RecipeValue();
  const HighFive::File file(path, HighFive::File::ReadOnly);
  return file.exist(group) ? read_list(file.getGroup(group)) : RecipeValue();
}

RecipeValue data_record(const Data &data)
{
  RecipeValue output = RecipeValue::list();
  for (const std::string &name : data.get_vector_variables())
  {
    const arma::mat &values = data[name];
    double sum = 0.0, weighted = 0.0;
    for (size_t i = 0; i < values.n_elem; ++i)
    {
      sum += values[i];
      weighted += values[i] * double(i + 1);
    }
    output.push_back(std::vector<double>{double(values.n_rows), sum, weighted}, name);
  }
  return output;
}

void write_run_record(const std::string &prefix, const RunRecord &record)
{
  const std::string path = prefix.empty() ? "" : output_file(prefix);
  if (path.empty())
    return;
  // (before the file is opened: this may run the model's code)
  const RecipeValue data = record.data ? data_record(record.data()) : RecipeValue();
  HighFive::File file(path, HighFive::File::ReadWrite);
  HighFive::Group top = file.getGroup("/");
  set_attribute(top, "ilike_format", std::vector<int>{format_of_results});
  set_attribute(top, "ilike_entry", std::vector<std::string>{record.entry});
  if (!ilike_version().empty())
    set_attribute(top, "ilike_version", std::vector<std::string>{ilike_version()});
  if (record.has_seed)
    set_attribute(top, "ilike_seed", std::vector<double>{record.seed});
  if (record.of_chains)
  {
    set_attribute(top, "mcmc_burn_in", std::vector<int>{record.burn_in});
    set_attribute(top, "mcmc_thin", std::vector<int>{record.thin});
  }
  if (record.own_transform)
    set_attribute(top, "mfds_own_transform", std::vector<int>{1});
  // the variables whose entries beyond the value of an indicator mean nothing
  if (record.padded_variables.is_string() && (record.padded_variables.size() > 0))
  {
    h5_set_str_attr(top, "padded_variables", record.padded_variables.strings());
    h5_set_str_attr(top, "padded_indicators", record.padded_indicators.as_strings());
  }
  // theta = A a + B i: the chain moves a and i, and the readers add theta
  const RecipeValue &r = record.reparameterisation;
  if (r.is_list())
  {
    const arma::mat A = r["A"].as_matrix(), B = r["B"].as_matrix();
    h5_set_str_attr(top, "reparameterised_names", {r["variable"].as_string(), r["active"].as_string(), r["inactive"].as_string()});
    set_attribute(top, "reparameterised_dimensions", std::vector<int>{int(A.n_rows), int(A.n_cols), int(B.n_cols)});
    // (datasets: an attribute holds at most 64 KB)
    write_dataset<double>(top, "reparameterised_A", A.memptr(), {size_t(A.n_elem)});
    write_dataset<double>(top, "reparameterised_B", B.memptr(), {size_t(B.n_elem)});
  }
  if (data.is_list())
    write_group(file, "data_record", data);
}

std::vector<int> cost_of_pairs(const std::vector<int> &meeting_times, int length, int lag, int cap)
{
  std::vector<int> cost;
  cost.reserve(meeting_times.size());
  for (int tau : meeting_times)
  {
    const int end = (tau == not_met) ? cap : tau;
    cost.push_back(lag + 2 * (end - lag) + std::max(0, length - end));
  }
  return cost;
}

void write_pairs(const std::string &prefix, const std::vector<int> &meeting_times, int burn_in, int length, int lag, int cap)
{
  if (prefix.empty())
    return;
  std::vector<int> pair(meeting_times.size()), met(meeting_times.size());
  for (size_t i = 0; i < pair.size(); ++i)
  {
    pair[i] = int(i + 1);
    met[i] = (meeting_times[i] != not_met);
  }
  RecipeValue table = RecipeValue::list(), record = RecipeValue::list();
  table.push_back(RecipeValue::integers(pair), "Pair");
  table.push_back(RecipeValue::integers(meeting_times), "MeetingTime");
  table.push_back(RecipeValue::logicals(met), "Met");
  table.push_back(RecipeValue::integers(cost_of_pairs(meeting_times, length, lag, cap)), "Cost");
  record.push_back(table, "pairs");
  record.push_back(burn_in, "burn_in");
  record.push_back(length, "length");
  record.push_back(lag, "lag");
  if (cap > 0)
    record.push_back(cap, "cap");
  write_values((std::filesystem::path(prefix).parent_path() / "unbiased_mcmc.h5").string(), "unbiased_mcmc", record);
}

}
