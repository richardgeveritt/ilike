#ifndef RESULTS_DATASETS_H
#define RESULTS_DATASETS_H

#include "ilike_hdf5_utils.h"
#include "results_reader.h"
#include <algorithm>
#include <map>
#include <memory>

// What the readers of results (results_reader.cpp, results_tables.cpp) share.

namespace ilike
{

inline std::vector<double> numbers_of(const HighFive::DataSet &dataset)
{
  std::vector<double> values(dataset.getElementCount());
  if (!values.empty())
    dataset.read_raw(values.data());
  return values;
}

inline std::vector<double> numbers_of(const HighFive::Group &group, const std::string &name) { return numbers_of(group.getDataSet(name)); }

inline std::vector<std::string> texts_of(const HighFive::DataSet &dataset)
{
  std::vector<std::string> values;
  if (dataset.getElementCount() == 0)
    return values;
  if (dataset.getDimensions().empty()) // (one text)
  {
    values.resize(1);
    dataset.read(values[0]);
  }
  else
    dataset.read(values);
  return values;
}

// a list of names: an attribute, or a dataset if it is too long for one (h5_set_str_attr)
inline std::vector<std::string> names_in(const HighFive::Group &group, const std::string &name)
{
  if (!group.hasAttribute(name))
    return texts_of(group.getDataSet(name));
  std::vector<std::string> values;
  group.getAttribute(name).read(values);
  return values;
}

template <class T>
std::vector<T> attribute_of(const HighFive::Group &group, const std::string &name)
{
  std::vector<T> values;
  const HighFive::Attribute attribute = group.getAttribute(name);
  if (attribute.getSpace().getDimensions().empty())
  {
    values.resize(1);
    attribute.read(values[0]);
  }
  else
    attribute.read(values);
  return values;
}

inline std::vector<std::string> split_at_commas(const std::string &text)
{
  std::vector<std::string> parts;
  size_t start = 0;
  while (start <= text.size())
  {
    const size_t comma = std::min(text.find(',', start), text.size());
    if ((comma > start) || (comma < text.size()))
      parts.push_back(text.substr(start, comma - start));
    start = comma + 1;
  }
  return parts;
}

// the numbers of the targets stored, in order
inline std::vector<int> stored_targets(const HighFive::Group &top)
{
  std::vector<int> stored;
  for (const std::string &name : top.getGroup("iteration").listObjectNames())
    stored.push_back(std::stoi(name));
  std::sort(stored.begin(), stored.end());
  return stored;
}

// The datasets with one row for each target hold all those written, or, if only the last ones kept in
// memory were written, those: the rows are then of the last numbers. From 1; 0: there is none.
inline size_t row_of_target(size_t rows, int target, const std::vector<int> &stored)
{
  const long row = long(rows) - long(stored.back() - target);
  return (row < 1) ? size_t(0) : size_t(row);
}

// how many points of each particle or chain are stored at a target (empty: not known)
inline std::vector<size_t> stored_lengths(const HighFive::Group &top, int target, const std::vector<int> &stored)
{
  const HighFive::DataSet lengths = top.getDataSet("output_lengths");
  const std::vector<size_t> shape = lengths.getDimensions();
  const size_t row = row_of_target(shape.at(0), target, stored);
  if (row == 0)
    return {};
  std::vector<double> of_row(shape.at(1));
  if (!of_row.empty())
    lengths.select({row - 1, 0}, {1, of_row.size()}).read_raw(of_row.data());
  return std::vector<size_t>(of_row.begin(), of_row.end());
}

// ---- a table made of parts, such as one for each target or file

enum class ColumnKind { Real, Integer, Logical, Text, Category };

// The columns and the number of rows of one part.
struct Layout
{
  struct Item
  {
    std::string name;
    ColumnKind kind;
    std::vector<std::string> values; // of texts
  };
  size_t rows = 0;
  std::vector<Item> items;
  void add(const std::string &name, ColumnKind kind, const std::vector<std::string> &values = {})
  {
    for (const Item &item : this->items)
      if (item.name == name)
        return;
    this->items.push_back({name, kind, values});
  }
};

// Where one part is written: the start of its rows in each column.
class Block
{
public:
  struct Place
  {
    double *reals = NULL;
    int *integers = NULL; // (and logicals)
    TableMaker::Texts *texts = NULL;
    size_t start = 0;
    std::vector<int> numbers; // of the part's texts, among those of the column
    void fill(size_t row, std::vector<int> of_part, size_t times) const
    {
      for (int &number : of_part)
        number = (number < 0) ? -1 : this->numbers[size_t(number)];
      this->texts->fill(this->start + row, of_part, times);
    }
  };
  std::map<std::string, Place> places;
  double *reals(const std::string &name) const { return this->places.at(name).reals; }
  int *integers(const std::string &name) const { return this->places.at(name).integers; }
  const Place &texts(const std::string &name) const { return this->places.at(name); }
};

// Makes the columns that any of the parts has (in the order of the first that has them) and gives
// each part its rows, one after another. What a part does not have is missing in its rows.
std::vector<Block> make_columns(TableMaker &table, const std::vector<const Layout *> &parts);

}

#endif
