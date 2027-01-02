#ifndef HELD_TABLE_H
#define HELD_TABLE_H

#include "results_reader.h"
#include <map>

// A table of results in C++'s own vectors.
namespace ilike
{

struct HeldTable : public TableMaker
{
  struct HeldTexts : public Texts
  {
    std::vector<std::string> values, rows;
    void fill(size_t start, const std::vector<int> &numbers, size_t times) override
    {
      for (size_t i = 0; i < times * numbers.size(); ++i)
        this->rows.at(start + i) = (numbers[i % numbers.size()] < 0) ? "" : this->values.at(size_t(numbers[i % numbers.size()]));
    }
  };

  size_t rows = 0;
  std::vector<std::string> names; // in the table's order
  std::map<std::string, std::vector<double>> real;
  std::map<std::string, std::vector<int>> integer;
  std::map<std::string, HeldTexts> text;

  void set_rows(size_t n) override { this->rows = n; }
  double *reals(const std::string &name) override
  {
    this->names.push_back(name);
    return (this->real[name] = std::vector<double>(this->rows)).data();
  }
  int *integers(const std::string &name) override
  {
    this->names.push_back(name);
    return (this->integer[name] = std::vector<int>(this->rows)).data();
  }
  int *logicals(const std::string &name) override { return this->integers(name); }
  Texts &texts(const std::string &name, const std::vector<std::string> &values, bool) override
  {
    this->names.push_back(name);
    HeldTexts &column = this->text[name];
    column.values = values;
    column.rows.resize(this->rows);
    return column;
  }
};

}

#endif
