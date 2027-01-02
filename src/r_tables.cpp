// Tables of results as R's data frames: the reader (results_reader.h) fills R's own vectors.

#include <RcppArmadillo.h>
#include "recipe_from_r.h"
#include "results_quantities.h"
#include "results_reader.h"
#include "hooks.h"
#include <deque>

namespace
{

class TextsOfR : public ilike::TableMaker::Texts
{
public:
  TextsOfR(SEXP column_in, const std::vector<std::string> &values, bool categories_in) : column(column_in), categories(categories_in)
  {
    if (!categories)
      for (const std::string &value : values)
        this->texts.push_back(Rcpp::RObject(Rf_mkCharLenCE(value.data(), int(value.size()), CE_UTF8)));
  }
  void fill(size_t start, const std::vector<int> &numbers, size_t times) override
  {
    R_xlen_t row = R_xlen_t(start);
    if (this->categories)
    {
      int *out = INTEGER(this->column);
      for (size_t t = 0; t < times; ++t)
        for (int number : numbers)
          out[row++] = (number < 0) ? NA_INTEGER : number + 1;
      return;
    }
    std::vector<SEXP> each;
    for (int number : numbers)
      each.push_back((number < 0) ? NA_STRING : SEXP(this->texts[size_t(number)]));
    for (size_t t = 0; t < times; ++t)
      for (SEXP text : each)
        SET_STRING_ELT(this->column, row++, text);
  }
private:
  SEXP column;
  bool categories;
  std::vector<Rcpp::RObject> texts; // (held)
};

class DataFrameMaker : public ilike::TableMaker
{
public:
  DataFrameMaker()
  {
    this->missing = NA_REAL;
    this->missing_integer = NA_INTEGER;
  }
  void set_rows(size_t n) override
  {
    if (n > size_t(std::numeric_limits<int>::max()))
      ilike::stop("The output has more rows (" + std::to_string(n) + ") than a data frame of R can have: load it with wide = TRUE, or fewer targets (which.targets).");
    this->rows = R_xlen_t(n);
  }
  double *reals(const std::string &name) override { return REAL(this->add(name, REALSXP)); }
  int *integers(const std::string &name) override { return INTEGER(this->add(name, INTSXP)); }
  int *logicals(const std::string &name) override { return LOGICAL(this->add(name, LGLSXP)); }
  Texts &texts(const std::string &name, const std::vector<std::string> &values, bool categories) override
  {
    SEXP column = this->add(name, categories ? INTSXP : STRSXP);
    if (categories)
    {
      Rf_setAttrib(column, R_LevelsSymbol, Rcpp::Shield<SEXP>(Rcpp::wrap(values)));
      Rf_setAttrib(column, R_ClassSymbol, Rcpp::Shield<SEXP>(Rf_mkString("factor")));
    }
    this->text_columns.emplace_back(column, values, categories);
    return this->text_columns.back();
  }
  Rcpp::List finish() const
  {
    Rcpp::List output(this->columns.size());
    for (size_t i = 0; i < this->columns.size(); ++i)
      output[i] = this->columns[i];
    output.attr("names") = Rcpp::wrap(this->names);
    output.attr("class") = "data.frame";
    output.attr("row.names") = Rcpp::IntegerVector::create(NA_INTEGER, -int(this->rows));
    return output;
  }
private:
  R_xlen_t rows = 0;
  std::vector<std::string> names;
  std::vector<Rcpp::RObject> columns;
  std::deque<TextsOfR> text_columns;
  SEXP add(const std::string &name, unsigned int type)
  {
    this->names.push_back(name);
    this->columns.push_back(Rcpp::RObject(Rf_allocVector(type, this->rows)));
    return this->columns.back();
  }
};

}

// The points stored in an output.h5 (read_output() in results_reader.h), with what is known of the
// whole table: list(output, chains, longest, burn_in, thin). targets: NULL for all.
// [[Rcpp::export(rng = false)]]
Rcpp::List read_output_in_core(const std::string &path, bool as_chains, bool is_ensemble, SEXP targets, bool wide, bool mask_padding,
                               bool one_parameter_column, const std::vector<double> &external_log_weights)
{
  ilike::OutputRequest request;
  request.path = path;
  request.as_chains = as_chains;
  request.is_ensemble = is_ensemble;
  request.every_target = Rf_isNull(targets);
  if (!request.every_target)
    request.targets = Rcpp::as<std::vector<int>>(targets);
  request.wide = wide;
  request.mask_padding = mask_padding;
  request.one_parameter_column = one_parameter_column;
  request.external_log_weights = external_log_weights;
  DataFrameMaker table;
  const ilike::OutputSummary found = ilike::read_output(request, table);
  return Rcpp::List::create(Rcpp::Named("output") = table.finish(), Rcpp::Named("chains") = int(found.chains), Rcpp::Named("longest") = double(found.longest),
                            Rcpp::Named("burn_in") = found.burn_in, Rcpp::Named("thin") = found.thin);
}

// The points of the algorithm inside another (read_nested_output()). targets: of the inner one, NULL for all.
// [[Rcpp::export(rng = false)]]
Rcpp::List read_nested_output_in_core(const std::string &folder, const std::string &prefix, int factor, bool as_chains, SEXP targets, bool wide,
                                      const std::string &target_parameters)
{
  ilike::NestedRequest request;
  request.target_parameters = target_parameters;
  request.folder = folder;
  request.prefix = prefix;
  request.factor = factor;
  request.as_chains = as_chains;
  request.every_target = Rf_isNull(targets);
  if (!request.every_target)
    request.targets = Rcpp::as<std::vector<int>>(targets);
  request.wide = wide;
  DataFrameMaker table;
  ilike::read_nested_output(request, table);
  return table.finish();
}

// Another table of a results folder (read_table()); who: the function that asks, for its errors. The
// table "filter" has an attribute, covariances: a list of matrices, named by their targets.
// [[Rcpp::export(rng = false)]]
Rcpp::List read_table_in_core(const std::string &folder, const std::string &name, const std::string &who, SEXP targets = R_NilValue, SEXP variable = R_NilValue)
{
  ilike::TableRequest request;
  request.folder = folder;
  request.table = name;
  request.who = who;
  request.every_target = Rf_isNull(targets);
  if (!request.every_target)
    request.targets = Rcpp::as<std::vector<int>>(targets);
  if (!Rf_isNull(variable))
    request.variable = Rcpp::as<std::string>(variable);
  DataFrameMaker table;
  std::vector<std::pair<int, arma::mat>> covariances;
  ilike::read_table(request, table, (name == "filter") ? &covariances : NULL);
  Rcpp::List output = table.finish();
  if (name == "filter")
  {
    Rcpp::List matrices(covariances.size());
    Rcpp::CharacterVector names(covariances.size());
    for (size_t t = 0; t < covariances.size(); ++t)
    {
      matrices[t] = Rcpp::wrap(covariances[t].second);
      names[t] = std::to_string(covariances[t].first);
    }
    matrices.attr("names") = names;
    output.attr("covariances") = matrices;
  }
  return output;
}

namespace
{

ilike::PairsRecord pairs_from_R(const Rcpp::List &record)
{
  ilike::PairsRecord output;
  output.meeting_times = Rcpp::as<std::vector<int>>(record["meeting_times"]);
  output.burn_in = Rcpp::as<int>(record["burn_in"]);
  output.length = Rcpp::as<int>(record["length"]);
  output.lag = Rcpp::as<int>(record["lag"]);
  output.in_rounds = record.containsElementNamed("round");
  if (output.in_rounds)
  {
    output.round = Rcpp::as<std::vector<int>>(record["round"]);
    output.place = Rcpp::as<std::vector<int>>(record["place"]);
    output.kept = Rcpp::as<std::vector<int>>(record["kept"]);
  }
  return output;
}

}

// The states of the chains of unbiased MCMC with their weights (read_pairs()). record: a list of
// meeting_times, burn_in, length and lag, and under a budget round, place and kept.
// [[Rcpp::export(rng = false)]]
Rcpp::List read_pairs_in_core(const std::string &folder, const Rcpp::List &record, const std::vector<int> &times, bool nonzero)
{
  DataFrameMaker table;
  ilike::read_pairs(folder, pairs_from_R(record), times, nonzero, table);
  return table.finish();
}

// list(times, warning): the meeting times to weight by (weighting_times()), and what to tell ("": nothing)
// [[Rcpp::export(rng = false)]]
Rcpp::List weighting_times_in_core(const std::vector<int> &meeting_times, int cap, bool truncate, const std::string &who)
{
  std::string warning;
  const std::vector<int> times = ilike::weighting_times(meeting_times, cap, truncate, who, warning);
  return Rcpp::List::create(Rcpp::Named("times") = times, Rcpp::Named("warning") = warning);
}

// The weight of each state of pairs of chains (weight_of_x(), weight_of_y()).
// [[Rcpp::export(rng = false)]]
Rcpp::NumericVector weights_of_pairs_in_core(const Rcpp::NumericVector &time, const Rcpp::LogicalVector &of_x, const Rcpp::NumericVector &meeting_time,
                                             double burn_in, double length, double lag)
{
  Rcpp::NumericVector output(time.size());
  for (R_xlen_t i = 0; i < time.size(); ++i)
    output[i] = of_x[i] ? ilike::weight_of_x(time[i], meeting_time[i], burn_in, length, lag) : ilike::weight_of_y(time[i], meeting_time[i], burn_in, length, lag);
  return output;
}

// The chains of MFDS on a hierarchical model (read_grouped_chains()); groups: NULL, or as an earlier version stored them.
// [[Rcpp::export(rng = false)]]
Rcpp::List read_grouped_chains_in_core(const std::string &folder, SEXP groups)
{
  DataFrameMaker table;
  const ilike::OutputSummary found = ilike::read_grouped_chains(folder, ilike::value_from_R(groups), table);
  Rcpp::List output = table.finish();
  output.attr("burn_in") = found.burn_in;
  output.attr("thin") = found.thin;
  return output;
}

// What a results folder says of its run (describe_results()).
// [[Rcpp::export(rng = false)]]
SEXP describe_results_in_core(const std::string &folder)
{
  return ilike::recipe_to_R(ilike::describe_results(folder));
}

// Datasets of one file as they are stored, by name, and attributes of the file, as "@name": NULL for what is not
// there. A dataset with rows and columns is a matrix with one column for each row of the dataset.
// [[Rcpp::export(rng = false)]]
Rcpp::List read_stored_in_core(const std::string &path, const std::vector<std::string> &names)
{
  const ilike::StoredFile file(path);
  Rcpp::List output(names.size());
  for (size_t i = 0; i < names.size(); ++i)
  {
    if (!file.has(names[i]))
      continue;
    if (file.is_text(names[i]))
    {
      output[i] = Rcpp::wrap(file.texts(names[i]));
      continue;
    }
    const std::vector<size_t> sizes = file.sizes(names[i]);
    Rcpp::NumericVector values(Rcpp::no_init(R_xlen_t(sizes[0]) * R_xlen_t(sizes.size() > 1 ? sizes[1] : 1)));
    file.numbers(names[i], REAL(values));
    if (sizes.size() > 1)
      values.attr("dim") = Rcpp::IntegerVector::create(int(sizes[0]), int(sizes[1]));
    output[i] = values;
  }
  output.attr("names") = Rcpp::wrap(names);
  return output;
}

// The names of the datasets and groups in a group of a file ("/": its top).
// [[Rcpp::export(rng = false)]]
std::vector<std::string> stored_names_in_core(const std::string &path, const std::string &group)
{
  return ilike::StoredFile(path).names(group);
}

// The quantities of the checks stored as data (results_quantities.h). table: "" for the one with the run's points.
namespace
{

ilike::TablePlace place_of(const std::string &folder, const std::string &table, int nesting_level, int factor) 
{
  ilike::TablePlace place;
  place.folder = folder;
  place.table = table;
  place.nesting_level = nesting_level;
  place.factor = factor;
  return place;
}

}

// c(mean, variance) of an element of a variable
// [[Rcpp::export(rng = false)]]
Rcpp::NumericVector moments_in_table_in_core(const std::string &folder, const std::string &table, const std::string &variable, int element,
                                             int nesting_level = 0, int factor = 1)
{
  const ilike::Moments found = ilike::moments_in_table(place_of(folder, table, nesting_level, factor), variable, element);
  return Rcpp::NumericVector::create(Rcpp::Named("mean") = found.mean, Rcpp::Named("variance") = found.variance);
}

// the same of numbers given, equally weighted
// [[Rcpp::export(rng = false)]]
Rcpp::NumericVector moments_in_core(const std::vector<double> &values)
{
  const ilike::Moments found = ilike::moments_of(values);
  return Rcpp::NumericVector::create(Rcpp::Named("mean") = found.mean, Rcpp::Named("variance") = found.variance);
}

// [[Rcpp::export(rng = false)]]
SEXP entry_of_table_in_core(const std::string &folder, const std::string &table, const std::string &column, const Rcpp::List &where,
                            int nesting_level = 0, int factor = 1)
{
  return ilike::recipe_to_R(ilike::entry_of_table(place_of(folder, table, nesting_level, factor), column, ilike::value_from_R(where)));
}

// list(columns, rows)
// [[Rcpp::export(rng = false)]]
Rcpp::List shape_of_table_in_core(const std::string &folder, const std::string &table, int nesting_level = 0, int factor = 1)
{
  const ilike::TableShape found = ilike::shape_of_table(place_of(folder, table, nesting_level, factor));
  return Rcpp::List::create(Rcpp::Named("columns") = found.columns, Rcpp::Named("rows") = double(found.rows));
}
