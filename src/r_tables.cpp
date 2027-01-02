// Tables of results as R's data frames: the reader (results_reader.h) fills R's own vectors.

#include <RcppArmadillo.h>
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
