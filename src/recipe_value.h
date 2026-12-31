#ifndef RECIPE_VALUE_H
#define RECIPE_VALUE_H

#include "linear_algebra.h"
#include "hooks.h"

#include <initializer_list>
#include <limits>
#include <memory>
#include <set>
#include <string>
#include <vector>

namespace ilike
{

// A reference to a function used by a recipe: the language it is written in,
// its name, and (once compiled) a pointer to the place where the C++
// function pointer is stored (for functions compiled by the R binding, the
// address held by an R XPtr). The engine only ever calls the C++ function.
struct FunctionReference
{
  std::string language;
  std::string name;
  const void *pointer = nullptr;
};

// What a result holds where a number is missing. In R these are NA: the first is
// a NaN with the bits of R's NA_real_ (1954 in its low half), which R shows as NA
// and not NaN; the second is R's NA_integer_. Elsewhere, a NaN and the least int.
double missing_number();
const int missing_integer = std::numeric_limits<int>::min();

// Something the user gave that nothing reads (a line of an algorithm section
// that the algorithm run does not use, an argument of a built-in that its
// constructor never looked at): stops with the message. The environment
// variable ILIKE_UNREAD_SETTINGS changes that, for surveys and in case a
// refusal is wrong: "off" (say nothing), "warn" (an R warning), or
// "report:<file>" (append the message to the file and go on).
void setting_not_read(const std::string &message);

// The intermediate representation of a recipe (dev/plan.md 3.14, I1): a tree
// of values, independent of the language that produced it. A value is one
// of: null; a vector of logicals, integers, reals or strings (a scalar is a
// vector of length 1); a real matrix; an ordered list of values, each with a
// name (possibly empty); a function reference; or a value of another kind
// that the core does not interpret (kept so that recipes convert without
// loss, refused if used). Values are cheap to copy (shared nodes); lists are
// built with push_back.
class RecipeValue
{

public:

  enum class Kind { Null, Logical, Integer, Real, String, Matrix, List, Function, Other };

  RecipeValue();
  RecipeValue(double value);
  RecipeValue(int value);
  RecipeValue(size_t value);
  RecipeValue(bool value);
  RecipeValue(const char *value);
  RecipeValue(const std::string &value);
  RecipeValue(const std::vector<double> &values);
  RecipeValue(const std::vector<int> &values);
  RecipeValue(std::vector<double> &&values); // (these two take the vector over, without copying it)
  RecipeValue(std::vector<int> &&values);
  RecipeValue(const std::vector<bool> &values);
  RecipeValue(const std::vector<std::string> &values);
  RecipeValue(const arma::mat &value);
  RecipeValue(arma::mat &&value); // (takes the matrix over, without copying it)
  RecipeValue(const arma::colvec &value);
  RecipeValue(const FunctionReference &value);
  RecipeValue(const std::vector<std::vector<double>> &values); // a list of real vectors
  RecipeValue(const RecipeValue &another) = default;
  RecipeValue &operator=(const RecipeValue &another) = default;

  // an empty list, or a list of unnamed values
  static RecipeValue list();
  static RecipeValue list(std::initializer_list<RecipeValue> values);
  static RecipeValue other(const std::string &description);
  static RecipeValue logicals(std::vector<int> values);
  static RecipeValue integers(std::vector<int> values);

  void push_back(RecipeValue value, std::string name = "");

  Kind kind() const;
  std::string kind_name() const;
  bool is_null() const;
  bool is_list() const;
  bool is_function() const;
  bool is_string() const;
  bool is_real() const;          // reals (vector or matrix)
  bool is_numeric() const;       // reals, integers or logicals (vector or matrix)
  bool is_matrix() const;
  bool is_vector() const;        // an atomic vector, a matrix or a list (as R's isVector)

  // the length of a vector or list, the number of elements of a matrix
  size_t size() const;
  size_t length() const { return this->size(); }

  // lists
  bool contains(const std::string &name) const;
  const RecipeValue &operator[](const std::string &name) const;
  // (an exact match for string literals: otherwise value["key"] could also
  // be read as the built-in "key"[value], through a numeric conversion)
  const RecipeValue &operator[](const char *name) const { return (*this)[std::string(name)]; }
  const RecipeValue &operator[](size_t index) const;
  const RecipeValue &operator[](int index) const;
  const RecipeValue &operator[](long index) const { return (*this)[int(index)]; }

  // replace the element with this name, or append it
  void set(const std::string &name, const RecipeValue &value);
  // replace the element at this place; remove the first with this name, if there is one
  void replace(size_t index, const RecipeValue &value);
  void erase(const std::string &name);
  // Two values with the same identity share what they hold, so the same is in both. (A value
  // that is changed while another shares what it holds gets a new identity.)
  const void *identity() const { return this->node.get(); }
  // From now on, note the names looked up in this list (by contains and by
  // name; copies share the note). For the check that every line of an
  // algorithm section is read by the algorithm that runs: nothing is noted,
  // and nothing costs anything, unless this was called.
  void track_lookups();
  bool was_looked_up(const std::string &name) const;
  std::vector<std::string> names() const;
  const std::string &name_of(size_t index) const; // (one of them, without copying it)

  // conversions (with R's rules: the first element of a vector; a vector as
  // a one-column matrix; integers and logicals as reals)
  double as_double() const;
  int as_int() const;
  size_t as_size_t() const;
  bool as_bool() const;
  std::string as_string() const;
  arma::mat as_matrix() const;
  arma::colvec as_colvec() const;
  arma::rowvec as_rowvec() const;
  std::vector<double> as_doubles() const;
  std::vector<int> as_ints() const;
  std::vector<size_t> as_size_ts() const;
  std::vector<std::string> as_strings() const;
  const FunctionReference &as_function() const;
  // what a matrix, a vector of reals, one of whole numbers or logicals, or one of strings holds, without copying it
  const arma::mat &matrix() const;
  const std::vector<double> &reals() const;
  const std::vector<int> &ints() const;
  const std::vector<std::string> &strings() const;

  operator double() const { return this->as_double(); }
  operator bool() const { return this->as_bool(); }
  operator int() const { return this->as_int(); }
  operator size_t() const { return this->as_size_t(); }
  operator std::string() const { return this->as_string(); }
  operator arma::mat() const { return this->as_matrix(); }
  operator arma::colvec() const { return this->as_colvec(); }
  operator std::vector<double>() const { return this->as_doubles(); }
  operator std::vector<int>() const { return this->as_ints(); }
  operator std::vector<size_t>() const { return this->as_size_ts(); }
  operator std::vector<std::string>() const { return this->as_strings(); }
  operator std::vector<std::vector<double>>() const { return this->as_list_of_doubles(); }

  // a list of numeric vectors
  std::vector<std::vector<double>> as_list_of_doubles() const;

  // the compiled C++ function a function reference points to
  template <class FunctionPointer>
  FunctionPointer function_pointer() const
  {
    const FunctionReference &reference = this->as_function();
    if (reference.pointer == nullptr)
      ilike::stop("Recipe: the function " + reference.name + " has not been compiled.");
    return *static_cast<const FunctionPointer*>(reference.pointer);
  }

  // JSON, for inspection and tests (function pointers are not written)
  std::string to_json() const;

private:

  struct Node
  {
    Kind kind = Kind::Null;
    std::vector<int> logicals;    // also integers
    std::vector<double> reals;
    std::vector<std::string> strings;
    arma::mat matrix;
    std::vector<RecipeValue> items;
    std::vector<std::string> keys;
    FunctionReference function;
    std::string description;      // Other
    std::shared_ptr<std::set<std::string>> looked_up; // (track_lookups; null otherwise)
  };

  std::shared_ptr<Node> node;

  explicit RecipeValue(std::shared_ptr<Node> node_in);
  Node &writable();
  // (the text is made only for an error: every lookup asks)
  void require(bool condition, const char *wanted) const;
  [[noreturn]] void refuse(const std::string &wanted) const;
  void write_json(std::string &out) const;

};

}

#endif
