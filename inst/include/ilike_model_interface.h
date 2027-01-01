#ifndef ILIKE_MODEL_INTERFACE_H
#define ILIKE_MODEL_INTERFACE_H

// What a compiled model and ilike say to each other. A model is a library built
// apart, and loaded; the one function of it that is looked up by name is
// ilike_model_register, written at the end of its C++:
//
//   extern "C" void ilike_model_register(ilike::ModelStamp *stamp, ilike::ModelTable *table)
//
// It fills in the stamp, and then, if there is a table, hands over the model's
// functions and setters. The stamp comes first because a model built with other
// settings of Armadillo, or against other headers, has objects of other shapes:
// calling its functions would crash, or give wrong numbers without a word.

#include "ilike_base.h"
#include "parameters.h"
#include <cstdint>
#include <string>
#include <vector>

namespace ilike
{

// one of a model's functions, whatever its type: its role says which
typedef void (*ModelFunction)();

// (whole numbers of a fixed size, so that any two versions can read each other's)
struct ModelStamp
{
  int32_t version; // of what is in this file: 1 more at each change of it
  int32_t armadillo;
  int32_t index_size, matrix_size, vector_size, cube_size, parameters_size, text_size;
};

// (of the code that calls it: each side has its own)
static inline ModelStamp model_stamp()
{
  return {1, ARMA_VERSION_MAJOR * 10000 + ARMA_VERSION_MINOR * 100 + ARMA_VERSION_PATCH, int32_t(sizeof(arma::uword)), int32_t(sizeof(arma::mat)),
          int32_t(sizeof(arma::colvec)), int32_t(sizeof(arma::cube)), int32_t(sizeof(Parameters)), int32_t(sizeof(std::string))};
}

// An argument of a function in another language (R, Python, Julia): its name, and
// what value points to: 'p' Parameters (or Data), 'm' an arma::mat, 'v' an
// arma::colvec, 's' a std::string, 'd' a double.
struct ForeignArgument
{
  const char *name;
  char kind;
  const void *value;
};

// What a model may ask of the program that loaded it. Any of these may be NULL.
struct ModelHost
{
  // a note for the user
  void (*message)(const std::string &text);
  // calls the model's function in another language of this number. results: what it
  // returned, by name ("" for values without one). context: as it is here
  void (*foreign)(void *context, int function, const ForeignArgument *arguments, int number_of_arguments, Parameters &results);
  void *context;
};

// (the model's copy, filled in when it is loaded)
inline ModelHost &model_host()
{
  static ModelHost host = {NULL, NULL, NULL};
  return host;
}

// What a model is told before a run. NULL where it has no use for it.
struct ModelSetters
{
  // the values of the constants that its C++ reads as parameters["name"]
  void (*constants)(const Parameters &values);
  // the name of its file, for messages
  void (*file)(const std::string &name);
  // how its differential equations are solved (method: 1 rk45, 2 rk4, 3 implicit), and how
  // often they were: {solved, stopped after too many steps, not finite}, set to 0 if reset
  void (*ode_solver)(int method, double tolerance, double absolute_tolerance, double max_steps, int steps);
  void (*ode_counts)(double *counts, bool reset);
};

struct ModelTable
{
  // given by the program
  ModelHost host;
  void *into;
  void (*add)(void *into, const char *name, ModelFunction function);
  // filled in by the model
  ModelSetters setters;
};

typedef void (*ModelRegister)(ModelStamp *stamp, ModelTable *table);

// The numbers that a function of a model returns, as the engine takes them, whichever
// of these its author wrote
inline std::vector<double> as_numbers(const std::vector<double> &x) { return x; }
inline std::vector<double> as_numbers(const arma::mat &x) { return std::vector<double>(x.begin(), x.end()); }
#ifndef ILIKE_WITHOUT_R
inline std::vector<double> as_numbers(const Rcpp::NumericVector &x) { return std::vector<double>(x.begin(), x.end()); }
#endif

}

#endif
