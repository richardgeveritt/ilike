/*
  The C interface of ilike's core: how Python, Julia, or any language that can call C
  uses it. (R has a route of its own.) The library that CMakeLists.txt builds,
  ilike_core, shows these functions and nothing else.

  Rules of the whole interface
   1. Every function that can fail returns a status, or NULL in place of a value. After
      that, ilike_last_error() has the message. No C++ exception leaves the library.
   2. What is given to keep (a value, a model, a run) is released once, in any order.
      Each side frees only its own memory.
   3. Pointers that the library hands to a callback are valid until the callback returns;
      those read out of a value, until that value is added to or released.
   4. Arrays given to the library are copied, once.
   5. One call at a time, from any thread. A second call made meanwhile, from another
      thread or from a callback, does nothing and returns ILIKE_BUSY. Only the functions
      marked (*) may be called at any time.
   6. Callbacks are made on the thread that made the call.
   7. Texts are UTF-8 and end with a 0. Positions in arrays are from 0.
   8. A matrix is stored by columns.
*/
#ifndef ILIKE_C_H
#define ILIKE_C_H

#include <stddef.h>
#include <stdint.h>

/* The version of this interface. The first number changes when something that existed
   changes or goes, the second when something is added. A program stops if the library's
   first number is not that of the header it was written with, or its second is lower. */
#define ILIKE_INTERFACE_MAJOR 1
#define ILIKE_INTERFACE_MINOR 2

#if defined(_WIN32)
#define ILIKE_API __declspec(dllexport)
#else
#define ILIKE_API __attribute__((visibility("default")))
#endif

#ifdef __cplusplus
extern "C" {
#endif

typedef int32_t ilike_status;
enum
{
  ILIKE_OK = 0,
  ILIKE_ERROR = 1,       /* refused, or failed */
  ILIKE_INTERRUPTED = 2, /* the user asked to stop */
  ILIKE_BUSY = 4         /* rule 5 */
};

/* ------------------------------------------------------------------ basics */

ILIKE_API int32_t ilike_interface_major(void);  /* (*) */
ILIKE_API int32_t ilike_interface_minor(void);  /* (*) */
ILIKE_API const char *ilike_version(void);      /* (*) of ilike: "0.1.0" */
/* (*) Of this thread. Valid until the thread's next call that is not one of these four. */
ILIKE_API const char *ilike_last_error(void);

/* ------------------------------------------------------------------ values */

/* A vector of logicals, whole numbers, numbers or texts (a single one is a vector of
   length 1), a matrix, a list, or nothing. All of these functions are (*), but one value
   must not be changed by one thread while another uses it. */
typedef struct ilike_value ilike_value;
enum
{
  ILIKE_NULL = 0,
  ILIKE_LOGICALS = 1, /* 0, 1, or ILIKE_MISSING */
  ILIKE_INTEGERS = 2, /* of 32 bits: a seed, or a count that may be larger, is a number */
  ILIKE_REALS = 3,
  ILIKE_TEXTS = 4,
  ILIKE_MATRIX = 5,
  ILIKE_LIST = 6,
  ILIKE_OPAQUE = 7    /* something of the library's own: it can be passed on, not read */
};
#define ILIKE_MISSING INT32_MIN

/* Making them. An array may be NULL if its length is 0. */
ILIKE_API ilike_value *ilike_value_logicals(const int32_t *x, size_t n);
ILIKE_API ilike_value *ilike_value_integers(const int32_t *x, size_t n);
ILIKE_API ilike_value *ilike_value_reals(const double *x, size_t n);
ILIKE_API ilike_value *ilike_value_texts(const char *const *x, size_t n);
ILIKE_API ilike_value *ilike_value_matrix(const double *by_columns, size_t rows, size_t columns);
ILIKE_API ilike_value *ilike_value_list(void);
/* Adds to the end of a list. name: NULL for none. The caller still releases the entry. */
ILIKE_API ilike_status ilike_list_add(ilike_value *list, const char *name, const ilike_value *entry);

/* Reading them. Of NULL, of a value of another kind, or past the end: 0 or NULL. */
ILIKE_API int32_t ilike_value_kind(const ilike_value *x);
ILIKE_API size_t ilike_value_length(const ilike_value *x);  /* of a matrix: how many numbers */
ILIKE_API size_t ilike_value_rows(const ilike_value *x);    /* of a matrix */
ILIKE_API size_t ilike_value_columns(const ilike_value *x); /* of a matrix */
ILIKE_API const int32_t *ilike_value_get_integers(const ilike_value *x); /* whole numbers, or logicals */
ILIKE_API const double *ilike_value_get_reals(const ilike_value *x);     /* numbers, or a matrix */
ILIKE_API const char *ilike_value_get_text(const ilike_value *x, size_t i);
ILIKE_API const ilike_value *ilike_list_entry(const ilike_value *x, size_t i); /* part of the list: not released */
ILIKE_API const char *ilike_list_name(const ilike_value *x, size_t i);         /* "" for none */
/* As JSON, to look at: a new value, one text. Nothing reads it back. */
ILIKE_API ilike_value *ilike_value_to_json(const ilike_value *x);

/* NULL is nothing to release. What was not given to keep, or was released, is refused. */
ILIKE_API ilike_status ilike_value_release(ilike_value *x);

/* ------------------------------------------------- what the program gives */

/* Any of the functions may be NULL: what is then done is beside it. */
typedef struct
{
  size_t size;   /* sizeof(ilike_front_end): a later version may add to the end */
  void *context; /* given back to each function */
  void (*message)(void *context, const char *text); /* to standard error */
  void (*warning)(void *context, const char *text); /* to standard error */
  /* Asked now and then in a long call: anything but 0 stops it. (never) */
  int32_t (*interrupted)(void *context);
  /* set: at most ten times a second. total < 0: not known. (no progress is shown) */
  void (*progress_start)(void *context, double total, const char *label);
  void (*progress_set)(void *context, double position, const char *status);
  void (*progress_done)(void *context);
  /* (the next three since 1.1)
     A folder for results is there already: anything but 0 to delete it. (the run is refused) */
  int32_t (*may_replace)(void *context, const char *folder);
  /* The seed of a run is settled, and nothing has been drawn yet: for a program whose own
     random numbers the model uses. */
  void (*seed_chosen)(void *context, double seed);
  /* Room for a large result: for sizes[0] * sizes[1] * ... numbers, by columns. names are of
     the last dimension's entries. NULL stops the run. what: "smoothed_members", of an ensemble
     smoother: members, times, elements. (they are in the results folder alone) */
  double *(*make_array)(void *context, const char *what, const size_t *sizes, size_t dimensions,
                        const char *const *names, size_t number_of_names);
} ilike_front_end;

/* Copies it. At any time between calls; NULL: as if none had been given. The functions that a
   struct of an earlier version does not have are NULL. */
ILIKE_API ilike_status ilike_set_front_end(const ilike_front_end *front_end);
/* How many threads share the work of a run that asks for it (parallel). 0: as many as the
   machine has, which is also what holds without this. The results do not depend on it. */
ILIKE_API ilike_status ilike_set_threads(int32_t number);

/* ------------------------------------------------------------------ models */

/* Models and runs are numbers, from 1 on, and none is given twice: so one that was released,
   or never given, is recognised and refused. */
typedef int64_t ilike_model;
typedef int64_t ilike_run;

/* The files that make up one model. */
typedef struct
{
  const char *const *names; /* their paths: imported files and headers are looked for beside them */
  const char *const *texts; /* NULL, or NULL for one of them: read from the file */
  size_t number;
} ilike_files;

/* What they hold, without compiling: a list of "sections" (each with the "entry" that most
   likely runs it), "constants" (name, type, value), "variables" and "languages" (of functions
   that are not in C++). */
ILIKE_API ilike_status ilike_describe_files(const ilike_files *files, ilike_value **out);

/* constants: a named list, or NULL. Those of an imported file are a list under its name.
   options: a named list of "settings" (the path of a file that says how C++ is compiled,
   written when this library was built) and "cache" (a folder for compiled models), which are
   needed, and "time_limit" (seconds, for each model's C++). */
ILIKE_API ilike_status ilike_compile(const ilike_files *files, const ilike_value *constants,
                                     const ilike_value *options, ilike_model *out);
/* Runs that were prepared with it go on working. */
ILIKE_API ilike_status ilike_model_release(ilike_model model);

/* -------------------------------------------------------------------- runs */

/* What can be run or evaluated with a model: a list by name, each with its title, the kinds
   of its section and output, and its options with type, default and help. */
ILIKE_API ilike_status ilike_entry_points(ilike_value **out);
/* The names of the methods that this version has in the R package alone: texts. */
ILIKE_API ilike_status ilike_methods_in_r(ilike_value **out);

/* entry: a name of ilike_entry_points(). section: the name of an algorithm section, or NULL for
   the only one. constants: as for ilike_compile(). options: a named list of the entry's, or NULL;
   "initial_values" is a named list, or for chains also a list of these, one for each. With
   "describe" among them (a logical) the run is prepared to be described, and no folder is made.
   A constant that is fixed when compiling, and has another value here, compiles the model again,
   for this run alone. */
ILIKE_API ilike_status ilike_prepare(ilike_model model, const char *entry, const char *section,
                                     const ilike_value *constants, const ilike_value *options, ilike_run *out);
/* A named list: "entry", "options" (every setting as it will be used) and "constants". */
ILIKE_API ilike_status ilike_run_describe(ilike_run run, ilike_value **out);
/* A named list: "value", if the entry has one, and what else was found; and "results_folder",
   if there is one, which is complete. A run can be started again only if it has no folder. */
ILIKE_API ilike_status ilike_run_start(ilike_run run, ilike_value **out);
/* A folder in which nothing was written is removed. */
ILIKE_API ilike_status ilike_run_release(ilike_run run);

/* Values of a model at given values of its variables. section, constants: as above. inputs: a
   named list. "parameters" has a value for each variable; "seed" is 1 without one; "factors"
   are numbers from 1, and without them all are used.
     what                     further inputs                        gives
     "log"                    factors                               a list: "value", and "sign" if it may be negative
     "gradient"               variable, factors                     a matrix, in the variable's shape
     "hessian"                variables, factors                    a matrix: the variables stacked, each by columns
     "gradients_at_points"    variable, points (a row each), factors, draws   a list: "points", "gradients"
     "terms"                  factors (one)                         the terms of that factor
     "data"                   (no parameters)                       a named list
     "predictive_score"       parameters_list, log_weights, factors (one), draws, data (no parameters)   a number
     "forward_backward"                                             a list: "log_likelihood", "filtering", ...
     "simulate_forecast"      time, draws                           a matrix, a draw in each row
     "simulate_unnormalised"  variable, draws, method ("exact"), sweeps (100)   the same */
ILIKE_API ilike_status ilike_evaluate(ilike_model model, const char *what, const char *section,
                                      const ilike_value *constants, const ilike_value *inputs, ilike_value **out);

/* Of numbers alone: "pareto_k_hat" and "pareto_smooth_log_weights" (log_weights), and
   "weighted_pareto_k_hat" (log_values, log_particle_weights); and "moments" (values), a list of
   their "mean" and "variance" as the stored checks mean them. */
ILIKE_API ilike_status ilike_helper(const char *name, const ilike_value *inputs, ilike_value **out);

/* The first numbers, uniform from 0 to 1, of the stream of a seed (a whole number from 0 to
   2^53): to show that every language and platform has the same. */
ILIKE_API ilike_status ilike_uniform_draws(double seed, double *into, size_t number);

/* ----------------------------------------------------------------- results */

/* What the folder of a run says of it: a named list with what is known of "entry", "version",
   "seed", "chains" (whether it holds Markov chains), "burn_in" and "thin". */
ILIKE_API ilike_status ilike_results_describe(const char *folder, ilike_value **out);

/* Where a table goes: into memory that the program makes, so that it is held once. rows comes
   first, once; then each column is asked for, in the table's order; then they are filled. None
   of the functions may be NULL. One that returns NULL (rows: not 0) ends the reading, as an error.
   After an error the columns hold nothing of use. */
typedef struct
{
  size_t size; /* sizeof(ilike_table_maker) */
  void *context;
  int32_t (*rows)(void *context, size_t number);
  double *(*reals)(void *context, const char *name);                       /* missing: a NaN */
  int32_t *(*integers)(void *context, const char *name, int32_t logicals); /* logicals: not 0 if they are; missing: ILIKE_MISSING */
  /* A column of texts: in each row a number, from 0, of one of the texts (-1: missing).
     categories: not 0 if the texts are all that there could be, in an order that means something */
  int32_t *(*codes)(void *context, const char *name, const char *const *texts, size_t number, int32_t categories);
} ilike_table_maker;

/* table: "output" (points, particles or members), "filter" (a Kalman filter's means), "pairs"
   (of coupled chains, with weights), "adaptation", "adaptation_final", "skeleton", "diagnostics",
   "tuning" or "inner_particles"; or NULL for the one with what the run is for.
   options: a named list, or NULL, of
     "targets"        the numbers of those wanted (all, or of chains the last)
     "wide"           a logical: of "output", a row for each point and not for each of its numbers
     "nesting_level"  1: of "output", the points of the algorithm that estimates a factor inside the one that ran,
     "factor"         of this factor (1),
     "as_chains"      a logical: and, inside MCMC, only its runs at the chains' last points
     "variable"       of "skeleton" (the first recorded)
   details: NULL, or a named list of what is known of the whole table: of "output", "chains",
   "longest", "burn_in" and "thin"; of "pairs", "burn_in", "length", "lag" and "meeting_times"; of
   "filter", "covariances", a matrix for each time. */
ILIKE_API ilike_status ilike_read_table(const char *folder, const char *table, const ilike_value *options,
                                        const ilike_table_maker *maker, ilike_value **details);

/* What the stored checks look at, worked out in one way for every language. place: a named list, or NULL, of
   "table", "nesting_level" and "factor", as above, and of what is beside each:
     "mean", "variance"   "variable", "element" (from 1): at the last target, with the weights; a number
     "entry"              "column", "where" (a list: columns, and what they hold in the one row meant)
     "shape"              a list of "columns" (their names) and "rows" */
ILIKE_API ilike_status ilike_results_quantity(const char *folder, const char *what, const ilike_value *place, ilike_value **out);

#ifdef __cplusplus
}
#endif
#endif
