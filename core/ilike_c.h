/*
  The C interface of ilike's core: how Python, Julia, or any language that can call C
  uses it. (R has a route of its own.) The library that CMakeLists.txt builds,
  ilike_core, shows these functions and nothing else.

  Rules of the whole interface
   1. Every function that can fail returns a status, or NULL in place of a value. After
      that, ilike_last_error() has the message. No C++ exception leaves the library.
   2. What is given to keep is released once. Each side frees only its own memory.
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
#define ILIKE_INTERFACE_MINOR 0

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
} ilike_front_end;

/* Copies it. At any time between calls; NULL: as if none had been given. */
ILIKE_API ilike_status ilike_set_front_end(const ilike_front_end *front_end);

/* -------------------------------------------------------------------- runs */

/* What can be run or evaluated with a model: a list by name, each with its title, the kinds
   of its section and output, and its options with type, default and help. */
ILIKE_API ilike_status ilike_entry_points(ilike_value **out);

/* The first numbers, uniform from 0 to 1, of the stream of a seed (a whole number from 0 to
   2^53): to show that every language and platform has the same. */
ILIKE_API ilike_status ilike_uniform_draws(double seed, double *into, size_t number);

#ifdef __cplusplus
}
#endif
#endif
