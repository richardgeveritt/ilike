// The C interface (ilike_c.h) over the C++ functions of the core. Nothing is worked out
// here: arguments are checked and turned into C++ values, and errors into statuses.

#include "ilike_c.h"

#include "chunk_parallel.h"
#include "distributions.h"
#include "entry_points.h"
#include "hooks.h"
#include "recipe_value.h"
#include "results_record.h"
#include <atomic>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <limits>
#include <memory>
#include <mutex>
#include <string>
#include <thread>
#include <unordered_set>
#include <vector>

using ilike::RecipeValue;
typedef RecipeValue::Kind Kind;

namespace
{

// ---- errors

thread_local std::string last_error;

// (not a std::exception, so that nothing that recovers from an error swallows it: hooks.h)
struct Interrupted
{
};

ilike_status fail(ilike_status status, const char *message)
{
  try
  {
    last_error = message;
  }
  catch (...)
  {
    last_error.clear();
  }
  return status;
}

// action(), with what it throws made a status
template <class Action>
ilike_status caught(const Action &action)
{
  try
  {
    action();
    return ILIKE_OK;
  }
  catch (const Interrupted &)
  {
    return fail(ILIKE_INTERRUPTED, "Interrupted.");
  }
  catch (const std::exception &error)
  {
    return fail(ILIKE_ERROR, error.what());
  }
  catch (...)
  {
    return fail(ILIKE_ERROR, "An error of an unknown kind.");
  }
}

void need(const void *argument, const char *function, const char *name)
{
  if (argument == NULL)
    ilike::stop(std::string(function) + ": " + name + " is NULL.");
}

// ---- the program that calls, and the engine's hooks

ilike_front_end front_end = {sizeof(ilike_front_end), NULL, NULL, NULL, NULL, NULL, NULL, NULL};
std::chrono::steady_clock::time_point progress_shown;

void hook_stop(const std::string &text)
{
  throw ilike::Error(text);
}

void hook_warning(const std::string &text)
{
  if (front_end.warning != NULL)
    front_end.warning(front_end.context, text.c_str());
  else
    std::fprintf(stderr, "Warning: %s\n", text.c_str());
}

void hook_message(const std::string &text)
{
  if (front_end.message != NULL)
    front_end.message(front_end.context, text.c_str());
  else
    std::fprintf(stderr, "%s\n", text.c_str());
}

void hook_interrupt()
{
  if ((front_end.interrupted != NULL) && (front_end.interrupted(front_end.context) != 0))
    throw Interrupted();
}

void hook_progress_start(double total, const std::string &label)
{
  progress_shown = std::chrono::steady_clock::now();
  if (front_end.progress_start != NULL)
    front_end.progress_start(front_end.context, total, label.c_str());
}

void hook_progress_set(double position, const std::string &status)
{
  if (front_end.progress_set == NULL)
    return;
  const auto now = std::chrono::steady_clock::now();
  if (now - progress_shown < std::chrono::milliseconds(100))
    return;
  progress_shown = now;
  front_end.progress_set(front_end.context, position, status.c_str());
}

void hook_progress_done()
{
  if (front_end.progress_done != NULL)
    front_end.progress_done(front_end.context);
}

// (when the library is loaded, before any thread can call it)
[[maybe_unused]] const bool hooks_installed =
  (ilike::install_hooks({hook_stop, hook_warning, hook_message, hook_interrupt, hook_progress_start, hook_progress_set, hook_progress_done}), true);

// ---- one call at a time: the engine has notes given once, a progress bar and constants
// told to models that are one for the process

std::atomic<bool> in_use(false);

template <class Action>
ilike_status one_call(const Action &action)
{
  if (in_use.exchange(true))
    return fail(ILIKE_BUSY, "ilike is running already: one call at a time, and none from inside another.");
  struct Leave
  {
    ~Leave() { in_use = false; }
  } leave;
  last_error.clear();
  return caught([&]() {
    ilike::ilike_main_thread() = std::this_thread::get_id(); // (callbacks are made on this thread)
    action(); });
}

// ---- values: an ilike_value is a RecipeValue. Those given to keep are known by their
// addresses, so that one released twice is refused.

const RecipeValue &value_of(const ilike_value *x)
{
  return *reinterpret_cast<const RecipeValue *>(x);
}

std::mutex kept_lock;
std::unordered_set<const ilike_value *> &kept()
{
  static std::unordered_set<const ilike_value *> values;
  return values;
}

bool is_kept(const ilike_value *x)
{
  const std::lock_guard<std::mutex> guard(kept_lock);
  return kept().count(x) > 0;
}

ilike_value *give(RecipeValue value)
{
  std::unique_ptr<RecipeValue> made(new RecipeValue(std::move(value)));
  ilike_value *const given = reinterpret_cast<ilike_value *>(made.get());
  const std::lock_guard<std::mutex> guard(kept_lock);
  kept().insert(given);
  made.release();
  return given;
}

template <class Make>
ilike_value *made(const Make &make)
{
  ilike_value *output = NULL;
  caught([&]() { output = give(make()); });
  return output;
}

Kind kind_of(const ilike_value *x)
{
  return (x == NULL) ? Kind::Null : value_of(x).kind();
}

size_t checked_seed(double seed)
{
  if (!(seed >= 0.0) || (seed > 9007199254740992.0) || (seed != std::floor(seed)))
    ilike::stop("seed must be a whole number from 0 to 2^53.");
  return size_t(seed);
}

}

extern "C"
{

int32_t ilike_interface_major(void)
{
  return ILIKE_INTERFACE_MAJOR;
}

int32_t ilike_interface_minor(void)
{
  return ILIKE_INTERFACE_MINOR;
}

const char *ilike_version(void)
{
  return ilike::ilike_version().c_str();
}

const char *ilike_last_error(void)
{
  return last_error.c_str();
}

ilike_value *ilike_value_logicals(const int32_t *x, size_t n)
{
  return made([&]() {
    if (n > 0)
      need(x, "ilike_value_logicals", "x");
    std::vector<int> values(x, x + n);
    for (int &value : values)
      value = (value == ILIKE_MISSING) ? value : int(value != 0);
    return RecipeValue::logicals(std::move(values)); });
}

ilike_value *ilike_value_integers(const int32_t *x, size_t n)
{
  return made([&]() {
    if (n > 0)
      need(x, "ilike_value_integers", "x");
    return RecipeValue::integers(std::vector<int>(x, x + n)); });
}

ilike_value *ilike_value_reals(const double *x, size_t n)
{
  return made([&]() {
    if (n > 0)
      need(x, "ilike_value_reals", "x");
    return RecipeValue(std::vector<double>(x, x + n)); });
}

ilike_value *ilike_value_texts(const char *const *x, size_t n)
{
  return made([&]() {
    if (n > 0)
      need(x, "ilike_value_texts", "x");
    std::vector<std::string> values;
    for (size_t i = 0; i < n; ++i)
    {
      need(x[i], "ilike_value_texts", "an entry of x");
      values.push_back(x[i]);
    }
    return RecipeValue(values); });
}

ilike_value *ilike_value_matrix(const double *by_columns, size_t rows, size_t columns)
{
  return made([&]() {
    // (Armadillo's sizes are of 32 bits, and a larger one would be cut without a word)
    const size_t most = std::numeric_limits<arma::uword>::max();
    if ((rows > most) || (columns > most) || ((columns > 0) && (rows > most / columns)))
      ilike::stop("ilike_value_matrix: a matrix of " + std::to_string(rows) + " by " + std::to_string(columns) + " is too large.");
    if (rows * columns > 0)
      need(by_columns, "ilike_value_matrix", "by_columns");
    arma::mat value(arma::uword(rows), arma::uword(columns), arma::fill::none);
    std::copy(by_columns, by_columns + rows * columns, value.memptr());
    return RecipeValue(std::move(value)); });
}

ilike_value *ilike_value_list(void)
{
  return made([]() { return RecipeValue::list(); });
}

ilike_status ilike_list_add(ilike_value *list, const char *name, const ilike_value *entry)
{
  return caught([&]() {
    need(list, "ilike_list_add", "list");
    need(entry, "ilike_list_add", "entry");
    if (!is_kept(list))
      ilike::stop("ilike_list_add: list is not a value that was given to keep, or was released.");
    if (!value_of(list).is_list())
      ilike::stop("ilike_list_add: list is not a list.");
    reinterpret_cast<RecipeValue *>(list)->push_back(value_of(entry), (name == NULL) ? "" : name); });
}

int32_t ilike_value_kind(const ilike_value *x)
{
  switch (kind_of(x))
  {
    case Kind::Null: return ILIKE_NULL;
    case Kind::Logical: return ILIKE_LOGICALS;
    case Kind::Integer: return ILIKE_INTEGERS;
    case Kind::Real: return ILIKE_REALS;
    case Kind::String: return ILIKE_TEXTS;
    case Kind::Matrix: return ILIKE_MATRIX;
    case Kind::List: return ILIKE_LIST;
    default: return ILIKE_OPAQUE;
  }
}

size_t ilike_value_length(const ilike_value *x)
{
  const int32_t kind = ilike_value_kind(x);
  return ((kind == ILIKE_NULL) || (kind == ILIKE_OPAQUE)) ? 0 : value_of(x).size();
}

size_t ilike_value_rows(const ilike_value *x)
{
  return (kind_of(x) == Kind::Matrix) ? value_of(x).matrix().n_rows : 0;
}

size_t ilike_value_columns(const ilike_value *x)
{
  return (kind_of(x) == Kind::Matrix) ? value_of(x).matrix().n_cols : 0;
}

const int32_t *ilike_value_get_integers(const ilike_value *x)
{
  const Kind kind = kind_of(x);
  return ((kind == Kind::Integer) || (kind == Kind::Logical)) ? value_of(x).ints().data() : NULL;
}

const double *ilike_value_get_reals(const ilike_value *x)
{
  const Kind kind = kind_of(x);
  return (kind == Kind::Real) ? value_of(x).reals().data() : (kind == Kind::Matrix) ? value_of(x).matrix().memptr() : NULL;
}

const char *ilike_value_get_text(const ilike_value *x, size_t i)
{
  return ((kind_of(x) == Kind::String) && (i < value_of(x).strings().size())) ? value_of(x).strings()[i].c_str() : NULL;
}

const ilike_value *ilike_list_entry(const ilike_value *x, size_t i)
{
  return ((kind_of(x) == Kind::List) && (i < value_of(x).size())) ? reinterpret_cast<const ilike_value *>(&value_of(x)[i]) : NULL;
}

const char *ilike_list_name(const ilike_value *x, size_t i)
{
  return ((kind_of(x) == Kind::List) && (i < value_of(x).size())) ? value_of(x).name_of(i).c_str() : NULL;
}

ilike_value *ilike_value_to_json(const ilike_value *x)
{
  return made([&]() {
    need(x, "ilike_value_to_json", "x");
    return RecipeValue(value_of(x).to_json()); });
}

ilike_status ilike_value_release(ilike_value *x)
{
  return caught([&]() {
    if (x == NULL)
      return;
    {
      const std::lock_guard<std::mutex> guard(kept_lock);
      if (kept().erase(x) == 0)
        ilike::stop("ilike_value_release: this is not a value that was given to keep, or it was released before.");
    }
    delete reinterpret_cast<RecipeValue *>(x); });
}

ilike_status ilike_set_front_end(const ilike_front_end *given)
{
  return one_call([&]() {
    ilike_front_end none = {sizeof(ilike_front_end), NULL, NULL, NULL, NULL, NULL, NULL, NULL};
    if (given != NULL)
    {
      if (given->size != sizeof(ilike_front_end))
        ilike::stop("ilike_set_front_end: size is " + std::to_string(given->size) + ", and sizeof(ilike_front_end) is " + std::to_string(sizeof(ilike_front_end)) +
                    " in this library: the program was written for another version of the interface.");
      none = *given;
    }
    front_end = none; });
}

ilike_status ilike_entry_points(ilike_value **out)
{
  return one_call([&]() {
    need(out, "ilike_entry_points", "out");
    *out = NULL;
    *out = give(ilike::describe_entry_points()); });
}

ilike_status ilike_uniform_draws(double seed, double *into, size_t number)
{
  return one_call([&]() {
    if (number > 0)
      need(into, "ilike_uniform_draws", "into");
    ilike::RandomNumberGenerator rng;
    rng.seed(checked_seed(seed));
    for (size_t i = 0; i < number; ++i)
      into[i] = ilike::runif(rng); });
}

}
