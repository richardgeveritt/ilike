/* Tests the C interface (ilike_c.h) from C, and above all what it does when it is misused.
   A program of this kind sees the header and the library, and nothing else of ilike.

     check_interface <model_compiler.txt> <a folder that is there, for models and results>
     check_interface --version-and-sizes    (for check_names.sh) */

#define _DEFAULT_SOURCE /* (glibc: getrusage, with -std=c99) */
#include "ilike_c.h"
#include <limits.h>
#include <math.h>
#include <pthread.h>
#include <sched.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <sys/resource.h>
#include <time.h>

static int failures = 0;

static void check(int passed, const char *what)
{
  printf("%s %s\n", passed ? "ok:    " : "FAILED:", what);
  if (!passed)
  {
    printf("        (the last error: %s)\n", ilike_last_error());
    ++failures;
  }
}

static double seconds(void)
{
  struct timespec now;
  clock_gettime(CLOCK_MONOTONIC, &now);
  return (double)now.tv_sec + 1e-9*(double)now.tv_nsec;
}

static int says(const char *text)
{
  return strstr(ilike_last_error(), text) != NULL;
}

/* ---- values */

static void values(void)
{
  const int32_t whole[3] = {7, -2, ILIKE_MISSING};
  const double numbers[6] = {1, 2, 3, 4, 5, 0.1};
  const char *const texts[2] = {"a", "b\xc3\xa9ta"};
  ilike_value *w = ilike_value_integers(whole, 3), *l = ilike_value_logicals(whole, 3), *r = ilike_value_reals(numbers, 6);
  ilike_value *t = ilike_value_texts(texts, 2), *m = ilike_value_matrix(numbers, 2, 3), *list = ilike_value_list(), *json;
  const ilike_value *entry;

  check((ilike_value_kind(w) == ILIKE_INTEGERS) && (ilike_value_length(w) == 3) && !memcmp(ilike_value_get_integers(w), whole, sizeof whole), "whole numbers go in and come out");
  check((ilike_value_kind(l) == ILIKE_LOGICALS) && (ilike_value_get_integers(l)[0] == 1) && (ilike_value_get_integers(l)[2] == ILIKE_MISSING), "logicals are 0, 1 or missing");
  check((ilike_value_kind(r) == ILIKE_REALS) && !memcmp(ilike_value_get_reals(r), numbers, sizeof numbers), "numbers keep every bit");
  check((ilike_value_kind(t) == ILIKE_TEXTS) && (ilike_value_length(t) == 2) && !strcmp(ilike_value_get_text(t, 1), texts[1]), "texts, with letters outside ASCII");
  check((ilike_value_kind(m) == ILIKE_MATRIX) && (ilike_value_rows(m) == 2) && (ilike_value_columns(m) == 3) && (ilike_value_length(m) == 6) &&
          !memcmp(ilike_value_get_reals(m), numbers, sizeof numbers), "a matrix, by columns");

  check((ilike_list_add(list, "m", m) == ILIKE_OK) && (ilike_list_add(list, NULL, t) == ILIKE_OK) && (ilike_list_add(list, "itself", list) == ILIKE_OK), "a list takes entries, with and without names, and a copy of itself");
  check((ilike_value_release(m) == ILIKE_OK) && (ilike_value_release(t) == ILIKE_OK), "the entries are released by who made them");
  entry = ilike_list_entry(list, 0);
  check((ilike_value_length(list) == 3) && !strcmp(ilike_list_name(list, 0), "m") && !strcmp(ilike_list_name(list, 1), "") && (ilike_value_get_reals(entry)[5] == 0.1) &&
          (ilike_value_length(ilike_list_entry(list, 2)) == 2), "and the list still has them");
  json = ilike_value_to_json(entry);
  check((json != NULL) && (strstr(ilike_value_get_text(json, 0), "0.10000000000000001") != NULL), "a value as JSON, to look at");

  /* of another kind, past the end, or NULL */
  check(!ilike_value_get_reals(w) && !ilike_value_get_integers(r) && !ilike_value_get_text(r, 0) && !ilike_list_entry(r, 0) && !ilike_list_name(r, 0) && (ilike_value_rows(r) == 0) &&
          (ilike_value_columns(r) == 0), "a value of another kind gives nothing");
  check(!ilike_list_entry(list, 3) && !ilike_list_name(list, 3) && !ilike_value_get_text(json, 1), "nor does a place past the end");
  check((ilike_value_kind(NULL) == ILIKE_NULL) && (ilike_value_length(NULL) == 0) && !ilike_value_get_reals(NULL) && !ilike_value_get_text(NULL, 0) && !ilike_list_entry(NULL, 0), "nor does NULL");

  /* what is refused */
  check((ilike_list_add(NULL, "x", r) == ILIKE_ERROR) && says("list is NULL"), "no list to add to: refused");
  check((ilike_list_add(list, "x", NULL) == ILIKE_ERROR) && says("entry is NULL"), "no entry to add: refused");
  check((ilike_list_add(r, "x", w) == ILIKE_ERROR) && says("not a list"), "adding to what is not a list: refused");
  check((ilike_list_add((ilike_value *)ilike_list_entry(list, 2), "x", w) == ILIKE_ERROR) && says("given to keep"), "adding to a part of a list: refused");
  check((ilike_value_release((ilike_value *)entry) == ILIKE_ERROR) && says("given to keep"), "releasing a part of a list: refused");
  check((ilike_value_release(json) == ILIKE_OK) && (ilike_value_release(json) == ILIKE_ERROR) && says("released before"), "releasing twice: refused");
  check(ilike_value_release(NULL) == ILIKE_OK, "releasing NULL: nothing");
  check(!ilike_value_reals(NULL, 2) && says("ilike_value_reals: x is NULL"), "numbers from NULL: refused");
  check(!ilike_value_integers(NULL, 2) && says("x is NULL") && !ilike_value_logicals(NULL, 2) && says("x is NULL") && !ilike_value_texts(NULL, 2) && says("x is NULL"), "the other vectors too");
  {
    const char *const broken[2] = {"a", NULL};
    check(!ilike_value_texts(broken, 2) && says("an entry of x is NULL"), "a text that is NULL: refused");
  }
  check(!ilike_value_matrix(NULL, 2, 3) && says("by_columns is NULL"), "a matrix from NULL: refused");
  check(!ilike_value_matrix(numbers, (size_t)1 << 33, 1) && says("too large") && !ilike_value_matrix(numbers, (size_t)1 << 20, (size_t)1 << 20) && says("too large") &&
          !ilike_value_matrix(numbers, SIZE_MAX, SIZE_MAX) && says("too large"), "a matrix larger than can be counted: refused");
  check(!ilike_value_to_json(NULL) && says("x is NULL"), "NULL as JSON: refused");
  {
    ilike_value *none = ilike_value_reals(NULL, 0), *flat = ilike_value_matrix(NULL, 0, 4);
    check((ilike_value_kind(none) == ILIKE_REALS) && (ilike_value_length(none) == 0) && (ilike_value_rows(flat) == 0) && (ilike_value_columns(flat) == 4), "nothing in a vector, or in a matrix, is allowed");
    ilike_value_release(none);
    ilike_value_release(flat);
  }
  ilike_value_release(w);
  ilike_value_release(l);
  ilike_value_release(r);
  check(ilike_value_release(list) == ILIKE_OK, "the list is released");
}

/* ---- calls */

static void calls(void)
{
  /* worked out in Python from the published algorithm: xoshiro256+ seeded by SplitMix64, each
     draw of 64 bits made a double and divided by 2^64 */
  static const double expected[3] = {0.010920792228053058, 0.88595204108078696, 0.15844584053365718};
  double draws[3] = {0, 0, 0}, again[3] = {0, 0, 0};
  size_t i;
  int all = 0;
  ilike_value *entries = NULL;
  const double wrong[6] = {-1.0, 0.5, 9007199254740994.0, NAN, INFINITY, -INFINITY};

  check((ilike_uniform_draws(1.0, draws, 3) == ILIKE_OK) && !memcmp(draws, expected, sizeof draws), "the stream of seed 1 is the one worked out apart, to every bit");
  check((ilike_uniform_draws(1.0, again, 3) == ILIKE_OK) && !memcmp(draws, again, sizeof draws) && (ilike_uniform_draws(9007199254740992.0, again, 3) == ILIKE_OK) && (again[0] != draws[0]),
        "it is the same again, and that of 2^53 another");
  for (i = 0; i < 6; ++i)
    all += (ilike_uniform_draws(wrong[i], draws, 3) == ILIKE_ERROR) && says("seed is one whole number");
  check(all == 6, "a seed that is negative, not whole, too large or not a number: refused");
  check((ilike_uniform_draws(1.0, NULL, 3) == ILIKE_ERROR) && says("into is NULL") && (ilike_uniform_draws(1.0, NULL, 0) == ILIKE_OK), "nowhere to put them: refused, unless there are none");
  check(!strcmp(ilike_last_error(), ""), "a call that goes well leaves no error");

  check((ilike_entry_points(&entries) == ILIKE_OK) && (ilike_value_kind(entries) == ILIKE_LIST), "the entry points are a list");
  for (i = 0, all = 0; i < ilike_value_length(entries); ++i)
    all += !strcmp(ilike_list_name(entries, i), "MCMC") || !strcmp(ilike_list_name(entries, i), "SMC") || !strcmp(ilike_list_name(entries, i), "KF");
  check(all == 3, "with MCMC, SMC and KF among them");
  check(ilike_value_release(entries) == ILIKE_OK, "which is released");
  check((ilike_entry_points(NULL) == ILIKE_ERROR) && says("out is NULL"), "nowhere to put them: refused");
}

/* ---- the front end, and one call at a time */

static void front_end(void)
{
  ilike_front_end mine;
  memset(&mine, 0, sizeof mine);
  check((ilike_set_front_end(&mine) == ILIKE_ERROR) && says("size is 0"), "a front end without its size: refused");
  mine.size = sizeof mine + 8;
  check((ilike_set_front_end(&mine) == ILIKE_ERROR) && says("another version"), "one of another size: refused");
  mine.size = sizeof mine;
  check((ilike_set_front_end(&mine) == ILIKE_OK) && (ilike_set_front_end(NULL) == ILIKE_OK), "one with no functions, and none");
}

static ilike_status long_status = -1;
static double *room;
enum { MANY = 20000000 };

static void *long_call(void *unused)
{
  (void)unused;
  do /* (it may itself be the one that is refused) */
    long_status = ilike_uniform_draws(1.0, room, MANY);
  while (long_status == ILIKE_BUSY);
  return NULL;
}

static void one_at_a_time(void)
{
  pthread_t other;
  double draw = 0.0;
  ilike_status status = ILIKE_OK;
  int said = 0, usable = 0;
  ilike_value *value;
  room = calloc(MANY, sizeof *room);
  if ((room == NULL) || pthread_create(&other, NULL, long_call, NULL))
  {
    check(0, "a second thread");
    return;
  }
  while ((status = ilike_uniform_draws(2.0, &draw, 1)) == ILIKE_OK) /* (until the other is at work) */
    sched_yield();
  said = says("one call at a time");
  value = ilike_value_reals(&draw, 1);
  usable = (value != NULL) && (ilike_value_release(value) == ILIKE_OK);
  pthread_join(other, NULL);
  check((status == ILIKE_BUSY) && said, "a call while another thread is in one: busy");
  check(usable, "values can be made meanwhile");
  check((long_status == ILIKE_OK) && (room[MANY - 1] > 0.0), "and the other call ends as it would have");
  check(ilike_uniform_draws(2.0, &draw, 1) == ILIKE_OK, "after which calls are taken again");
  free(room);
}

/* ---- models and runs */

static const char *settings, *work;

/* mu ~ N(0, 1), y ~ N(mu, s^2) at y = 1: the evidence is N(1 | 0, 1 + s^2). fixed is read when
   compiling; k by the C++ alone. */
static const char *const text =
  "constants { s = 1; integer n = 2 }\n"
  "data { y = 1 }\n"
  "model {\n  mu ~ norm(0, 1)\n  y ~ norm(mu, s)\n  factor other = cpp::f\n}\n"
  "algorithm chains {\n  move m = metropolis(norm_rw(mu, 1))\n  termination = iterations(2000)\n  chains = 2\n}\n"
  "algorithm long_chain {\n  move m = metropolis(norm_rw(mu, 1))\n  termination = iterations(100000000)\n}\n"
  "algorithm points { importance_points = 20000 }\n"
  "cpp {\ndouble f(const Parameters &parameters, const Data &data) {\n"
  "  if (parameters[\"mu\"][0] > 50.0) ilike::stop(\"the model itself stops\");\n  return 0.0;\n}\n}\n";

static ilike_value *number(double x) { return ilike_value_reals(&x, 1); }
static ilike_value *word(const char *x) { return ilike_value_texts(&x, 1); }

static void add(ilike_value *list, const char *name, ilike_value *entry) /* (and releases it) */
{
  ilike_list_add(list, name, entry);
  ilike_value_release(entry);
}

static const ilike_value *part(const ilike_value *list, const char *name)
{
  size_t i;
  for (i = 0; i < ilike_value_length(list); ++i)
    if (!strcmp(ilike_list_name(list, i), name))
      return ilike_list_entry(list, i);
  return NULL;
}

static double value_of(const ilike_value *list)
{
  const double *x = ilike_value_get_reals(part(list, "value"));
  return (x == NULL) ? NAN : x[0];
}

static ilike_status compiled(const char *name, const char *model_text, ilike_model *out)
{
  ilike_value *options = ilike_value_list();
  ilike_files files;
  char cache[4000];
  ilike_status status;
  snprintf(cache, sizeof cache, "%s/models", work);
  files.names = &name;
  files.texts = &model_text;
  files.number = 1;
  add(options, "settings", word(settings));
  add(options, "cache", word(cache));
  add(options, "time_limit", number(600.0));
  status = ilike_compile(&files, NULL, options, out);
  ilike_value_release(options);
  return status;
}

/* the log density at mu, with the constant s (0: as in the file) */
static ilike_status density(ilike_model model, double mu, double s, double *out)
{
  ilike_value *inputs = ilike_value_list(), *at = ilike_value_list(), *constants = ilike_value_list(), *found = NULL;
  ilike_status status;
  add(at, "mu", number(mu));
  add(inputs, "parameters", at);
  if (s > 0.0)
    add(constants, "s", number(s));
  status = ilike_evaluate(model, "log", "points", constants, inputs, &found);
  *out = value_of(found);
  ilike_value_release(found);
  ilike_value_release(constants);
  ilike_value_release(inputs);
  return status;
}

static double normal(double x, double sd) { return -0.91893853320467274178 - log(sd) - 0.5 * x * x / (sd * sd); }

struct told
{
  int messages, warnings, questions, started, set, done, stop_after, seeds, inside;
  double seed;
  ilike_model model;
  char last[2000];
};
static void on_message(void *context, const char *said) { struct told *t = context; ++t->messages; snprintf(t->last, sizeof t->last, "%s", said); }
static void on_warning(void *context, const char *said) { struct told *t = context; ++t->warnings; snprintf(t->last, sizeof t->last, "%s", said); }
static int32_t on_question(void *context)
{
  struct told *t = context;
  double out;
  if (t->model != 0)
    t->inside = density(t->model, 0.0, 0.0, &out); /* (a call from inside another) */
  return (++t->questions > t->stop_after) ? 1 : 0;
}
static void on_start(void *context, double total, const char *label) { (void)total; (void)label; ++((struct told *)context)->started; }
static void on_set(void *context, double position, const char *status) { (void)position; (void)status; ++((struct told *)context)->set; }
static void on_done(void *context) { ++((struct told *)context)->done; }
static int32_t on_folder(void *context, const char *folder) { (void)folder; return ((struct told *)context)->stop_after; }
static void on_seed(void *context, double seed) { struct told *t = context; ++t->seeds; t->seed = seed; }

static ilike_status prepared(ilike_model model, const char *entry, const char *section, double seed, const char *results, const char *more, double value, ilike_run *out)
{
  ilike_value *options = ilike_value_list();
  ilike_status status;
  add(options, "seed", number(seed));
  if (results != NULL)
  {
    add(options, "results_name", word(results));
    add(options, "results_path", word(work));
  }
  if (more != NULL)
  {
    const int32_t yes = (int32_t)value;
    if (!strcmp(more, "describe") || !strcmp(more, "check_chains") || !strcmp(more, "parallel"))
      add(options, more, ilike_value_logicals(&yes, 1));
    else
      add(options, more, number(value));
  }
  status = ilike_prepare(model, entry, section, NULL, options, out);
  ilike_value_release(options);
  return status;
}

static void models_and_runs(void)
{
  ilike_model model = 0, other = 0, none = 7;
  ilike_run run = 0, second = 0;
  ilike_value *found = NULL, *again = NULL;
  double x = 0.0, y = 0.0, began, took;
  const char *name = "model.ilike", *missing = "nowhere.ilike";
  ilike_files files;
  struct told told;
  ilike_front_end mine;
  char folder[4200];
  memset(&told, 0, sizeof told);
  memset(&mine, 0, sizeof mine);
  mine.size = sizeof mine;
  mine.context = &told;
  mine.message = on_message;
  mine.warning = on_warning;

  /* before compiling */
  files.names = &name;
  files.texts = &text;
  files.number = 1;
  check((ilike_describe_files(&files, &found) == ILIKE_OK) && (ilike_value_length(part(found, "sections")) == 3) && (ilike_value_length(part(found, "constants")) == 2) &&
          !strcmp(ilike_value_get_text(part(ilike_list_entry(part(found, "sections"), 0), "entry"), 0), "MCMC"), "what a file holds, without compiling it");
  ilike_value_release(found);
  check((ilike_describe_files(NULL, &found) == ILIKE_ERROR) && says("files is NULL") && !found, "no files: refused, and nothing is given");
  files.names = &missing;
  files.texts = NULL;
  check((ilike_describe_files(&files, &found) == ILIKE_ERROR) && says("nowhere.ilike cannot be read"), "a file that is not there: refused");
  files.number = 0;
  check((ilike_describe_files(&files, &found) == ILIKE_ERROR) && says("files has none"), "files without one: refused");
  files.number = 1;
  files.names = &name;
  files.texts = &text;
  check((ilike_compile(&files, NULL, NULL, &none) == ILIKE_ERROR) && says("settings is needed") && (none == 0), "compiling without settings: refused, and the model is 0");
  check((compiled("model.ilike", "model { mu ~ norm(0, }", &model) == ILIKE_ERROR) && says("model.ilike:1:"), "a text that is not in the language: refused, with its place");
  check((compiled("new.ilike", "// ilike-version: 999.0.0\nmodel { mu ~ norm(0, 1) }", &model) == ILIKE_ERROR) && says("is newer than this ilike"), "a file for a later version: refused");
  check((compiled("old.ilike", "// ilike-version: 0.0.3.1\nmodel { mu ~ norm(0, 1) }", &model) == ILIKE_ERROR) && says("convert it in R"), "one for a version before the last change: refused");
  check((compiled("bad.ilike", "model { mu ~ norm(0, 1)\n factor a = cpp::f }\ncpp {\ndouble f(const Parameters &parameters, const Data &data) { return nothing; }\n}\n", &model) == ILIKE_ERROR) &&
          says("nothing"), "C++ that does not compile: refused, with what the compiler says");

  check(compiled("model.ilike", text, &model) == ILIKE_OK && (model > 0), "a model is compiled");
  check((compiled("model.ilike", text, &other) == ILIKE_OK) && (other > model), "once more, with a number of its own");

  /* evaluations */
  check((density(model, 0.3, 0.0, &x) == ILIKE_OK) && (fabs(x - normal(0.3, 1) - normal(0.7, 1)) < 1e-12), "its log density");
  check((density(model, 0.3, 2.0, &x) == ILIKE_OK) && (fabs(x - normal(0.3, 1) - normal(0.7, 2)) < 1e-12) && (density(model, 0.3, 0.0, &y) == ILIKE_OK) && (fabs(y - normal(0.3, 1) - normal(0.7, 1)) < 1e-12),
        "with another constant, and then as it was");
  check((density(model, 60.0, 0.0, &x) == ILIKE_ERROR) && says("the model itself stops"), "an error of the model's own C++ crosses");
  check((density(model, 0.3, 0.0, &x) == ILIKE_OK) && (x == y), "and the model works after it");
  check((ilike_evaluate(model, "nonsense", NULL, NULL, NULL, &found) == ILIKE_ERROR) && says("\"nonsense\""), "an evaluation that there is not: refused");
  check((ilike_evaluate(model, NULL, NULL, NULL, NULL, &found) == ILIKE_ERROR) && says("what is NULL"), "or NULL");
  check((ilike_evaluate(model, "gradient", "points", NULL, NULL, &found) == ILIKE_ERROR) && says("parameters is needed"), "one without its inputs: refused");
  check((ilike_evaluate(model, "data", "points", NULL, NULL, &found) == ILIKE_OK) && (ilike_value_get_reals(part(found, "y"))[0] == 1.0), "the data");
  ilike_value_release(found);
  {
    ilike_value *wrong = number(1.0), *list = ilike_value_list();
    check((ilike_evaluate(model, "log", NULL, NULL, wrong, &found) == ILIKE_ERROR) && says("inputs is a list"), "inputs that are not a list: refused");
    add(list, NULL, number(1.0));
    check((ilike_evaluate(model, "log", NULL, list, NULL, &found) == ILIKE_ERROR) && says("constants is a list whose entries have names"), "constants without names: refused");
    check((ilike_helper("pareto_k_hat", NULL, &found) == ILIKE_ERROR) && says("log_weights is needed") && (ilike_helper("nonsense", NULL, &found) == ILIKE_ERROR) && says("nonsense") &&
            (ilike_helper(NULL, NULL, &found) == ILIKE_ERROR) && says("name is NULL"), "helpers without their inputs or their name: refused");
    ilike_value_release(wrong);
    ilike_value_release(list);
  }

  /* runs */
  ilike_set_front_end(&mine);
  told.messages = told.warnings = 0;
  check((prepared(model, "IS", "points", 1.0, NULL, NULL, 0, &run) == ILIKE_OK) && (run > other), "a run is prepared");
  check((ilike_run_start(run, &found) == ILIKE_OK) && (fabs(value_of(found) - normal(1, sqrt(2))) < 0.02), "it gives the evidence");
  check((told.messages == 1) && (told.warnings == 0) && strstr(told.last, "using prior"), "with one note for the user");
  check((ilike_run_start(run, &again) == ILIKE_OK) && (value_of(again) == value_of(found)), "and again, as it has no folder");
  ilike_value_release(again);
  ilike_set_threads(3);
  check((prepared(model, "IS", "points", 1.0, NULL, "parallel", 1, &second) == ILIKE_OK) && (ilike_run_start(second, &again) == ILIKE_OK) && (value_of(again) == value_of(found)), "the same on 3 threads");
  ilike_value_release(again);
  ilike_value_release(found);
  check((ilike_set_threads(-1) == ILIKE_ERROR) && says("0 or more") && (ilike_set_threads(0) == ILIKE_OK), "fewer than no threads: refused");
  ilike_run_release(second);

  check((ilike_run_describe(run, &found) == ILIKE_OK) && !strcmp(ilike_value_get_text(part(found, "entry"), 0), "IS") &&
          (ilike_value_get_reals(part(part(found, "options"), "number_of_importance_points"))[0] == 20000.0), "a run is described, with the section's settings");
  ilike_value_release(found);
  check((prepared(model, "MCMC", "chains", 1.0, "only_described", "describe", 1, &second) == ILIKE_OK) && (ilike_run_start(second, &found) == ILIKE_ERROR) && says("to be described only"),
        "one that was prepared to be described is not run");
  ilike_run_release(second);

  /* what is refused when preparing */
  check((prepared(model, "nonsense", NULL, 1.0, NULL, NULL, 0, &second) == ILIKE_ERROR) && says("nonsense") && (second == 0), "an entry that there is not: refused, and the run is 0");
  check((prepared(model, "bridge_sampling", NULL, 1.0, NULL, NULL, 0, &second) == ILIKE_ERROR) && says("can only be used from R"), "a method that R alone has: refused by name");
  check((prepared(model, "MCMC", "chains", 1.0, "checked", "check_chains", 1, &second) == ILIKE_ERROR) && says("check_chains = true can only be used from R"), "a part of a run that R alone has: refused");
  check((prepared(model, "MCMC", "nonsense", 1.0, NULL, NULL, 0, &second) == ILIKE_ERROR) && says("nonsense"), "a section that there is not: refused");
  check((prepared(model, "MCMC", NULL, 1.0, NULL, NULL, 0, &second) == ILIKE_ERROR) && says("algorithm"), "no section, where there are several: refused");
  check((prepared(model, "MCMC", "chains", 1.0, NULL, "nonsense", 1, &second) == ILIKE_ERROR) && says("no option called nonsense"), "an option that there is not: refused");
  check((prepared(model, "MCMC", "chains", 0.5, NULL, NULL, 0, &second) == ILIKE_ERROR) && says("seed is one whole number") && (prepared(model, "MCMC", "chains", -1.0, NULL, NULL, 0, &second) == ILIKE_ERROR) &&
          says("seed is one whole number"), "a seed that is not one: refused");
  check((ilike_prepare(model, NULL, NULL, NULL, NULL, &second) == ILIKE_ERROR) && says("entry is NULL") && (ilike_prepare(model, "IS", "points", NULL, NULL, NULL) == ILIKE_ERROR) && says("out is NULL"),
        "no entry, or nowhere for the run: refused");

  /* folders */
  snprintf(folder, sizeof folder, "%s/kept", work);
  check((prepared(model, "MCMC", "chains", 1.0, "kept", NULL, 0, &second) == ILIKE_OK) && (ilike_run_start(second, &found) == ILIKE_OK) && !strcmp(ilike_value_get_text(part(found, "results_folder"), 0), folder) &&
          (part(found, "value") == NULL), "chains are run, and say where their results are");
  ilike_value_release(found);
  check((ilike_run_start(second, &found) == ILIKE_ERROR) && says("started before"), "a run with a folder is not started twice");
  ilike_run_release(second);
  check((prepared(model, "MCMC", "chains", 1.0, "kept", NULL, 0, &second) == ILIKE_ERROR) && says("already exists"), "a folder that is there is not written over");
  mine.may_replace = on_folder;
  ilike_set_front_end(&mine);
  check((prepared(model, "MCMC", "chains", 1.0, "kept", NULL, 0, &second) == ILIKE_ERROR) && (ilike_last_error()[0] != 0), "nor if the program says no");
  told.stop_after = 1;
  check(prepared(model, "MCMC", "chains", 1.0, "kept", NULL, 0, &second) == ILIKE_OK, "but it is if it says yes");
  check((ilike_run_release(second) == ILIKE_OK) && (prepared(model, "MCMC", "chains", 1.0, "kept", NULL, 0, &second) == ILIKE_OK) && (ilike_run_release(second) == ILIKE_OK), "and a run that is not started leaves no folder");

  /* callbacks */
  mine.seed_chosen = on_seed;
  mine.interrupted = on_question;
  mine.progress_start = on_start;
  mine.progress_set = on_set;
  mine.progress_done = on_done;
  ilike_set_front_end(&mine);
  told.questions = 0;
  told.stop_after = 500;
  check((prepared(model, "MCMC", "long_chain", 5.0, NULL, NULL, 0, &second) == ILIKE_OK) && (told.seeds == 1) && (told.seed == 5.0), "the seed is told");
  began = seconds();
  check((ilike_run_start(second, &found) == ILIKE_INTERRUPTED) && (told.questions == 501) && !found, "a run stops when the program says so");
  took = seconds() - began; /* (the limit is a rate, ten times a second: a slow machine is told more often in all) */
  check((told.started == told.done) && (told.started <= 1) && (told.set <= 10.0*took), "its progress is ended, and was not told too often");
  ilike_run_release(second);
  told.questions = 0;
  told.stop_after = INT_MAX;
  told.model = other;
  check((prepared(model, "MCMC", "chains", 1.0, NULL, NULL, 0, &second) == ILIKE_OK) && (ilike_run_start(second, &found) == ILIKE_OK) && (told.questions > 0) && (told.inside == ILIKE_BUSY),
        "a call from inside a callback: busy, and the run ends as it would have");
  ilike_value_release(found);
  ilike_run_release(second);
  told.model = 0;

  /* handles */
  check((ilike_run_start(model, &found) == ILIKE_ERROR) && says("it is a model") && (density(run, 0.0, 0.0, &x) == ILIKE_ERROR) && says("it is a run"), "a model for a run, and a run for a model: refused");
  check((ilike_model_release(0) == ILIKE_ERROR) && (ilike_model_release(-3) == ILIKE_ERROR) && (ilike_model_release(12345) == ILIKE_ERROR) && says("never given") && (ilike_run_release(0) == ILIKE_ERROR),
        "numbers that were never given: refused");
  check((ilike_model_release(model) == ILIKE_OK) && (ilike_model_release(model) == ILIKE_ERROR) && says("released") && (density(model, 0.0, 0.0, &x) == ILIKE_ERROR), "a model that was released: refused");
  check((ilike_run_start(run, &found) == ILIKE_OK) && (fabs(value_of(found) - normal(1, sqrt(2))) < 0.02), "a run goes on working when its model was released");
  ilike_value_release(found);
  check((density(other, 0.3, 0.0, &x) == ILIKE_OK) && (x == y), "as does the other model, which is the same library");
  check((ilike_run_release(run) == ILIKE_OK) && (ilike_run_release(run) == ILIKE_ERROR) && (ilike_run_start(run, &found) == ILIKE_ERROR), "a run that was released: refused");
  check(ilike_model_release(other) == ILIKE_OK, "the other model is released");
  ilike_set_front_end(NULL);

  check((ilike_methods_in_r(&found) == ILIKE_OK) && (ilike_value_length(found) > 10), "the methods that R alone has are listed");
  ilike_value_release(found);
}

/* ---- results */

enum { MOST = 20 };
struct table
{
  size_t rows, columns;
  int rows_calls, refuse; /* refuse: 1 the rows, n + 1 the n-th column */
  char names[MOST][40], first_text[MOST][40];
  double *reals[MOST];
  int32_t *integers[MOST];
  size_t texts[MOST];
};
static int32_t table_rows(void *context, size_t n)
{
  struct table *t = context;
  ++t->rows_calls;
  t->rows = n;
  return t->refuse == 1;
}
static int table_column(struct table *t, const char *name)
{
  if ((t->columns == MOST) || (t->refuse == (int)t->columns + 2))
    return -1;
  snprintf(t->names[t->columns], 40, "%s", name);
  return (int)t->columns++;
}
static double *table_reals(void *context, const char *name)
{
  struct table *t = context;
  const int k = table_column(t, name);
  return (k < 0) ? NULL : (t->reals[k] = calloc(t->rows + 1, sizeof(double)));
}
static int32_t *table_integers(void *context, const char *name, int32_t logicals)
{
  struct table *t = context;
  const int k = table_column(t, name);
  (void)logicals;
  return (k < 0) ? NULL : (t->integers[k] = calloc(t->rows + 1, sizeof(int32_t)));
}
static int32_t *table_codes(void *context, const char *name, const char *const *texts, size_t number, int32_t categories)
{
  struct table *t = context;
  const int k = table_column(t, name);
  (void)categories;
  if (k < 0)
    return NULL;
  t->texts[k] = number;
  if (number > 0)
    snprintf(t->first_text[k], 40, "%s", texts[0]);
  return t->integers[k] = calloc(t->rows + 1, sizeof(int32_t));
}
static void clear(struct table *t, int refuse)
{
  size_t k;
  for (k = 0; k < MOST; ++k)
  {
    free(t->reals[k]);
    free(t->integers[k]);
  }
  memset(t, 0, sizeof *t);
  t->refuse = refuse;
}
static int column(const struct table *t, const char *name)
{
  size_t k;
  for (k = 0; k < t->columns; ++k)
    if (!strcmp(t->names[k], name))
      return (int)k;
  return -1;
}

static void results(void)
{
  ilike_model model = 0;
  ilike_run run = 0;
  ilike_value *found = NULL, *options = NULL, *shape = NULL, *place;
  struct table long_one, wide;
  ilike_table_maker maker = {sizeof(ilike_table_maker), NULL, table_rows, table_reals, table_integers, table_codes};
  char folder[4200];
  size_t i;
  int good = 1;
  double sum = 0.0;
  const int32_t yes = 1;
  memset(&long_one, 0, sizeof long_one);
  memset(&wide, 0, sizeof wide);
  snprintf(folder, sizeof folder, "%s/read", work);
  check((compiled("model.ilike", text, &model) == ILIKE_OK) && (prepared(model, "MCMC", "chains", 3.0, "read", NULL, 0, &run) == ILIKE_OK) && (ilike_run_start(run, &found) == ILIKE_OK), "chains to read");
  ilike_value_release(found);
  ilike_run_release(run);
  ilike_model_release(model);

  check((ilike_results_describe(folder, &found) == ILIKE_OK) && !strcmp(ilike_value_get_text(part(found, "entry"), 0), "MCMC") && (ilike_value_get_reals(part(found, "seed"))[0] == 3.0) &&
          (ilike_value_get_integers(part(found, "chains"))[0] == 1), "a folder says what made it");
  ilike_value_release(found);

  maker.context = &long_one;
  check((ilike_read_table(folder, "output", NULL, &maker, &found) == ILIKE_OK) && (long_one.rows == 4000) && (long_one.rows_calls == 1) && (column(&long_one, "Value") >= 0) && (column(&long_one, "Chain") >= 0),
        "its chains are read, into memory made here");
  check((ilike_value_get_reals(part(found, "chains"))[0] == 2.0) && (ilike_value_get_reals(part(found, "longest"))[0] == 2000.0) && (ilike_value_get_integers(part(found, "thin"))[0] == 1), "with what is known of them");
  ilike_value_release(found);
  options = ilike_value_list();
  add(options, "wide", ilike_value_logicals(&yes, 1));
  maker.context = &wide;
  check((ilike_read_table(folder, NULL, options, &maker, NULL) == ILIKE_OK) && (wide.rows == 4000) && (column(&wide, "mu_1") >= 0) && (column(&wide, "Value") < 0), "or with a row for each point");
  for (i = 0; good && (i < wide.rows); ++i)
  {
    good = (wide.reals[column(&wide, "mu_1")][i] == long_one.reals[column(&long_one, "Value")][i]) && (long_one.integers[column(&long_one, "ParameterName")][i] == 0);
    sum += wide.reals[column(&wide, "mu_1")][i];
  }
  check(good && !strcmp(long_one.first_text[column(&long_one, "ParameterName")], "mu"), "the two hold the same numbers");

  place = ilike_value_list();
  add(place, "variable", word("mu"));
  add(place, "element", number(1.0));
  check((ilike_results_quantity(folder, "mean", place, &found) == ILIKE_OK) && (fabs(ilike_value_get_reals(found)[0] - sum / 4000.0) < 1e-12), "the mean of a variable is theirs");
  ilike_value_release(found);
  check((ilike_results_quantity(folder, "shape", NULL, &shape) == ILIKE_OK) && (ilike_value_length(part(shape, "columns")) == long_one.columns) && (ilike_value_get_reals(part(shape, "rows"))[0] == 4000.0), "and the shape");
  ilike_value_release(shape);

  /* what is refused */
  check((ilike_results_quantity(folder, "shape", place, &found) == ILIKE_ERROR) && says("no option called variable") && (ilike_results_quantity(folder, "median", place, &found) == ILIKE_ERROR) && says("median") &&
          (ilike_results_quantity(folder, NULL, place, &found) == ILIKE_ERROR) && says("what is NULL") && (ilike_results_quantity(folder, "mean", NULL, &found) == ILIKE_ERROR) && says("variable is needed"),
        "a quantity that there is not, or without its inputs: refused");
  ilike_value_release(place);
  check((ilike_results_describe("nowhere", &found) == ILIKE_ERROR) && says("There is no folder nowhere") && (ilike_results_describe(NULL, &found) == ILIKE_ERROR) && says("folder is NULL"), "a folder that is not there: refused");
  check((ilike_read_table(work, "output", NULL, &maker, NULL) == ILIKE_ERROR) && says("not found"), "one without results: refused");
  clear(&wide, 0);
  check((ilike_read_table(folder, "nonsense", NULL, &maker, NULL) == ILIKE_ERROR) && (ilike_last_error()[0] != 0) && (ilike_read_table(folder, "tuning", NULL, &maker, &found) == ILIKE_ERROR) && !found,
        "a table that there is not, or that this run has not: refused");
  check((ilike_read_table(folder, "output", NULL, NULL, NULL) == ILIKE_ERROR) && says("maker is NULL"), "nowhere for the table: refused");
  maker.size = 8;
  check((ilike_read_table(folder, "output", NULL, &maker, NULL) == ILIKE_ERROR) && says("another version"), "a maker of another size: refused");
  maker.size = sizeof maker;
  maker.codes = NULL;
  check((ilike_read_table(folder, "output", NULL, &maker, NULL) == ILIKE_ERROR) && says("function of maker is NULL"), "one that lacks a function: refused");
  maker.codes = table_codes;
  ilike_value_release(options);
  options = ilike_value_list();
  add(options, "nonsense", number(1.0));
  check((ilike_read_table(folder, "output", options, &maker, NULL) == ILIKE_ERROR) && says("no option called nonsense"), "an option that there is not: refused");
  ilike_value_release(options);
  for (i = 1, good = 1; i <= long_one.columns + 1; ++i)
  {
    clear(&wide, (int)i);
    good = good && (ilike_read_table(folder, "output", NULL, &maker, NULL) == ILIKE_ERROR) && says("has no room");
  }
  check(good, "no room for the rows, or for any one of the columns: the reading ends");
  clear(&wide, 0);
  check((ilike_read_table(folder, "output", NULL, &maker, NULL) == ILIKE_OK) && (wide.rows == 4000) && !memcmp(wide.reals[column(&wide, "Value")], long_one.reals[column(&long_one, "Value")], 4000 * sizeof(double)),
        "and the next reading is whole");
  clear(&wide, 0);
  clear(&long_one, 0);
}

/* A model shares the numbers of its constants with the caller's value: what it does with them must
   not be seen by the caller, or by a later run. */
static void constants_are_safe(void)
{
  static const char *const ordinary =
    "constants { matrix x }\ndata { y = 1 }\nmodel {\n  mu ~ norm(0, 1)\n  factor a = cpp::f\n}\nalgorithm points { importance_points = 10 }\n"
    "cpp {\ndouble f(const Parameters &parameters, const Data &data) {\n"
    "  const double before = parameters[\"x\"](1, 0);\n"
    "  arma::mat mine = parameters[\"x\"];\n  mine.fill(9.0);\n  mine *= 2.0;\n"            /* a matrix of its own */
    "  Parameters all = parameters;\n  all[\"x\"] = mine;\n  all[\"x\"](1, 0) = 7.0;\n"     /* and values of its own */
    "  arma::mat moved = std::move(parameters[\"x\"]);\n  moved.zeros(3, 3);\n"
    "  return before + all[\"x\"](1, 0) - 7.0;\n}\n}\n";
  static const char *const writes =
    "constants { matrix x }\ndata { y = 1 }\nmodel {\n  mu ~ norm(0, 1)\n  factor a = cpp::f\n}\n"
    "cpp {\ndouble f(const Parameters &parameters, const Data &data) { parameters[\"x\"](1, 0) = 9.0; return 0.0; }\n}\n";
  const double numbers[4] = {1, 2, 3, 4};
  double vector[2] = {5, 6};
  ilike_value *x = ilike_value_matrix(numbers, 2, 2), *v = ilike_value_reals(vector, 2), *constants = ilike_value_list(), *inputs = ilike_value_list(), *at = ilike_value_list();
  ilike_model model = 0, wrong = 0;
  double values[3] = {0, 0, 0};
  int i, good = 0;
  add(at, "mu", number(0.0));
  add(inputs, "parameters", at);
  ilike_list_add(constants, "x", x);
  check((compiled("ordinary.ilike", ordinary, &model) == ILIKE_OK), "a model that changes copies of its constants");
  for (i = 0; i < 3; ++i)
  {
    ilike_value *found = NULL;
    good += ilike_evaluate(model, "log", NULL, constants, inputs, &found) == ILIKE_OK;
    values[i] = value_of(found);
    ilike_value_release(found);
  }
  check((good == 3) && (fabs(values[0] - normal(0, 1) - 2.0) < 1e-12) && (values[1] == values[0]) && (values[2] == values[0]) && !memcmp(ilike_value_get_reals(x), numbers, sizeof numbers),
        "changes neither the caller's value nor the next evaluations");
  {
    ilike_value *other = ilike_value_list(), *found = NULL;
    vector[1] = 0.0; /* (the caller's own array: the value has a copy) */
    ilike_list_add(other, "x", v);
    ilike_value_release(v); /* (and the value is released before it is used) */
    check((ilike_evaluate(model, "log", NULL, other, inputs, &found) == ILIKE_OK) && (fabs(value_of(found) - normal(0, 1) - 6.0) < 1e-12), "a vector for it, whose array and value are gone");
    ilike_value_release(found);
    ilike_value_release(other);
  }
  check((compiled("writes.ilike", writes, &wrong) == ILIKE_ERROR) && says("does not compile"), "one that writes to them does not compile");
  ilike_model_release(model);
  ilike_value_release(x);
  ilike_value_release(constants);
  ilike_value_release(inputs);
}

static double peak(void)
{
  struct rusage usage;
  getrusage(RUSAGE_SELF, &usage);
#ifdef __APPLE__
  return (double)usage.ru_maxrss / 1e6;
#else
  return (double)usage.ru_maxrss / 1e3;
#endif
}

static void no_growth_of_runs(void)
{
  double after_few = 0.0;
  int i, good = 0;
  for (i = 0; i < 200; ++i)
  {
    ilike_model model;
    ilike_run run;
    ilike_value *found = NULL;
    good += (compiled("model.ilike", text, &model) == ILIKE_OK) && (prepared(model, "IS", "points", 1.0, NULL, NULL, 0, &run) == ILIKE_OK) && (ilike_model_release(model) == ILIKE_OK) &&
            (ilike_run_start(run, &found) == ILIKE_OK) && (ilike_value_release(found) == ILIKE_OK) && (ilike_run_release(run) == ILIKE_OK);
    if (i == 40)
      after_few = peak();
  }
  printf("        (%.0f MB after 40 rounds, %.0f after 200)\n", after_few, peak());
  check((good == 200) && (peak() < after_few + 20.0), "200 rounds of compile, run and release do not make the program grow");
}

static void silent(void *context, const char *said) { (void)context; (void)said; }

static void no_growth(void)
{
  enum { N = 1000000 };
  double *const numbers = calloc(N, sizeof *numbers);
  double after_few = 0.0;
  int i;
  for (i = 0; i < 400; ++i)
  {
    ilike_value *list = ilike_value_list(), *x = ilike_value_reals(numbers, N), *refused = ilike_value_reals(NULL, 1), *entries = NULL;
    ilike_list_add(list, "x", x);
    ilike_entry_points(&entries);
    ilike_value_release(x);
    ilike_value_release(list);
    ilike_value_release(refused);
    ilike_value_release(entries);
    if (i == 20)
      after_few = peak();
  }
  free(numbers);
  printf("        (%.0f MB after 20 rounds, %.0f after 400)\n", after_few, peak());
  check(peak() < after_few + 20.0, "400 rounds of 8 MB each do not make the program grow");
}

int main(int argc, char **argv)
{
  if ((argc == 2) && !strcmp(argv[1], "--version-and-sizes"))
  {
    printf("version %d.%d\nsizeof ilike_front_end %d\nsizeof ilike_files %d\nsizeof ilike_table_maker %d\n", ILIKE_INTERFACE_MAJOR, ILIKE_INTERFACE_MINOR, (int)sizeof(ilike_front_end), (int)sizeof(ilike_files), (int)sizeof(ilike_table_maker));
    return 0;
  }
  if (argc != 3)
  {
    printf("usage: check_interface <model_compiler.txt> <a folder>\n");
    return 2;
  }
  settings = argv[1];
  work = argv[2];
  setvbuf(stdout, NULL, _IOLBF, 0);
  no_growth(); /* (first, while the peak is low) */
  check((ilike_interface_major() == ILIKE_INTERFACE_MAJOR) && (ilike_interface_minor() == ILIKE_INTERFACE_MINOR), "the library has the version of the header");
  check(strlen(ilike_version()) >= 5, ilike_version());
  values();
  calls();
  front_end();
  models_and_runs();
  constants_are_safe();
  results();
  {
    ilike_front_end quiet;
    memset(&quiet, 0, sizeof quiet);
    quiet.size = offsetof(ilike_front_end, may_replace); /* (that of version 1.0) */
    quiet.message = silent;
    check(ilike_set_front_end(&quiet) == ILIKE_OK, "a front end of an earlier version is taken");
    no_growth_of_runs();
    ilike_set_front_end(NULL);
  }
  one_at_a_time();
  if (failures)
    printf("%d failed.\n", failures);
  else
    printf("All passed.\n");
  return failures ? 1 : 0;
}
