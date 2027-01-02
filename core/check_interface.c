/* Tests the C interface (ilike_c.h) from C, and above all what it does when it is misused.
   A program of this kind sees the header and the library, and nothing else of ilike.

     check_interface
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
    all += (ilike_uniform_draws(wrong[i], draws, 3) == ILIKE_ERROR) && says("seed must be");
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
    printf("version %d.%d\nsizeof ilike_front_end %d\n", ILIKE_INTERFACE_MAJOR, ILIKE_INTERFACE_MINOR, (int)sizeof(ilike_front_end));
    return 0;
  }
  setvbuf(stdout, NULL, _IOLBF, 0);
  no_growth(); /* (first, while the peak is low) */
  check((ilike_interface_major() == ILIKE_INTERFACE_MAJOR) && (ilike_interface_minor() == ILIKE_INTERFACE_MINOR), "the library has the version of the header");
  check(strlen(ilike_version()) >= 5, ilike_version());
  values();
  calls();
  front_end();
  one_at_a_time();
  if (failures)
    printf("%d failed.\n", failures);
  else
    printf("All passed.\n");
  return failures ? 1 : 0;
}
