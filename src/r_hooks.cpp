#include <RcppArmadillo.h>
#include <cli/progress.h>
#include <thread>
#include "chunk_parallel.h"
#include "hooks.h"

// The R package's side of hooks.h: what the engine's errors, warnings, notes,
// interrupt checks and progress do in R.

// Rcpp's own exception, not one of the engine's: Rcpp gives the R condition the
// exception's class, and tests and users' handlers see that class and the call.
static void r_stop(const std::string &message)
{
  Rcpp::stop(message);
}

static void r_warning(const std::string &message)
{
  Rcpp::warning(message);
}

// R's message(), so that suppressMessages() hides it
static void r_message(const std::string &message)
{
  Rcpp::Function show("message");
  show(message);
}

// throws Rcpp's InterruptedException, which the exported functions turn into
// R's interrupt condition
static void r_interrupt()
{
  Rcpp::checkUserInterrupt();
}

// Progress bars, through cli's C API. All cli calls are here (cli's timer flag
// is per compilation unit).
static SEXP progress_bar = NULL; // (preserved while it is shown)

static void r_progress_done_with_bar()
{
  if (progress_bar == NULL)
    return;
  R_ReleaseObject(progress_bar);
  progress_bar = NULL;
}

static void r_progress_start(double total, const std::string &name)
{
  r_progress_done_with_bar(); // (one left by a run that could not finish it)
  SEXP config = PROTECT(Rf_allocVector(VECSXP, 1));
  SEXP names = PROTECT(Rf_allocVector(STRSXP, 1));
  SET_VECTOR_ELT(config, 0, Rf_mkString(name.c_str()));
  SET_STRING_ELT(names, 0, Rf_mkChar("name"));
  Rf_setAttrib(config, R_NamesSymbol, names);
  progress_bar = cli_progress_bar((total < 0.0) ? NA_REAL : total, config);
  R_PreserveObject(progress_bar);
  UNPROTECT(2);
}

// only when cli's timer says an update is due
static void r_progress_set(double position, const std::string &status)
{
  if (!CLI_SHOULD_TICK || (progress_bar == NULL))
    return;
  if (!status.empty())
    cli_progress_set_status(progress_bar, status.c_str());
  cli_progress_set(progress_bar, position);
}

static void r_progress_done()
{
  if (progress_bar == NULL)
    return;
  cli_progress_done(progress_bar);
  r_progress_done_with_bar();
}

// Installed when the package is loaded.
// [[Rcpp::init]]
void ilike_install_r_hooks(DllInfo* dll)
{
  ilike::install_hooks({r_stop, r_warning, r_message, r_interrupt, r_progress_start, r_progress_set, r_progress_done});
}

// Record R's main thread when the package is loaded, for the interrupt
// checks (check_interrupt in chunk_parallel.h; dev/plan.md 3.11).
// [[Rcpp::init]]
void ilike_record_main_thread(DllInfo* dll)
{
  ilike::ilike_main_thread() = std::this_thread::get_id();
}
