#include "hooks.h"

#include <iostream>

namespace ilike
{

// Without a front end: errors are ilike::Error, warnings and notes go to
// standard error (std::clog), and there is no progress and no interrupt.
static void default_stop(const std::string &message)
{
  throw Error(message);
}

static void default_warning(const std::string &message)
{
  std::clog << "Warning: " << message << std::endl;
}

static void default_message(const std::string &message)
{
  std::clog << message << std::endl;
}

static void default_interrupt() {}
static void default_progress_start(double, const std::string &) {}
static void default_progress_set(double, const std::string &) {}
static void default_progress_done() {}

static Hooks& installed_hooks()
{
  static Hooks hooks = {default_stop, default_warning, default_message, default_interrupt,
                        default_progress_start, default_progress_set, default_progress_done};
  return hooks;
}

void install_hooks(const Hooks &hooks)
{
  installed_hooks() = hooks;
}

void stop(const std::string &message)
{
  installed_hooks().stop(message);
  throw Error(message); // (a front end's function that returned)
}

void warning(const std::string &message)
{
  installed_hooks().warning(message);
}

void message(const std::string &message)
{
  installed_hooks().message(message);
}

void check_user_interrupt()
{
  installed_hooks().interrupt();
}

void progress_start(double total, const std::string &name)
{
  installed_hooks().progress_start(total, name);
}

void progress_set(double position, const std::string &status)
{
  installed_hooks().progress_set(position, status);
}

void progress_done()
{
  installed_hooks().progress_done();
}

}
