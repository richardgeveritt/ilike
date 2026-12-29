#ifndef HOOKS_H
#define HOOKS_H

#include <exception>
#include <string>

// How the engine speaks to whoever runs it: errors, warnings, notes, the check
// for a user's interrupt, and progress. The engine calls the functions below;
// each calls the function that the front end installed when it was loaded (the R
// package's are in r_hooks.cpp). This header names nothing of R.
//
// All of them but stop() may only be called where the front end may be called:
// on the main thread, outside a parallel region (check_interrupt() in
// chunk_parallel.h, inform_once() and ProgressReporter see to that themselves).

namespace ilike
{

// What stop() throws when no front end has installed its own. It is not a
// std::runtime_error: some code catches those (Armadillo's) as a point outside
// the model, which a refusal is not.
class Error : public std::exception
{
public:
  explicit Error(const std::string &message_in) : message(message_in) {}
  const char* what() const noexcept override { return this->message.c_str(); }
private:
  std::string message;
};

struct Hooks
{
  // throws the front end's exception, which must derive from std::exception
  // and carry the message in what(); called from any thread
  void (*stop)(const std::string &message);
  void (*warning)(const std::string &message);
  void (*message)(const std::string &message);
  // returns if the run is to go on, and throws if the user asked to stop. What
  // it throws must not derive from std::exception, so that no code that
  // recovers from an error also swallows an interrupt
  void (*interrupt)();
  // total < 0: not known. `set` decides itself whether a redraw is due
  void (*progress_start)(double total, const std::string &name);
  void (*progress_set)(double position, const std::string &status);
  void (*progress_done)();
};

// Called once, when the front end is loaded, before any run.
void install_hooks(const Hooks &hooks);

// The text is given as it is: a % in it means nothing.
[[noreturn]] void stop(const std::string &message);
void warning(const std::string &message);
void message(const std::string &message);
// asks at once, wherever it is called: most code wants check_interrupt()
void check_user_interrupt();
void progress_start(double total, const std::string &name);
void progress_set(double position, const std::string &status);
void progress_done();

}

#endif
