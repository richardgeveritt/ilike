#ifndef PROGRESS_REPORTER_H
#define PROGRESS_REPORTER_H

#include <string>

namespace ilike
{

// Progress of a run, shown by the front end (the progress functions of
// hooks.h; in R a cli bar, r_hooks.cpp). One reporter for the whole package (the
// run that asked for one owns it; inner algorithms never start one). The front
// end is called only on the main thread, outside parallel regions, and decides
// itself whether an update is due, so a call costs a branch when nothing is
// shown.
class ProgressReporter
{
public:
  static ProgressReporter& instance();
  // total < 0: unknown (a spinner)
  void begin(double total, const std::string &name);
  void update(double position, const std::string &status = "");
  void end();
  bool is_active() const { return this->active; }
private:
  bool active = false;
};

// Ends the bar when it goes out of scope (also on an error or interrupt).
struct ProgressScope
{
  bool owns;
  ProgressScope(bool show, double total, const std::string &name) : owns(show)
  {
    if (owns)
      ProgressReporter::instance().begin(total, name);
  }
  ~ProgressScope()
  {
    if (owns)
      ProgressReporter::instance().end();
  }
};

}

#endif
