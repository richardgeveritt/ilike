#include "progress_reporter.h"
#include "hooks.h"
#include "chunk_parallel.h"

namespace ilike
{

ProgressReporter& ProgressReporter::instance()
{
  static ProgressReporter reporter;
  return reporter;
}

static bool on_main_thread_outside_parallel()
{
  return (std::this_thread::get_id() == ilike_main_thread()) && (ilike_parallel_depth() == 0);
}

void ProgressReporter::begin(double total, const std::string &name)
{
  if (this->active || !on_main_thread_outside_parallel())
    return;
  progress_start(total, name);
  this->active = true;
}

void ProgressReporter::update(double position, const std::string &status)
{
  if (!this->active || !on_main_thread_outside_parallel())
    return;
  progress_set(position, status);
}

void ProgressReporter::end()
{
  if (!this->active)
    return;
  if (on_main_thread_outside_parallel())
    progress_done();
  this->active = false;
}

}
