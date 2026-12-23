#ifndef NESTEDRECORDS_H
#define NESTEDRECORDS_H

#include <memory>
#include <string>
#include <vector>

#include "filesystem.h"
#include "ilike_hdf5_utils.h"

namespace ilike
{

// (C2270) the output file of a filter that runs inside another algorithm: one
// file per outer iteration, to which the outer points' runs are appended one
// after another (the layout of SMCOutput::write_compact_nested). Used by the
// ensemble Kalman filter and (C2290) the Kalman filter; the copies of a filter
// share it (each ensemble Kalman output owns one, and each parallel chunk
// group uses one), so the file is opened once and the appends are written in
// blocks.
struct NestedRecords
{
  std::shared_ptr<HighFive::File> file;
  std::string path;
  H5AppendBuffer buffer;

  // directory/output.h5, made with its attributes the first time
  void open(const std::string &directory, const std::vector<std::string> &names, const std::vector<size_t> &sizes)
  {
    const std::string new_path = directory + "/output.h5";
    if (this->file && (this->path == new_path))
      return;
    this->close();
    if (!directory_exists(directory))
      make_directory(directory);
    this->file = h5_open_or_create(new_path);
    this->path = new_path;
    auto root = this->file->getGroup("/");
    if (!root.hasAttribute("variable_names"))
    {
      size_t packed_state_size = 0;
      for (size_t size : sizes)
        packed_state_size += size;
      h5_set_str_attr(root, "variable_names", names);
      h5_set_sizet_attr(root, "variable_sizes", sizes);
      h5_set_sizet_attr(root, "nested_external_points", {1});
      h5_set_sizet_attr(root, "packed_state_size", {packed_state_size});
    }
  }

  // the group of one of the runs' iterations; its schedule parameters are the
  // same for every outer point
  void make_iteration(const std::string &name, const std::string &schedule_parameters)
  {
    HighFive::Group group = h5_ensure_group(*this->file, name);
    if (!group.exist("schedule_parameters"))
      h5_write_string(group, "schedule_parameters", schedule_parameters);
  }

  // one outer point's run is complete: its appends may be written
  void end_of_run()
  {
    if (this->buffer.full())
      this->buffer.flush(*this->file);
  }

  // the appends still held, written; the file closed
  void close()
  {
    if (this->file && !this->buffer.empty())
      this->buffer.flush(*this->file);
    this->file.reset();
    this->path.clear();
  }

  ~NestedRecords()
  {
    try
    {
      this->close();
    }
    catch (...)
    {
    }
  }
};

}

#endif
