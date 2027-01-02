#ifndef MODEL_COMPILER_H
#define MODEL_COMPILER_H

// Builds the C++ of a model (model_source.h) into a library, keeps it, and loads it: for
// front ends other than R, which has Rcpp do this. Not on Windows yet.

#include "model_library.h"
#include <memory>
#include <string>
#include <vector>

namespace ilike
{

// How a model is built. Nothing of it is found here: whoever built ilike records it
// (core/CMakeLists.txt writes it into a file).
struct CompilerSettings
{
  std::string compiler;
  std::vector<std::string> flags;      // before the file's name: -O2, -I..., -D..., -shared
  std::vector<std::string> libraries;  // after it
  std::string headers;                 // the folder of ilike's own headers, among the -I...
  std::string cache;                   // the folder in which built models are kept
  double time_limit = 0.0;             // seconds for one model (0: none)
};

// Reads a file with a setting on each line: its name, a space, and its value. compiler, headers,
// cache and time_limit are there once at most; flag and library once for each, in their order.
// Empty lines, and lines that start with #, are skipped.
CompilerSettings read_compiler_settings(const std::string &file);

// A key for a text: two texts with one key are the same, for all practical purposes.
std::string text_key(const std::string &text);

// A model that is loaded: it is unloaded when the last that holds this lets it go. So it must
// be held as long as any of its functions may be called.
class LoadedModel
{
public:
  LoadedModel(const std::string &file, decltype(ModelHost::foreign) foreign, std::shared_ptr<void> context);
  ~LoadedModel();
  LoadedModel(const LoadedModel &) = delete;
  LoadedModel &operator=(const LoadedModel &) = delete;

  const ModelLibrary &library() const { return *this->functions; }

private:
  void *handle;
  std::shared_ptr<void> context;
  std::unique_ptr<ModelLibrary> functions;
};

// The model with this C++, built if it is not in the cache. folders: where the author's own
// headers are looked for (#include "file.h"); a change of one of them builds the model anew.
// foreign and context: as for register_model(). (Models with the same C++ are one: the
// context of the first is kept.)
//
// Several processes may ask for one model at once: one builds it, and the others wait. An
// interrupt by the user, or the time limit, ends the compiler and all that it started.
std::shared_ptr<LoadedModel> compile_model(const std::string &text, const CompilerSettings &settings, const std::vector<std::string> &folders = {},
                                           decltype(ModelHost::foreign) foreign = NULL, const std::shared_ptr<void> &context = nullptr);

}

#endif
