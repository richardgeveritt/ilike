#include "model_library.h"
#include "chunk_parallel.h"
#include "hooks.h"
#include <cstdio>

namespace ilike
{

// A note from a model's own C++. It may be written from any thread, and only the main
// one may speak to the front end.
static void message_from_model(const std::string &text)
{
  if ((std::this_thread::get_id() == ilike_main_thread()) && (ilike_parallel_depth() == 0))
    ilike::message(text);
  else
    std::fprintf(stderr, "%s\n", text.c_str());
}

std::string difference_of_stamps(const ModelStamp &model, const ModelStamp &own)
{
  auto differ = [](const std::string &what, int a, int b) { return what + " (" + std::to_string(a) + ", and ilike's is " + std::to_string(b) + ")"; };
  if (model.version != own.version)
    return differ("the version of the interface", model.version, own.version);
  if (model.armadillo != own.armadillo)
    return differ("the version of Armadillo", model.armadillo, own.armadillo);
  const std::pair<const char *, int32_t ModelStamp::*> sizes[] = {
      {"the size of Armadillo's whole numbers", &ModelStamp::index_size}, {"the size of a matrix", &ModelStamp::matrix_size},
      {"the size of a vector", &ModelStamp::vector_size}, {"the size of a cube", &ModelStamp::cube_size},
      {"the size of Parameters", &ModelStamp::parameters_size}, {"the size of a text", &ModelStamp::text_size}};
  for (const auto &size : sizes)
    if (model.*size.second != own.*size.second)
      return differ(size.first, model.*size.second, own.*size.second);
  return "";
}

std::unique_ptr<ModelLibrary> register_model(ModelRegister model, decltype(ModelHost::foreign) foreign, void *context)
{
  ModelStamp stamp = {0, 0, 0, 0, 0, 0, 0, 0};
  model(&stamp, NULL);
  const std::string difference = difference_of_stamps(stamp, model_stamp());
  if (!difference.empty())
    ilike::stop("The compiled model does not fit this ilike: it differs in " + difference +
                ". It was built with other settings or headers: remove it from the cache of compiled models, and compile it again.");
  std::unique_ptr<ModelLibrary> library(new ModelLibrary);
  ModelTable table = {{message_from_model, foreign, context}, library.get(),
                      [](void *into, const char *name, ModelFunction function) { static_cast<ModelLibrary *>(into)->functions.emplace_back(name, function); },
                      {NULL, NULL, NULL, NULL}};
  model(&stamp, &table);
  library->setters = table.setters;
  return library;
}

}
