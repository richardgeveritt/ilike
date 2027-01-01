#ifndef MODEL_LIBRARY_H
#define MODEL_LIBRARY_H

// A compiled model as ilike has it: the functions it handed over by name, and what
// it is told before a run (ilike_model_interface.h). The library itself is loaded,
// and kept loaded, by whoever asks for this.

#include "ilike_model_interface.h"
#include <memory>
#include <string>
#include <utility>
#include <vector>

namespace ilike
{

struct ModelLibrary
{
  std::vector<std::pair<std::string, ModelFunction>> functions;
  ModelSetters setters = {NULL, NULL, NULL, NULL};
};

// Asks a model for its functions. Stops, having called nothing else of it, if it was
// built with other shapes of the objects that it shares with ilike. foreign: how the front
// end calls the model's functions in other languages, if it can (ModelHost::foreign), given
// context, which it keeps as long as the library is loaded.
std::unique_ptr<ModelLibrary> register_model(ModelRegister model, decltype(ModelHost::foreign) foreign = NULL, void *context = NULL);

// what does not fit, or nothing ("")
std::string difference_of_stamps(const ModelStamp &model, const ModelStamp &own);

}

#endif
