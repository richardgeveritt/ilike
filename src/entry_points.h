#ifndef ENTRY_POINTS_H
#define ENTRY_POINTS_H

#include "recipe_value.h"
#include <string>
#include <vector>

// The entry points: what a user can run or evaluate with a model file, with the
// options of each. There is one description, here. The core checks the settings
// of an algorithm section with it, and gives it to a front end that asks. A
// front end's functions repeat the options as their arguments (R's need them for
// their help pages); a test holds them against this description.

namespace ilike
{

// An option of an entry point, as the user of any language gives it.
struct EntryOption
{
  std::string name;
  // "number", "whole number", "logical", "text", "texts", "numbers", "values" (a
  // named list), "points" (a list of them, or one)
  std::string type;
  // null if there is none: the option is needed, or what is done without it is
  // settled when the run is prepared
  RecipeValue default_value;
  std::string help;
  bool needed = false;
  bool in_section = true; // whether a line of an algorithm section may set it
};

struct EntryPoint
{
  std::string name;
  std::vector<EntryOption> options; // (in the order in which they are shown)
  // the entry point that is given the options this one does not know ("": none)
  std::string passes_others_to;
};

const std::vector<EntryPoint> &entry_points();
// (stops if there is none of that name)
const EntryPoint &entry_point(const std::string &name);

// the same as a value: a list, by name, of list(options, passes_others_to)
RecipeValue describe_entry_points();

// The names by which a section may set an option: its own, and its short form
// (particles for number_of_particles; iterations_to_store for
// smc_iterations_to_store). The short form, or the only name, is last.
std::vector<std::string> setting_aliases(const std::string &option);

// For each setting of a section, the option of this entry point that it sets.
// Empty where it sets none: the option was given in the call (given), or the
// setting is another entry point's, for which the same section may be written.
// A setting that no entry point has is refused, unless ignore_unknown.
std::vector<std::string> options_set_by_section(const std::string &entry, const std::vector<std::string> &settings,
                                                const std::vector<std::string> &given, bool ignore_unknown);

}

#endif
