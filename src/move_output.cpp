#include "move_output.h"
#include "hooks.h"

#include <numeric>
#include <unordered_map>

namespace ilike
{

// where each name is in `all`, or all.size() for those that are not there
static std::vector<size_t> find_names(const std::vector<std::string> &names, const std::vector<std::string> &all)
{
  std::vector<size_t> positions(names.size());
  if (names == all)
  {
    std::iota(positions.begin(), positions.end(), size_t(0));
    return positions;
  }
  std::unordered_map<std::string, std::vector<size_t>> places;
  for (size_t k = all.size(); k > 0; --k)
    places[all[k - 1]].push_back(k - 1); // (the first occurrence last, taken first)
  for (size_t k = 0; k < names.size(); ++k)
  {
    auto found = places.find(names[k]);
    if ((found == places.end()) || found->second.empty())
    {
      positions[k] = all.size();
      continue;
    }
    positions[k] = found->second.back();
    found->second.pop_back();
  }
  return positions;
}

std::vector<size_t> positions_of_names(const std::vector<std::string> &names, const std::vector<std::string> &all)
{
  std::vector<size_t> positions = find_names(names, all);
  for (size_t k = 0; k < names.size(); ++k)
    if (positions[k] == all.size())
      ilike::stop("The output of an adapting move: the column " + names[k] + " was not found.");
  return positions;
}

void add_missing_names(std::vector<std::string> &all, const std::vector<std::string> &names)
{
  const std::vector<size_t> positions = find_names(names, all);
  const size_t known = all.size();
  for (size_t k = 0; k < names.size(); ++k)
    if (positions[k] == known)
      all.push_back(names[k]);
}

MoveOutput::MoveOutput()
{
}

MoveOutput::~MoveOutput()
{
  
}

MoveOutput::MoveOutput(const MoveOutput &another)
{
  this->make_copy(another);
}

void MoveOutput::operator=(const MoveOutput &another)
{
  if(this == &another)
    return;
  
  this->make_copy(another);
}

void MoveOutput::make_copy(const MoveOutput &another)
{
}
}
