#include "file_version.h"
#include "hooks.h"
#include "results_record.h"
#include <algorithm>
#include <regex>
#include <sstream>
#include <vector>

namespace ilike
{

const std::string &last_version_step()
{
  static const std::string version = "0.0.284.15";
  return version;
}

// -1, 0 or 1: number by number (one that is not there comes before 0, as in R)
static int compare_versions(const std::string &a, const std::string &b)
{
  auto numbers = [](const std::string &version) {
    std::vector<unsigned long long> output;
    std::istringstream in(version);
    for (std::string part; std::getline(in, part, '.'); )
      output.push_back(std::stoull(part));
    return output;
  };
  const std::vector<unsigned long long> x = numbers(a), y = numbers(b);
  return (x < y) ? -1 : (y < x) ? 1 : 0;
}

void check_file_version(const std::string &text, const std::string &name)
{
  static const std::regex line_start("^\\s*//\\s*ilike-version\\s*:"), whole_line("^\\s*//\\s*ilike-version\\s*:\\s*([0-9]{1,9}(\\.[0-9]{1,9})+)\\s*$");
  const std::string &current = ilike_version();
  if (text.find("ilike-version") == std::string::npos)
    return;
  std::string found;
  std::istringstream lines(text);
  for (std::string line; std::getline(lines, line); )
  {
    // (most lines are not looked at twice: a regular expression is slow)
    if ((line.find("ilike-version") == std::string::npos) || !std::regex_search(line, line_start))
      continue;
    std::smatch match;
    if (!std::regex_match(line, match, whole_line))
      ilike::stop(name + ": the version line \"" + line + "\" should be \"// ilike-version: a.b.c.d\" (e.g. " + current + ").");
    const std::string version = match[1];
    if (!found.empty() && (version != found))
      ilike::stop(name + " names more than one ilike version (" + found + ", " + version + "): keep one \"// ilike-version:\" line.");
    found = version;
  }
  if (found.empty() || current.empty())
    return;
  if (compare_versions(found, current) > 0)
    ilike::stop(name + ": version " + found + " is newer than this ilike (" + current + "): install that version of ilike, or a later one, to read it.");
  if (compare_versions(found, last_version_step()) < 0)
    ilike::stop(name + " was written for ilike " + found + ", and version " + last_version_step() + " changed what such files mean: convert it in R, with "
                "convert_ilike_version().");
}

}
