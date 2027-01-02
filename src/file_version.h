#ifndef FILE_VERSION_H
#define FILE_VERSION_H

#include <string>

// The version of ilike that a model file was written for, if it names one:
//   // ilike-version: 0.1.0
// R converts files between versions (R/version.R). A program that reads files without R takes
// those that mean now what they meant then, and refuses the others.

namespace ilike
{

// The last version that changed the meaning or form of files that existed (the last step of
// R/version.R, against which a test holds it).
const std::string &last_version_step();

// Stops if the file (its text, and its name for the message) names a version that is newer than this
// ilike, or so old that the file has to be converted.
void check_file_version(const std::string &text, const std::string &name);

}

#endif
