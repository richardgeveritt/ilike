#ifndef ILIKE_ERROR_H
#define ILIKE_ERROR_H

#include <exception>
#include <string>

namespace ilike
{

// The engine's own exception: what an error is when no front end has given its
// own (in R an error is Rcpp's exception instead). It is not a
// std::runtime_error: some code catches those (Armadillo's) as a point outside
// the model, which a refusal is not.
class Error : public std::exception
{
public:
  explicit Error(const std::string &message_in) : message(message_in) {}
  const char* what() const noexcept override { return this->message.c_str(); }
private:
  std::string message;
};

}

#endif
