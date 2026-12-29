#ifndef FACTORNEEDS_H
#define FACTORNEEDS_H

// (C2990, dev/engine.md CD1 to CD3) What a move needs from its factors, and the
// one place where that is compared with what the factors are: once, when the
// moves are built, before anything runs. Moves and proposals declare their
// needs (MCMC::factor_needs, ProposalKernel::factor_needs); a factor's answers
// are its LikelihoodEstimator's virtual functions, collected by describe().

#include <string>
#include <vector>
#include <cstddef>

namespace ilike
{

class LikelihoodEstimator;
class MCMC;

struct FactorProperties
{
  // estimate_known: made of random numbers, but its value is known exactly
  // (the factor of an estimated gradient, whose value is 0)
  enum class Value { exact, estimate, estimate_known };
  Value value = Value::exact;
  bool gradient = true;  // whether it can give a gradient in any variable
  // an estimate that draws nothing: at the same variables it has the same value
  // and gradient (integrate ... is(..., as = P), whose points are the variable P)
  bool same_again = false;
  std::string kind;      // for messages: "a particle filter" ("": not named)
};

struct FactorNeed
{
  enum class Kind {
    exact_value,       // the value of the target itself
    no_random_value,   // as exact_value, but an estimate whose value is known will do
    same_again,        // the same value and gradient when evaluated again at the same variables
    gradient,          // the gradient of the factor's log
    one_element_terms, // terms that each read at most one element of `variable`
    several_threads    // may be evaluated at several points at once, by several threads
  };
  Kind kind = Kind::exact_value;
  std::string who;     // the move as the messages name it: "slice(x)"
  std::string because; // why it needs it: "slice sampling needs the exact target"
  std::string advice;  // what to do instead: a sentence ("": none)
  std::string variable;             // for one_element_terms
  bool given_factors = false;       // whether the need is of `factors`, or of the move's own
  std::vector<size_t> factors;      // 0-based
  bool only_warn = false;           // a need not met is a warning: the move runs, and is not exact
};

FactorProperties describe(const LikelihoodEstimator &factor);

// moves[k]'s own factors are own_factors[k]; stops with every need not met
void check_factors(const std::vector<MCMC*> &moves, const std::vector<std::vector<size_t>> &own_factors,
                   const std::vector<LikelihoodEstimator*> &factors);

}

#endif
