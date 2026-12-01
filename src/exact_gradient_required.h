#ifndef EXACTGRADIENTREQUIRED_H
#define EXACTGRADIENTREQUIRED_H

namespace ilike
{

// (C375, dev/algorithms/conditional-smc.md E (b)) Set while an unadjusted move
// (one with no accept step, biased by any error in a gradient) computes its
// proposal: a factor whose gradient is only partly exact, known only when the
// model is run (ssm(…, path = x), whose inner model is compiled then), refuses
// it there. Gradients by finite differences declared in the file are refused
// when it is compiled.
inline bool& exact_gradient_required()
{
  static thread_local bool required = false;
  return required;
}

struct ExactGradientRequired
{
  bool saved;
  ExactGradientRequired() : saved(exact_gradient_required()) { exact_gradient_required() = true; }
  ~ExactGradientRequired() { exact_gradient_required() = this->saved; }
  ExactGradientRequired(const ExactGradientRequired&) = delete;
  ExactGradientRequired& operator=(const ExactGradientRequired&) = delete;
};

}

#endif
