#ifndef ACCEPTANCETEST_H
#define ACCEPTANCETEST_H

#include <cmath>
#include <string>

namespace ilike
{

// The acceptance rule of a Metropolis-type move (mcmc-kernels.md BA-1).
// Metropolis accepts with probability min(1, r); Barker (1965) with r/(1 + r).
// With u ~ U(0, 1), Metropolis accepts iff log u < log r, and Barker iff
// u < r/(1 + r), i.e. iff log(u/(1 - u)) < log r. So the two differ only in
// the threshold made from the uniform: every accept site keeps its comparison
// (early rejection included), and a move with the default rule draws and
// computes exactly what it did before the rule existed.
// (BA-2) Portkey Barker (Vats, Goncalves, Latuszynski & Roberts 2022) with
// beta in (0, 1]: each loop of the Bernoulli factory first stops with a
// rejection with probability 1 - beta. Without bernoulli_factory factors it
// accepts with probability beta r/(1 + r). Its decision is the factory's, in
// decide_by_factors, not a threshold alone.
enum class AcceptanceRule : unsigned char { metropolis, barker, portkey };

// The test: accept iff threshold(u) < log ratio. A NaN ratio is never
// accepted. Held by value by each move (MCMC::acceptance); light, so that
// mcmc.h can include it (AcceptUniforms and the decision are in accept_step.h).
class AcceptanceTest
{
public:
  AcceptanceTest() {}
  explicit AcceptanceTest(AcceptanceRule rule_in, double beta_in = 1.0) : rule(rule_in), beta(beta_in) {}

  AcceptanceRule get_rule() const { return this->rule; }
  bool is_metropolis() const { return this->rule == AcceptanceRule::metropolis; }
  bool is_portkey() const { return this->rule == AcceptanceRule::portkey; }
  double get_beta() const { return this->beta; }
  // for messages
  std::string name() const
  {
    return this->is_metropolis() ? "metropolis" : (this->is_portkey() ? "portkey" : "barker");
  }

  // log u (Metropolis) or logit u = log u - log(1 - u) (Barker, and portkey's
  // first coin in each loop of the factory)
  double threshold(double u) const
  {
    if (this->rule == AcceptanceRule::metropolis)
      return std::log(u);
    return std::log(u) - std::log1p(-u);
  }
  static bool passes(double threshold, double log_ratio) { return threshold < log_ratio; }

  // the acceptance probability, for adaptors and diagnostics: min(1, r),
  // r/(1 + r), or beta r/(1 + r) (portkey, without coins); 0 for NaN
  double probability(double log_ratio) const
  {
    if (log_ratio != log_ratio)
      return 0.0;
    if (this->rule == AcceptanceRule::metropolis)
    {
      if (log_ratio >= 0.0)
        return 1.0;
      return std::exp(log_ratio);
    }
    // r/(1 + r) = 1/(1 + 1/r), written so that neither exp overflows
    double barker;
    if (log_ratio >= 0.0)
      barker = 1.0/(1.0 + std::exp(-log_ratio));
    else
    {
      const double r = std::exp(log_ratio);
      barker = r/(1.0 + r);
    }
    return this->is_portkey() ? this->beta*barker : barker;
  }

private:
  AcceptanceRule rule = AcceptanceRule::metropolis;
  double beta = 1.0;
};

}

#endif
