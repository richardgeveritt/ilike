#ifndef COUPLING_H
#define COUPLING_H

#include <string>
#include <typeinfo>

namespace ilike
{

// (dev/algorithms/unbiased-mcmc.md UM-2) How a move's proposals are coupled
// in a pair of chains (unbiased MCMC):
// - automatic: the kernel's own choice (natural_coupling);
// - reflection: the reflection-maximal coupling of two Gaussians with the
//   same covariance (Jacob, O'Leary & Atchade 2020, section 4.1);
// - maximal: the eta-coupling of Gerber & Lee (eta = 1: maximal), from the
//   kernel's draws and density alone;
// - common: the same random numbers for both chains (synchronous; the chains
//   get closer, but in continuous spaces do not meet);
// - common_draw: one draw for both chains (an independent proposal, whose
//   law does not depend on the chain: its maximal coupling);
// - none: the kernel cannot be coupled;
// - w2 (UM-26): common random numbers, with a kernel's own choice among
//   points (multinomial HMC's point of the trajectory) coupled by the W2
//   optimal transport coupling instead of the maximal one.
enum class CouplingKind : unsigned char { automatic, reflection, maximal, common, common_draw, none, w2 };

struct Coupling
{
  CouplingKind kind = CouplingKind::automatic;
  // maximal: the eta of the eta-coupling, in (0, 1]
  double eta = 1.0;
};

inline std::string coupling_name(CouplingKind kind)
{
  switch (kind)
  {
    case CouplingKind::automatic: return "automatic";
    case CouplingKind::reflection: return "reflection";
    case CouplingKind::maximal: return "maximal";
    case CouplingKind::common: return "common";
    case CouplingKind::common_draw: return "common draw";
    case CouplingKind::w2: return "w2";
    default: return "none";
  }
}

}

#endif
