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
//   optimal transport coupling instead of the maximal one;
// - gcrn, gcrefl (UM-27.2, Papp & Sherlock 2024): a Gaussian random walk's
//   noise coupled along the target's gradients (gradient common random
//   numbers; gradient-corrected reflection) while the chains are more than
//   switch_distance apart on the proposal's scale, and by the
//   reflection-maximal coupling once they are within it;
// - maximal_then_common (UM-27.3, Biswas, Bhattacharya, Jacob & Johndrow
//   2022, section 3.2, "switch-to-CRN"): moves on elements, each element's
//   draws coupled maximally until the first element whose two values differ
//   in a scan, the rest of that scan by common random numbers.
enum class CouplingKind : unsigned char { automatic, reflection, maximal, common, common_draw, none, w2, gcrn, gcrefl,
                                          maximal_then_common };

struct Coupling
{
  CouplingKind kind = CouplingKind::automatic;
  // maximal: the eta of the eta-coupling, in (0, 1]
  double eta = 1.0;
  // gcrn, gcrefl: the distance |L^-1 (x - y)| (L L' the proposal's
  // covariance) at or below which the reflection-maximal coupling is used
  double switch_distance = 1.0;
  // (UM-27.2, Wang, O'Leary & Jacob 2021, Algorithm 5) reflection or maximal
  // with accept = maximal: the accept decisions coupled so that the whole
  // MH transition's coupling is maximal
  bool maximal_accept = false;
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
    case CouplingKind::gcrn: return "gcrn";
    case CouplingKind::gcrefl: return "gcrefl";
    case CouplingKind::maximal_then_common: return "maximal_then_common";
    default: return "none";
  }
}

}

#endif
