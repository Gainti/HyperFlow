#pragma once
#include <algorithm>

namespace hyperflow::diffusion {
// Before mass correction, keep the sign and bound of the two-point flux.
// Projection is continuous at both switching points, including orth == 0.
inline double boundedNeutralFlux(double candidate, double orth) {
  return std::clamp(candidate, std::min(0., 2 * orth), std::max(0., 2 * orth));
}
} // namespace hyperflow::diffusion
