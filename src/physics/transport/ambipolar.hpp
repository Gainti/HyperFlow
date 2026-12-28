#pragma once
#include <Eigen/Dense>
namespace hyperflow::diffusion {
using Species = Eigen::Matrix<double, 11, 1>;
using Pairs = Eigen::Matrix<double, 11, 11>;
struct Data {
  Species mole = Species::Zero(), pressure = Species::Zero();
  Pairs resistance = Pairs::Zero();
};
Species stefanMaxwell(const Data &a, const Data &b, const Species &mw,
                      double distance);
// left/right are heavy partial densities (first ten entries).
inline bool limit(Species &J, const Species &molecularWeight, const Species &yl,
                  const Species &yr, const Species &left, const Species &right,
                  double speed, bool individual) {
  using std::abs;
  using std::copysign;
  using std::min;
  bool changed = false;
  // Bound each outgoing diffusive flux by the donor partial
  // density times the face speed used in the CFL estimate.
  // For second order, limit trace fluxes individually. Otherwise a
  // vanishing ion can switch off N2/O2 diffusion on an entire face.
  if (individual) {
    bool limited = false;
    for (int h=1; h<11; ++h) {
      const double bound = (J[h]>0 ? left : right)[h-1]*speed;
      if (abs(J[h]) > bound) {
        J[h] = copysign(bound,J[h]);
        limited = true;
      }
    }
    if (limited) {
      J[0] = molecularWeight[0] *
          J.segment<5>(1).cwiseQuotient(molecularWeight.segment<5>(1)).sum();
      // The donor composition is itself quasi-neutral.
      const double correction = -J.sum();
      J += correction * (correction > 0 ? yl : yr);
      changed = true;
    }
  }
  // Common scaling also bounds the correction and preserves constraints.
  double limiter = 1.;
  for (int h = 1; h < 11; ++h) {
    if (J[h] == 0) continue;
    const auto &donor = J[h] > 0 ? left : right;
    limiter = min(limiter, donor[h-1] * speed / abs(J[h]));
  }
  if (limiter < 1.) {
    J *= limiter;
    changed = true;
  }
  return changed;
}
} // namespace hyperflow::diffusion
