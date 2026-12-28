#pragma once
#include "mesh/face.hpp"

namespace hyperflow {
// Far-field/inlet prescribe the exterior state. Outlet extrapolates.
// A wall reflects only the normal velocity for the inviscid flux.
inline Q exterior(const Face &f, Q r, const Q &far) {
  if (f.bc == 1 || f.bc == 7) return far;
  if (f.bc != 2)
    r.segment<3>(1) -= 2 * f.n.dot(r.segment<3>(1)) * f.n;
  return r;
}
} // namespace hyperflow
