#pragma once
#include "core/types.hpp"

namespace hyperflow {
inline Q conserved(Q w) {
  w.segment<3>(1) *= w[0];
  w[4] = w[4] / (g - 1) + 0.5 * w.segment<3>(1).squaredNorm() / w[0];
  return w;
}
inline Q primitive(Q u) {
  u.segment<3>(1) /= u[0];
  u[4] = (g - 1) * (u[4] - 0.5 * u[0] * u.segment<3>(1).squaredNorm());
  return u;
}
inline bool valid(Q w) { return w.allFinite() && w[0] > 0 && w[4] > 0; }
} // namespace hyperflow
