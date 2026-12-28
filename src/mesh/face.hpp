#pragma once
#include "core/types.hpp"

namespace hyperflow {
struct Face {
  int i, j, bc;
  V x, n;
  double a, speed = 0, heat = 0, qtr = 0, qv = 0, qdiff = 0;
  bool reduced = false;
  Q f = Q::Zero();
};
} // namespace hyperflow
