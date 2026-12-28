#pragma once
#include "core/types.hpp"

namespace hyperflow {
// R is the integrated outward residual. Divide by cell volume once.
inline void explicitUpdate(Mat &trial, int i, double dt, double volume, const Mat &R) {
  trial.row(i) -= dt / volume * R.row(i);
}
} // namespace hyperflow
