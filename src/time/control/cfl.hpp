#pragma once
#include "core/types.hpp"

namespace hyperflow {
inline double scheduledCfl(const Mat &P, int step, int warmup, const Mat &finish, double cflCap) {
  // Absolute step count keeps the same CFL schedule across restarts.
  double cfl = P(1);
  if (P.size() >= 13 && step < P(12))
    cfl *= pow(P.size()==17 ? P(15)/P(1) : 0.1, 1. - step / P(12));
  // During initialization use the same decade ramp as cfl_ramp_steps.
  if (step<0 && step+warmup<150)
    cfl *= pow(0.1, 1. - (step+warmup)/150.);
  // Absolute step includes the entire fast start across checkpoint restarts.
  if (finish.size() && step>=finish(0)) cfl = finish(1);
  return min(cfl, cflCap);
}
} // namespace hyperflow
