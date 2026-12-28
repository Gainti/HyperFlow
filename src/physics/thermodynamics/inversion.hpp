#pragma once
#include <algorithm>
#include <cmath>
#include <stdexcept>

namespace hyperflow {
using std::min;
using std::max;
using std::abs;
using std::runtime_error;
inline void ensure(bool ok) {
  if (!ok)
    throw runtime_error("invalid air property");
}
template <class F> double invert(F value, double target, double hi = 20000, double guess = 3000, int *iterations = nullptr) {
  double lo = 100, x = (guess > lo && guess < hi) ? guess : 3000;
  ensure(value(hi) > value(lo) && target >= value(lo) && target <= value(hi));
  for (int i = 0; i < 80; i++) {
    if (iterations) ++*iterations;
    double err = value(x) - target;
    if (abs(err) < 1e-12 * max(1., abs(target)))
      return x;
    double dx = min(1e-5 * x, (hi - lo) * .25);
    double slope = (value(min(hi, x + dx)) - value(max(lo, x - dx))) /
                   (min(hi, x + dx) - max(lo, x - dx));
    if (err > 0)
      hi = x;
    else
      lo = x;
    if (std::nextafter(lo, hi) >= hi)
      return abs(value(lo) - target) < abs(value(hi) - target) ? lo : hi;
    double y = x - err / slope;
    x = (y > lo && y < hi) ? y : (lo + hi) / 2;
  }
  throw runtime_error("temperature inversion");
}
} // namespace hyperflow
