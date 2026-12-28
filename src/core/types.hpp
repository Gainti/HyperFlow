#pragma once
#include <Eigen/Dense>
#include <vector>
#include <stdexcept>
#include <string>

namespace hyperflow {
using namespace Eigen;
using namespace std;
using Mat = Matrix<double, Dynamic, Dynamic, RowMajor>;
using V = Vector3d;
using Q = Matrix<double, 5, 1>;
constexpr double g = 1.4;
using Grad = Matrix<double, 5, 3>;
using Block = Matrix<double, 5, 5>;
inline void check(bool x, const string &s) {
  if (!x)
    throw runtime_error(s);
}
} // namespace hyperflow
