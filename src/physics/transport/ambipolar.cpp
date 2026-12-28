#include "ambipolar.hpp"
#include <stdexcept>
namespace hyperflow::diffusion {
// First approximation, no thermal diffusion ratios. Unknowns are X_i V_i,
// avoiding division by the mole fractions of trace species.
Species stefanMaxwell(const Data &a, const Data &b, const Species &mw,
                      double distance) {
  Species x = (a.mole + b.mole) * .5;
  Species y = x.cwiseProduct(mw);
  y /= y.sum();
  Species z = Species::Zero();
  z[0] = -1;
  z.segment<5>(1).setOnes();
  const double pressure = (a.pressure + b.pressure).sum() * .5;
  Species dp = b.pressure - a.pressure;
  Species drive = (dp - y * dp.sum()) / (pressure * distance);
  Pairs R = (a.resistance + b.resistance) * .5;
  std::vector<int> active;
  for (int i = 0; i < 11; i++)
    if (x[i] > 0)
      active.push_back(i);
  const int n = active.size();
  const bool charged = x[0] > 0;
  int size = n + 1 + int(charged);
  Eigen::MatrixXd A = Eigen::MatrixXd::Zero(size, size);
  Eigen::VectorXd rhs = Eigen::VectorXd::Zero(size);
  double scale = 0;
  for (int i : active)
    for (int j : active)
      scale = std::max(scale, R(i, j));
  if (n == 1)
    return Species::Zero();
  if (!(scale > 0 && distance > 0))
    throw std::runtime_error("binary diffusion input");
  for (int k = 0; k < n; k++) {
    int i = active[k];
    for (int l = 0; l < n; l++) {
      int j = active[l];
      if (k == l)
        continue;
      A(k, k) += R(i, j) * x[j] / scale;
      A(k, l) = -R(i, j) * x[i] / scale;
    }
    A(k, n) = y[i];
    A(n, k) = mw[i] / mw.maxCoeff();
    if (charged) {
      A(k, n + 1) = z[i] * x[i] / x[0];
      A(n + 1, k) = z[i];
    }
    rhs[k] = -drive[i] / scale;
  }
  auto lu = A.partialPivLu();
  Eigen::VectorXd q = lu.solve(rhs);
  if (!q.allFinite() || (A * q - rhs).norm() > 1e-9 * rhs.norm() + 1e-26)
    throw std::runtime_error("Stefan-Maxwell residual");
  Species mol = Species::Zero();
  for (int k = 0; k < n; k++)
    mol[active[k]] = q[k];
  Species mass = mw.cwiseProduct(mol);
  if (std::abs(mass.sum()) > 1e-9 * mass.norm() + 1e-27 ||
      std::abs(z.dot(mol)) > 1e-9 * mol.norm() + 1e-25)
    throw std::runtime_error("diffusion constraint");
  return mass;
}
} // namespace hyperflow::diffusion
