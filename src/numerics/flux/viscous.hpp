#pragma once
#include "mesh/face.hpp"

namespace hyperflow {
constexpr double gas = 287.05;
inline V tempGrad(Q w, const Grad &D) {
  return (D.row(4) - w[4] / w[0] * D.row(0)).transpose() / (gas * w[0]);
}
inline void viscous(Face &f, const Mat &W, const Mat &C, const vector<Grad> &D,
             double mu, double kap, double Tw, double lid) {
  if (f.bc == 3 || f.bc == 6 || f.a == 0)
    return;
  int i = f.i, j = f.j;
  Q l = W.row(i), r = l;
  V x = C.block<1, 3>(i, 0);
  V dx = f.x - x;
  Matrix3d A = D[i].middleRows<3>(1);
  V grad = tempGrad(l, D[i]);
  double t = l[4] / (gas * l[0]), tr = t;
  if (j >= 0) {
    r = W.row(j);
    dx = C.block<1, 3>(j, 0).transpose() - x;
    A = (A + D[j].middleRows<3>(1)) * .5;
    grad = (grad + tempGrad(r, D[j])) * .5;
    tr = r[4] / (gas * r[0]);
  } else if (f.bc == 4 || f.bc == 5) {
    r.segment<3>(1).setZero();
    if (f.n[1] > .99)
      r[1] = lid;
    if (f.bc == 4)
      tr = Tw;
  } else
    return;
  V u = l.segment<3>(1), v = r.segment<3>(1);
  A += ((v - u - A * dx) * dx.transpose() / dx.squaredNorm()).eval();
  grad += (tr - t - grad.dot(dx)) * dx / dx.squaredNorm();
  if (f.bc == 5)
    grad -= grad.dot(f.n) * f.n;
  V uf = j < 0 ? v : V((u + v) / 2);
  double hoop = C(i, 4) > 0 ? uf[1] / f.x[1] : 0;
  Matrix3d tau = mu * (A + A.transpose() -
                       2. / 3 * (A.trace() + hoop) * Matrix3d::Identity());
  V stress = tau * f.n;
  f.f.segment<3>(1) -= stress;
  f.qtr = f.heat = -kap * grad.dot(f.n);
  f.f[4] += f.heat - uf.dot(stress);
  f.speed +=
      2 * max(4 * mu / 3, kap * (g - 1) / gas) / (min(l[0], r[0]) * dx.norm());
}
} // namespace hyperflow
