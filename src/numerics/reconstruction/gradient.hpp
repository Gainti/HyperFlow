#pragma once
#include "mesh/face.hpp"

namespace hyperflow {
struct Stencil {
  Matrix3d inverse;
  vector<pair<int, V>> offsets;
};
inline vector<Stencil> stencils(const Mat &C, const vector<Face> &faces) {
  vector<Stencil> ls(C.rows());
  for (const auto &f : faces)
    if (f.j >= 0) {
      V dx = C.block<1, 3>(f.j, 0) - C.block<1, 3>(f.i, 0);
      check(dx.squaredNorm() > 0, "coincident cells");
      ls[f.i].offsets.emplace_back(f.j, dx);
      ls[f.j].offsets.emplace_back(f.i, -dx);
    }
  for (auto &s : ls) {
    Matrix3d A = Matrix3d::Zero();
    for (auto &[j, d] : s.offsets)
      A += d * d.transpose() / d.squaredNorm();
    // In a one-cell-thick direction roundoff in centroids is not a stencil.
    SelfAdjointEigenSolver<Matrix3d> eig(A);
    check(eig.info()==Success,"least squares eigensolve");
    V inv=eig.eigenvalues();
    double cutoff=1e-12*inv.maxCoeff();
    for(int j=0;j<3;j++)inv[j]=inv[j]>cutoff?1./inv[j]:0.;
    s.inverse=eig.eigenvectors()*inv.asDiagonal()*eig.eigenvectors().transpose();
  }
  return ls;
}
inline void reconstruct(int i, const Mat &W, const Mat &C, const Stencil &s,
                 const vector<int> &adj, const vector<Face> &faces, Grad &raw,
                 Grad &slope, bool protectGas = true) {
  Q w = W.row(i), lo = w, hi = w;
  raw.setZero();
  for (auto &[j, d] : s.offsets) {
    Q v = W.row(j);
    lo = lo.cwiseMin(v);
    hi = hi.cwiseMax(v);
    raw += (v - w) * d.transpose() / d.squaredNorm();
  }
  raw = raw * s.inverse;
  Q phi = Q::Ones();
  for (int k : adj) {
    Q delta = raw * (faces[k].x - C.block<1, 3>(i, 0).transpose());
    for (int t = 0; t < 5; t++) {
      double a = delta[t], b = (a > 0 ? hi : lo)[t] - w[t];
      if (a != 0) {
        double e = 1e-26 * (1 + w[t] * w[t]);
        phi[t] = min(phi[t],
                     (b * b + 2 * b * a + e) / (b * b + b * a + 2 * a * a + e));
      }
    }
  }
  slope = phi.asDiagonal() * raw;
  if (!protectGas) return;
  double alpha = 1;
  for (int k : adj) {
    Q delta = slope * (faces[k].x - C.block<1, 3>(i, 0).transpose());
    for (int t : {0, 4})
      if (delta[t] <= -w[t])
        alpha = min(alpha, -.99 * w[t] / delta[t]);
  }
  slope *= alpha;
}
} // namespace hyperflow
