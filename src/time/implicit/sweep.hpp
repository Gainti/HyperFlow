#pragma once
#include "flow/perfect/state.hpp"
#include "mesh/face.hpp"

namespace hyperflow {
// Product of the frozen normal Euler Jacobian and a conservative increment.
inline Q action(Q w, Q du, V n) {
  V v = w.segment<3>(1), dm = du.segment<3>(1);
  double un = v.dot(n), dv = (dm - v * du[0]).dot(n) / w[0];
  double dp = (g - 1) * (du[4] - v.dot(dm) + .5 * v.squaredNorm() * du[0]);
  Q y = un * du + dv * conserved(w);
  y.segment<3>(1) += dp * n;
  y[4] += dp * un + w[4] * dv;
  return y;
}
inline void sweep(Mat &delta, const Mat &R, const Mat &W,
           const vector<vector<int>> &adj, const vector<Face> &faces,
           const VectorXd &spec, double cfl, int owned) {
  // D is a scalar multiple of I for the source-free spectral split.
  for (int pass = 0; pass < 2; pass++)
    for (int k = 0; k < owned; k++) {
      int i = pass ? owned - 1 - k : k;
      double diag = spec[i] * (1 / cfl + .5);
      Q rhs = pass ? Q::Zero().eval() : Q(-R.row(i).transpose());
      for (int index : adj[i]) {
        auto &f = faces[index];
        int j = f.i == i ? f.j : f.i;
        if (j < 0 || j >= owned || (pass ? j < i : j > i))
          continue;
        Q du = delta.row(j);
        rhs -= .5 * f.a *
               (action(W.row(j), du, f.i == i ? f.n : -f.n) - f.speed * du);
      }
      if (pass)
        delta.row(i) += rhs.transpose() / diag;
      else
        delta.row(i) = rhs.transpose() / diag;
    }
}
} // namespace hyperflow
