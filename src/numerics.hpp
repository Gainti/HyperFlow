using Grad = Matrix<double, 5, 3>;
using Block = Matrix<double, 5, 5>;
struct Stencil {
  Matrix3d inverse;
  vector<pair<int, V>> offsets;
};
vector<Stencil> stencils(const Mat &C, const vector<Face> &faces) {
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
void reconstruct(int i, const Mat &W, const Mat &C, const Stencil &s,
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
constexpr double gas = 287.05;
V tempGrad(Q w, const Grad &D) {
  return (D.row(4) - w[4] / w[0] * D.row(0)).transpose() / (gas * w[0]);
}
void viscous(Face &f, const Mat &W, const Mat &C, const vector<Grad> &D,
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
// Product of the frozen normal Euler Jacobian and a conservative increment.
Q action(Q w, Q du, V n) {
  V v = w.segment<3>(1), dm = du.segment<3>(1);
  double un = v.dot(n), dv = (dm - v * du[0]).dot(n) / w[0];
  double dp = (g - 1) * (du[4] - v.dot(dm) + .5 * v.squaredNorm() * du[0]);
  Q y = un * du + dv * conserved(w);
  y.segment<3>(1) += dp * n;
  y[4] += dp * un + w[4] * dv;
  return y;
}
void sweep(Mat &delta, const Mat &R, const Mat &W,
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
