#include "flow/air/air_flow.hpp"
#include <iostream>

namespace hyperflow {

void AirFlow::implicitSweep(Mat &delta, const Mat &U, const Mat &R, const Mat &C,
                   const vector<vector<int>> &adj, const vector<Face> &faces,
                   const VectorXd &spec, double cfl, int N) {
  // Local block SGS uses the full residual and a rank-block Jacobi split.
  int n = heavy + int(two) + 4;
  diagonal.resize(N);
  Mat change = Mat::Zero(N, n);
  Mat dp;
  if (fluxJac) dp = Mat::Zero(N,n);
  correction.resize(N);
  // All cells share the same block size for this mixture.
  MatrixXd block(n, n);
  VectorXd rhs(n);
  for (int i = 0; i < N; i++) {
    block.setZero();
    block.diagonal().setConstant(spec[i] * (1 / cellCfl(i,U(i,0),cfl) + .5));
    if (analytic) {
      const auto &s = state[i];
      auto jac = analytic->evaluate(*mixture(), s.rho.head<5>(),
          U.block<1,3>(i,1).transpose()/U(i,0), s.T, s.Tv, source[i].head<5>());
      block.topRows<6>() -= C(i,3)*jac.topRows<6>();
      if (fluxJac) dp.row(i) = jac.row(6);
    } else if (reference)
      for (int j = 0; j < n; j++) {
        // Air-5 rates depend on momentum only through internal energy.
        if (!offset && j >= n - 4 && j < n - 1)
          continue;
        Props p = state[i];
        Q u = U.row(i);
        double scale = u[0];
        if (j == heavy && two)
          scale = max(p.rho[10], 1.e-4 * abs(u[4]));
        if (j >= n - 4)
          scale = max(abs(u[j - n + 5]),
                      u[0] * (j == n - 1 ? p.sound * p.sound : p.sound));
        double eps = 1e-7 * scale;
        if (j < heavy)
          p.rho[j] += eps;
        else if (j < n - 4)
          p.rho[10] += eps;
        else
          u[j - n + 5] += eps;
        if (!recover(p, u, !offset)) {
          cerr << "source perturbation cell " << i << " column " << j
               << " eps " << eps << " T " << state[i].T << " Tv " << state[i].Tv << endl;
          throw runtime_error("source Jacobian perturbation local cell " + to_string(i) +
                              " column " + to_string(j));
        }
        if (fluxJac) dp(i,j) = (p.p-state[i].p)/eps;
        S derivative = (localSource(p) - source[i]) / eps;
        block.col(j).head(heavy) -= C(i, 3) * derivative.head(heavy);
        if (two)
          block(heavy, j) -= C(i, 3) * derivative[10];
      }
    if (!analytic && reference && !offset)
      for (int d = 0; d < 3; ++d)
        block.col(n-4+d).head(n-4) =
            (-U(i,1+d)/U(i,0)) * block.col(n-1).head(n-4);
    if (!analytic && fluxJac)
      dp.block<1,3>(i,n-4) = -dp(i,n-1)*U.block<1,3>(i,1)/U(i,0);
    auto &info = stats[i];
    ++info.sweeps;
    info.cfl = cellCfl(i,U(i,0),cfl);
    // Dimensionless source diagonal relative to the pseudo-time diagonal.
    info.stiffness = 0;
    for (int j = 0; j < heavy + int(two); ++j)
      info.stiffness = max(info.stiffness,
          abs(block(j,j) - spec[i]*(1/info.cfl + .5))*info.cfl/spec[i]);
    diagonal[i].compute(block);
    auto pivots = diagonal[i].matrixLU().diagonal().cwiseAbs();
    if (!block.allFinite() || !(pivots.minCoeff() > 0)) {
      cerr << "Jacobian failure local cell " << i << endl;
      throw runtime_error("singular or nonfinite Jacobian local cell " + to_string(i));
    }
    info.condition = 1 / max(diagonal[i].rcond(), 1.e-300);
  }
  for (int pass = 0; pass < 2; pass++)
    for (int k = 0; k < N; k++) {
      int i = pass ? N - 1 - k : k;
      rhs.setZero();
      if (!pass) {
        rhs.head(heavy) = -residual[i].head(heavy);
        if (two)
          rhs[heavy] = -residual[i][10];
        rhs.tail<4>() = -R.row(i).tail<4>();
      }
      for (int index : adj[i]) {
        auto &f = faces[index];
        int j = f.i == i ? f.j : f.i;
        if (j < 0 || j >= N || (pass ? j < i : j > i))
          continue;
        rhs += .5 * f.speed * f.a * change.row(j).transpose();
        if (fluxJac) {
          // Rusanov off-diagonal (A_n - speed I)/2, outward from i.
          // Differentiate u_n Q + (0, p n, p u_n) at cell j.
          V normal = f.i==i ? f.n : -f.n;
          double un = U.block<1,3>(j,1).dot(normal)/U(j,0);
          double dun = (change.block<1,3>(j,n-4).dot(normal)
                        - un*change.row(j).head(heavy).sum())/U(j,0);
          double pressure = dp.row(j).dot(change.row(j));
          double area = .5*f.a;
          rhs -= area*un*change.row(j).transpose();
          rhs.head(heavy) -= area*dun*state[j].rho.head(heavy);
          rhs[heavy] -= area*dun*state[j].rho[10];
          rhs.segment<3>(n-4) -= area*(dun*U.block<1,3>(j,1).transpose()+pressure*normal);
          rhs[n-1] -= area*((U(j,4)+state[j].p)*dun + un*pressure);
        }
      }
      change.row(i) += diagonal[i].solve(rhs).transpose();
    }
  check(change.allFinite(), "nonfinite implicit Jacobian solve");
  delta.setZero();
  for (int i = 0; i < N; i++) {
    correction[i].setZero();
    correction[i].head(heavy) = change.row(i).head(heavy);
    if (two)
      correction[i][10] = change(i, heavy);
    delta.row(i).tail<4>() = change.row(i).tail<4>();
  }
}

bool AirFlow::advance(int i, double dt, Mat &trial) {
  if (correction.empty())
    next[i].rho = state[i].rho - dt * residual[i];
  else
    next[i].rho = state[i].rho + dt * correction[i];
  Q u = trial.row(i);
  if (!recover(next[i], u))
    return false;
  trial.row(i) = u;
  return true;
}
} // namespace hyperflow
