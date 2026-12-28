#pragma once
#include "mesh/face.hpp"

namespace hyperflow {
struct Topology {
  vector<Face> faces;
  vector<vector<int>> adj;
};

inline Topology topology(const Mat &C, const Mat &F, int owned) {
  const int N = C.rows();
  vector<Face> faces;
  vector<vector<int>> adj(N);
  Mat closure = Mat::Zero(N, 3);
  VectorXd areas = VectorXd::Zero(N);
  for (int k = 0; k < F.rows(); k++) {
    Face f{int(F(k, 0)),        int(F(k, 1)),        int(F(k, 2)),
           F.block<1, 3>(k, 3), F.block<1, 3>(k, 6), F(k, 9)};
    check(f.bc >= 0 && f.bc <= 7 && (f.bc == 0) == (f.j >= 0) &&
              (f.a == 0) == (f.bc == 6),
          "boundary");
    check(f.i >= 0 && f.i < N && f.j >= -1 && f.j < N && f.i != f.j &&
              abs(f.n.norm() - 1) < 1e-10 && f.a >= 0,
          "face");
    for (int i : {f.i, f.j})
      if (i >= 0) {
        adj[i].push_back(k);
        areas[i] += f.a;
        closure.row(i) += (i == f.i ? 1 : -1) * f.a * f.n.transpose();
      }
    faces.push_back(f);
  }
  closure.col(1) -= C.col(4);
  for (int i = 0; i < owned; i++)
    check(C(i, 3) > 0 && areas[i] > 0 &&
              closure.row(i).norm() < 1e-10 * areas[i],
          "cell closure");
  return {std::move(faces), std::move(adj)};
}
} // namespace hyperflow
