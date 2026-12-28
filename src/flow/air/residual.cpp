#include "flow/air/air_flow.hpp"
#include "numerics/flux/riemann.hpp"
#include <iostream>

namespace hyperflow {

void AirFlow::reconstructAir(const Mat &W, const Mat &C, const vector<Stencil> &ls,
                    const vector<vector<int>> &adj, const vector<Face> &faces, int owned) {
  int n = W.rows();
  speciesSlope.resize(n);
  thermalSlope.resize(n);
  Mat species(n, 5), neutral(offset ? n : 0,5), thermal = W;
  if (offset) neutralSlope.resize(n);
  for (int i = 0; i < n; ++i) {
    species.row(i) = state[i].rho.head<5>();
    if (offset) neutral.row(i) = state[i].rho.segment<5>(5);
    thermal(i, 0) = state[i].T;
    thermal(i, 4) = state[i].Tv;
  }
#pragma omp parallel for if (n > 512)
  for (int i = 0; i < owned; ++i) {
    stats[i].limiter = 0;
    Grad raw;
    reconstruct(i, species, C, ls[i], adj[i], faces, raw, speciesSlope[i], false);
    reconstruct(i, thermal, C, ls[i], adj[i], faces, raw, thermalSlope[i], false);
    if (offset) reconstruct(i, neutral, C, ls[i], adj[i], faces, raw, neutralSlope[i], false);
    // Bound all reconstructed thermodynamic variables by their stencil.
    for (int group = 0; group < 2 + offset; ++group) {
      auto &D = group == 2 ? neutralSlope[i] : group ? thermalSlope[i] : speciesSlope[i];
      const Mat &field = group == 2 ? neutral : group ? thermal : species;
      Q w = field.row(i), lo = w, hi = w;
      for (auto &[j, dx] : ls[i].offsets) {
        Q q = field.row(j);
        lo = lo.cwiseMin(q);
        hi = hi.cwiseMax(q);
      }
      for (int k : adj[i]) {
        Q jump = D * (faces[k].x - C.block<1,3>(i,0).transpose());
        for (int t = 0; t < 5; ++t) {
          if (group == 1 && t > 0 && t < 4) continue;
          double bound = (jump[t] > 0 ? hi : lo)[t] - w[t];
          if (abs(jump[t]) > abs(bound)) {
            stats[i].limiter = max(stats[i].limiter, 1 - bound / jump[t]);
            D.row(t) *= bound / jump[t];
          }
        }
      }
    }
  }
}

Q AirFlow::atFace(int i, V dx, Props &a, Q w) {
  a.rho.head<5>() = (a.rho.head<5>() + speciesSlope[i] * dx).cwiseMax(0.);
  Q dt = thermalSlope[i] * dx;
  double temp[] = {a.T + dt[0], a.Tv + dt[4]}, e[2] = {};
  if (offset)
    a.rho.segment<5>(5) = (a.rho.segment<5>(5) + neutralSlope[i] * dx).cwiseMax(0.);
  S r = full(a);
  w[0] = r.sum();
  check(w[0] > 0, "empty face mixture");
  mixture()->setState(r.data(), temp, 1);
  mixture()->mixtureEnergies(e);
  update(a);
  a.rho[10] = w[0] * e[1];
  w[4] = w[0] * (e[0] + .5 * w.segment<3>(1).squaredNorm());
  w.segment<3>(1) *= w[0];
  return w;
}

void AirFlow::face(Face &f, int k, Q l, Q r, const Mat &U, const Mat &C) {
  int i = f.i, j = f.j;
  bool incoming = f.bc == 1 || f.bc == 7;
  Props a = state[i];
  Props b = j >= 0 ? state[j] : (incoming ? ambient : a);
  Q L = U.row(i), R = L;
  if (j >= 0)
    R = U.row(j);
  else if (incoming)
    R = farU;
  else
    R.segment<3>(1) = r[0] * r.segment<3>(1);
  if (!speciesSlope.empty()) {
    L = atFace(i, f.x - C.block<1,3>(i,0).transpose(), a, l);
    if (j >= 0)
      R = atFace(j, f.x - C.block<1,3>(j,0).transpose(), b, r);
    else if (!incoming) {
      b = a;
      R = L;
      R.segment<3>(1) = L[0] * r.segment<3>(1);
    }
  }
  double u = l.segment<3>(1).dot(f.n), v = r.segment<3>(1).dot(f.n);
  double sl = min({0., u - a.sound, v - b.sound}),
         sr = max({0., u + a.sound, v + b.sound});
  f.speed = max(-sl, sr);
  f.f = (sr * flux(L, a.p, u, f.n) - sl * flux(R, b.p, v, f.n) +
         sl * sr * (R - L)) /
        (sr - sl);
  terms[k].flux =
      (sr * u * a.rho - sl * v * b.rho + sl * sr * (b.rho - a.rho)) /
      (sr - sl);
  terms[k].speed = (sr * u - sl * v) / (sr - sl);
}

void AirFlow::assemble(int i, const vector<int> &adj, const vector<Face> &faces,
              double vol) {
  residual[i] = -vol * source[i];
  for (int k : adj) {
    double A = faces[k].a * (faces[k].i == i ? 1 : -1);
    residual[i] += A * terms[k].flux;
    if (two)
      residual[i][10] += A * state[i].pe * terms[k].speed;
  }
}

AirFlow::S AirFlow::localSource(Props &s) {
  S result = S::Zero(), rate = S::Zero(), r = full(s);
  double temp[] = {s.T, s.Tv};
  mixture()->setState(r.data(), temp, 1);
  if (!chemistry.empty())
    result[10] = chemistry[omp_get_thread_num()]->eval(r, rate, s.T, s.Tv);
  else {
    mixture()->netProductionRates(rate.data());
    if (two)
      mixture()->energyTransferSource(result.data() + 10);
  }
  result.head(heavy) = rate.segment(offset, heavy);
  check(result.allFinite(), "nonfinite source");
  return result;
}
} // namespace hyperflow
