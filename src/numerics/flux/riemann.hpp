#pragma once
#include "flow/perfect/state.hpp"
#include "mesh/face.hpp"

namespace hyperflow {
inline Q flux(Q u, double p, double v, V n) {
  Q f = v * u;
  f.segment<3>(1) += p * n;
  f[4] += v * p;
  return f;
}
inline void riemann(Face &f, Q l, Q r, bool contact) {
  V n = f.n;
  double u = l.segment<3>(1).dot(n), v = r.segment<3>(1).dot(n);
  double a = sqrt(g * l[4] / l[0]), b = sqrt(g * r[4] / r[0]);
  double sl = min(u - a, v - b), sr = max(u + a, v + b);
  f.speed = max(abs(sl), abs(sr));
  Q L = conserved(l), R = conserved(r), fl = flux(L, l[4], u, n),
    fr = flux(R, r[4], v, n);
  if (sl >= 0) {
    f.f = fl;
    return;
  }
  if (sr <= 0) {
    f.f = fr;
    return;
  }
  f.f = (sr * fl - sl * fr + sl * sr * (R - L)) / (sr - sl);
  if (!contact)
    return;
  double dl = l[0] * (sl - u), dr = r[0] * (sr - v);
  double m = (r[4] - l[4] + dl * u - dr * v) / (dl - dr);
  double ps = l[4] + dl * (m - u);
  if (!(ps > 0 && sl < m && m < sr)) {
    f.reduced = true;
    return;
  }
  auto star = [&](Q U, double p, double w, double s) -> Q {
    Q h = (s - w) * U;
    h.segment<3>(1) += (ps - p) * n;
    h[4] += ps * m - p * w;
    return h / (s - m);
  };
  Q ls = star(L, l[4], u, sl), rs = star(R, r[4], v, sr);
  if (!valid(primitive(ls)) || !valid(primitive(rs))) {
    f.reduced = true;
    return;
  }
  double blend = u > v ? min(1., 3 * abs(l[4] - r[4]) / (l[4] + r[4])) : 0;
  f.f = blend * f.f +
        (1 - blend) * (m >= 0 ? fl + sl * (ls - L) : fr + sr * (rs - R));
}
} // namespace hyperflow
