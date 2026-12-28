#include "flow/air/air_flow.hpp"
#include <iostream>

namespace hyperflow {

void AirFlow::write(H5File &ck, int owned) {
  Mat s(owned, 11), p(owned, 5), sound(owned,1);
  for (int i = 0; i < owned; i++) {
    auto &a = state[i];
    sound(i) = a.sound;
    s.row(i) = a.rho;
    p.row(i) << a.T, a.Tv, a.p, a.ne, a.alpha;
  }
  save(ck, "partial", s);
  save(ck, "properties", p);
  save(ck, "frozen_sound", sound);
  if (transport) {
    // tr belongs to the last residual evaluation, before the accepted update.
    Mat coeff(owned, 3);
    for (int i = 0; i < owned; ++i) {
      auto a = state[i];
      S r = full(a);
      double temp[] = {a.T, a.Tv}, k[2] = {};
      mixture()->setState(r.data(), temp, 1);
      mixture()->frozenThermalConductivityVector(k);
      coeff.row(i) << mixture()->viscosity(), k[0], k[1];
    }
    save(ck, "transport_coeff", coeff);
  }
}

void AirFlow::restore(H5File &ck, Mat &U) {
  Mat s = readData(ck, "partial", 11);
  check(s.rows() == U.rows(), "partial size");
  for (int i = 0; i < U.rows(); i++) {
    state[i].rho = s.row(i);
    Q u = U.row(i);
    check(recover(state[i], u) && abs(u[0] - U(i, 0)) < 1e-12 * u[0],
          "bad mixture checkpoint");
  }
}
} // namespace hyperflow
