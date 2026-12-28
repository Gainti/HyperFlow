#pragma once
#include "core/types.hpp"
#include <mutation++.h>

namespace hyperflow {
// Columns: rho_N,O,NO,N2,O2, rho*ev, rho*u,v,w, rho*E (SI).
// Rows: five mass production rates, mode energy source, pressure.
class ParkJacobian {
  struct Vibrator {
    int index;
    Q a, b;
    double theta, collision;
  };
  vector<Vibrator> vibrators;
  struct Node { double T; Q z, m; };
  vector<Node> nodes;
  void buildTable(Mutation::Mixture &mix);
  void electronic(double T, Q &correction, Q &capacity) const;
  Q mw;
  Mat rates;

public:
  using Derivatives = Matrix<double, 7, 10>;
  ParkJacobian(Mutation::Mixture &mix, Mat table);
  Derivatives evaluate(Mutation::Mixture &mix, const Q &rho, const V &velocity,
                       double T, double Tv, const Q &omega) const;
};
} // namespace hyperflow
