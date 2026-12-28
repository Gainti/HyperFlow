#pragma once
#include "core/types.hpp"
#include <memory>
#include <mutation++.h>
#include <AutoRegistration.h>
#include <TransferModel.h>

namespace hyperflow {
class Park {
  using S = Matrix<double, 11, 1>;
  using Transfer = Mutation::Transfer::TransferModel;
  using Factory = Mutation::Utilities::Config::Factory<Transfer>;
  Mat table;
  Mutation::Mixture &mix;
  unique_ptr<Transfer> vt, et;
  int ns;

public:
  Park(Mat t, Mutation::Mixture &m, bool two)
      : table(std::move(t)), mix(m), ns(m.nSpecies()) {
    check(table.rows() == (ns == 5 ? 5 : 21), "reaction count");
    if (two) {
      vt.reset(Factory::create("OmegaVT", m));
      if (ns == 11)
        et.reset(Factory::create("OmegaET", m));
    }
  }
  // Concentrations in mol/m^3. The reversible reference state is thermal
  // equilibrium at T for heavy reactions, Te for electron impact.
  double eval(const S &rho, S &mass, double T, double Tv) {
    constexpr double R = 8.31446261815324;
    S c = S::Zero(), gT = S::Zero(), gV = S::Zero(), hf = S::Zero(),
      prod = S::Zero();
    for (int i = 0; i < ns; i++)
      c[i] = rho[i] / mix.speciesMw(i);
    double pressure = mix.standardStateP();
    mix.speciesGOverRT(T, pressure, gT.data());
    if (ns == 11)
      mix.speciesGOverRT(Tv, pressure, gV.data());
    if (et)
      mix.speciesHOverRT(nullptr, nullptr, nullptr, nullptr, nullptr,
                         hf.data());
    double loss = 0;
    for (int k = 0; k < table.rows(); k++) {
      const double *row = table.row(k).data();
      double A = row[0], b = row[1], theta = row[2], s = row[3];
      Map<const S> left(row + 4), right(row + 15), weights(row + 26);
      S nu = right - left;
      double control = s == 1 ? T : (s == 0 ? Tv : sqrt(T * Tv)),
             back = s == 0 ? Tv : T;
      double logK =
          nu.sum() * log(pressure / (R * back)) - nu.dot(s == 0 ? gV : gT);
      double forward = log(A) + b * log(control) - theta / control;
      double reverse = log(A) + b * log(back) - theta / back - logK;
      for (int j = 0; j < ns; j++) {
        if (left[j])
          forward += left[j] * log(c[j]);
        if (right[j])
          reverse += right[j] * log(c[j]);
      }
      double extent = (exp(forward) - exp(reverse)) *
                      (weights.maxCoeff() > 0 ? weights.dot(c) : 1.);
      prod += extent * nu;
      if (s == 0)
        loss += extent * nu.dot(hf) * R * T;
    }
    for (int j = 0; j < ns; j++)
      mass[j] = prod[j] * mix.speciesMw(j);
    if (!vt)
      return 0;
    double e[22] = {};
    mix.getEnergiesMass(e);
    double mode = vt->source() - loss;
    if (et && rho[0] > 0)
      mode += et->source();
    for (int j = 0; j < ns; j++)
      mode += mass[j] * e[j + ns];
    return mode;
  }
};
} // namespace hyperflow
