#include "flow/air/air_flow.hpp"
#include <iostream>

namespace hyperflow {

void AirFlow::properties(int i, S r) {
  auto &t = tr[i];
  t.mu = mixture()->viscosity();
  t.cv = mixture()->mixtureFrozenCvMass();
  if (modeDiffusion) {
    // Second block of getCvsMass is d(e_v)/d(Tv) for each species.
    double cv[10];
    mixture()->getCvsMass(cv);
    t.modeCapacity = r.head<5>().dot(Map<Q>(cv+5));
    check(t.modeCapacity>0, "nonpositive volumetric mode heat capacity");
  }
  mixture()->frozenThermalConductivityVector(t.k);
  if (!offset)
    mixture()->averageDiffusionCoeffs(t.D.data());
  else {
    auto &db = binary[i];
    db.mole = Map<const S>(mixture()->X());
    db.pressure =
        r.cwiseQuotient(molecularWeight) * (8.31446261815324 * mixture()->T());
    db.pressure[0] *= mixture()->Te() / mixture()->T();
    const auto &hh = mixture()->collisionDB().nDij();
    const auto &eh = mixture()->collisionDB().nDei();
    auto set = [&](int l, int j, double nd) {
      double d = nd / mixture()->numberDensity();
      // Electron flux is constrained by the ion current, not free diffusion.
      if (l > 0 && db.mole[l] > 0 && db.mole[j] > 0)
        t.D[l] = max(t.D[l], d);
      db.resistance(l, j) = db.resistance(j, l) = 1 / d;
    };
    t.D.setZero();
    for (int l = 1, k = 1; l < 11; l++, k++) {
      set(0, l, eh[l]);
      for (int j = l + 1; j < 11; j++, k++)
        set(l, j, hh[k]);
    }
  }
  t.Y = r / r.sum();
  double enthalpies[22] = {};
  mixture()->getEnthalpiesMass(enthalpies);
  for (int j = 0; j < heavy + offset; j++) {
    t.H[j] = enthalpies[j];
    if (two)
      t.Hv[j] = enthalpies[j + heavy + offset];
  }
  check(t.mu > 0 && t.k[0] > 0 && t.D.allFinite() && t.cv > 0, "transport");
}

void AirFlow::gradientsAt(int i, const Stencil &ls) {
  auto &A = gradients[i];
  A.setZero();
  for (auto &[j, d] : ls.offsets) {
    Matrix<double, 7, 1> diff;
    diff << state[j].T - state[i].T, state[j].Tv - state[i].Tv,
        (tr[j].Y - tr[i].Y).head<5>();
    A += diff * d.transpose() / d.squaredNorm();
  }
  A = A * ls.inverse;
}

void AirFlow::diffuse(Face &f, int k, const Mat &C, const Mat &W,
             const vector<Grad> &raw, double wall) {
  int i = f.i, j = f.j;
  if (f.a == 0 || (j < 0 && f.bc != 4 && f.bc != 5))
    return;
  auto &a = tr[i];
  auto &b = tr[j < 0 ? i : j];
  double mu = .5 * (a.mu + b.mu);
  V dx = f.x - C.block<1, 3>(i, 0).transpose();
  V u = W.block<1, 3>(i, 1), v = V::Zero();
  Matrix3d G = raw[i].middleRows<3>(1);
  auto D = gradients[i];
  Matrix<double, 7, 1> jump = Matrix<double, 7, 1>::Zero();
  if (j >= 0) {
    dx = C.block<1, 3>(j, 0).transpose() - C.block<1, 3>(i, 0).transpose();
    v = W.block<1, 3>(j, 1);
    G = .5 * (G + raw[j].middleRows<3>(1));
    D = .5 * (D + gradients[j]);
    jump << state[j].T - state[i].T, state[j].Tv - state[i].Tv,
        (b.Y - a.Y).head<5>();
  } else if (f.bc == 4) {
    jump[0] = wall - state[i].T;
    jump[1] = wall - state[i].Tv;
  }
  if (j < 0 && !offset) {
    // Stationary no-slip walls have no tangential velocity derivative.
    // Constant Tw also fixes both tangential temperature derivatives.
    // Use the perpendicular distance even on skew boundary cells.
    double distance = dx.dot(f.n);
    check(distance > 0, "nonpositive Air-5 wall distance");
    dx = distance * f.n;
    G.setZero();
    D.topRows<2>().setZero();
  }
  G += ((v - u - G * dx) * dx.transpose() / dx.squaredNorm()).eval();
  D += ((jump - D * dx) * dx.transpose() / dx.squaredNorm()).eval();
  V uf = j < 0 ? v : V((u + v) / 2);
  double hoop = C(i, 4) > 0 ? uf[1] / f.x[1] : 0;
  V shear = mu *
            (G + G.transpose() -
             2. / 3 * (G.trace() + hoop) * Matrix3d::Identity()) *
            f.n;
  f.f.segment<3>(1) -= shear;
  double rho = j < 0 ? W(i, 0) : .5 * (W(i, 0) + W(j, 0));
  S J = S::Zero();
  if (j >= 0) {
    if (offset && speciesDiffusion) {
      double moles =
          .5 * (W(i, 0) * a.Y.cwiseQuotient(molecularWeight).sum() +
                W(j, 0) * b.Y.cwiseQuotient(molecularWeight).sum());
      J = moles * diffusion::stefanMaxwell(binary[i], binary[j],
                                           molecularWeight, dx.dot(f.n));
      if (diffusion::limit(J, molecularWeight, a.Y, b.Y, state[i].rho,
                           state[j].rho, f.speed, !speciesSlope.empty()))
        f.reduced = true;
      terms[k].flux.head<10>() += J.tail<10>();
    } else if (!offset) {
      J.head<5>() =
          -.5 * rho *
          (a.D + b.D).head<5>().cwiseProduct(D.bottomRows<5>() * f.n);
      // Limit the nonorthogonal correction to a down-gradient flux.
      // Use the donor composition for the compensating mass velocity.
      for (int h = 0; h < 5; h++) {
        double orth =
            -.5 * rho * (a.D[h] + b.D[h]) * (b.Y[h] - a.Y[h]) / dx.dot(f.n);
        const double bounded = diffusion::boundedNeutralFlux(J[h], orth);
        if (bounded != J[h])
          f.reduced = true;
        J[h] = bounded;
      }
      double correction = -J.sum();
      J += correction * (correction > 0 ? a.Y : b.Y);
      terms[k].flux += J;
    }
  }
  // Neutral N and O wall recombination. Outgoing atomic mass
  // returns as N2 and O2 with zero net mass, charge and element flux.
  if (f.bc == 4 && wallGamma > 0) {
    for (int h : {6,7}) {
      const double v = wallGamma * sqrt(8.31446261815324 * wall /
                                        (2 * acos(-1.) * molecularWeight[h]));
      J[h] = v * state[i].rho[h-1];
      J[h+3] = -J[h];
      f.speed += v;
    }
    terms[k].flux.head<10>() += J.tail<10>();
  }
  f.qtr = f.bc == 5 ? 0 : -.5 * (a.k[0] + b.k[0]) * D.row(0).dot(f.n);
  f.qv = f.bc == 5 ? 0 : -.5 * (a.k[1] + b.k[1]) * D.row(1).dot(f.n);
  f.qdiff = j < 0 ? wallH.dot(J) : .5 * (a.H + b.H).dot(J);
  f.heat = f.qtr + f.qv + f.qdiff;
  f.f[4] += f.heat - uf.dot(shear);
  if (two)
    terms[k].flux[10] += f.qv + (j < 0 ? wallHv.dot(J) : .5 * (a.Hv + b.Hv).dot(J));
  double alpha =
      max({4 * mu / (3 * rho), (a.k[0] + a.k[1]) / (rho * a.cv),
           (b.k[0] + b.k[1]) / (rho * b.cv), a.D.maxCoeff(), b.D.maxCoeff()});
  if (modeDiffusion && f.bc!=5) {
    // A cold cell can have a small mode heat capacity next to a hot
    // shock. Use the same face conductivity as qv, with the smaller
    // volumetric capacity, to bound both one-sided diffusion speeds.
    double kv = .5*(a.k[1]+b.k[1]);
    alpha = max(alpha, kv/min(a.modeCapacity,b.modeCapacity));
  }
  f.speed += 2 * alpha / dx.norm();
}
} // namespace hyperflow
