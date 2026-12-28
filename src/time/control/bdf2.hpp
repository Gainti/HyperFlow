#pragma once
#include "core/types.hpp"
#include <fstream>

namespace hyperflow {
struct PhysicalLevels {
  Mat current, previous;
  using Species = Matrix<double, 11, 1>;
  vector<Species> species, oldSpecies;

  // The caller supplies the equation-specific extra fields when enabled.
  template<class System>
  bool correct(System &system, int step, int inner, double physicalDt, ofstream &innerLog) {
    auto &U = system.U;
    auto &R = system.R;
    auto &spec = system.spec;
    const auto &C = system.C, &W = system.W, &P = system.P, &ids = system.ids;
    int N = system.N;
#ifdef AIR_FLOW
    auto air = system.air;
#endif
    bool accepted = false;
    // Freeze both physical levels throughout each nonlinear solve. The first
    // backward Euler step has O(dt^2) starting error, sufficient for BDF2.
    if (!inner) {
      previous.swap(current);
      current = U;
      if (!step) previous = current;
#ifdef AIR_FLOW
      if (air) {
        oldSpecies.swap(species);
        species.resize(N);
        for (int i=0; i<N; ++i) species[i] = air->state[i].rho;
        if (!step) oldSpecies = species;
      }
#endif
    }
    const double alpha = step ? 1.5 : 1.;
    double defect = 0;
    int worst = -1;
    Mat spatial = R;
    for (int i=0; i<N; ++i) {
      const double rate = C(i,3)/physicalDt;
      R.row(i) += rate * (alpha*(U.row(i)-current.row(i))
                          -.5*(current.row(i)-previous.row(i)));
      // Normalize by local density, momentum scale sqrt(rho E), energy.
      // Trace species use total density to avoid division by absent species.
      const double rho = current(i,0), energy = max(abs(current(i,4)), W(i,4));
      double err = max({abs(R(i,0))/rho, abs(R(i,4))/energy,
                        R.row(i).template segment<3>(1).cwiseAbs().maxCoeff()/sqrt(rho*energy)});
#ifdef AIR_FLOW
      if (air) {
        auto &r = air->residual[i];
        r += rate * (alpha*(air->state[i].rho-species[i])
                     -.5*(species[i]-oldSpecies[i]));
        err = max({err, r.template head<5>().cwiseAbs().maxCoeff()/rho, abs(r[10])/energy});
      }
#endif
      if (!isfinite(err)) throw runtime_error("nonfinite BDF2 residual");
      if (err/rate > defect) { defect = err/rate; worst = i; }
      // Existing SGS diagonal is spec*(1/CFL+1/2). Add alpha*V/dt
      // without changing any off-diagonal face coupling or physical flux.
      spec[i] += alpha*rate/(1/P(1)+.5);
    }
    accepted = defect <= 1.e-10;
    if (accepted || inner>=400) {
      innerLog << step+1 << ',' << inner << ',' << defect << ','
               << (worst<0 ? -1 : ids(worst)) << endl;
      check(accepted, "BDF2 did not converge, see inner.csv");
      R.swap(spatial); // monitor the spatial residual at the accepted state
    }
    return accepted;
  }
};
} // namespace hyperflow
