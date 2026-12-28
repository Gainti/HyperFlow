#include "flow/driver/system.hpp"
#include "time/implicit/sweep.hpp"
#include "time/explicit/update.hpp"
#include <iostream>

namespace hyperflow {
void FlowSystem::advance(Mat &trial, Mat &delta, bool implicit, bool localStep,
                         bool physical, double relaxation, double cfl, double &dt,
                         int &retries, int &fallback, int &traceFallback,
                         double &minCfl, double &maxCfl) {
#ifndef AIR_FLOW
  (void)physical;
  (void)fallback;
  (void)traceFallback;
  (void)minCfl;
  (void)maxCfl;
#endif
  if (implicit) {
#ifdef AIR_FLOW
    if (air)
      air->implicitSweep(delta, U, R, C, adj, faces, spec, cfl, owned);
    else
#endif
      sweep(delta, R, W, adj, faces, spec, cfl, owned);
    // Apply one common damping to the full conservative correction,
    // including the local positivity fallback, without changing R.
    dt = relaxation;
  }
  if (localStep) dt = 1;
#ifdef AIR_FLOW
  if (implicit && air) {
    if (air->coldCfl) maxCfl=0;
    // A coupled Newton step can point out of the positive cone even
    // at arbitrarily small damping when a trace species is absent.
    for (int i = 0; i < owned; i++) {
      double localCfl = air->cellCfl(i,U(i,0),cfl);
      minCfl = min(minCfl,localCfl);
      maxCfl = max(maxCfl,localCfl);
      air->stats[i].alpha = 1;
      if ((air->state[i].rho + air->correction[i]).minCoeff() < 0) {
        // Diagnostic only. Count cells where a negative prediction
        // involves a species with current mass fraction below 1e-12.
        for (int j=0; j<air->heavy; ++j) {
          double rho = air->state[i].rho[j];
          if (rho<1.e-12*U(i,0) && rho+air->correction[i][j]<0) {
            ++air->stats[i].trace;
            ++traceFallback;
            break;
          }
        }
        double factor = -min(localCfl, 1.) / spec[i];
        air->correction[i] = factor * air->residual[i];
        delta.row(i) = factor * R.row(i);
        // BDF history can point out of the positive cone for vanishing
        // upstream species. Dampen the whole local correction, never
        // clip a partial density or alter the conservative residual.
        // The next sweep still tests every equation in this cell.
        if (physical) {
          double scale = 1.;
          for (int j = 0; j < 5; ++j) {
            const double change = air->correction[i][j];
            if (change < -air->state[i].rho[j])
              scale = min(scale, .5 * air->state[i].rho[j] / -change);
          }
          air->stats[i].alpha = scale;
          air->correction[i] *= scale;
          delta.row(i) *= scale;
        }
        ++air->stats[i].fallback;
        fallback++;
      }
    }
  }
#endif
  for (;;) {
    trial = U;
    int bad = -1;
#pragma omp parallel for if (localStep && N > 512) reduction(+:retries) reduction(max:bad)
    for (int i = 0; i < owned; i++) {
      if (localStep) {
        // Each cell damps its own update, leaving the steady residual unchanged.
        double factor = P(1) / spec[i];
        int cuts = 0;
        for (;;) {
          trial.row(i) = U.row(i) - factor * R.row(i);
#ifdef AIR_FLOW
          if (air ? air->advance(i, factor, trial) : valid(primitive(trial.row(i))))
#else
          if (valid(primitive(trial.row(i))))
#endif
            break;
          if (++cuts > 20) { bad = i; break; }
          factor *= .5;
        }
        retries += cuts;
        continue;
      }
      if (implicit)
        trial.row(i) += dt * delta.row(i);
      else
        explicitUpdate(trial, i, dt, C(i, 3), R);
#ifdef AIR_FLOW
      if (air) {
        if (!air->advance(i, implicit ? dt : dt / C(i, 3), trial)) {
          bad = i;
        }
        continue;
      }
#endif
      if (!valid(primitive(trial.row(i)))) {
        bad = i;
      }
    }
    check(!localStep || bad < 0, "local positivity");
    if (minimum(bad < 0 ? 1. : 0.))
      break;
    if (++retries > 20) {
#ifdef AIR_FLOW
      if (air && bad >= 0)
        cerr << "partial " << air->state[bad].rho.transpose() << " residual "
             << air->residual[bad].transpose() << endl;
#endif
      if (bad >= 0) {
        cerr << ids(bad) << " " << U.row(bad) << endl;
      }
      throw runtime_error("positivity");
    }
    dt *= 0.5;
  }
#ifdef AIR_FLOW
  if (air) {
    if (implicit)
      for (int i = 0; i < owned; ++i) air->stats[i].alpha *= dt;
    air->state.swap(air->next);
  }
#endif
}
} // namespace hyperflow
