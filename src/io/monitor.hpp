#pragma once
#include "mesh/face.hpp"
#include <fstream>
#include <deque>
#ifdef DISTRIBUTED
#include <mpi.h>
#endif

namespace hyperflow {
// Relative budgets are normalized by half the unsigned throughput.
struct Monitor {
  double mass, energy, heat, peak, force, electrons;
  ofstream out{"monitor.csv"};
  Monitor() {
    out.precision(17);
    out << "step,mass_relative,energy_relative,heat_W,peak_W_m2,force_x_N,peak_"
           "ne,min_rho,min_pressure";
    for (int j = 0; j < 11; j++)
      out << ",extra_R" << j;
#ifdef DISTRIBUTED
    out << ",mass_throughput,energy_throughput";
#endif
    out << "\n";
  }
  void write(int step, const vector<Face> &faces, const Mat &W, int owned,
             Q budget, double ne, const Matrix<double, 11, 1> &extra) {
    mass = energy = heat = peak = force = 0;
    electrons = ne;
    for (auto &f : faces)
      if (f.j < 0) {
        mass += abs(f.f[0]) * f.a;
        energy += abs(f.f[4]) * f.a;
        if (f.bc == 4 || f.bc == 5 || f.bc == 3) {
          heat += f.heat * f.a;
          peak = max(peak, abs(f.heat));
          force += f.f[1] * f.a;
        }
      }
    out << step << "," << (mass ? 2 * abs(budget[0]) / mass : 0) << ","
        << (energy ? 2 * abs(budget[4]) / energy : 0) << "," << heat << ","
        << peak << "," << force << "," << ne << ","
        << W.col(0).head(owned).minCoeff() << ","
        << W.col(4).head(owned).minCoeff();
    for (auto x : extra)
      out << "," << x;
#ifdef DISTRIBUTED
    out << "," << mass << "," << energy;
#endif
    out << "\n";
  }
};

// Same debug gates as python/diagnose.py. Each solve or resume starts a
// fresh history. Rank-local CSV values are not used as global criteria.
struct SteadyCheck {
  int window;
  double tolerance;
  VectorXd maxima = VectorXd::Zero(16);
  deque<Vector4d> samples;
  SteadyCheck(int w, double tol) : window(w), tolerance(tol) {}
  bool converged(const Monitor &m, const Q &norms,
                 const Matrix<double, 11, 1> &extra, const Q &budget) {
    Matrix<double, 22, 1> sums;
    sums << norms, extra, budget[0], budget[4], m.mass, m.energy, m.heat, m.force;
    Vector2d peaks(m.peak, m.electrons);
#ifdef DISTRIBUTED
    MPI_Allreduce(MPI_IN_PLACE, sums.data(), sums.size(), MPI_DOUBLE, MPI_SUM, MPI_COMM_WORLD);
    MPI_Allreduce(MPI_IN_PLACE, peaks.data(), peaks.size(), MPI_DOUBLE, MPI_MAX, MPI_COMM_WORLD);
#endif
    check(sums.allFinite() && peaks.allFinite(), "nonfinite steady monitor");
    maxima = maxima.cwiseMax(sums.head<16>());
    samples.emplace_back(sums[20], sums[21], peaks[0], peaks[1]);
    if (samples.size() < size_t(window))
      return false;
    if (samples.size() > size_t(window))
      samples.pop_front();
    for (int j = 0; j < 16; ++j)
      if (sums[j] > tolerance * (maxima[j] > 1.e-14 ? maxima[j] : 1.))
        return false;
    for (int j : {16, 17})
      if (2 * abs(sums[j]) > 1.e-5 * sums[j+2])
        return false;
    Vector4d lo = samples.front(), hi = lo;
    for (const auto &sample : samples) {
      lo = lo.cwiseMin(sample);
      hi = hi.cwiseMax(sample);
    }
    for (int j = 0; j < 4; ++j)
      if (hi[j] - lo[j] > 1.e-4 * max({abs(hi[j]), abs(lo[j]), 1.e-14}))
        return false;
    return true;
  }
};
} // namespace hyperflow
