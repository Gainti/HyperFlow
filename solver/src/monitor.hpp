#pragma once
// Relative budgets are normalized by half the unsigned throughput.
struct Monitor {
  ofstream out{"monitor.csv"};
  Monitor() {
    out.precision(17);
    out << "step,mass_relative,energy_relative,heat_W,peak_W_m2,force_x_N,peak_"
           "ne,min_rho,min_pressure";
    for (int j = 0; j < 11; j++)
      out << ",extra_R" << j;
    out << "\n";
  }
  void write(int step, const vector<Face> &faces, const Mat &W, int owned,
             Q budget, double ne, const Matrix<double, 11, 1> &extra) {
    double mass = 0, energy = 0, heat = 0, peak = 0, force = 0;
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
    out << "\n";
  }
};
