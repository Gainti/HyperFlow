#include <Eigen/Dense>
#include <omp.h>
#include <H5Cpp.h>
#include <chrono>
#include <csignal>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <vector>
using namespace Eigen;
using namespace H5;
using namespace std;
using Mat = Matrix<double, Dynamic, Dynamic, RowMajor>;
using V = Vector3d;
using Q = Matrix<double, 5, 1>;
constexpr double g = 1.4;
volatile sig_atomic_t halt = 0;
void check(bool x, const string &s) {
  if (!x)
    throw runtime_error(s);
}
Mat readData(H5File &h, string key, int cols) {
  auto d = h.openDataSet(key);
  auto s = d.getSpace();
  hsize_t n[2] = {0, 1};
  check(s.getSimpleExtentNdims() <= 2, key);
  s.getSimpleExtentDims(n);
  check(s.getSimpleExtentNdims() > 0 && n[0] && n[1] == unsigned(cols), key);
  Mat x(n[0], cols);
  d.read(x.data(), PredType::NATIVE_DOUBLE);
  check(x.allFinite(), key);
  return x;
}
void save(H5File &h, string key, const Mat &x) {
  hsize_t dims[] = {size_t(x.rows()), size_t(x.cols())};
  h.createDataSet(key, PredType::IEEE_F64LE, DataSpace(2, dims))
      .write(x.data(), PredType::NATIVE_DOUBLE);
}
Q conserved(Q w) {
  w.segment<3>(1) *= w[0];
  w[4] = w[4] / (g - 1) + 0.5 * w.segment<3>(1).squaredNorm() / w[0];
  return w;
}
Q primitive(Q u) {
  u.segment<3>(1) /= u[0];
  u[4] = (g - 1) * (u[4] - 0.5 * u[0] * u.segment<3>(1).squaredNorm());
  return u;
}
bool valid(Q w) { return w.allFinite() && w[0] > 0 && w[4] > 0; }
Q flux(Q u, double p, double v, V n) {
  Q f = v * u;
  f.segment<3>(1) += p * n;
  f[4] += v * p;
  return f;
}
struct Face {
  int i, j, bc;
  V x, n;
  double a, speed = 0, heat = 0, qtr = 0, qv = 0, qdiff = 0;
  bool reduced = false;
  Q f = Q::Zero();
};
void riemann(Face &f, Q l, Q r, bool contact) {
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
#include "monitor.hpp"
#include "numerics.hpp"
#include "parallel.hpp"
#ifdef AIR_FLOW
#include "air_flow.hpp"
#endif
int main(int argc, char **argv) try {
#ifdef DISTRIBUTED
  Halo halo(argc, argv);
#endif
  Exception::dontPrint();
  check(argc == 2, "usage: flow input.h5");
  H5File h(argv[1], H5F_ACC_RDONLY);
  check(readData(h, "schema", 1)(0) == 1, "schema");
  Mat C = readData(h, "cells", 5), F = readData(h, "faces", 11),
      P = readData(h, "params", 1);
  Mat ids = readData(h, "cell_id", 1), hash = readData(h, "digest", 1);
  int N = C.rows();
  check(P.size() == 12 && ids.rows() == N && P(1) > 0 && P(1) <= 1 &&
            P(5) >= 0 && floor(P(5)) == P(5),
        "input");
  int owned = N;
#ifdef DISTRIBUTED
  owned = int(readData(h, "owned", 1)(0));
  halo.setup(h);
  check(owned > 0 && owned <= N && !P(7), "MPI supports explicit only");
#endif
  vector<Face> faces;
  vector<vector<int>> adj(N);
  Mat closure = Mat::Zero(N, 3);
  VectorXd areas = VectorXd::Zero(N);
  for (int k = 0; k < F.rows(); k++) {
    Face f{int(F(k, 0)),        int(F(k, 1)),        int(F(k, 2)),
           F.block<1, 3>(k, 3), F.block<1, 3>(k, 6), F(k, 9)};
    check(f.bc >= 0 && f.bc <= 7 && (f.bc == 0) == (f.j >= 0) &&
              (f.a == 0) == (f.bc == 6),
          "boundary");
    check(f.i >= 0 && f.i < N && f.j >= -1 && f.j < N && f.i != f.j &&
              abs(f.n.norm() - 1) < 1e-10 && f.a >= 0,
          "face");
    for (int i : {f.i, f.j})
      if (i >= 0) {
        adj[i].push_back(k);
        areas[i] += f.a;
        closure.row(i) += (i == f.i ? 1 : -1) * f.a * f.n.transpose();
      }
    faces.push_back(f);
  }
  closure.col(1) -= C.col(4);
  for (int i = 0; i < owned; i++)
    check(C(i, 3) > 0 && areas[i] > 0 &&
              closure.row(i).norm() < 1e-10 * areas[i],
          "cell closure");
  if (P(0) < 0)
    return 0;
  Q far = readData(h, "far", 5).row(0);
  Mat W = readData(h, "initial", 5), U(N, 5), R(N, 5), trial(N, 5);
  check(W.rows() == N && valid(far), "initial");
  for (int i = 0; i < N; i++) {
    check(valid(W.row(i)), "state");
    U.row(i) = conserved(W.row(i));
  }
#ifdef AIR_FLOW
  unique_ptr<AirFlow> air;
  if (h.nameExists("air")) {
    check(!P(2) && !P(8) && !P(9),
          "mixtures require HLLE and library transport");
    air = make_unique<AirFlow>(h, W, U, far, faces.size());
  }
#else
  check(!h.nameExists("air"), "rebuild with AIR_PROBE");
#endif
  int step = 0;
  double time = 0;
  if (P(3)) {
    H5File ck("start.h5", H5F_ACC_RDONLY);
    check(readData(ck, "digest", 1) == hash &&
              readData(ck, "cell_id", 1) == ids,
          "restart mismatch");
    U = readData(ck, "U", 5);
    check(U.rows() == N, "restart size");
#ifdef AIR_FLOW
    if (air)
      air->restore(ck, U);
#endif
    Mat state = readData(ck, "state", 1);
    check(state.size() == 2, "restart state");
    step = state(0);
    time = state(1);
  }
  auto checkpoint = [&]() {
    Mat state(2, 1);
    state << step, time;
    {
      H5File out("new.h5", H5F_ACC_TRUNC);
      save(out, "digest", hash);
      save(out, "cell_id", ids);
      save(out, "state", state);
      save(out, "U", U);
#ifdef AIR_FLOW
      if (air)
        air->write(out);
#endif
    }
    {
      H5File test("new.h5", H5F_ACC_RDONLY);
      check(readData(test, "U", 5) == U, "checkpoint");
    }
    if (filesystem::exists("latest.h5"))
      filesystem::rename("latest.h5", "previous.h5");
    filesystem::rename("new.h5", "latest.h5");
  };
  signal(SIGTERM, [](int) { halt = 1; });
  signal(SIGINT, [](int) { halt = 1; });
  Monitor monitor;
  ofstream log("history.csv");
  log.precision(17);
  log << "step,time,dt,retries,rho,mx,my,mz,E,mass_out,energy_out,block_"
         "fallback_cells,reduced_"
         "faces\n";
  VectorXd spec(N);
  auto ls = stencils(C, faces);
  vector<Grad> raw(N, Grad::Zero()), slope = raw;
  Mat delta(N, 5);
  bool implicit = P(7)==1, localStep = P(7)==2;
  check(!(implicit || localStep) || !P(4), "pseudo-time is not physical time");
  auto start = chrono::steady_clock::now();
  int first = step;
  while (step < P(0) && minimum(halt ? 0. : 1.) && (!P(4) || time < P(4))) {
#ifdef AIR_FLOW
    if (air)
      air->prepare(W, U);
    else
#endif
      for (int i = 0; i < N; i++) {
        W.row(i) = primitive(U.row(i));
        check(valid(W.row(i)), "state");
      }
#ifdef DISTRIBUTED
    auto local = [&](int k) {
      auto &f = faces[k];
      return f.i < owned ? f.i : f.j;
    };
    auto ghost = [&](int k) {
      auto &f = faces[k];
      return f.i < owned ? f.j : f.i;
    };
    halo.exchange(
        5,
        [&](int k, double *b) {
          Map<Q> q(b);
          q = W.row(local(k));
        },
        [&](int k, double *b) { W.row(ghost(k)) = Map<Q>(b); });
#endif
    bool gradientsNeeded = P(6) || P(8) || P(9);
#ifdef AIR_FLOW
    if (air && air->transport) {
      gradientsNeeded = true;
      for (int i = 0; i < N; i++)
        air->gradientsAt(i, ls[i]);
    }
#endif
    if (gradientsNeeded) {
#pragma omp parallel for if (N > 512)
      for (int i = 0; i < owned; i++)
        reconstruct(i, W, C, ls[i], adj[i], faces, raw[i], slope[i]);
#ifdef DISTRIBUTED
      halo.exchange(
          30,
          [&](int k, double *b) {
            Map<Grad> a(b), d(b + 15);
            a = raw[local(k)];
            d = slope[local(k)];
          },
          [&](int k, double *b) {
            raw[ghost(k)] = Map<Grad>(b);
            slope[ghost(k)] = Map<Grad>(b + 15);
          });
#endif
    }
    exception_ptr faceError;
#ifdef AIR_FLOW
    if (air && P(6))
      air->reconstructAir(W, C, ls, adj, faces);
#endif
#pragma omp parallel for if (N > 512)
    for (auto &f : faces) {
      f.reduced = false;
      if (f.i >= owned)
        continue;
      auto value = [&](int i) -> Q {
        Q w = W.row(i);
        if (P(6))
          w += slope[i] * (f.x - C.block<1, 3>(i, 0).transpose());
        return w;
      };
      Q l = value(f.i), r = l;
      if (f.j >= 0)
        r = value(f.j);
      else if (f.bc == 1 || f.bc == 7)
        r = far;
      else if (f.bc != 2)
        r.segment<3>(1) -= 2 * f.n.dot(l.segment<3>(1)) * f.n;
#ifdef AIR_FLOW
      if (air) {
        try {
          air->face(f, &f - faces.data(), l, r, U, C);
          if (air->transport)
            air->diffuse(f, &f - faces.data(), C, W, raw, P(10));
        } catch (...) {
#pragma omp critical
          { faceError = current_exception(); }
        }
        continue;
      }
#endif
      riemann(f, l, r, P(2));
      if (P(8) || P(9))
        viscous(f, W, C, raw, P(8), P(9), P(10), P(11));
    }
    if (faceError) rethrow_exception(faceError);
#ifdef DISTRIBUTED
    halo.exchange(
        6,
        [&](int k, double *b) {
          Map<Q> q(b);
          q = faces[k].f;
          b[5] = faces[k].speed;
        },
        [&](int k, double *b) {
          if (faces[k].i >= owned) {
            faces[k].f = Map<Q>(b);
            faces[k].speed = b[5];
          }
        });
#endif
    Q budget = Q::Zero();
    for (auto &f : faces)
      if (f.j < 0)
        budget += f.a * f.f;
#pragma omp parallel for if (N > 512)
    for (int i = 0; i < owned; i++) {
      Q res = Q::Zero();
      spec[i] = 0;
      for (int k : adj[i]) {
        auto &f = faces[k];
        res += (i == f.i ? 1 : -1) * f.a * f.f;
        spec[i] += f.a * f.speed;
      }
#ifdef AIR_FLOW
      if (air)
        air->assemble(i, adj[i], faces, C(i, 3));
#endif
      double hoop = 0;
      double mu = P(8);
#ifdef AIR_FLOW
      if (air && air->transport)
        mu = air->tr[i].mu;
#endif
      if (C(i, 4) > 0)
        hoop =
            2 * mu / 3 * (2 * W(i, 2) / C(i, 1) - raw[i](1, 0) - raw[i](2, 1));
      res[2] -= (W(i, 4) - hoop) * C(i, 4);
      R.row(i) = res;
    }
    double ne = 0;
    Matrix<double, 11, 1> extra = Matrix<double, 11, 1>::Zero();
#ifdef AIR_FLOW
    if (air)
      for (int i = 0; i < N; i++) {
        ne = max(ne, air->state[i].ne);
        extra += air->residual[i].cwiseAbs();
      }
#endif
    monitor.write(step + 1, faces, W, owned, budget, ne, extra);
    double dt = minimum(
        P(1) *
        (C.col(3).head(owned).array() / spec.head(owned).array()).minCoeff());
    if (P(4))
      dt = min(dt, P(4) - time);
    if (implicit) {
#ifdef AIR_FLOW
      if (air)
        air->implicitSweep(delta, U, R, C, adj, faces, spec, P(1));
      else
#endif
        sweep(delta, R, W, adj, faces, spec, P(1));
      dt = 1;
    }
    if (localStep) dt = 1;
    int fallback = 0;
#ifdef AIR_FLOW
    if (implicit && air) {
      // A coupled Newton step can point out of the positive cone even
      // at arbitrarily small damping when a trace species is absent.
      for (int i = 0; i < N; i++) {
        if ((air->state[i].rho + air->correction[i]).minCoeff() < 0) {
          double factor = -P(1) / spec[i];
          air->correction[i] = factor * air->residual[i];
          delta.row(i) = factor * R.row(i);
          fallback++;
        }
      }
    }
#endif
    int retries = 0;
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
          trial.row(i) -= dt / C(i, 3) * R.row(i);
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
    if (air)
      air->state.swap(air->next);
#endif
    U.swap(trial);
    step++;
    if (!implicit && !localStep)
      time += dt;
    log << step << "," << time << "," << dt << "," << retries;
    for (int j = 0; j < 5; j++)
      log << "," << R.col(j).head(owned).lpNorm<1>();
    log << "," << budget[0] << "," << budget[4] << "," << fallback << ","
        << count_if(faces.begin(), faces.end(),
                    [](const Face &f) { return f.reduced; })
        << "\n";
    if (P(5) > 0 && step % int(P(5)) == 0) {
      log.flush();
      monitor.out.flush();
      checkpoint();
    }
  }
  if (!P(5) || step % int(P(5)) || step == first)
    checkpoint();
  ofstream wall("wall.csv");
  wall.precision(17);
  wall << "face,area,q_total_W_m2,normal_momentum_Pa,q_tr,q_v,q_diff,p_cell_Pa,"
          "x,y,z\n";
  for (size_t k = 0; k < faces.size(); k++) {
    auto &f = faces[k];
    if (f.bc == 4 || f.bc == 5)
      wall << k << "," << f.a << "," << f.heat << ","
           << f.f.segment<3>(1).dot(f.n) << "," << f.qtr << "," << f.qv << ","
           << f.qdiff << "," << W(f.i, 4) << "," << f.x[0] << "," << f.x[1]
           << "," << f.x[2] << "\n";
  }
  cout << step - first << " steps "
       << chrono::duration<double>(chrono::steady_clock::now() - start).count()
       << " s\n";
  return 0;
} catch (Exception &e) {
  cerr << e.getDetailMsg() << endl;
  return 2;
} catch (exception &e) {
  cerr << e.what() << endl;
  return 1;
}
