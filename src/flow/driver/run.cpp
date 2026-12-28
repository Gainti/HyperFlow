#include <omp.h>
#include <H5Cpp.h>
#include <chrono>
#include <csignal>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <vector>
#include "flow/driver/run.hpp"
#include "mesh/topology.hpp"
#include "io/monitor.hpp"
#include "io/output.hpp"
#include "parallel/halo.hpp"
#include "numerics/reconstruction/gradient.hpp"
#include "numerics/flux/riemann.hpp"
#include "numerics/flux/viscous.hpp"
#include "time/implicit/sweep.hpp"
using namespace hyperflow;
using namespace std;
using namespace Eigen;
using namespace H5;
#ifdef AIR_FLOW
#include "air_flow.hpp"
#endif

namespace hyperflow {
volatile sig_atomic_t halt = 0;
int run(int argc, char **argv) {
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
  check(((P.size() >= 12 && P.size() <= 15) || P.size()==17) && ids.rows() == N &&
            P(1) > 0 && P(1) <= (P(7)==1 ? 10000 : P(7)==3 ? 10 : 1) &&
            (P.size() == 12 || !P(12) || (P(7) == 1 && P(12) > 0 && floor(P(12)) == P(12))) &&
            (P.size() < 15 || (P(7)==1 && (P(14)==1 || (P.size()==17 && P(14)==0)))) &&
            (P.size()!=17 || (P(15)>0 && P(15)<=P(1) &&
                              (P(16)==0 || (P(16)==1 && P(14)==1)))) &&
            (P.size() < 14 || !P(13) || (P(7) && P(13) >= 2 && P(13) <= 2147483647 && floor(P(13)) == P(13))) &&
            P(5) >= 0 && floor(P(5)) == P(5),
        "input");
  int owned = N;
#ifdef DISTRIBUTED
  owned = int(readData(h, "owned", 1)(0));
  halo.setup(h, F, owned);
  check(owned > 0 && owned <= N, "invalid MPI partition");
#endif
  auto [faces, adj] = topology(C, F, owned);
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
#ifdef DISTRIBUTED
    check(readData(h, "air", 1)(0) == 5, "MPI supports Air-5 only");
#endif
    air = make_unique<AirFlow>(h, W, U, far, faces.size());
  }
#else
  check(!h.nameExists("air"), "rebuild with AIR_PROBE");
#endif
  int step = 0;
  double time = 0;
  bool backoff = P.size() >= 15 && P(14);
  const bool adaptive = P.size()==17 && P(16);
  double lastMassNorm = 0;
  const double relaxation = h.nameExists("sgs_relaxation") ?
      readData(h,"sgs_relaxation",1)(0) : 1.;
  check(relaxation>0 && relaxation<=1 && (relaxation==1 || P(7)==1), "SGS relaxation");
  Mat finish;
  if (h.nameExists("cfl_finish")) {
    finish = readData(h,"cfl_finish",1);
    check(P(7)==1 && finish.size()==2 && finish(0)>0 && finish(1)>0 &&
          finish(1)<P(1), "CFL finishing stage");
  }
  double cflCap = P(1);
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
    if (backoff) {
      Mat control = readData(ck, "cfl_cap", 1);
      check(control.size()==1+int(adaptive) && control.allFinite(), "CFL state");
      cflCap = control(0);
      if (adaptive) lastMassNorm = control(1);
      check(cflCap > 0 && cflCap <= P(1), "CFL checkpoint");
    }
  }
  auto checkpoint = [&](const string &snapshot = "") {
    saveCheckpoint(snapshot, hash, ids, U, owned, step, time, backoff, adaptive,
                   cflCap, lastMassNorm, [&](H5File &out) {
#ifdef AIR_FLOW
      if (air) air->write(out, owned);
#else
      (void)out;
#endif
    });
  };
  signal(SIGTERM, [](int) { halt = 1; });
  signal(SIGINT, [](int) { halt = 1; });
  Monitor monitor;
  SteadyCheck steady(P.size() >= 14 ? int(P(13)) : 0);
  ofstream log("history.csv");
  log.precision(17);
  log << "step,time,dt,retries,rho,mx,my,mz,E,mass_out,energy_out,block_"
         "fallback_cells,reduced_"
         "faces,cfl,trace_fallback_cells,min_sgs_cfl,peak_sgs_cfl\n";
  VectorXd spec(N);
  auto ls = stencils(C, faces);
  vector<Grad> raw(N, Grad::Zero()), slope = raw;
  Mat delta(N, 5);
  const bool bdf = P(7)==3;
  bool implicit = P(7)==1 || bdf, localStep = P(7)==2;
  check(!bdf || (P.size()==12 && P(4)>0 && !P(3) && P(0)>0), "BDF2 input");
#ifdef DISTRIBUTED
  check(!bdf, "BDF2 requires serial flow");
#endif
  const double physicalDt = bdf ? P(4)/P(0) : 0.;
  Mat current, previous;
  // Negative counters are steady LU-SGS initialization, not physical time.
  const int warmup = bdf && h.nameExists("warmup_steps")
                         ? int(readData(h,"warmup_steps",1)(0)) : 0;
  if (bdf) step = -warmup;
  int inner = 0, stepFallback = 0, stepRetries = 0;
  ofstream innerLog;
  if (bdf) {
    innerLog.open("inner.csv");
    innerLog.precision(17);
    innerLog << "step,iterations,defect,cell\n";
  }
#ifdef AIR_FLOW
  vector<AirFlow::S> species, oldSpecies;
#endif
  check(bdf || !(implicit || localStep) || !P(4), "pseudo-time is not physical time");
  auto start = chrono::steady_clock::now();
  const int outputInterval = h.nameExists("output_interval")
      ? int(readData(h,"output_interval",1)(0)) : 0;
  // Use the absolute checkpoint step to avoid repeating startup on restart.
  const int startup = h.nameExists("first_order_steps")
      ? int(readData(h,"first_order_steps",1)(0)) : 0;
  int first = step;
  while (step < P(0) && minimum(halt ? 0. : 1.) && (!P(4) || time < P(4))) {
    const bool secondOrder = P(6) && (!startup || step >= startup);
#ifdef DISTRIBUTED
    auto local = [&](int k) {
      auto &f = faces[k];
      return f.i < owned ? f.i : f.j;
    };
    auto ghost = [&](int k) {
      auto &f = faces[k];
      return f.i < owned ? f.j : f.i;
    };
    // Transfer the recovered thermodynamic state once, before property and
    // gradient evaluation. No inversion or chemistry solve on halo cells.
    int stateWidth = 5;
#ifdef AIR_FLOW
    if (air) stateWidth += 10;
#endif
    halo.exchange(
        stateWidth,
        [&](int k, double *b) {
          int i = local(k);
          Map<Q> q(b);
          q = U.row(i);
#ifdef AIR_FLOW
          if (air) {
            const auto &a = air->state[i];
            Map<Q>(b + 5) = a.rho.head<5>();
            b[10] = a.rho[10];
            b[11] = a.T;
            b[12] = a.Tv;
            b[13] = a.p;
            b[14] = a.sound;
          }
#endif
        },
        [&](int k, double *b) {
          int j = ghost(k);
          U.row(j) = Map<Q>(b);
#ifdef AIR_FLOW
          if (air) {
            auto &a = air->state[j];
            a.rho.head<5>() = Map<Q>(b + 5);
            a.rho[10] = b[10];
            a.T = b[11];
            a.Tv = b[12];
            a.p = b[13];
            a.sound = b[14];
          }
#endif
        });
#endif
#ifdef AIR_FLOW
    if (air)
      air->prepare(W, U, owned);
    else
#endif
      for (int i = 0; i < N; i++) {
        W.row(i) = primitive(U.row(i));
        check(valid(W.row(i)), "state");
      }
    bool gradientsNeeded = secondOrder || P(8) || P(9);
#ifdef AIR_FLOW
    if (air && air->transport) {
      gradientsNeeded = true;
      for (int i = 0; i < owned; i++)
        air->gradientsAt(i, ls[i]);
    }
#endif
#ifdef AIR_FLOW
    if (air && secondOrder)
      air->reconstructAir(W, C, ls, adj, faces, owned);
#endif
    if (gradientsNeeded) {
#pragma omp parallel for if (N > 512)
      for (int i = 0; i < owned; i++)
        reconstruct(i, W, C, ls[i], adj[i], faces, raw[i], slope[i]);
#ifdef DISTRIBUTED
      int width = 30;
#ifdef AIR_FLOW
      using TransportGrad = Matrix<double, 7, 3>;
      if (air && secondOrder) width += 30;
      if (air && air->transport) width += 21;
#endif
      halo.exchange(
          width,
          [&](int k, double *b) {
            int i = local(k);
            Map<Grad> a(b), d(b + 15);
            a = raw[i];
            d = slope[i];
#ifdef AIR_FLOW
            if (air && secondOrder) {
              Map<Grad>(b + 30) = air->speciesSlope[i];
              Map<Grad>(b + 45) = air->thermalSlope[i];
            }
            if (air && air->transport)
              Map<TransportGrad>(b + width - 21) = air->gradients[i];
#endif
          },
          [&](int k, double *b) {
            int j = ghost(k);
            raw[j] = Map<Grad>(b);
            slope[j] = Map<Grad>(b + 15);
#ifdef AIR_FLOW
            if (air && secondOrder) {
              air->speciesSlope[j] = Map<Grad>(b + 30);
              air->thermalSlope[j] = Map<Grad>(b + 45);
            }
            if (air && air->transport)
              air->gradients[j] = Map<TransportGrad>(b + width - 21);
#endif
          }, Halo::Direction::Gradients);
#endif
    }
    exception_ptr faceError;
#pragma omp parallel for if (N > 512)
    for (auto &f : faces) {
      f.reduced = false;
      if (f.i >= owned)
        continue;
      auto value = [&](int i) -> Q {
        Q w = W.row(i);
        if (secondOrder)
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
    int fluxWidth = 6;
#ifdef AIR_FLOW
    if (air) fluxWidth += 7;
#endif
    halo.exchange(
        fluxWidth,
        [&](int k, double *b) {
          Map<Q> q(b);
          q = faces[k].f;
          b[5] = faces[k].speed;
#ifdef AIR_FLOW
          if (air) {
            Map<Q>(b + 6) = air->terms[k].flux.head<5>();
            b[11] = air->terms[k].flux[10];
            b[12] = air->terms[k].speed;
          }
#endif
        },
        [&](int k, double *b) {
          faces[k].f = Map<Q>(b);
          faces[k].speed = b[5];
#ifdef AIR_FLOW
          if (air) {
            air->terms[k].flux.head<5>() = Map<Q>(b + 6);
            air->terms[k].flux[10] = b[11];
            air->terms[k].speed = b[12];
          }
#endif
        }, Halo::Direction::Fluxes);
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
      for (int i = 0; i < owned; i++) {
        ne = max(ne, air->state[i].ne);
        extra += air->residual[i].cwiseAbs();
      }
#endif
    // Freeze both physical levels throughout each nonlinear solve. The first
    // backward Euler step has O(dt^2) starting error, sufficient for BDF2.
    bool accepted = false;
    const bool physical = bdf && step >= 0;
    if (physical) {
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
                          R.row(i).segment<3>(1).cwiseAbs().maxCoeff()/sqrt(rho*energy)});
#ifdef AIR_FLOW
        if (air) {
          auto &r = air->residual[i];
          r += rate * (alpha*(air->state[i].rho-species[i])
                       -.5*(species[i]-oldSpecies[i]));
          err = max({err, r.head<5>().cwiseAbs().maxCoeff()/rho, abs(r[10])/energy});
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
    }
    if (!physical || accepted) monitor.write(step + 1, faces, W, owned, budget, ne, extra);
    // Absolute step count keeps the same CFL schedule across restarts.
    double cfl = P(1);
    if (P.size() >= 13 && step < P(12))
      cfl *= pow(P.size()==17 ? P(15)/P(1) : 0.1, 1. - step / P(12));
    // During initialization use the same decade ramp as cfl_ramp_steps.
    if (step<0 && step+warmup<150)
      cfl *= pow(0.1, 1. - (step+warmup)/150.);
    // Absolute step includes the entire fast start across checkpoint restarts.
    if (finish.size() && step>=finish(0)) cfl = finish(1);
    cfl = min(cfl, cflCap);
    double dt = (implicit || localStep) ? 1. : minimum(
        cfl *
        (C.col(3).head(owned).array() / spec.head(owned).array()).minCoeff());
    if (P(4))
      dt = min(dt, P(4) - time);
    double minCfl = cfl, maxCfl = cfl;
    int fallback = 0, traceFallback = 0, retries = 0;
    if (!accepted) {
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
          if ((air->state[i].rho + air->correction[i]).minCoeff() < 0) {
            // Diagnostic only. Count cells where a negative prediction
            // involves a species with current mass fraction below 1e-12.
            for (int j=0; j<air->heavy; ++j) {
              double rho = air->state[i].rho[j];
              if (rho<1.e-12*U(i,0) && rho+air->correction[i][j]<0) {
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
              air->correction[i] *= scale;
              delta.row(i) *= scale;
            }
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
      // All ranks use the same positivity decision. Keep a conservative cap
      // after a retry so that ramp-up cannot immediately repeat the overshoot.
      if (backoff && retries)
        cflCap = min(cflCap, max(adaptive ? 1.e-6 : P(1)*1.e-4, cfl*dt/relaxation));
      U.swap(trial);
      if (physical) {
        stepFallback += fallback;
        stepRetries += retries;
        ++inner;
        continue;
      }
    } else {
      inner = 0;
      fallback = stepFallback;
      retries = stepRetries;
      stepFallback = stepRetries = 0;
      dt = physicalDt;
      time = step+1 == P(0) ? P(4) : (step+1)*dt;
    }
    step++;
    if (!implicit && !localStep)
      time += dt;
    log << step << "," << time << "," << dt << "," << retries;
    Q norms;
    for (int j = 0; j < 5; j++) {
      norms[j] = R.col(j).head(owned).lpNorm<1>();
      log << "," << norms[j];
    }
    // Check successive 20-step samples globally. Only adjust the next
    // sweep, leaving conservative residuals and convergence gates intact.
    if (adaptive && step%20==0) {
      double massNorm = norms[0];
#ifdef DISTRIBUTED
      MPI_Allreduce(MPI_IN_PLACE, &massNorm, 1, MPI_DOUBLE, MPI_SUM, MPI_COMM_WORLD);
#endif
      if (!retries && lastMassNorm>0) {
        if (massNorm>1.5*lastMassNorm)
          cflCap = max(1.e-6, .5*cfl);
        else if (massNorm<lastMassNorm)
          cflCap = min(P(1), 1.2*cflCap);
      }
      lastMassNorm = massNorm;
    }
    log << "," << budget[0] << "," << budget[4] << "," << fallback << ","
        << count_if(faces.begin(), faces.end(),
                    [](const Face &f) { return f.reduced; }) << "," << cfl << "," << traceFallback << "," << minCfl << "," << maxCfl
        << "\n";
    if (outputInterval > 0 && step > 0 && step < P(0) && step % outputInterval == 0) {
      string base = "hf_snapshot_" + to_string(step);
      writeWall(faces, W, base + ".csv");
      checkpoint(base + ".h5");
    }
    if (startup && step % 5 == 0) { log.flush(); monitor.out.flush(); }
    if (P(5) > 0 && step % int(P(5)) == 0) {
      log.flush();
      monitor.out.flush();
      if (step>=0) { checkpoint(); if (startup) writeWall(faces, W); }
    }
    if (steady.window && (!startup || step > startup) && steady.converged(monitor, norms, extra, budget) && step > P(12)) {
      cout << "steady criteria met at step " << step << "\n";
      break;
    }
  }
  if (!P(5) || step % int(P(5)) || step == first)
    checkpoint();
  writeWall(faces, W);
  cout << step - first << " steps "
       << chrono::duration<double>(chrono::steady_clock::now() - start).count()
       << " s\n";
  return 0;
}
} // namespace hyperflow
