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
#include "io/engineering.hpp"
#include "io/output.hpp"
#include "flow/driver/system.hpp"
#include "time/control/cfl.hpp"
#include "time/control/bdf2.hpp"
#include "flow/perfect/state.hpp"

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
  Engineering engineering;
  // Preserve the stopping criterion of pre-option HDF5 inputs.
  double tolerance = h.nameExists("residual_tolerance")
      ? readData(h,"residual_tolerance",1)(0) : 1.e-6;
  check(tolerance > 0 && tolerance < 1, "residual_tolerance");
  SteadyCheck steady(P.size() >= 14 ? int(P(13)) : 0, tolerance);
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
  PhysicalLevels levels;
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
  check(bdf || !(implicit || localStep) || !P(4), "pseudo-time is not physical time");
  auto start = chrono::steady_clock::now();
  const int outputInterval = h.nameExists("output_interval")
      ? int(readData(h,"output_interval",1)(0)) : 0;
  // Use the absolute checkpoint step to avoid repeating startup on restart.
  const int startup = h.nameExists("first_order_steps")
      ? int(readData(h,"first_order_steps",1)(0)) : 0;
  int first = step;
  FlowSystem system{N, owned, C, P, ids, far, faces, adj, ls, U, W, R, spec, raw, slope,
#ifdef AIR_FLOW
                    air.get(),
#endif
#ifdef DISTRIBUTED
                    halo,
#endif
  };
  // Residuals use the pre-update state. Refresh only wall fluxes for
  // output, including on a restart with no additional iterations.
  int wallStep = -1;
  auto outputWall = [&](const string &path = "wall.csv") {
    if (wallStep != step) {
      const bool second = P(6) && step >= startup;
      system.prepare(second);
      system.computeFluxes(second, true);
      wallStep = step;
    }
    writeWall(faces, W, path);
  };
  bool converged = false;
  while (step < P(0) && minimum(halt ? 0. : 1.) && (!P(4) || time < P(4))) {
    const bool secondOrder = P(6) && (!startup || step >= startup);
    system.prepare(secondOrder);
    system.computeFluxes(secondOrder);
    Q budget = system.assemble();
    double ne = 0;
    Matrix<double, 11, 1> extra = Matrix<double, 11, 1>::Zero();
#ifdef AIR_FLOW
    if (air)
      for (int i = 0; i < owned; i++) {
        ne = max(ne, air->state[i].ne);
        extra += air->residual[i].cwiseAbs();
      }
#endif
    const bool physical = bdf && step >= 0;
    bool accepted = physical && levels.correct(system, step, inner, physicalDt, innerLog);
    if (!physical || accepted) {
      engineering.sample(system, secondOrder);
      monitor.write(step + 1, faces, W, owned, budget, ne, extra);
    }
    double cfl = scheduledCfl(P, step, warmup, finish, cflCap);
    double dt = (implicit || localStep) ? 1. : minimum(
        cfl *
        (C.col(3).head(owned).array() / spec.head(owned).array()).minCoeff());
    if (P(4))
      dt = min(dt, P(4) - time);
    double minCfl = cfl, maxCfl = cfl;
    int fallback = 0, traceFallback = 0, retries = 0;
    if (!accepted) {
      try {
        system.advance(trial, delta, implicit, localStep, physical, relaxation, cfl,
                       dt, retries, fallback, traceFallback, minCfl, maxCfl);
      } catch (const std::exception &error) {
        ofstream("advance_failure.txt") << step+1 << " " << error.what() << endl;
        throw;
      }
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
    engineering.write(step, system);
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
      outputWall(base + ".csv");
      checkpoint(base + ".h5");
    }
    if (startup && step % 5 == 0) { log.flush(); monitor.out.flush(); }
    if (P(5) > 0 && step % int(P(5)) == 0) {
      log.flush();
      monitor.out.flush();
      engineering.log.flush();
      if (step>=0) { checkpoint(); if (startup) outputWall(); }
    }
    if (steady.window && (!startup || step > startup) && steady.converged(monitor, norms, extra, budget) && step > P(12)) {
      converged = true;
      cout << "steady criteria met at step " << step << "\n";
      break;
    }
  }
  ofstream("stop.txt") << (converged ? "steady" : step >= P(0) ? "step_limit"
                           : P(4) && time >= P(4) ? "end_time" : "interrupted") << "\n";
  if (!P(5) || step % int(P(5)) || step == first)
    checkpoint();
#ifdef AIR_FLOW
  engineering.spatial(system);
#endif
  outputWall();
  cout << step - first << " steps "
       << chrono::duration<double>(chrono::steady_clock::now() - start).count()
       << " s\n";
#ifdef DISTRIBUTED
  ofstream timing("halo.csv");
  timing.precision(17);
  timing << "state_wait_s,gradient_wait_s,flux_wait_s\n"
         << halo.waitSeconds[0] << "," << halo.waitSeconds[1] << ","
         << halo.waitSeconds[2] << "\n";
#endif
  return 0;
}
} // namespace hyperflow
