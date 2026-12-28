#include "flow/driver/system.hpp"
#include "numerics/flux/riemann.hpp"
#include "numerics/flux/viscous.hpp"
#include "numerics/boundary/exterior.hpp"
#include <iostream>

namespace hyperflow {
void FlowSystem::prepare(bool secondOrder) {
  auto recover = [&](int begin, int end) {
#ifdef AIR_FLOW
    if (air)
      air->prepare(W, U, owned, begin, end);
    else
#endif
      for (int i = begin; i < end; i++) {
        W.row(i) = primitive(U.row(i));
        check(valid(W.row(i)), "state");
      }
  };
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
  halo.begin(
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
      }, Halo::Direction::Both);
  // MPI reads packed buffers only. Owned thermochemistry needs no ghosts.
  recover(0, owned);
  halo.finish(stateWidth,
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
      }, Halo::Direction::Both);
  recover(owned, N);
#else
  recover(0, N);
#endif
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
  }
}

void FlowSystem::computeFluxes(bool secondOrder, bool wallsOnly) {
  auto evaluate = [&](bool interface) {
    exception_ptr faceError;
    int count = int(faces.size());
#ifdef DISTRIBUTED
    if (interface) count = int(halo.interfaceFaces.size());
#endif
#pragma omp parallel for if (N > 512)
    for (int t = 0; t < count; ++t) {
#ifdef DISTRIBUTED
      auto &f = faces[interface ? halo.interfaceFaces[t] : t];
#else
      auto &f = faces[t];
#endif
      if (f.i >= owned || (f.j >= owned) != interface ||
          (wallsOnly && f.bc != 4 && f.bc != 5))
        continue;
      f.reduced = false;
      auto value = [&](int i) -> Q {
        Q w = W.row(i);
        if (secondOrder)
          w += slope[i] * (f.x - C.block<1, 3>(i, 0).transpose());
        return w;
      };
      Q l = value(f.i);
      Q r = f.j >= 0 ? value(f.j) : exterior(f, l, far);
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
  };
#ifdef DISTRIBUTED
  bool gradientsNeeded = secondOrder || P(8) || P(9);
#ifdef AIR_FLOW
  gradientsNeeded = gradientsNeeded || (air && air->transport);
#endif
  if (!wallsOnly && gradientsNeeded && !halo.neighbors.empty()) {
    int width = 30;
#ifdef AIR_FLOW
    using TransportGrad = Matrix<double, 7, 3>;
    if (air && secondOrder) width += 30;
    if (air && air->transport) width += 21;
#endif
    halo.begin(
        width,
        [&](int k, double *b) {
          int i = faces[k].j;  // Only the right owner sends gradients.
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
        }, Halo::Direction::Gradients);
    // Local faces have two owned states or a physical boundary.
    evaluate(false);
    halo.finish(width,
        [&](int k, double *b) {
          int j = faces[k].j;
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
  } else
#endif
    evaluate(false);
#ifdef DISTRIBUTED
  if (!wallsOnly && !halo.neighbors.empty()) evaluate(true);
#endif
}

#ifdef DISTRIBUTED
void FlowSystem::beginFluxes() {
  int fluxWidth = 6;
#ifdef AIR_FLOW
  if (air) fluxWidth += 7;
#endif
  halo.begin(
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
      }, Halo::Direction::Fluxes);
}
void FlowSystem::finishFluxes() {
  int fluxWidth = 6;
#ifdef AIR_FLOW
  if (air) fluxWidth += 7;
#endif
  halo.finish(fluxWidth,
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
}
#endif

Q FlowSystem::assemble() {
#ifdef DISTRIBUTED
  beginFluxes();
#endif
  Q budget = Q::Zero();
  for (auto &f : faces)
    if (f.j < 0)
      budget += f.a * f.f;
  auto accumulate = [&](int i) {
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
  };
#ifdef DISTRIBUTED
#pragma omp parallel for if (N > 512)
  for (int i : halo.readyCells) accumulate(i);
  finishFluxes();
#pragma omp parallel for if (halo.waitingCells.size() > 512)
  for (int i : halo.waitingCells) accumulate(i);
#else
#pragma omp parallel for if (N > 512)
  for (int i = 0; i < owned; ++i) accumulate(i);
#endif
  return budget;
}
} // namespace hyperflow
