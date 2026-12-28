#include "flow/driver/system.hpp"
#include "numerics/flux/riemann.hpp"
#include "numerics/flux/viscous.hpp"
#include "numerics/boundary/exterior.hpp"
#include <iostream>

namespace hyperflow {
void FlowSystem::prepare(bool secondOrder) {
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
}

void FlowSystem::computeFluxes(bool secondOrder) {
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
}

#ifdef DISTRIBUTED
void FlowSystem::exchangeFluxes() {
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
}
#endif

Q FlowSystem::assemble() {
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
  return budget;
}
} // namespace hyperflow
