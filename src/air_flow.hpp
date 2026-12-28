#pragma once
#include "ambipolar.hpp"
#include "neutral_diffusion.hpp"
#include "inversion.hpp"
#include "park.hpp"
#include <mutation++.h>
// Extra conservative variables are heavy species densities and mode energy.
// U[0] is derived from these, including the mass of the neutralizing electrons.
struct AirFlow {
  using S = Matrix<double, 11, 1>;
  struct Props {
    S rho = S::Zero();
    double sound = 0, T = 0, Tv = 0, p = 0, ne = 0, alpha = 0, pe = 0;
  };
  struct ExtraFlux {
    S flux = S::Zero();
    double speed = 0;
  };
  // Air-5 mixture-averaged mass diffusion. The face difference corrects
  // the normal projection on nonorthogonal meshes.
  struct Transport {
    double mu = 0, k[2] = {}, cv = 0, modeCapacity = 0;
    S Y = S::Zero(), D = S::Zero(), H = S::Zero(), Hv = S::Zero();
  };
  vector<Transport> tr;
  vector<Matrix<double, 7, 3>> gradients;
  vector<diffusion::Data> binary;
  S molecularWeight = S::Zero();
  bool transport = false, speciesDiffusion = true;
  double coldCfl = 0, ambientModeCv = 0;
  double cellCfl(int i, double rho, double target) const {
    // In cold gas the same mode energy change produces a larger Tv change.
    // Limit the local pseudo-time step in proportion to specific mode Cv.
    if (!coldCfl) return target;
    return min(target,coldCfl*tr[i].modeCapacity/(rho*ambientModeCv));
  }
  double wallGamma = 0;
  S wallH = S::Zero(), wallHv = S::Zero();
  void properties(int i, S r) {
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
  void gradientsAt(int i, const Stencil &ls) {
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
  void diffuse(Face &f, int k, const Mat &C, const Mat &W,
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
  int heavy, offset;
  bool two, reference, fluxJac, modeDiffusion;
  // Mutation++ and transfer models cache the current thermodynamic state.
  vector<unique_ptr<Mutation::Mixture>> mixtures;
  vector<unique_ptr<Park>> chemistry;
  Mutation::Mixture *mixture() { return mixtures[omp_get_thread_num()].get(); }
  vector<Props> state, next;
  vector<ExtraFlux> terms;
  vector<S> residual, source;
  Props ambient;
  Q farU;
  S fractions = S::Zero();
  double ratio, inversionMax = 20000.;
  AirFlow(H5File &h, Mat &W, Mat &U, Q far, int nf)
      : state(W.rows()), next(W.rows()), terms(nf), residual(W.rows()),
        source(W.rows()) {
    Mat data = readData(h, "air", 1);
    check(data.size() == 15, "air parameters");
    heavy = int(data(0));
    offset = heavy == 10;
    two = data(1);
    if (offset && two) inversionMax = 50000.;
    // Frozen post-shock translational energy can exceed the default
    // bracket before vibrational relaxation. Never clip the energy or Tv.
    if (h.nameExists("air5_inversion_max_K")) {
      inversionMax = readData(h,"air5_inversion_max_K",1)(0);
      check(!offset && two && inversionMax >= 20000. && inversionMax <= 50000.,
            "Air-5 translational inversion range");
    }
    reference = data(2);
    fluxJac = h.nameExists("sgs_flux_jacobian");
    check(!fluxJac || (heavy==5 && two && data(2)==2), "SGS flux model");
    ratio = data(3);
    check(heavy == 5 || heavy == 10, "species");
    transport = data(14);
    modeDiffusion = h.nameExists("sgs_mode_diffusion");
    check(!modeDiffusion || (transport && fluxJac), "SGS mode diffusion");
    if (transport && offset)
      binary.resize(W.rows());
    if (transport) {
      tr.resize(W.rows());
      gradients.resize(W.rows());
    }
    Mutation::MixtureOptions opt(offset ? "air_11" : "air_5");
    opt.setStateModel(two ? "ChemNonEqTTv" : "ChemNonEq1T");
    opt.setThermodynamicDatabase("RRHO");
    const int workers = W.rows() > 512 ? omp_get_max_threads() : 1;
    for (int k = 0; k < workers; ++k) {
      mixtures.push_back(make_unique<Mutation::Mixture>(opt));
      if (data(2) == 2)
        chemistry.push_back(make_unique<Park>(readData(h, "park93", 37), *mixtures.back(), two));
    }
    for (int j = 0; j < heavy + offset; j++)
      molecularWeight[j] = mixture()->speciesMw(j);

    for (int i = 0; i < heavy; i++)
      fractions[i] = data(4 + i);
    farU = initial(ambient, far);
    if (h.nameExists("sgs_cold_cfl")) {
      coldCfl = readData(h,"sgs_cold_cfl",1)(0);
      check(coldCfl>0 && modeDiffusion, "cold CFL model");
      double cv[10];
      mixture()->getCvsMass(cv);
      ambientModeCv = ambient.rho.head<5>().dot(Map<Q>(cv+5))/farU[0];
      check(ambientModeCv>0, "freestream mode heat capacity");
    }
    if (h.nameExists("air_options")) {
      Mat options = readData(h, "air_options", 1);
      check(options.size() == 2 && offset && transport, "air_options");
      wallGamma = options(0);
      speciesDiffusion = options(1);
      check(wallGamma >= 0 && wallGamma <= 1 && (!wallGamma || speciesDiffusion),
            "wall recombination");
      if (wallGamma > 0) {
        double tw = readData(h, "params", 1)(10);
        double temp[] = {tw,tw}, enthalpies[22] = {};
        S r = full(ambient);
        mixture()->setState(r.data(), temp, 1);
        mixture()->getEnthalpiesMass(enthalpies);
        wallH = Map<S>(enthalpies);
        if (two) wallHv = Map<S>(enthalpies+11);
      }
    }
    for (int i = 0; i < W.rows(); i++)
      U.row(i) = initial(state[i], W.row(i));
  }
  S full(Props &s) {
    S r = S::Zero();
    double ions = 0, all = 0;
    for (int i = 0; i < heavy; i++) {
      int j = i + offset;
      r[j] = s.rho[i];
      double n = r[j] / mixture()->speciesMw(j);
      all += n;
      if (mixture()->speciesName(j).back() == '+')
        ions += n;
    }
    if (offset)
      r[0] = ions * mixture()->speciesMw(0);
    s.ne = ions * 6.02214076e23;
    s.alpha = ions / all;
    return r;
  }
  Q initial(Props &s, Q w) {
    s.rho = fractions;
    double mass = full(s).sum();
    s.rho *= w[0] / mass;
    S r = full(s);
    double t[] = {1000, 1000 * ratio}, e[2] = {};
    mixture()->setState(r.data(), t, 1);
    t[0] *= w[4] / mixture()->P();
    t[1] = t[0] * ratio;
    check(t[0] >= 100 && t[0] <= 20000 && t[1] >= 100 && t[1] <= 20000,
          "initial temperature range");
    mixture()->setState(r.data(), t, 1);
    mixture()->mixtureEnergies(e);
    s.rho[10] = w[0] * e[1];
    update(s);
    Q u = w;
    u[4] = w[0] * (e[0] + .5 * w.segment<3>(1).squaredNorm());
    u.segment<3>(1) *= w[0];
    return u;
  }
  void update(Props &s) {
    s.p = mixture()->P();
    s.T = mixture()->T();
    s.Tv = two ? mixture()->Tv() : s.T;
    s.pe = s.ne * 1.380649e-23 * s.Tv;
    s.sound = mixture()->frozenSoundSpeed();
    check(isfinite(s.sound) && s.sound > 0 && s.p > 0, "air properties");
  }
  bool recover(Props &s, Q &u, bool warm = false) {
    if (!s.rho.allFinite() || s.rho.minCoeff() < 0 ||
        s.rho.head(heavy).sum() <= 0)
      return false;
    S r = full(s);
    u[0] = r.sum();
    double energy = (u[4] - .5 * u.segment<3>(1).squaredNorm() / u[0]) / u[0];
    auto eval = [&](double a, double b, int k) {
      double t[] = {a, b}, e[2] = {};
      mixture()->setState(r.data(), t, 1);
      mixture()->mixtureEnergies(e);
      return e[k];
    };
    try {
      double v = two ? invert([&](double x) { return eval(3000, x, 1); },
                              s.rho[10] / u[0], 20000., warm ? s.Tv : 3000.)
                     : 1000;
      double t = invert([&](double x) { return eval(x, v, 0); }, energy, inversionMax, warm ? s.T : 3000.);
      eval(t, v, 0);
      update(s);
    } catch (const runtime_error &) {
      return false;
    }
    return true;
  }
  void prepare(Mat &W, const Mat &U, int owned) {
    // Collision integrals share static transport buffers across mixtures.
    for (int i = 0; i < W.rows(); i++) {
      auto &s = state[i];
      W.row(i) = U.row(i);
      W.block<1, 3>(i, 1) /= U(i, 0);
      W(i, 4) = s.p;
      source[i].setZero();
      if ((reference && i < owned) || transport) {
        S r = full(s);
        double temp[] = {s.T, s.Tv};
        mixture()->setState(r.data(), temp, 1);
        if (transport)
          properties(i, r);
        if (reference && i < owned)
          source[i] = localSource(s);
      }
    }
  }
  // Air-11 uses separate five-component ion and neutral blocks.
  vector<Grad> speciesSlope, neutralSlope, thermalSlope;
  void reconstructAir(const Mat &W, const Mat &C, const vector<Stencil> &ls,
                      const vector<vector<int>> &adj, const vector<Face> &faces, int owned) {
    int n = W.rows();
    speciesSlope.resize(n);
    thermalSlope.resize(n);
    Mat species(n, 5), neutral(offset ? n : 0,5), thermal = W;
    if (offset) neutralSlope.resize(n);
    for (int i = 0; i < n; ++i) {
      species.row(i) = state[i].rho.head<5>();
      if (offset) neutral.row(i) = state[i].rho.segment<5>(5);
      thermal(i, 0) = state[i].T;
      thermal(i, 4) = state[i].Tv;
    }
#pragma omp parallel for if (n > 512)
    for (int i = 0; i < owned; ++i) {
      Grad raw;
      reconstruct(i, species, C, ls[i], adj[i], faces, raw, speciesSlope[i], false);
      reconstruct(i, thermal, C, ls[i], adj[i], faces, raw, thermalSlope[i], false);
      if (offset) reconstruct(i, neutral, C, ls[i], adj[i], faces, raw, neutralSlope[i], false);
      // Bound all reconstructed thermodynamic variables by their stencil.
      for (int group = 0; group < 2 + offset; ++group) {
        auto &D = group == 2 ? neutralSlope[i] : group ? thermalSlope[i] : speciesSlope[i];
        const Mat &field = group == 2 ? neutral : group ? thermal : species;
        Q w = field.row(i), lo = w, hi = w;
        for (auto &[j, dx] : ls[i].offsets) {
          Q q = field.row(j);
          lo = lo.cwiseMin(q);
          hi = hi.cwiseMax(q);
        }
        for (int k : adj[i]) {
          Q jump = D * (faces[k].x - C.block<1,3>(i,0).transpose());
          for (int t = 0; t < 5; ++t) {
            if (group == 1 && t > 0 && t < 4) continue;
            double bound = (jump[t] > 0 ? hi : lo)[t] - w[t];
            if (abs(jump[t]) > abs(bound))
              D.row(t) *= bound / jump[t];
          }
        }
      }
    }
  }
  Q atFace(int i, V dx, Props &a, Q w) {
    a.rho.head<5>() = (a.rho.head<5>() + speciesSlope[i] * dx).cwiseMax(0.);
    Q dt = thermalSlope[i] * dx;
    double temp[] = {a.T + dt[0], a.Tv + dt[4]}, e[2] = {};
    if (offset)
      a.rho.segment<5>(5) = (a.rho.segment<5>(5) + neutralSlope[i] * dx).cwiseMax(0.);
    S r = full(a);
    w[0] = r.sum();
    check(w[0] > 0, "empty face mixture");
    mixture()->setState(r.data(), temp, 1);
    mixture()->mixtureEnergies(e);
    update(a);
    a.rho[10] = w[0] * e[1];
    w[4] = w[0] * (e[0] + .5 * w.segment<3>(1).squaredNorm());
    w.segment<3>(1) *= w[0];
    return w;
  }
  void face(Face &f, int k, Q l, Q r, const Mat &U, const Mat &C) {
    int i = f.i, j = f.j;
    bool incoming = f.bc == 1 || f.bc == 7;
    Props a = state[i];
    Props b = j >= 0 ? state[j] : (incoming ? ambient : a);
    Q L = U.row(i), R = L;
    if (j >= 0)
      R = U.row(j);
    else if (incoming)
      R = farU;
    else
      R.segment<3>(1) = r[0] * r.segment<3>(1);
    if (!speciesSlope.empty()) {
      L = atFace(i, f.x - C.block<1,3>(i,0).transpose(), a, l);
      if (j >= 0)
        R = atFace(j, f.x - C.block<1,3>(j,0).transpose(), b, r);
      else if (!incoming) {
        b = a;
        R = L;
        R.segment<3>(1) = L[0] * r.segment<3>(1);
      }
    }
    double u = l.segment<3>(1).dot(f.n), v = r.segment<3>(1).dot(f.n);
    double sl = min({0., u - a.sound, v - b.sound}),
           sr = max({0., u + a.sound, v + b.sound});
    f.speed = max(-sl, sr);
    f.f = (sr * flux(L, a.p, u, f.n) - sl * flux(R, b.p, v, f.n) +
           sl * sr * (R - L)) /
          (sr - sl);
    terms[k].flux =
        (sr * u * a.rho - sl * v * b.rho + sl * sr * (b.rho - a.rho)) /
        (sr - sl);
    terms[k].speed = (sr * u - sl * v) / (sr - sl);
  }
  void assemble(int i, const vector<int> &adj, const vector<Face> &faces,
                double vol) {
    residual[i] = -vol * source[i];
    for (int k : adj) {
      double A = faces[k].a * (faces[k].i == i ? 1 : -1);
      residual[i] += A * terms[k].flux;
      if (two)
        residual[i][10] += A * state[i].pe * terms[k].speed;
    }
  }
  S localSource(Props &s) {
    S result = S::Zero(), rate = S::Zero(), r = full(s);
    double temp[] = {s.T, s.Tv};
    mixture()->setState(r.data(), temp, 1);
    if (!chemistry.empty())
      result[10] = chemistry[omp_get_thread_num()]->eval(r, rate, s.T, s.Tv);
    else {
      mixture()->netProductionRates(rate.data());
      if (two)
        mixture()->energyTransferSource(result.data() + 10);
    }
    result.head(heavy) = rate.segment(offset, heavy);
    check(result.allFinite(), "nonfinite source");
    return result;
  }
  vector<S> correction;
  // Conservative block order: heavy densities, optional mode, momentum, energy.
  // The electron pressure work is part of the spatial residual.
  void implicitSweep(Mat &delta, const Mat &U, const Mat &R, const Mat &C,
                     const vector<vector<int>> &adj, const vector<Face> &faces,
                     const VectorXd &spec, double cfl, int N) {
    // Local block SGS uses the full residual and a rank-block Jacobi split.
    int n = heavy + int(two) + 4;
    vector<PartialPivLU<MatrixXd>> diagonal(N);
    Mat change = Mat::Zero(N, n);
    Mat dp;
    if (fluxJac) dp = Mat::Zero(N,n);
    correction.resize(N);
    for (int i = 0; i < N; i++) {
      MatrixXd block = MatrixXd::Identity(n, n) * (spec[i] * (1 / cellCfl(i,U(i,0),cfl) + .5));
      if (reference)
        for (int j = 0; j < n; j++) {
          // Air-5 rates depend on momentum only through internal energy.
          if (!offset && j >= n - 4 && j < n - 1)
            continue;
          Props p = state[i];
          Q u = U.row(i);
          double scale = u[0];
          if (j == heavy && two)
            scale = max(p.rho[10], 1.e-4 * abs(u[4]));
          if (j >= n - 4)
            scale = max(abs(u[j - n + 5]),
                        u[0] * (j == n - 1 ? p.sound * p.sound : p.sound));
          double eps = 1e-7 * scale;
          if (j < heavy)
            p.rho[j] += eps;
          else if (j < n - 4)
            p.rho[10] += eps;
          else
            u[j - n + 5] += eps;
          if (!recover(p, u, !offset)) {
            cerr << "source perturbation cell " << i << " column " << j
                 << " eps " << eps << " T " << state[i].T << " Tv " << state[i].Tv << endl;
            throw runtime_error("source Jacobian perturbation");
          }
          if (fluxJac) dp(i,j) = (p.p-state[i].p)/eps;
          S derivative = (localSource(p) - source[i]) / eps;
          block.col(j).head(heavy) -= C(i, 3) * derivative.head(heavy);
          if (two)
            block(heavy, j) -= C(i, 3) * derivative[10];
        }
      if (reference && !offset)
        for (int d = 0; d < 3; ++d)
          block.col(n-4+d).head(n-4) =
              (-U(i,1+d)/U(i,0)) * block.col(n-1).head(n-4);
      if (fluxJac)
        dp.block<1,3>(i,n-4) = -dp(i,n-1)*U.block<1,3>(i,1)/U(i,0);
      diagonal[i].compute(block);
    }
    for (int pass = 0; pass < 2; pass++)
      for (int k = 0; k < N; k++) {
        int i = pass ? N - 1 - k : k;
        VectorXd rhs = VectorXd::Zero(n);
        if (!pass) {
          rhs.head(heavy) = -residual[i].head(heavy);
          if (two)
            rhs[heavy] = -residual[i][10];
          rhs.tail<4>() = -R.row(i).tail<4>();
        }
        for (int index : adj[i]) {
          auto &f = faces[index];
          int j = f.i == i ? f.j : f.i;
          if (j < 0 || j >= N || (pass ? j < i : j > i))
            continue;
          rhs += .5 * f.speed * f.a * change.row(j).transpose();
          if (fluxJac) {
            // Rusanov off-diagonal (A_n - speed I)/2, outward from i.
            // Differentiate u_n Q + (0, p n, p u_n) at cell j.
            V normal = f.i==i ? f.n : -f.n;
            double un = U.block<1,3>(j,1).dot(normal)/U(j,0);
            double dun = (change.block<1,3>(j,n-4).dot(normal)
                          - un*change.row(j).head(heavy).sum())/U(j,0);
            double pressure = dp.row(j).dot(change.row(j));
            double area = .5*f.a;
            rhs -= area*un*change.row(j).transpose();
            rhs.head(heavy) -= area*dun*state[j].rho.head(heavy);
            rhs[heavy] -= area*dun*state[j].rho[10];
            rhs.segment<3>(n-4) -= area*(dun*U.block<1,3>(j,1).transpose()+pressure*normal);
            rhs[n-1] -= area*((U(j,4)+state[j].p)*dun + un*pressure);
          }
        }
        change.row(i) += diagonal[i].solve(rhs).transpose();
      }
    check(change.allFinite(), "implicit solve");
    delta.setZero();
    for (int i = 0; i < N; i++) {
      correction[i].setZero();
      correction[i].head(heavy) = change.row(i).head(heavy);
      if (two)
        correction[i][10] = change(i, heavy);
      delta.row(i).tail<4>() = change.row(i).tail<4>();
    }
  }
  bool advance(int i, double dt, Mat &trial) {
    if (correction.empty())
      next[i].rho = state[i].rho - dt * residual[i];
    else
      next[i].rho = state[i].rho + dt * correction[i];
    Q u = trial.row(i);
    if (!recover(next[i], u))
      return false;
    trial.row(i) = u;
    return true;
  }
  void write(H5File &ck, int owned) {
    Mat s(owned, 11), p(owned, 5), sound(owned,1);
    for (int i = 0; i < owned; i++) {
      auto &a = state[i];
      sound(i) = a.sound;
      s.row(i) = a.rho;
      p.row(i) << a.T, a.Tv, a.p, a.ne, a.alpha;
    }
    save(ck, "partial", s);
    save(ck, "properties", p);
    save(ck, "frozen_sound", sound);
    if (transport) {
      // tr belongs to the last residual evaluation, before the accepted update.
      Mat coeff(owned, 3);
      for (int i = 0; i < owned; ++i) {
        auto a = state[i];
        S r = full(a);
        double temp[] = {a.T, a.Tv}, k[2] = {};
        mixture()->setState(r.data(), temp, 1);
        mixture()->frozenThermalConductivityVector(k);
        coeff.row(i) << mixture()->viscosity(), k[0], k[1];
      }
      save(ck, "transport_coeff", coeff);
    }
  }
  void restore(H5File &ck, Mat &U) {
    Mat s = readData(ck, "partial", 11);
    check(s.rows() == U.rows(), "partial size");
    for (int i = 0; i < U.rows(); i++) {
      state[i].rho = s.row(i);
      Q u = U.row(i);
      check(recover(state[i], u) && abs(u[0] - U(i, 0)) < 1e-12 * u[0],
            "bad mixture checkpoint");
    }
  }
};
