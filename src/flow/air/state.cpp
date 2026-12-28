#include "flow/air/air_flow.hpp"
#include "physics/thermodynamics/inversion.hpp"
#include <iostream>

namespace hyperflow {

AirFlow::AirFlow(H5File &h, Mat &W, Mat &U, Q far, int nf)
    : stats(W.rows()), state(W.rows()), next(W.rows()), terms(nf), residual(W.rows()),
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
  if (h.nameExists("analytic_chemistry")) {
    check(heavy==5 && two && data(2)==2 && readData(h,"params",1)(7)==1,
          "analytic Jacobian requires Park93 Air-5 2T LU-SGS");
    analytic = make_unique<ParkJacobian>(*mixture(), readData(h, "park93", 37));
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

AirFlow::S AirFlow::full(Props &s) {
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

Q AirFlow::initial(Props &s, Q w) {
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

void AirFlow::update(Props &s) {
  s.p = mixture()->P();
  s.T = mixture()->T();
  s.Tv = two ? mixture()->Tv() : s.T;
  s.pe = s.ne * 1.380649e-23 * s.Tv;
  s.sound = mixture()->frozenSoundSpeed();
  check(isfinite(s.sound) && s.sound > 0 && s.p > 0, "air properties");
}

bool AirFlow::recover(Props &s, Q &u, bool warm) {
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
  s.iterations = 0;
  try {
    double v = two ? invert([&](double x) { return eval(3000, x, 1); },
                            s.rho[10] / u[0], 20000., warm ? s.Tv : 3000., &s.iterations)
                   : 1000;
    double t = invert([&](double x) { return eval(x, v, 0); }, energy, inversionMax, warm ? s.T : 3000., &s.iterations);
    eval(t, v, 0);
    update(s);
  } catch (const runtime_error &) {
    return false;
  }
  return true;
}

void AirFlow::prepare(Mat &W, const Mat &U, int owned, int begin, int end) {
  // Collision integrals share static transport buffers across mixtures.
  for (int i = begin; i < end; i++) {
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
} // namespace hyperflow
