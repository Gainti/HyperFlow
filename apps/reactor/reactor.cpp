// Integration cross-check with either reference or imported Park kinetics.
#include <Eigen/Dense>
#include <cvode/cvode.h>
#include <iostream>
#include <mutation++.h>
#include <nvector/nvector_serial.h>
#include <sunlinsol/sunlinsol_dense.h>
#include <sunmatrix/sunmatrix_dense.h>
using namespace Mutation;
using namespace std;
using namespace Eigen;
using Mat = Matrix<double, Dynamic, Dynamic, RowMajor>;
void check(bool ok, string msg) {
  if (!ok)
    throw runtime_error(msg);
}
#include "park.hpp"
using Y = Eigen::Matrix<double, 6, 1>;
void ok(int flag) {
  if (flag < 0)
    throw runtime_error("CVODE failure");
}
struct Reactor {
  Mixture mix;
  unique_ptr<Park> park;
  bool two;
  double E = 0;
  Reactor(const MixtureOptions &o, bool tt) : mix(o), two(tt) {}
  Y initial() {
    Y y = Y::Zero();
    y[mix.speciesIndex("N2")] = .0767;
    y[mix.speciesIndex("O2")] = .0233;
    double t[] = {6000, 3500}, e[2] = {};
    mix.setState(y.data(), t, 1);
    mix.mixtureEnergies(e);
    E = e[0] * mix.density();
    y[5] = e[1] * mix.density();
    return y;
  }
  Y eval(const Y &y) {
    if (y.head<5>().minCoeff() < 0 || !y.allFinite())
      throw runtime_error("negative concentration");
    double e[] = {E, y[5]};
    mix.setState(y.data(), e, 0);
    Y f = Y::Zero();
    if (park) {
      Matrix<double, 11, 1> rho = Matrix<double, 11, 1>::Zero(), mass = rho;
      rho.head<5>() = y.head<5>();
      f[5] = park->eval(rho, mass, mix.T(), two ? mix.Tv() : mix.T());
      f.head<5>() = mass.head<5>();
    } else {
      mix.netProductionRates(f.data());
      if (two)
        mix.energyTransferSource(f.data() + 5);
    }
    if (!f.allFinite())
      throw runtime_error("invalid source");
    return f;
  }
  void verify(const Y &y, const Y &initial) {
    eval(y);
    double e[2] = {};
    mix.mixtureEnergies(e);
    auto atoms = [&](const Y &u) {
      Eigen::VectorXd mol(5);
      for (int i = 0; i < 5; i++)
        mol[i] = u[i] / mix.speciesMw(i);
      return (mix.elementMatrix().transpose().cast<double>() * mol).eval();
    };
    if (abs(y.head<5>().sum() - .1) > 1e-11 ||
        (atoms(y) - atoms(initial)).norm() > 1e-9 ||
        abs(e[0] * mix.density() / E - 1) > 1e-8)
      throw runtime_error("conservation");
  }
};
int rhs(double, N_Vector x, N_Vector dx, void *user) {
  try {
    Eigen::Map<Y> out(N_VGetArrayPointer(dx));
    out = static_cast<Reactor *>(user)->eval(
        Eigen::Map<Y>(N_VGetArrayPointer(x)));
    return 0;
  } catch (...) {
    return 1;
  }
}
Y bdf(Reactor &r, Y y, double end) {
  SUNContext ctx;
  ok(SUNContext_Create(nullptr, &ctx));
  N_Vector x = N_VMake_Serial(6, y.data(), ctx);
  auto A = SUNDenseMatrix(6, 6, ctx);
  auto ls = SUNLinSol_Dense(x, A, ctx);
  void *mem = CVodeCreate(CV_BDF, ctx);
  ok(CVodeInit(mem, rhs, 0, x));
  ok(CVodeSetUserData(mem, &r));
  ok(CVodeSStolerances(mem, 1e-10, 1e-15));
  ok(CVodeSetLinearSolver(mem, ls, A));
  ok(CVodeSetMaxNumSteps(mem, 10000));
  double t = 0;
  ok(CVode(mem, end, x, &t, CV_NORMAL));
  CVodeFree(&mem);
  SUNLinSolFree(ls);
  SUNMatDestroy(A);
  N_VDestroy(x);
  SUNContext_Free(&ctx);
  return y;
}
int main(int argc, char **argv) {
  Mat table(5, 37);
  if (argc > 1) {
    check(string(argv[1]) == "--park", "usage: reactor [--park <table]");
    for (int i = 0; i < table.size(); i++)
      cin >> table.data()[i];
    check(bool(cin), "missing park table");
  }
  cout.precision(15);
  cout << "modes,substeps,T_bdf,Tv_bdf,T_rk4,scaled_error\n";
  for (bool two : {false, true}) {
    MixtureOptions o("air_5");
    o.setStateModel(two ? "ChemNonEqTTv" : "ChemNonEq1T");
    o.setThermodynamicDatabase("RRHO");
    Reactor r(o, two);
    if (argc > 1)
      r.park = make_unique<Park>(table, r.mix, two);
    Y start = r.initial();
    double end = 1e-7;
    Y ref = bdf(r, start, end);
    r.verify(ref, start);
    double T = r.mix.T(), Tv = r.mix.Tv();
    double first = 0;
    for (int n : {4, 8, 16, 32}) {
      Y y = start;
      double dt = end / n;
      for (int k = 0; k < n; k++) {
        Y a = r.eval(y), b = r.eval(y + dt * .5 * a),
          c = r.eval(y + dt * .5 * b), d = r.eval(y + dt * c);
        y += dt / 6 * (a + 2 * b + 2 * c + d);
      }
      r.verify(y, start);
      double err =
          (y - ref).head<5>().norm() / .1 + abs(y[5] - ref[5]) / abs(r.E);
      cout << 1 + two << "," << n << "," << T << "," << Tv << "," << r.mix.T()
           << "," << err << endl;
      if (n == 4)
        first = err;
      if (n == 32 && (err > 1e-7 || err > max(first, 1e-9)))
        return 1;
    }
  }
}
