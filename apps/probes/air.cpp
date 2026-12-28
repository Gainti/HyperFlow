#include <algorithm>
#include <cmath>
#include <iostream>
#include <mutation++.h>
#include <stdexcept>
#include <vector>
using namespace std;
using namespace Mutation;
#include "physics/thermodynamics/inversion.hpp"
using namespace hyperflow;
int main() {
  cout.precision(15);
  cout << "species,modes,T,Tv,P,ne,ion_fraction,mu,a,k0,k1\n";
  for (int ns : {5, 11})
    for (int modes : {1, 2}) {
      MixtureOptions opt(ns == 5 ? "air_5" : "air_11");
      opt.setStateModel(modes == 1 ? "ChemNonEq1T" : "ChemNonEqTTv");
      opt.setThermodynamicDatabase("RRHO");
      Mixture mix(opt);
      ensure(mix.nSpecies() == ns);
      for (double ion : {0., 1e-12, 1e-5}) {
        if (ns == 5 && ion != 0)
          continue;
        vector<double> rho(ns);
        rho[mix.speciesIndex("N2")] = .0767 - ion;
        rho[mix.speciesIndex("O2")] = .0233;
        if (ns == 11)
          rho[mix.speciesIndex("N2+")] = ion;
        double charge = 0, heavy = 0;
        for (int i = ns == 11; i < ns; i++) {
          double mol = rho[i] / mix.speciesMw(i);
          heavy += mol;
          if (mix.speciesName(i).back() == '+')
            charge += mol;
        }
        if (ns == 11)
          rho[0] = charge * mix.speciesMw(0);
        for (double T : {500., 6500.}) {
          double Tv = modes == 2 ? .8 * T : T;
          auto energy = [&](double a, double b, int k) {
            double temp[] = {a, b}, e[2] = {};
            mix.setState(rho.data(), temp, 1);
            mix.mixtureEnergies(e);
            return e[k];
          };
          double e = energy(T, Tv, 0), ev = energy(T, Tv, 1);
          double vib =
              modes == 2
                  ? invert([&](double v) { return energy(3000, v, 1); }, ev)
                  : T;
          double trans = invert([&](double x) { return energy(x, vib, 0); }, e);
          ensure(abs(trans / T - 1) < 1e-9 && abs(vib / Tv - 1) < 1e-9);
          energy(trans, vib, 0);
          ensure(abs(mix.P() / ((heavy * T + charge * Tv) * 8.314462618) - 1) <
                 1e-5);
          double mu = mix.viscosity(), a = mix.frozenSoundSpeed(), k[2] = {};
          mix.frozenThermalConductivityVector(k);
          ensure(isfinite(mu + a + k[0] + k[1]) && mu > 0 && a > 0 && k[0] > 0);
          cout << ns << "," << modes << "," << trans << "," << vib << ","
               << mix.P() << "," << charge * 6.02214076e23 << ","
               << charge / heavy << "," << mu << "," << a << "," << k[0] << ","
               << k[1] << endl;
        }
      }
    }
}
