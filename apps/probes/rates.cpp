#include <iostream>
#include <mutation++.h>
#include <vector>
int main() {
  std::cout.precision(17);
  for (int n : {5, 11}) {
    Mutation::MixtureOptions opt(n == 5 ? "air_5" : "air_11");
    opt.setStateModel("ChemNonEq1T");
    opt.setThermodynamicDatabase("RRHO");
    Mutation::Mixture gas(opt);
    for (double T : {2500., 6000., 11000.}) {
      std::vector<double> rho(n), k(gas.nReactions());
      rho[gas.speciesIndex("N2")] = .0767;
      rho[gas.speciesIndex("O2")] = .0233;
      gas.setState(rho.data(), &T, 1);
      gas.forwardRateCoefficients(k.data());
      for (int i = 0; i < gas.nReactions(); i++)
        std::cout << n << " " << T << " " << i << " " << k[i] << "\n";
    }
  }
}
