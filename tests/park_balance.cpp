// Probe the production Park source using independent equilibrium compositions.
#include <Eigen/Dense>
#include <iostream>
#include <mutation++.h>
using namespace Eigen;
using namespace std;
using Mat = Matrix<double, Dynamic, Dynamic, RowMajor>;
void check(bool ok, string msg) {
  if (!ok) throw runtime_error(msg);
}
#include "park.hpp"

int main(int argc, char **argv) {
  Mat rates(5,37);
  for (int k=0; k<rates.size(); ++k)
    if (!(cin >> rates.data()[k])) return 2;
  cout.precision(17);
  for (bool two : {false,true}) {
    Mutation::MixtureOptions opt("air_5");
    opt.setStateModel(two ? "ChemNonEqTTv" : "ChemNonEq1T");
    opt.setThermodynamicDatabase("RRHO");
    Mutation::Mixture mix(opt);
    if (argc==2 && string(argv[1])=="--forward") {
      // N, O, NO, N2, O2. Each state lacks a required reverse reactant.
      const double inputs[5][5] = {
        {0,2,1,3,1}, {2,0,1,3,1}, {0,2,1,3,1}, {0,2,1,3,1}, {0,2,1,3,1}
      };
      for (int k=0;k<5;++k) {
        Mat isolated=rates;
        isolated.col(0).setConstant(1.e-200);
        isolated(k,0)=rates(k,0);
        Park model(isolated,mix,two);
        Matrix<double,11,1> rho=Matrix<double,11,1>::Zero(), mass=rho;
        for (int j=0;j<5;++j) rho[j]=inputs[k][j]*mix.speciesMw(j);
        double temp[]={8000.,two ? 4500. : 8000.};
        mix.setState(rho.data(),temp,1);
        model.eval(rho,mass,temp[0],temp[1]);
        cout<<two<<' '<<k;
        for (int j=0;j<5;++j) cout<<' '<<mass[j]/mix.speciesMw(j);
        cout<<'\n';
      }
      continue;
    }
    for (double T : {3000.,5000.,8000.,11000.})
      for (double P : {1000.,100000.}) {
        using S = Matrix<double,11,1>;
        S x=S::Zero(), rho=S::Zero();
        mix.equilibriumComposition(T,P,x.data());
        double temp[]={T,T};
        S c=x*(P/(8.31446261815324*T));
        for (int j=0; j<5; ++j) rho[j]=c[j]*mix.speciesMw(j);
        mix.setState(rho.data(),temp,1);
        for (int k=0;k<5;++k) {
          // Suppress all other reactions without taking log(0) in Park.
          Mat isolated=rates;
          isolated.col(0).setConstant(1.e-200);
          isolated(k,0)=rates(k,0);
          Park model(isolated,mix,two);
          S mass=S::Zero();
          model.eval(rho,mass,T,T);
          double f=rates(k,0)*pow(T,rates(k,1))*exp(-rates(k,2)/T);
          double collider=0;
          for (int j=0;j<5;++j) {
            f*=pow(c[j],rates(k,4+j));
            collider+=rates(k,26+j)*c[j];
          }
          if (collider>0) f*=collider;
          check(f>0 && isfinite(f) && mass.allFinite(),"invalid equilibrium");
          double defect=0;
          for (int j=0;j<5;++j) {
            double nu=abs(rates(k,15+j)-rates(k,4+j));
            if (nu>0) defect=max(defect,abs(mass[j])/(nu*mix.speciesMw(j)*f));
          }
          cout<<two<<' '<<T<<' '<<P<<' '<<k<<' '<<f<<' '<<defect<<'\n';
        }
      }
  }
}
