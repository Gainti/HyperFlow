#include "flow/air/air_flow.hpp"
#include <iostream>
using namespace hyperflow;

// Independently perturb the actual conservative state and use the production
// energy inversions and unmodified Park/OmegaVT sources as the reference.
int main(int argc, char **argv) {
  if (argc!=2) return 2;
  H5File h(argv[1], H5F_ACC_RDONLY);
  Mat W=readData(h,"initial",5), U(W.rows(),5);
  AirFlow air(h,W,U,readData(h,"far",5).row(0),0);
  check(bool(air.analytic),"analytic option");
  using Rates = Matrix<double,7,1>;
  V vel(3100.,-370.,140.);
  for (int k=0; k<5; ++k) {
    Q rho;
    rho << .003,.002,.005,.06,.03;
    if (k==2) rho << 0,0,0,.0767,.0233;
    if (k==3) rho << .02,.01,0,.07,0;
    double t[][2]={{7800,3600},{5100,7500},{6300,2800},{10500,10500},{300,300}};
    auto &temp=t[k];
    double energy[2];
    air.mixture()->setState(rho.data(),temp,1);
    air.mixture()->mixtureEnergies(energy);
    Matrix<double,10,1> x;
    x << rho,rho.sum()*energy[1],rho.sum()*vel,
         rho.sum()*(energy[0]+.5*vel.squaredNorm());
    auto sample = [&](int j, double dx) {
      auto y=x;
      y[j]+=dx;
      AirFlow::Props s;
      s.rho.head<5>()=y.head<5>();
      s.rho[10]=y[5];
      Q u;
      u << y.head<5>().sum(),y.tail<4>();
      check(air.recover(s,u),"perturbed state");
      auto source=air.localSource(s);
      Rates values;
      values << source.head<5>(),source[10],s.p;
      return values;
    };
    Rates val=sample(0,0);
    auto jac=air.analytic->evaluate(*air.mixture(),rho,vel,temp[0],temp[1],val.head<5>());
    double worst=0;
    for (int j=0; j<10; ++j) {
      double scale=j<5 ? rho.sum() : abs(x[j]);
      // Absent species need a smaller one-sided step to resolve the
      // quadratic recombination terms coupled to the energy inversion.
      double dx=(x[j]==0 ? 1.e-6 : 1.e-5)*scale;
      Rates fd;
      if (x[j]==0)
        fd=(-3*val+4*sample(j,dx)-sample(j,2*dx))/(2*dx);
      else
        fd=(sample(j,dx)-sample(j,-dx))/(2*dx);
      for (int i=0; i<7; ++i) {
        double error=abs(jac(i,j)-fd[i])/
          max({abs(jac(i,j)),abs(fd[i]),abs(val[i])/scale,1.e-20});
        worst=max(worst,error);
        if (!(error<1.e-5)) {
          cerr<<"state "<<k<<" row "<<i<<" col "<<j<<" analytic "<<jac(i,j)
              <<" fd "<<fd[i]<<" scaled error "<<error<<endl;
          return 1;
        }
      }
      auto species=jac.col(j).head<5>();
      Q mol=species.cwiseQuotient(air.molecularWeight.head<5>());
      double bound=1.e-12*mol.cwiseAbs().sum();
      check(abs(mol[0]+mol[2]+2*mol[3])<=bound &&
            abs(mol[1]+mol[2]+2*mol[4])<=bound, "element balance");
      check(abs(species.sum())<=1.e-12*species.cwiseAbs().sum(),"mass balance");
    }
    cout<<"state "<<k<<" max scaled error "<<worst<<"\n";
  }
}
