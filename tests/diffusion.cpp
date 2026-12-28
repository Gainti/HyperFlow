#include "physics/transport/ambipolar.hpp"
namespace diffusion = hyperflow::diffusion;
#include <cmath>
#include <iostream>
using namespace diffusion;
int main() {
  Species mw = Species::Constant(.028);
  mw[0] = 5.485799e-7;
  mw[1] -= mw[0];
  mw[10] = .032;
  for (double ion : {0., 1e-12, 1e-3}) {
    Data a, b;
    a.mole[0] = a.mole[1] = ion;
    a.mole[9] = .8 - 2 * ion;
    a.mole[10] = .2;
    b.mole[0] = b.mole[1] = ion * 2;
    b.mole[9] = .6 - 4 * ion;
    b.mole[10] = .4;
    for (Data *t : {&a, &b}) {
      t->pressure = 1.e5 * t->mole;
      t->resistance.setConstant(1.e4);
      t->resistance.diagonal().setZero();
    }
    Species J = stefanMaxwell(a, b, mw, .1);
    double current = J[1] / mw[1] - J[0] / mw[0];
    if (std::abs(J.sum()) > 1.e-16 || std::abs(current) > 1.e-17 || J[9] <= 0)
      return 1;
    if (!ion && (J[0] != 0 || J[1] != 0))
      return 2;
    if ((J + stefanMaxwell(b, a, mw, .1)).norm() > 1e-18)
      return 3;
    if (ion) {
      Species yl=mw.cwiseProduct(a.mole), yr=mw.cwiseProduct(b.mole);
      yl /= yl.sum();
      yr /= yr.sum();
      Species left=Species::Zero(), right=Species::Zero();
      left.head<10>()=yl.tail<10>();
      right.head<10>()=yr.tail<10>();
      Species trial=J;
      trial[1]=1.;
      Species reverse=-trial;
      if (!limit(trial,mw,yl,yr,left,right,1.,true)) return 4;
      limit(reverse,mw,yr,yl,right,left,1.,true);
      if (std::abs(trial.sum())>1e-16 ||
          std::abs(trial[1]/mw[1]-trial[0]/mw[0])>1.e-16 ||
          (reverse+trial).norm()>1e-16 ||
          trial[1]>left[0]*(1+1e-12) || std::abs(trial[9])<1e-12) return 5;
    }
    std::cout << ion << " " << J.sum() << " " << current << "\n";
  }
}
