#include "physics/transport/neutral_diffusion.hpp"
namespace diffusion = hyperflow::diffusion;
#include <cmath>
int main() {
  using diffusion::boundedNeutralFlux;
  for (double o : {-1., -1.e-100, 0., 1.e-100, 1.}) {
    for (double x : {-3., -1., -.5, 0., .5, 1., 2., 3.}) {
      double y = boundedNeutralFlux(x,o);
      if (y != -boundedNeutralFlux(-x,-o) || std::abs(y)>2*std::abs(o) || o*y<0)
        return 1;
    }
    if (boundedNeutralFlux(o,o)!=o || boundedNeutralFlux(-o,o)!=0 ||
        boundedNeutralFlux(3*o,o)!=2*o) return 2;
    for (double x : {0.,2*o}) {
      double eps = 1.e-8;
      if (std::abs(boundedNeutralFlux(x+eps,o)-boundedNeutralFlux(x-eps,o))>2.1*eps)
        return 3;
    }
  }
}
