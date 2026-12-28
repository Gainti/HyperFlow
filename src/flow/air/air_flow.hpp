#pragma once
#include "io/hdf5.hpp"
#include "numerics/reconstruction/gradient.hpp"
#include "physics/chemistry/park.hpp"
#include "physics/chemistry/park_jacobian.hpp"
#include "physics/transport/neutral_diffusion.hpp"
#include "physics/transport/ambipolar.hpp"
#include <omp.h>
#include <memory>

namespace hyperflow {
// Extra conservative variables are heavy species densities and mode energy.
// U[0] is derived from these, including the mass of the neutralizing electrons.
struct AirFlow {
  using S = Matrix<double, 11, 1>;
  struct CellStats {
    int fallback = 0, trace = 0, sweeps = 0;
    double alpha = 1, cfl = 0, stiffness = 0, condition = 0, limiter = 0;
  };
  vector<CellStats> stats;
  struct Props {
    int iterations = 0;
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
  // Reuse LU storage between sweeps. Coefficients are recomputed each step.
  vector<PartialPivLU<MatrixXd>> diagonal;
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
  void properties(int i, S r);
  void gradientsAt(int i, const Stencil &ls);
  void diffuse(Face &f, int k, const Mat &C, const Mat &W,
               const vector<Grad> &raw, double wall);
  int heavy, offset;
  bool two, reference, fluxJac, modeDiffusion;
  // Mutation++ and transfer models cache the current thermodynamic state.
  vector<unique_ptr<Mutation::Mixture>> mixtures;
  vector<unique_ptr<Park>> chemistry;
  unique_ptr<ParkJacobian> analytic;
  Mutation::Mixture *mixture() { return mixtures[omp_get_thread_num()].get(); }
  vector<Props> state, next;
  vector<ExtraFlux> terms;
  vector<S> residual, source;
  Props ambient;
  Q farU;
  S fractions = S::Zero();
  double ratio, inversionMax = 20000.;
  AirFlow(H5File &h, Mat &W, Mat &U, Q far, int nf);
  S full(Props &s);
  Q initial(Props &s, Q w);
  void update(Props &s);
  bool recover(Props &s, Q &u, bool warm = false);
  void prepare(Mat &W, const Mat &U, int owned, int begin, int end);
  // Air-11 uses separate five-component ion and neutral blocks.
  vector<Grad> speciesSlope, neutralSlope, thermalSlope;
  void reconstructAir(const Mat &W, const Mat &C, const vector<Stencil> &ls,
                      const vector<vector<int>> &adj, const vector<Face> &faces, int owned);
  Q atFace(int i, V dx, Props &a, Q w);
  void face(Face &f, int k, Q l, Q r, const Mat &U, const Mat &C);
  void assemble(int i, const vector<int> &adj, const vector<Face> &faces,
                double vol);
  S localSource(Props &s);
  vector<S> correction;
  // Conservative block order: heavy densities, optional mode, momentum, energy.
  // The electron pressure work is part of the spatial residual.
  void implicitSweep(Mat &delta, const Mat &U, const Mat &R, const Mat &C,
                     const vector<vector<int>> &adj, const vector<Face> &faces,
                     const VectorXd &spec, double cfl, int N);
  bool advance(int i, double dt, Mat &trial);
  void write(H5File &ck, int owned);
  void restore(H5File &ck, Mat &U);
};
} // namespace hyperflow
