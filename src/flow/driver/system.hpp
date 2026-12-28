#pragma once
#include "parallel/halo.hpp"
#include "numerics/reconstruction/gradient.hpp"
#ifdef AIR_FLOW
#include "flow/air/air_flow.hpp"
#endif

namespace hyperflow {
// Non-owning views over a single run. Halo rows follow the owned rows.
struct FlowSystem {
  int N, owned;
  const Mat &C, &P, &ids;
  const Q &far;
  vector<Face> &faces;
  const vector<vector<int>> &adj;
  const vector<Stencil> &ls;
  Mat &U, &W, &R;
  VectorXd &spec;
  vector<Grad> &raw, &slope;
#ifdef AIR_FLOW
  AirFlow *air;
#endif
#ifdef DISTRIBUTED
  Halo &halo;
  void beginFluxes();
  void finishFluxes();
#endif
  void prepare(bool secondOrder);
  void computeFluxes(bool secondOrder, bool wallsOnly = false);
  Q assemble();
  void advance(Mat &trial, Mat &delta, bool implicit, bool localStep, bool physical,
               double relaxation, double cfl, double &dt, int &retries, int &fallback,
               int &traceFallback, double &minCfl, double &maxCfl);
};
} // namespace hyperflow
