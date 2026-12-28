#pragma once
#include "flow/driver/system.hpp"
#include <fstream>

namespace hyperflow {
// Rank-local extensive quantities. Combine signed fluxes before normalization.
struct Engineering {
  ofstream log{"engineering.csv"};
  Vector2d net, throughput;
  double charge, radius, nose, heat, gradient, shock, limiter, minPartial;
  int limited, negative;
  Engineering() {
    log.precision(17);
    log << "step,cells,N_out,N_abs,O_out,O_abs,peak_charge_relative,min_wall_r,"
           "nose_x,stagnation_W_m2,peak_dp_dx,shock_x,limited_cells,"
           "peak_limiter_strength,negative_cells,min_partial,peak_condition,"
           "peak_stiffness,min_alpha,peak_iterations,sweeps,trace_count\n";
  }
  void sample(const FlowSystem &s, bool second) {
    net.setZero();
    throughput.setZero();
    radius = minPartial = 1.e300;
    nose = heat = gradient = shock = charge = limiter = 0;
    limited = negative = 0;
#ifdef AIR_FLOW
    auto *a = s.air;
    // N, O, NO, N2, O2 in both blocks. Convert heavy mass to neutral
    // atomic mass using the actual (possibly ionic) molar masses.
    Matrix<double,2,11> elements = Matrix<double,2,11>::Zero();
    if (a) {
      Matrix<double,2,5> atoms;
      atoms << 1,0,1,2,0, 0,1,1,0,2;
      for (int j=0; j<a->heavy; ++j)
        for (int k=0; k<2; ++k)
          elements(k,j) = atoms(k,j%5)*a->molecularWeight[a->heavy-5+a->offset+k]
                          /a->molecularWeight[j+a->offset];
    }
#endif
    for (size_t k=0; k<s.faces.size(); ++k) {
      const auto &f = s.faces[k];
      if (f.j >= 0) continue;
#ifdef AIR_FLOW
      if (a) {
        Vector2d flux = elements*a->terms[k].flux*f.a;
        net += flux;
        throughput += flux.cwiseAbs();
      }
#endif
      // Axisymmetric blunt body, flow along positive x. Compare adjacent
      // cell pressures along the axis, including partition neighbours.
      if (s.C(f.i,4)<=0 || s.far[1]<=0) continue;
      if (f.bc>=3 && f.bc<=5 && f.n[0]>0 && f.x[1]<radius) {
        radius=f.x[1]; nose=f.x[0]; heat=f.heat;
      }
      if (f.bc==6)
        for (auto &[j,d] : s.ls[f.i].offsets) {
          if (d[0]<=abs(d[1])) continue;
          double g=(s.W(j,4)-s.W(f.i,4))/d[0];
          if (g>gradient) {
            gradient=g;
            shock=.5*(s.C(j,0)+s.C(f.i,0));
          }
        }
    }
    for (int i=0; i<s.owned; ++i) {
      bool bad = s.W(i,0)<=0 || s.W(i,4)<=0;
      double strength = 0;
      if (second)
        for (int j=0; j<5; ++j) {
          double norm=s.raw[i].row(j).norm();
          if (norm>0) strength=max(strength,1-s.slope[i].row(j).norm()/norm);
        }
#ifdef AIR_FLOW
      if (a) {
        const auto &p=a->state[i];
        minPartial=min(minPartial,p.rho.head(a->heavy).minCoeff());
        bad |= p.rho.minCoeff()<0;
        if (second) {
          strength=max(strength,a->stats[i].limiter);
          a->stats[i].limiter=strength;
        }
        if (a->offset) {
          double ions=0;
          for (int j=0; j<5; ++j) ions+=p.rho[j]/a->molecularWeight[j+1];
          double electrons=p.ne/6.02214076e23;
          if (ions+electrons>0)
            charge=max(charge,abs(ions-electrons)/(ions+electrons));
        }
      }
#endif
      negative+=bad;
      limited+=strength>1.e-12;
      limiter=max(limiter,strength);
    }
    if (minPartial==1.e300) minPartial=0;
  }
  void write(int step, const FlowSystem &s) {
    double condition=0, stiffness=0, alpha=1;
    int iterations=0;
    long long sweeps=0, trace=0;
#ifdef AIR_FLOW
    if (s.air)
      for (int i=0; i<s.owned; ++i) {
        const auto &v=s.air->stats[i];
        condition=max(condition,v.condition);
        stiffness=max(stiffness,v.stiffness);
        alpha=min(alpha,v.alpha);
        iterations=max(iterations,s.air->state[i].iterations);
        sweeps+=v.sweeps;
        trace+=v.trace;
      }
#endif
    log << step << ',' << s.owned << ',' << net[0] << ',' << throughput[0]
        << ',' << net[1] << ',' << throughput[1] << ',' << charge << ',' << radius
        << ',' << nose << ',' << heat << ',' << gradient << ',' << shock
        << ',' << limited << ',' << limiter << ',' << negative << ',' << minPartial
        << ',' << condition << ',' << stiffness << ',' << alpha << ',' << iterations
        << ',' << sweeps << ',' << trace << '\n';
  }
#ifdef AIR_FLOW
  void spatial(const FlowSystem &s) {
    if (!s.air) return;
    ofstream out("cell_health.csv");
    out.precision(17);
    out << "cell_id,x,y,z,fallback_count,trace_count,sweeps,positivity_alpha,local_cfl,"
           "source_stiffness,limiter_strength,temperature_recovery_iterations,jacobian_condition_estimate\n";
    for (int i=0; i<s.owned; ++i) {
      const auto &v=s.air->stats[i];
      out << s.ids(i) << ',' << s.C(i,0) << ',' << s.C(i,1) << ',' << s.C(i,2)
          << ',' << v.fallback << ',' << v.trace << ',' << v.sweeps << ',' << v.alpha
          << ',' << v.cfl << ',' << v.stiffness << ',' << v.limiter << ','
          << s.air->state[i].iterations << ',' << v.condition << '\n';
    }
  }
#endif
};
}
