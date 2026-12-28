#include "physics/chemistry/park_jacobian.hpp"
#include <Constants.h>
#include <HarmonicOscillator.h>
#include <MillikanWhite.h>
#include <cmath>
#include <ParticleRRHO.h>
#include <LookupTable.h>
#include <Utilities.h>

namespace hyperflow {
namespace {
// Match the installed Mutation++ RrhoDB electronic table. Its interpolated
// Boltzmann moments are piecewise linear, so the continuous heat capacity
// and Gibbs-Helmholtz identity alone do not differentiate the discrete EOS.
struct Boltzmann {
  struct DataProvider {
    vector<Mutation::Thermodynamics::ParticleRRHO> particles;
    vector<double> samples;
  };
  void operator()(double T, double *out, DataProvider &db) const {
    db.samples.push_back(T);
    for (auto &p : db.particles) {
      out[0]=out[1]=out[2]=0;
      for (size_t j=0; j<p.nElectronicLevels(); ++j) {
        auto [g,theta]=p.electronicEnergy(j);
        double w=g*exp(-theta/T);
        out[0]+=w;
        out[1]+=w*theta;
        out[2]+=w*theta*theta;
      }
      out+=3;
    }
    // A linear identity column leaves the subdivision error unchanged.
    *out=T;
  }
};
} // namespace

void ParkJacobian::buildTable(Mutation::Mixture &mix) {
  using namespace Mutation::Utilities;
  Boltzmann::DataProvider db;
  IO::XmlDocument xml(databaseFileName("species.xml","thermo"));
  for (int i=0; i<5; ++i) {
    auto sp=xml.root().findTagWithAttribute("species","name",mix.speciesName(i));
    check(sp!=xml.root().end(),"missing RRHO species");
    auto entry=sp->findTagWithAttribute("thermodynamics","type","RRHO");
    check(entry!=sp->end(),"missing RRHO parameters");
    db.particles.emplace_back(*entry);
  }
  // RrhoDB.cpp uses these endpoints, relative interpolation tolerance and
  // all three moments to choose knots. Query the public nearest-index API
  // to distinguish retained knots from the adaptive builder's trial points.
  LookupTable<double,double,Boltzmann> table(50.,50000.,16,db,.005);
  sort(db.samples.begin(),db.samples.end());
  for (double T : db.samples) {
    if (!nodes.empty() && nodes.back().T==T) continue;
    double values[16];
    table.lookup(T,values,NEAREST_INDEX);
    if (values[15]!=T) continue;
    Node node;
    node.T=T;
    for (int i=0; i<5; ++i) {
      node.z[i]=values[3*i];
      node.m[i]=values[3*i+1];
    }
    nodes.push_back(node);
  }
  check(nodes.size()==table.nIndices() && nodes.size()>1,"RRHO interpolation knots");
}

void ParkJacobian::electronic(double T, Q &correction, Q &capacity) const {
  auto hi=lower_bound(nodes.begin()+1,nodes.end()-1,T,
                      [](const Node &n,double t){return n.T<t;});
  const auto &lo=*(hi-1);
  double dt=hi->T-lo.T;
  Q dz=(hi->z-lo.z)/dt, dm=(hi->m-lo.m)/dt;
  Q z=lo.z+(T-lo.T)*dz, m=lo.m+(T-lo.T)*dm;
  // g_el/RT = -ln Z and e_el/R = M/Z. Use the left slope at a knot.
  correction=(T*dz-m/T).cwiseQuotient(z);
  capacity=(dm-dz.cwiseProduct(m.cwiseQuotient(z))).cwiseQuotient(z);
}
ParkJacobian::ParkJacobian(Mutation::Mixture &mix, Mat table) : rates(std::move(table)) {
  check(mix.nSpecies()==5 && rates.rows()==5 && rates.cols()==37, "Park Air-5 Jacobian");
  buildTable(mix);
  Mutation::Thermodynamics::HarmonicOscillatorDB ho;
  Mutation::Transfer::MillikanWhiteModelDB mwdb(mix);
  for (int i=0; i<5; ++i) {
    mw[i] = mix.speciesMw(i);
    if (i<2) continue; // N and O have no vibrational oscillator.
    auto oscillator = ho.create(mix.speciesName(i));
    check(oscillator.characteristicTemperatures().size()==1, "Air-5 diatomic oscillator");
    double theta = oscillator.characteristicTemperatures()[0];
    auto model = mwdb.create(mix.speciesName(i), theta);
    const auto &data = model.data();
    // 1/tau_Park = collision * c_i * T^(-3/2), using the library's
    // limiting cross section (proportional to T^-2) and molecular speed.
    double collision = Mutation::NA * sqrt(8*Mutation::RU/(Mutation::PI*mw[i]))
                       * data.limitingCrossSection(1.);
    vibrators.push_back({i, data.a().matrix(), data.b().matrix(), theta, collision});
  }
}

ParkJacobian::Derivatives ParkJacobian::evaluate(Mutation::Mixture &mix,
    const Q &rho, const V &velocity, double T, double Tv, const Q &omega) const {
  using Row = Matrix<double,1,10>;
  double temperatures[] = {T,Tv}, energies[10], cv[10];
  mix.setState(rho.data(), temperatures, 1);
  mix.getEnergiesMass(energies);
  mix.getCvsMass(cv);
  Map<Q> e(energies), ev(energies+5), cr(cv), cvv(cv+5);
  Q correction, unused, mode;
  electronic(T,correction,unused);
  electronic(Tv,unused,mode);
  for (const auto &v : vibrators) {
    double a=v.theta/expm1(v.theta/Tv);
    mode[v.index]+=a*(a+v.theta)/(Tv*Tv);
  }
  cvv=Mutation::RU*mode.cwiseQuotient(mw);
  const double Ct = rho.dot(cr), Cv = rho.dot(cvv);
  check(Ct>0 && Cv>0, "nonpositive Park heat capacity");
  // Subtract mode energy before differentiating translational energy.
  // At fixed momentum d(-kinetic energy)/d rho_s = |u|^2/2.
  Row dT = Row::Zero(), dTv = Row::Zero();
  dT.head<5>() = (ev-e).transpose();
  dT.head<5>().array() += .5*velocity.squaredNorm();
  dT[5] = -1;
  dT.segment<3>(6) = -velocity.transpose();
  dT[9] = 1;
  dT /= Ct;
  dTv.head<5>() = -ev.transpose();
  dTv[5] = 1;
  dTv /= Cv;

  Q c = rho.cwiseQuotient(mw), g, h;
  const double C = c.sum();
  Derivatives jac = Derivatives::Zero();
  jac.row(6) = Mutation::RU*C*dT;
  jac.row(6).head<5>() += Mutation::RU*T*mw.cwiseInverse().transpose();
  mix.speciesGOverRT(T,mix.standardStateP(),g.data());
  mix.speciesHOverRT(T,h.data());
  h += correction;
  // Match the concentration standard state in Park::eval, which uses
  // this SI constant. RRHO pressure and relaxation use Mutation::RU.
  constexpr double R = 8.31446261815324;
  for (int k=0; k<rates.rows(); ++k) {
    const double *r = rates.row(k).data();
    Map<const Q> left(r+4), right(r+15), weights(r+26);
    Q nu = right-left;
    double b=r[1], theta=r[2];
    bool dissociation = r[3]==.5;
    check(dissociation || r[3]==1., "unsupported Air-5 control temperature");
    double control = dissociation ? sqrt(T*Tv) : T;
    Row dlogControl = dT/T;
    if (dissociation) dlogControl = .5*(dlogControl+dTv/Tv);
    double logK = nu.sum()*log(mix.standardStateP()/(R*T))-nu.dot(g);
    // Gibbs-Helmholtz: d ln Kc / d ln T = sum nu_s (h_s/RT - 1).
    double dlogK = nu.dot(h)-nu.sum();
    double f=exp(log(r[0])+b*log(control)-theta/control);
    double rev=exp(log(r[0])+b*log(T)-theta/T-logK);
    Row df=f*(b+theta/control)*dlogControl;
    Row dr=rev*(b+theta/T-dlogK)*dT/T;
    // Differentiate each concentration factor before multiplying. This
    // retains the derivative of a missing reactant without dividing by zero.
    auto multiply = [&](double &rate, Row &deriv, const Q &order) {
      for (int j=0; j<5; ++j)
        for (int m=0; m<order[j]; ++m) {
          deriv *= c[j];
          deriv[j] += rate/mw[j];
          rate *= c[j];
        }
    };
    multiply(f,df,left);
    multiply(rev,dr,right);
    Row extent = df-dr;
    if (weights.maxCoeff()>0) {
      extent *= weights.dot(c);
      extent.head<5>() += (f-rev)*weights.cwiseQuotient(mw).transpose();
    }
    jac.topRows<5>().noalias() += nu.cwiseProduct(mw)*extent;
  }
  jac.row(5) = ev.transpose()*jac.topRows<5>() + omega.dot(cvv)*dTv;
  // Differentiate Mutation++ OmegaVT, including both relaxation times.
  // tau_MW = ONEATM * sum(c_j exp_j)/(RU T C^2).
  double tf=pow(T,-1./3.);
  for (const auto &v : vibrators) {
    int i=v.index;
    Q factors=(v.a.array()*(tf-v.b.array())-18.42).exp().matrix();
    double B=c.dot(factors), tau=Mutation::ONEATM*B/(Mutation::RU*T*C*C);
    Row dtau = -tau*(1+tf*c.dot(factors.cwiseProduct(v.a))/(3*B))*dT/T;
    dtau.head<5>() += tau*((factors.array()/B-2/C)/mw.array()).matrix().transpose();
    // Use inverse Park time to keep the zero-molecule limit regular.
    double coeff=v.collision/(T*sqrt(T)), z=coeff*c[i], den=1+tau*z;
    Row dz = -1.5*z*dT/T;
    dz[i] += coeff/mw[i];
    double freq=z/den;
    Row dfreq=(dz-z*z*dtau)/(den*den);
    double a=v.theta/expm1(v.theta/T), b=v.theta/expm1(v.theta/Tv);
    Row denergy=a*(a+v.theta)/(T*T)*dT-b*(b+v.theta)/(Tv*Tv)*dTv;
    jac.row(5) += Mutation::RU*c[i]*((a-b)*dfreq+freq*denergy);
    jac(5,i) += Mutation::RU*(a-b)*freq/mw[i];
  }
  check(jac.allFinite(), "nonfinite analytic Park Jacobian");
  return jac;
}
} // namespace hyperflow
