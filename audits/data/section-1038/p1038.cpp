#include "modules/crem_collapse.hpp"
#include <cstdio>
// Audit 1038 (copy of p1036 with v/c = 0.01, 0.1, 0.5, 0.9; B = 1 T; D = 1 m): spin dependence of the engine's cyclotron rate for a (nearly) free electron in the uniform external field.
// Electron at the origin, v along x, B along z; proton at distance D along y, at rest, without a moment.  The electron's
// moment parallel / antiparallel to B; acceleration from the engine's force sums through relativisticAcceleration.
// C_E = [(omega_par - omega_anti)/omega_c'] / [hbar omega_c/(m c^2)], omega = a_perp/|v|, omega_c' = |q|B/(gamma m).
int main(){
  applyPairFromOption("proton,electron");
  const bool eFirst=firstCharge<0.0;
  const double q=eFirst?firstCharge:secondCharge, m=eFirst?firstMass:secondMass;
  const double mu=std::abs(eFirst?firstMagneticMoment:secondMagneticMoment);
  std::printf("pierwsza czastka q %+.6e, druga q %+.6e; elektron = %s; |mu_e| %.9e J/T\n",firstCharge,secondCharge,eFirst?"pierwsza":"druga",mu);
  for(double beta:{0.01,0.1,0.5,0.9}) for(int sum=0;sum<2;++sum){ const double B=1.0, D=1.0;
    const double v=beta*c, gam=1.0/std::sqrt(1.0-v*v/(c*c)), omegaRef=std::abs(q)*B/(gam*m), x=hbar*std::abs(q)*B/(m*m*c*c);
    gExternalMagneticField=Vec3{0,0,B};
    double om[2];
    for(int k=0;k<2;++k){
      const Vec3 mom{0,0,k==0?mu:-mu}, vel{v,0,0};
      State s{};
      Vec3& ep=eFirst?s.firstPosition:s.secondPosition; Vec3& pp=eFirst?s.secondPosition:s.firstPosition;
      ep=Vec3{0,0,0}; pp=Vec3{0,D,0};
      (eFirst?s.firstVelocity:s.secondVelocity)=vel;
      (eFirst?s.firstDipole:s.secondDipole)=mom;
      (eFirst?s.firstProperDipole:s.secondProperDipole)=mom;
      (eFirst?s.firstElectricDipole:s.secondElectricDipole)=cross(vel,mom)*(1.0/(c*c));
      MutualForces f;
      if(sum==0) f=allExternalForces(s); else { const StateHistory h{s}; f=retardedExternalForces(s,h); }
      const Vec3 a=relativisticAcceleration(vel,eFirst?f.first:f.second,m);
      om[k]=std::sqrt(a.y*a.y+a.z*a.z)/v;   // perpendicular to v
      // the proton's Coulomb pull is along +y like the cyclotron force for q<0, v=+x, B=+z: same in both spin states
    }
    const double CE=((om[0]-om[1])/omegaRef)/x;
    std::printf("v/c %.2f gamma %.9f B %7.1e T  D %7.1e m  suma %-12s omega_par %.15e omega_anti %.15e  omega_c' %.15e  x %.6e  C_E %+.6e\n",
      beta,gam,B,D,sum==0?"chwilowa":"opozniona",om[0],om[1],omegaRef,x,CE);
  }
  gExternalMagneticField=Vec3{0,0,0};
}
