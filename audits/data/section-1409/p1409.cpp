#include "modules/crem_collapse.hpp"
#include <cstdio>
// Audit 1409: force of the uniform static external electric field in the engine's two force sums.  One particle at the origin
// (first, then second of the pair), the other 1 m away along y, both without moments; B = 0; v = 0 and v = 0.01 c along x
// (perpendicular to E).  Check: |F(E) - F(0) - q E| / |q E| for E = 1, 100, 1e4 V/cm along +z (F(0) removes the partner's Coulomb force).
int main(){
  applyPairFromOption("proton,electron");
  gExternalMagneticField=Vec3{0,0,0};
  double worst=0.0;
  for(int which=0;which<2;++which) for(double vfrac:{0.0,0.01}) for(double EVcm:{1.0,100.0,1.0e4}) for(int sum=0;sum<2;++sum){
    auto force=[&](double Esi){
      gExternalElectricField=Vec3{0,0,Esi};
      State s{};
      s.firstPosition=which==0?Vec3{0,0,0}:Vec3{0,1.0,0};
      s.secondPosition=which==0?Vec3{0,1.0,0}:Vec3{0,0,0};
      (which==0?s.firstVelocity:s.secondVelocity)=Vec3{vfrac*c,0,0};
      MutualForces f;
      if(sum==0) f=allExternalForces(s); else { const StateHistory h{s}; f=retardedExternalForces(s,h); }
      return which==0?f.first:f.second;
    };
    const double q=which==0?firstCharge:secondCharge;
    const Vec3 F1=force(EVcm*100.0), F0=force(0.0);
    const Vec3 d=F1-F0-Vec3{0,0,q*EVcm*100.0};
    const double rel=d.norm()/std::abs(q*EVcm*100.0);
    if(rel>worst) worst=rel;
    std::printf("czastka %s q %+.6e  v %.2f c  E %8.1e V/cm  suma %-10s  F_z(pole) %+.12e N  q E %+.12e N  wzgl. %.3e\n",
      which==0?"pierwsza":"druga ",q,vfrac,EVcm,sum==0?"chwilowa":"opozniona",(F1-F0).z,q*EVcm*100.0,rel);
  }
  gExternalElectricField=Vec3{0,0,0};
  std::printf("H1409p (max wzgl. <= 1e-6): max %.3e -> %s\n",worst,worst<=1e-6?"TAK":"NIE");
}
