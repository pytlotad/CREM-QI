#include "modules/crem_collapse.hpp"
#include <cstdio>
// Audit 1330 (= p1148 + Zemach term): Audit 1148 (from p1013): S-state contact energies of hydrogen F = 1 / F = 0 (sFRule branch, 739/740) at n = 1..3,
// a = n^2 a_B, L = hbar/2; HFS = U(F1) - U(F0) in kHz; factor of the 1148 import.
int main(){
  applyPairFromOption("proton,electron");
  gSingletChannelEligible=true;   // as in a run with the channel (sFRule branch, 739/740)
  const double hP=2*pi*hbar, kHz=1e-3/hP, aB=pairBohrRadius(activePair);
  const Vec3 z{0,0,1}, x{1,0,0};
  const double s1=(firstCharge<0?-1.0:1.0), s2=(secondCharge<0?-1.0:1.0);
  for(int n=1;n<=3;++n){ const double a=n*n*aB, e=std::sqrt(1.0-0.25/(n*n));
    const Vec3 m1=z*(s1*firstMagneticMoment), m2p=z*(s2*secondMagneticMoment), m2a=z*(-s2*secondMagneticMoment);
    const double u1=spinCouplingEnergy(a,e,z,x,m1,m2p,0.5*hbar)*kHz, u0=spinCouplingEnergy(a,e,z,x,m1,m2a,0.5*hbar)*kHz;
    std::printf("n %d U_F1 %.6f U_F0 %.6f HFS_kHz %.6f centroid %.3e factor %.12f\n",n,u1,u0,u1-u0,0.75*u1+0.25*u0,
                hydrogenHyperfineTheoryFactor(a)); }
  std::printf("zemach_kHz %.6f\n", hydrogenZemachKHz1330(1418840.11));
}
