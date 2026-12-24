// Audit 1291 (copy of section-1014/p1014.cpp, unchanged code): Ps levels from the engine's level functions (as p629 / p640), MHz beyond Bohr: n^3S1, n^1S0 (n = 1, 2, 3), 2^3P_J,
// 2^1P1, 3^3P_J, 3^1P1; and the lines 1^3S1 - 2^3S1, HFS 1S, nu_J, 2^3S1 - 2^1P1.
#include "modules/crem_collapse.hpp"
#include <cstdio>
#include <cstdlib>
int main(){
  gSingletChannelEligible=true;
  const double hP=2*pi*hbar, MHz=1e-6/hP, aB=pairBohrRadius(activePair);
  const double mu1=firstMagneticMoment, mu2=secondMagneticMoment, s1=firstCharge<0?-1:1, s2=secondCharge<0?-1:1;
  const Vec3 z{0,0,1}, x{1,0,0};
  double T[4], S[4];
  for(int n=1;n<=3;++n){ const double a=aB*n*n, e=std::sqrt(1.0-0.25/(n*n));
    const double F=levelFineStructureEnergy(a,0.5*hbar);
    const double Ut=spinCouplingEnergy(a,e,z,x,z*(s1*mu1),z*(s2*mu2),0.5*hbar);
    const double Us=spinCouplingEnergy(a,e,z,x,z*(s1*mu1),z*(-s2*mu2),0.5*hbar);
    T[n]=(F+Ut)*MHz; S[n]=(F+Us)*MHz;
    std::printf("%d^3S1 %.6f\n%d^1S0 %.6f\n",n,T[n],n,S[n]); }
  double P2[4], P2s=0;
  for(int n=2;n<=3;++n){ const double a=aB*n*n, eP=std::sqrt(1-std::pow(1.5/n,2));
    const double FP=levelFineStructureEnergy(a,1.5*hbar);
    const double Us=spinCouplingEnergy(a,eP,z,x,z*(s1*mu1),z*(-s2*mu2),1.5*hbar);
    std::printf("%d^1P1 %.6f\n",n,(FP+Us)*MHz); if(n==2) P2s=(FP+Us)*MHz;
    for(int J=0;J<3;++J){ const double Jm=J+0.5, ct=(Jm*Jm-2.25-1)/(2*1.5), st=std::sqrt(std::max(0.0,1-ct*ct)); const Vec3 sh=x*st+z*ct;
      const double U=spinCouplingEnergy(a,eP,z,x,sh*(s1*mu1),sh*(s2*mu2),1.5*hbar);
      std::printf("%d^3P%d %.6f\n",n,J,(FP+U)*MHz); if(n==2) P2[J]=(FP+U)*MHz; } }
  const double lead=0.75*pairBindingEnergy(activePair)*MHz;
  std::printf("LINE 1S-2S_oPs %.6f\nLINE HFS1S %.6f\nLINE HFS2S %.6f\n",lead+T[2]-T[1],T[1]-S[1],T[2]-S[2]);
  for(int J=0;J<3;++J) std::printf("LINE nu%d %.6f\n",J,T[2]-P2[J]);
  std::printf("LINE 2^3S1-2^1P1 %.6f\n",T[2]-P2s);
  std::printf("CONST alpha %.13e mc2_MHz %.10e g %.12f\n",fineStructureConstant,firstMass*c*c/hP*1e-6,firstGFactor);
}
