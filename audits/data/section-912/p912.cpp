// Audit 912: engine level energies for the prototype target (as ../section-721/p721.cpp and ../section-640/p640.cpp).
// argv[1] = pair option ("proton,electron" / "positron,electron").  Run once with the default engine (mode A: F_eng, U) and once with
// CREM_NO_SOMMERFELD_S=1 CREM_NO_S_CONTACT_ENERGY=1 CREM_NO_H_LAMB=1 CREM_NO_PS_LAMB=1 (mode B: F_cl, classical part at Langer L).
// Output: key value, energies in MHz.
#include "modules/crem_collapse.hpp"
#include <cstdio>
#include <cstdlib>
#include <cmath>
int main(int argc,char** argv){
  if(argc>1) applyPairFromOption(argv[1]);
  gSingletChannelEligible=true;
  const double MHz=1e-6/(2*pi*hbar), aB=pairBohrRadius(activePair);
  const double s1=firstCharge<0?-1:1, s2=secondCharge<0?-1:1, m1=firstMagneticMoment, m2=secondMagneticMoment;
  std::printf("alpha_inv %.9f\nbinding_MHz %.6f\nmass_ratio %.9f\n",1.0/fineStructureConstant,pairBindingEnergy(activePair)*MHz,secondMass/firstMass);
  const Vec3 z{0,0,1}, x{1,0,0};
  const int st[3][2]={{1,1},{2,1},{2,3}};
  for(auto& s:st){ const int n=s[0]; const double L=0.5*s[1], a=n*n*aB, e=std::sqrt(1.0-L*L/(n*n));
    std::printf("F_n%d_L%d %.6f\n",n,s[1],levelFineStructureEnergy(a,L*hbar)*MHz);
    std::printf("U1_n%d_L%d %.6f\n",n,s[1],spinCouplingEnergy(a,e,z,x,z*(s1*m1),z*(s2*m2),L*hbar)*MHz);      // parallel spins: F = 1 / o-Ps
    std::printf("U0_n%d_L%d %.6f\n",n,s[1],spinCouplingEnergy(a,e,z,x,z*(s1*m1),z*(-s2*m2),L*hbar)*MHz); }   // antiparallel: F = 0 / p-Ps
}
