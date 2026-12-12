#include "modules/crem_collapse.hpp"
#include <cstdio>
// Audit 1028: hydrogen n = 2 levels of the engine for the comparison with Yerokhin, Pachucki, Patkos (arXiv:1809.00462).
// F as in p1013/p1027 (levelEnergyBeyondBohr minus spin coupling; S: levelFineStructureEnergy), the Lamb import alone
// (hydrogenLambShift at Langer, hydrogenAlpha6JSplit), the Bethe logarithms, constants.  Run with and without CREM_NO_H_LAMB=1.
int main(){
  applyPairFromOption("proton,electron");
  const double hP=2*pi*hbar, MHz=1e-6/hP, aB=pairBohrRadius(activePair);
  const bool firstLight=firstMass<secondMass;
  std::printf("alpha %.15e\n",fineStructureConstant);
  std::printf("me_c2_MHz %.9f\n",electronMass*c*c*MHz);
  std::printf("mp_over_me %.12f\n",(firstLight?secondMass:firstMass)/electronMass);
  std::printf("binding_MHz %.9f\n",pairBindingEnergy(activePair)*MHz);
  std::printf("lnk0_2S %.12f\nlnk0_2P %.12f\n",betheLogarithmTable[betheLogarithmIndex(2,0)],betheLogarithmTable[betheLogarithmIndex(2,1)]);
  const double ml=firstLight?firstMagneticMoment:secondMagneticMoment, mh=firstLight?secondMagneticMoment:firstMagneticMoment;
  const double ql=firstLight?firstCharge:secondCharge, qh=firstLight?secondCharge:firstCharge;
  const Vec3 z{0,0,1}, x{1,0,0};
  const int n=2; const double a=n*n*aB;
  std::printf("F_2S %.9f\n",levelFineStructureEnergy(a,0.5*hbar)*MHz);
  const double L=1.5*hbar, el=std::sqrt(1.0-std::pow(1.5/n,2));
  for(int par:{-1,1}){
    const Vec3 mL=z*(par*(ql<0?-1.0:1.0)*ml), mH=x*((qh<0?-1.0:1.0)*mh);
    const Vec3 M1=firstLight?mL:mH, M2=firstLight?mH:mL;
    std::printf("F_2P%d/2 %.9f\n",2+par,(levelEnergyBeyondBohr(a,el,z,x,M1,M2,L)-spinCouplingEnergy(a,el,z,x,M1,M2,L))*MHz); }
  std::printf("Lamb_2S %.9f\n",hydrogenLambShift(a,0.5*hbar)*MHz);
  std::printf("Lamb_2P_avg %.9f\n",hydrogenLambShift(a,1.5*hbar)*MHz);
  std::printf("Jsplit_2P1/2 %.9f\n",hydrogenAlpha6JSplit(a,1,1.0*hbar)*MHz);
}
