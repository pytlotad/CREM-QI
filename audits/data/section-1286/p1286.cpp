#include "modules/crem_collapse.hpp"
#include <cstdio>
#include <cstdlib>
// Audit 1286 = p1160 + annihilation rates (as currentAnnihilationRate at w = 1 / 0).  Audit 1160 (p1030 + p1148): engine levels of a pair given as argv[1] ("antimuon,electron" or "proton,electron"):
// S band F_nS, P levels (levelEnergyBeyondBohr - spinCouplingEnergy, as 1030), binding, and the S contact U(F=1), U(F=0) in the
// sFRule branch (gSingletChannelEligible, as 1148).  Output: key value (MHz unless stated).
int main(int argc, char** argv){
  applyPairFromOption(argc > 1 ? argv[1] : "muon,antimuon");
  gSingletChannelEligible=true;
  const double hP=2*pi*hbar, MHz=1e-6/hP, aB=pairBohrRadius(activePair);
  const bool firstLight=firstMass<secondMass;
  std::printf("alpha_inv %.9f\n",1.0/fineStructureConstant);
  std::printf("heavy_over_me %.9f\n",(firstLight?secondMass:firstMass)/electronMass);
  std::printf("binding_MHz %.6f\n",pairBindingEnergy(activePair)*MHz);
  std::printf("heavyG %.14f lightG %.14f\n",std::abs(firstLight?secondGFactor:firstGFactor),std::abs(firstLight?firstGFactor:secondGFactor));
  const double ml=firstLight?firstMagneticMoment:secondMagneticMoment, mh=firstLight?secondMagneticMoment:firstMagneticMoment;
  const double ql=firstLight?firstCharge:secondCharge, qh=firstLight?secondCharge:firstCharge;
  const double s1=(firstCharge<0?-1.0:1.0), s2=(secondCharge<0?-1.0:1.0);
  const Vec3 z{0,0,1}, x{1,0,0};
  for(int n=1;n<=3;++n){ const double a=n*n*aB, e=std::sqrt(1.0-0.25/(n*n));
    std::printf("F_%dS %.6f\n",n,levelFineStructureEnergy(a,0.5*hbar)*MHz);
    const Vec3 m1=z*(s1*firstMagneticMoment), m2p=z*(s2*secondMagneticMoment), m2a=z*(-s2*secondMagneticMoment);
    const double u1=spinCouplingEnergy(a,e,z,x,m1,m2p,0.5*hbar)*MHz, u0=spinCouplingEnergy(a,e,z,x,m1,m2a,0.5*hbar)*MHz;
    std::printf("U_%dS_F1 %.9f U_%dS_F0 %.9f HFS_%dS %.9f centroid %.3e\n",n,u1,n,u0,n,u1-u0,0.75*u1+0.25*u0);
    for(int l=1;l<n;++l){ const double L=(l+0.5)*hbar, el=std::sqrt(1.0-std::pow((l+0.5)/n,2));
      for(int par:{-1,1}){
        const Vec3 mL=z*(par*(ql<0?-1.0:1.0)*ml), mH=x*((qh<0?-1.0:1.0)*mh);
        const Vec3 M1=firstLight?mL:mH, M2=firstLight?mH:mL;
        std::printf("F_%d%c%d/2 %.6f\n",n,"SPDFG"[l],2*l+par,(levelEnergyBeyondBohr(a,el,z,x,M1,M2,L)-spinCouplingEnergy(a,el,z,x,M1,M2,L))*MHz); } } }
  { const double a1=pairBohrRadius(activePair), rho=quiggaRosnerContactDensity(a1,0.5*hbar), k=geometricAnnihilationRateCoefficient();
    const double gp=k*paraRateQedFactor()*rho, go=gp*threePhotonRateRatio();
    std::printf("contact_distance_m %.9e rho_m3 %.9e coef_m3s %.9e\n",pairContactDistance(),rho,k);
    std::printf("paraQed %.12f threePhotonRatio %.12e\n",paraRateQedFactor(),threePhotonRateRatio());
    std::printf("tau_para_s %.9e tau_ortho_s %.9e\n",1.0/gp,1.0/go); }
}
