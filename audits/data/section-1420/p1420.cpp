// Audit 1420: one rate rule for every pair?  E1 (2p->1s), E2 (3d->1s), M1 (1S HFS), contact annihilation on engine functions.
// Offline probe; modules unchanged.  Prints one line per pair, then the general r_ee test.
#include "modules/crem_collapse.hpp"
#include <cstdio>
#include <cmath>
int main(){
  const char* P[7][2]={{"H","proton,electron"},{"Ps","positron,electron"},{"Mu","antimuon,electron"},{"muH","proton,muon"},
                       {"MuMu","antimuon,muon"},{"ppbar","proton,antiproton"},{"tautau","antitau,tau"}};
  const double a=fineStructureConstant, h=2*pi*hbar;
  std::printf("# k pair mu_kg qdip_e qQ_e R_E1 tau2p_s A_E1 R_E2 A_E2 pAA Gp_s-1 Go_s-1 rLepEng rLepGen M1_A_s-1\n");
  for(int k=0;k<7;++k){
    applyPairFromOption(P[k][1]);
    const double mu=firstMass*secondMass/(firstMass+secondMass);
    const double e1=ebkE1Rate(2,1,1,0), e1ref=std::pow(2.0/3.0,8)*a*a*a*mu*c*c/hbar;
    const double qQ=pairQuadrupoleCharge(firstCharge,firstMass,secondCharge,secondMass)/elementaryCharge;
    const double e2=ebkE2Rate(3,2,1,0), e2ref=mu/electronMass*qQ*qQ;
    const bool paa=particleAntiparticlePair();
    const double aB=pairBohrRadius(activePair), dens=1.0/(pi*aB*aB*aB);
    const double Gp=geometricAnnihilationRateCoefficient()*paraRateQedFactor()*dens;
    const double Go=Gp*tripletRateRatio();
    double rGen=0; if(paa){ const double x=electronMass/firstMass; rGen=(x<1)?(1.0/3.0)*(1+0.5*x*x)*std::sqrt(1-x*x):0.0; }
    double hfs=0; if(k==0) hfs=1420.405751768e6; if(k==1) hfs=203.3915e9; if(k==2) hfs=4463.302765e6;
    const double m1=hfs>0?spinWaveM1Rate(h*hfs):0.0;
    std::printf("%d %s %.10e %+.12f %+.12f %.15e %.10e %.10e %.15e %.10e %d %.10e %.10e %.15e %.15e %.10e\n",k,P[k][0],mu,
      pairDipoleCharge/elementaryCharge,qQ,e1/e1ref,1.0/e1,e1,(qQ!=0?e2/e2ref:0.0),e2,int(paa),Gp,Go,leptonPairRateRatio(),rGen,m1);
  }
}
