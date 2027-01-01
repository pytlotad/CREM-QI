// Audit 1429 probe: which species-gated level-QED functions act on which pair (engine headers, modules unchanged).
// Columns per prereg: A6 PL HL HF NG(point) VP LP; a = 4 a_pair (n = 2); S: L = 0.5 hbar, P: L = 1.5 hbar.
#include "modules/crem_collapse.hpp"
#include <cstdio>
#include <algorithm>
int main(){
  const char* P[7][2]={{"H","proton,electron"},{"Ps","positron,electron"},{"Mu","antimuon,electron"},{"muH","proton,muon"},
                       {"MuMu","antimuon,muon"},{"ppbar","proton,antiproton"},{"tautau","antitau,tau"}};
  std::printf("# pair A6 PL HL HF NG point VP LP | PL_S PL_P HL_S HL_P HF VP_S VP_P LP\n");
  for(int k=0;k<7;++k){
    applyPairFromOption(P[k][1]);
    const double a=4.0*pairBohrRadius(activePair), LS=0.5*hbar, LPp=1.5*hbar;
    const int A6=positroniumAlpha6Active()?1:0;
    const double plS=positroniumLambShift(a,LS), plP=positroniumLambShift(a,LPp);
    const double hlS=hydrogenLambShift(a,LS), hlP=hydrogenLambShift(a,LPp);
    const double hf=hydrogenHyperfineTheoryFactor(a);
    bool pn=false; const bool ng=qedNucleusGate(std::min(firstMass,secondMass),std::max(firstMass,secondMass),pn);
    const double vpS=muonicVacuumPolarization(a,LS), vpP=muonicVacuumPolarization(a,LPp);
    const double lp=leptonPairRateRatio();
    std::printf("%-7s %d %d %d %d %d %d %d %d | %.6e %.6e %.6e %.6e %.12f %.6e %.6e %.12f\n",P[k][0],A6,
      (plS!=0.0||plP!=0.0)?1:0,(hlS!=0.0||hlP!=0.0)?1:0,hf!=1.0?1:0,ng?1:0,pn?1:0,(vpS!=0.0||vpP!=0.0)?1:0,lp>0.0?1:0,
      plS,plP,hlS,hlP,hf,vpS,vpP,lp);
  }
}
