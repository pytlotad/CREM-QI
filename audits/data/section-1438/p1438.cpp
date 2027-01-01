// Audit 1438 probe: pairNuclearCutoffRadius per pair (engine headers); Ps bits against nuclearCutoff.
#include "modules/contact_annihilation.hpp"
#include <cstdio>
#include <cstring>
int main(){
  const char* P[7][2]={{"H","proton,electron"},{"Ps","electron,positron"},{"Mu","antimuon,electron"},{"muH","proton,muon"},
                       {"MuMu","muon,antimuon"},{"ppbar","proton,antiproton"},{"tautau","tau,antitau"}};
  for(int k=0;k<7;++k){
    applyPairFromOption(P[k][1]);
    const double r=pairNuclearCutoffRadius, n=nuclearCutoff;
    std::printf("%-7s cutoff %.15e m = %.6f fm  cutoff/a_pair %.6e  same_bits_as_nuclearCutoff %d\n",P[k][0],r,r*1e15,
                r/pairBohrRadius(activePair),std::memcmp(&r,&n,sizeof r)==0?1:0);
  }
}
