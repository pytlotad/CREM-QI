// Audit 1432 probe: contactBarrierRadius() per pair from the engine headers; Ps against comptonBarrierRadius bit for bit.
#include "modules/contact_annihilation.hpp"
#include <cstdio>
#include <cstring>
int main(){
  const char* P[7][2]={{"H","proton,electron"},{"Ps","positron,electron"},{"Mu","antimuon,electron"},{"muH","proton,muon"},
                       {"MuMu","antimuon,muon"},{"ppbar","proton,antiproton"},{"tautau","antitau,tau"}};
  for(int k=0;k<7;++k){
    applyPairFromOption(P[k][1]);
    const double r=contactBarrierRadius(), c=comptonBarrierRadius;
    std::printf("%-7s r* %.15e m = %.6f fm  r*/a_pair %.6f  same_bits_as_compton %d\n",P[k][0],r,r*1e15,r/pairBohrRadius(activePair),
                std::memcmp(&r,&c,sizeof r)==0?1:0);
  }
}
