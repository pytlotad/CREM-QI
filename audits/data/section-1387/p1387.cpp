#include "modules/crem_collapse.hpp"
#include <cstdio>
// Audit 1387: probe on the ENGINE functions after import 28 (leptonPairRateRatio, tripletRateRatio): the rates as currentAnnihilationRate at
// w = 1 / 0.  argv[1]: "electron,positron" or "muon,antimuon".  Run with and without CREM_NO_MUMU_EE=1.
int main(int argc, char** argv){
  applyPairFromOption(argc > 1 ? argv[1] : "muon,antimuon");
  const double a1=pairBohrRadius(activePair), rho=quiggaRosnerContactDensity(a1,0.5*hbar), k=geometricAnnihilationRateCoefficient();
  const double gp=k*paraRateQedFactor()*rho, go=gp*tripletRateRatio(), g3=gp*threePhotonRateRatio();
  std::printf("r_ee %.12e threePhotonRatio %.12e tripletRatio %.12e\n",leptonPairRateRatio(),threePhotonRateRatio(),tripletRateRatio());
  std::printf("tau_para_s %.9e tau_ortho_s %.9e tau_ortho_3g_s %.9e BR_ee %.9f\n",1.0/gp,1.0/go,1.0/g3,(go-g3)/go);
}
