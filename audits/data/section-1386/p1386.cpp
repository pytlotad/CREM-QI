#include "modules/crem_collapse.hpp"
#include <cstdio>
#include <cmath>
// Audit 1386: probe = the rate block of p1286 (as currentAnnihilationRate at w = 1 / 0) + the one-photon channel of the triplet into a lighter
// lepton pair, import #28 (probe only, the engine is unchanged): Gamma(3S1 -> e+ e-) = r_ee x k rho at leading order, with
// r_ee = (1/3)(1 + x^2/2) sqrt(1 - x^2), x = m_e / m (constituent mass m; 4 m_e^2 / M^2 = x^2 for M = 2 m), no QED factor.  r_ee = 0 when the
// constituent is not heavier than the electron (Ps).  Output: key value.  argv[1]: "electron,positron" or "muon,antimuon".
int main(int argc, char** argv){
  applyPairFromOption(argc > 1 ? argv[1] : "muon,antimuon");
  const double a1=pairBohrRadius(activePair), rho=quiggaRosnerContactDensity(a1,0.5*hbar), k=geometricAnnihilationRateCoefficient();
  const double fp=paraRateQedFactor(), tpr=threePhotonRateRatio(), m=firstMass;
  const bool heavier=particleAntiparticlePair()&&m>1.5*electronMass;
  const double x=electronMass/m, ree=heavier?(1.0/3.0)*(1.0+0.5*x*x)*std::sqrt(1.0-x*x):0.0;
  const double g0=k*rho, gp=g0*fp, g3=gp*tpr, gee=g0*ree, go=g3+gee;
  const double lo=std::pow(fineStructureConstant,5)*m*speedOfLight*speedOfLight/(2.0*hbar);
  std::printf("pair_mass_over_me %.9f particleAntiparticle %d heavier_than_e %d\n",m/electronMass,(int)particleAntiparticlePair(),(int)heavier);
  std::printf("rho_m3 %.9e coef_m3s %.9e k_rho_s %.12e alpha5_m_over_2hbar_s %.12e ratio %.12f\n",rho,k,g0,lo,g0/lo);
  std::printf("paraQed %.12f threePhotonRatio %.12e r_ee %.12e x %.9e\n",fp,tpr,ree,x);
  std::printf("tau_para_s %.9e tau_ortho_3g_s %.9e tau_ortho_ee_only_s %.9e tau_ortho_with_ee_s %.9e BR_ee %.9f\n",
              1.0/gp,1.0/g3,gee>0?1.0/gee:0.0,1.0/go,gee/go);
}
