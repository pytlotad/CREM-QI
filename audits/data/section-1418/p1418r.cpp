// Audit 1418: p1412r.cpp + after each run "LABPH idx k E_J" per labFramePhotons entry and "SSHIFT idx J" (starkShiftImportJoules).
// Audit 1412 (copy of p1411r.cpp + calibrationSeconds, calibrationOutcome in END, SEEDBASE env). Audit 1411: hydrogen-like runs of estimateCremCollapse with a static electric field (rule S).  Copy of audit 693's p693.cpp (est mode)
// with: EFIELD [V/cm] along +z (gExternalElectricField), Poisson emission threshold always (the engine default since 561), the Stark
// photon count in the END line, and a "RUNIDX i" line on stdout before each run (CREM_EMISSION_REACH lines follow it).
// Needed because crem_interactions experiments 1 / 2 refuse pairs other than electron + positron (pilot of 1411).
// env PAIR, PHEN (1 = F 0, 2 = F 1 for hydrogen with QSPIN 1), NLEV, LFRAC, QSPIN, EFIELD, BUDGET [s]; argv: run indices.
#include "modules/crem_collapse.hpp"
#include <cstdio>
#include <cstdlib>
#include <random>
#include <string>
static double envd(const char* k,double d){ const char* v=std::getenv(k); return v?std::atof(v):d; }
int main(int argc,char**argv){
  if(const char* p=std::getenv("PAIR")) applyPairFromOption(p);
  const int phen=(int)envd("PHEN",1);
  gSpinQuantization=envd("QSPIN",1)!=0.0;
  gInitialAngularMomentumFraction=envd("LFRAC",0.25);
  gExternalMagneticField=Vec3{0,0,0};
  gExternalElectricField=Vec3{0,0,envd("EFIELD",0.0)*100.0};
  for(int a=1;a<argc;++a){ const int i=std::atoi(argv[a]);
    const double nl=envd("NLEV",2.0); gInitialSeparationOverride=nl*nl*pairBohrRadius(activePair);
    const std::uint64_t seed=splitMix64((std::uint64_t)envd("SEEDBASE",1412000.0)+(std::uint64_t)i);
    gDeterministicEmission=false;
    gRadiationReactionModel=ChargeRadiationReactionModel::stochasticElectricDipole; gMeasureCollapseTransit=false;
    std::printf("RUNIDX %d\n",i); std::fflush(stdout);
    std::fprintf(stderr,"START idx %d\n",i); std::fflush(stderr);
    const CremCollapseEstimate e=estimateCremCollapse(seed,phen,envd("BUDGET",900.0));
    for(size_t k=0;k<e.labFramePhotons.size();++k) std::printf("LABPH %d %zu %.17g %.17g\n",i,k,e.labFramePhotons[k].energyJoules,e.labFramePhotons[k].sourceBeta);   // 1418
    std::printf("SSHIFT %d %.17g\n",i,e.starkShiftImportJoules);   // 1418
    std::fflush(stdout);
    std::fprintf(stderr,"END idx %d stop %d photons %lld stark %lld tau %.12e calib %.12e outcome %d\n",i,(int)e.stopCause,
                 (long long)e.emittedPhotonCount,(long long)e.starkPhotonCount,e.lifetimeSeconds,e.calibrationSeconds,(int)e.calibrationOutcome);
    std::fflush(stderr);
  }
}
