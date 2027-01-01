// Audit 1436 probe: as p1433, plus g of BOTH particles overridden on the pair copy before applyPair (argv[2], 0 = species g).
// Usage: p1436 <pair option> <g override or 0>
#include "modules/contact_annihilation.hpp"
#include <chrono>
#include <cstdio>
int main(int argc,char** argv){
  if(argc<2){std::fprintf(stderr,"pair?\n");return 2;}
  { const std::string v=argv[1]; const size_t k=v.find(','); ParticlePair sel{*speciesByName(v.substr(0,k)),*speciesByName(v.substr(k+1))};
    const double g=argc>2?std::atof(argv[2]):0.0; if(g>0.0){ sel.first.gFactor=g; sel.second.gFactor=g; } applyPair(sel);
    std::printf("gFactors %.15g %.15g\n",firstGFactor,secondGFactor); }
  gContactBarrierMechanism=true;
  const double rs=contactBarrierRadius(), a=pairBohrRadius(activePair);
  const char* floorScale=std::getenv("CREM_SEPARATION_FLOOR_SCALE");
  std::printf("pair %s r* %.9e m a_pair %.9e m r*/a %.6f separationFloor %.6e m (scale env %s)\n",
              argv[1],rs,a,rs/a,separationFloor(),floorScale?floorScale:"unset");
  const auto t0=std::chrono::steady_clock::now();
  const std::vector<ContactAnnihilationPair> pairs=runContactAnnihilationExperiment(42,4);
  const double wall=std::chrono::duration<double>(std::chrono::steady_clock::now()-t0).count();
  for(size_t i=0;i<pairs.size();++i)
    for(int c=0;c<2;++c){
      const ContactAnnihilationEvent& e=c==0?pairs[i].para:pairs[i].ortho;
      std::printf("EV run %zu %s valid %d entry %d exposure_orbits %.9g rmin_over_rstar %.9g rmin_over_apair %.9g\n",
                  i,c==0?"para":"ortho",e.valid?1:0,e.reachedContact?1:0,e.exposureOrbits,
                  e.minimumSeparationOverBarrier,e.minimumSeparationOverBarrier*rs/a);
    }
  const ContactChannelSummary p=summarizeContactChannel(pairs,true), o=summarizeContactChannel(pairs,false);
  std::printf("SUM para entries %d/%d tau_orbits %.6g\n",p.entries,p.trajectories,p.lifetimeOrbits);
  std::printf("SUM ortho entries %d/%d tau_orbits %.6g\n",o.entries,o.trajectories,o.lifetimeOrbits);
  std::printf("WALL %.1f s\n",wall);
}
