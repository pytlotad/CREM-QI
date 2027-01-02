// Audit 1439 probe: experiment 7 per trajectory and channel, N runs (seed 42), engine headers unchanged (HEAD after 1438).
// Usage: p1439 <pair option> <N>
#include "modules/contact_annihilation.hpp"
#include <chrono>
#include <cstdio>
#include <cstdlib>
static void sum(const char* tag,const std::vector<ContactAnnihilationPair>& v){
  const ContactChannelSummary p=summarizeContactChannel(v,true), o=summarizeContactChannel(v,false);
  std::printf("%s para entries %d/%d exposure_orbits %.9g rate %.6g tau_orbits %.6g\n",tag,p.entries,p.trajectories,p.exposureOrbits,p.entryRatePerOrbit,p.lifetimeOrbits);
  std::printf("%s ortho entries %d/%d exposure_orbits %.9g rate %.6g tau_orbits %.6g\n",tag,o.entries,o.trajectories,o.exposureOrbits,o.entryRatePerOrbit,o.lifetimeOrbits);
}
int main(int argc,char** argv){
  if(argc<3){std::fprintf(stderr,"pair N?\n");return 2;}
  applyPairFromOption(argv[1]);
  gContactBarrierMechanism=true;
  const int N=std::atoi(argv[2]);
  const double rs=contactBarrierRadius(), a=pairBohrRadius(activePair);
  std::printf("pair %s r* %.9e m a_pair %.9e m r*/a %.6f cutoff/a %.6e lepton %.6g\n",argv[1],rs,a,rs/a,pairNuclearCutoffRadius/a,leptonPairRateRatio());
  const auto t0=std::chrono::steady_clock::now();
  const std::vector<ContactAnnihilationPair> pairs=runContactAnnihilationExperiment(42,N);
  const double wall=std::chrono::duration<double>(std::chrono::steady_clock::now()-t0).count();
  for(size_t i=0;i<pairs.size();++i)
    for(int c=0;c<2;++c){
      const ContactAnnihilationEvent& e=c==0?pairs[i].para:pairs[i].ortho;
      std::printf("EV run %zu %s valid %d entry %d exposure_orbits %.9g w2g %.6g rmin_over_apair %.9g\n",
                  i,c==0?"para":"ortho",e.valid?1:0,e.reachedContact?1:0,e.exposureOrbits,e.weightTwoPhoton,
                  e.minimumSeparationOverBarrier*rs/a);
    }
  sum("SUM",pairs);
  std::vector<ContactAnnihilationPair> first(pairs.begin(),pairs.begin()+std::min<size_t>(4,pairs.size()));
  sum("SUM4",first);
  std::printf("WALL %.1f s\n",wall);
}
