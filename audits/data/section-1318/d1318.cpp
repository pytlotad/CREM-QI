// Audit 1318: reader of the engine's step dump (CREM_DUMP_BELOW_R / CREM_DUMP_FAIL, crem_engine.hpp): dt, State, node count,
// nodes.  Prints the separation, the step, the history nodes inside the retention window 4 r/c and the effective node density
// NH_eff = (4 r/c) / (mean node spacing inside the window), comparable with the NH argument of p1317.
#include "modules/crem_collapse.hpp"
#include <cstdint>
#include <cstdio>
#include <vector>
int main(int argc,char**argv){
  if(argc<2){ std::fprintf(stderr,"usage: dumpfile\n"); return 1; }
  std::FILE* f=std::fopen(argv[1],"rb"); if(!f){ std::fprintf(stderr,"no file\n"); return 1; }
  double dt=0; State s{}; std::uint64_t n=0;
  if(std::fread(&dt,sizeof dt,1,f)!=1||std::fread(&s,sizeof(State),1,f)!=1||std::fread(&n,sizeof n,1,f)!=1){ std::fprintf(stderr,"short\n"); return 1; }
  std::vector<State> h(n); if(n&&std::fread(h.data(),sizeof(State),n,f)!=n){ std::fprintf(stderr,"short nodes\n"); return 1; }
  std::fclose(f);
  const double r=(s.firstPosition-s.secondPosition).norm(), win=4*r/c, v=(s.firstVelocity-s.secondVelocity).norm();
  int inside=0; double tmin=s.time;
  for(const State& x:h) if(x.time>=s.time-win&&x.time<s.time){ ++inside; tmin=std::min(tmin,x.time); }
  const double spacing=inside>1?(s.time-tmin)/inside:win;
  double gmax=0; for(std::size_t i=1;i<h.size();++i) gmax=std::max(gmax,h[i].time-h[i-1].time);
  std::printf("DUMP1318 r_pm %.6f v_c %.6f dt_s %.6e window_s %.6e nodes %llu inside %d NH_eff %.3f maxgap_over_window %.4f dt_over_window %.4f\n",
    r*1e12,v/c,dt,win,(unsigned long long)n,inside,win/spacing,gmax/win,dt/win);
}
