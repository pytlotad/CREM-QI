// Audit 1050 (b): geometric annihilation rule pi (r_1 + r_2)^2 c against the old 4.0*pi*R*R*c -- bitwise.
// Engine headers; pairs set with applyPair; then 10^6 random radii through the same two expressions.
#include <cstdio>
#include <cstring>
#include <cstdint>
#include <random>
#include "pair_configuration.hpp"
static std::uint64_t bits(double x){ std::uint64_t u; std::memcpy(&u,&x,8); return u; }
int main(){
    struct P{const char* n; ParticlePair p;} pairs[]={{"e+e-",{electron,positron}},{"mu+mu-",{muon,antimuon}},
        {"p pbar",{proton,antiproton}},{"e-p",{electron,proton}}};
    int bad=0;
    for(auto& q:pairs){
        applyPair(q.p);
        const double R=pairAnnihilationRadius();
        const double oldv=4.0*pi*R*R*c, newv=geometricAnnihilationRateCoefficient();
        // the second site multiplies by a density and a QED factor afterwards: check that chain too
        const double dens=1.234567890123e28, f=0.9940293;
        const double old2=4.0*pi*R*R*c*dens*f, new2=geometricAnnihilationRateCoefficient()*dens*f;
        const bool ok=bits(oldv)==bits(newv)&&bits(old2)==bits(new2);
        bad+=!ok;
        std::printf("%-7s R %.12e m  d %.12e m  sigma v old %.17e  new %.17e  chain %s  %s\n",q.n,R,pairContactDistance(),
            oldv,newv,bits(old2)==bits(new2)?"same":"DIFF",ok?"SAME":"DIFF");
    }
    std::mt19937_64 g(1050); std::uniform_real_distribution<double> u(-18.0,-12.0);
    long nd=0;
    for(long i=0;i<1000000;++i){
        const double R=std::pow(10.0,u(g)), d=2.0*R;
        const double o=4.0*pi*R*R*c, n=pi*d*d*speedOfLight;
        nd+=bits(o)!=bits(n);
    }
    std::printf("random R in [1e-18, 1e-12] m: 1000000 cases, %ld bit differences\n",nd);
    std::printf("H1050b (bit identity): %s\n",(bad==0&&nd==0)?"TAK":"NIE");
    return 0;
}
