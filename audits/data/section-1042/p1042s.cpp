#include "modules/crem_collapse.hpp"
#include <cstdio>
#include <random>
// Audit 1042 POST HOC: the secular path (orbitAveragedBmtAngularVelocities, as the validation row g_J of H 1s, 499 T1) at
// L = hbar/2 and L = hbar, (0) 40000 Haar-random frames (seed 1042) and five random orthonormal bases (z along each axis, averaged), (a) with the validation's 4000 Fibonacci orientations, (b) with the three frames of p1042.
static double rate(const Vec3& n,const Vec3& peri,double L,double B,double reduced){
  gExternalMagneticField=Vec3{0,0,B};
  const auto r=orbitAveragedBmtAngularVelocities(pairBohrRadius(activePair),n*L,Vec3{0,0,firstMagneticMoment},
    Vec3{0,0,-secondMagneticMoment},reduced,0.0,peri);
  return r.valid?r.secondExternal.z:std::numeric_limits<double>::quiet_NaN();
}
int main(){
  applyPairFromOption("proton,electron");
  const Vec3 zA{0,0,1},xA{1,0,0},yA{0,1,0}; 
  const double reduced=firstMass*secondMass/(firstMass+secondMass);
  for(double B:{1.0e-3,1.0}){
  const double freeRate=dot(thomasBmtEffectiveField({},{{},zA*B},secondGFactor)*(-secondCharge/secondMass),zA);
  for(double Lh:{0.5,1.0}){ const double L=Lh*hbar;
    double sum=0; int cnt=0; const int K=4000;
    for(int k=0;k<K;++k){
      const double cz=1.0-2.0*(k+0.5)/K, sz=std::sqrt(1.0-cz*cz), az=pi*(3.0-std::sqrt(5.0))*k;
      const Vec3 n{sz*std::cos(az),sz*std::sin(az),cz}; const Vec3 h=std::abs(n.z)<0.9?zA:xA;
      Vec3 p=cross(n,h); p=p*(1.0/p.norm()); const double turn=2.399963*k; p=p*std::cos(turn)+cross(n,p)*std::sin(turn);
      const double a=rate(n,p,L,B,reduced), b=rate(n,p,L,-B,reduced);
      if(std::isfinite(a)&&std::isfinite(b)){ sum+=0.5*(a-b)/freeRate; ++cnt; }
    }
    const Vec3 ns[3]={zA,xA,yA}, ps[3]={xA,yA,zA}; double s3=0, each[3];
    for(int k=0;k<3;++k){ each[k]=(0.5*(rate(ns[k],ps[k],L,B,reduced)-rate(ns[k],ps[k],L,-B,reduced))/freeRate-1.0)*1e6; s3+=each[k]/3; }
    std::mt19937_64 g(1042u); std::normal_distribution<double> nd(0.0,1.0); double hs=0, hs2=0; const int H=40000;
    for(int k=0;k<H;++k){ Vec3 n{nd(g),nd(g),nd(g)}; n=n*(1.0/n.norm()); Vec3 w{nd(g),nd(g),nd(g)}; w=w-n*dot(w,n); w=w*(1.0/w.norm());
      const double x=(0.5*(rate(n,w,L,B,reduced)-rate(n,w,L,-B,reduced))/freeRate-1.0)*1e6; hs+=x; hs2+=x*x; }
    const double hm=hs/H, he=std::sqrt((hs2/H-hm*hm)/H);
    for(int t=0;t<5;++t){ // random orthonormal basis b_i in the orbit body frame (n_body = z, peri_body = x); z_lab along b_i
      Vec3 b[3]; b[0]=Vec3{nd(g),nd(g),nd(g)}; b[0]=b[0]*(1.0/b[0].norm()); b[1]=Vec3{nd(g),nd(g),nd(g)}; b[1]=b[1]-b[0]*dot(b[1],b[0]);
      b[1]=b[1]*(1.0/b[1].norm()); b[2]=cross(b[0],b[1]); double sb=0;
      for(int i=0;i<3;++i){ const Vec3 a3=b[i]; const Vec3 hh=std::abs(a3.x)<0.9?xA:yA; Vec3 a1=cross(hh,a3); a1=a1*(1.0/a1.norm()); const Vec3 a2=cross(a3,a1);
        const Vec3 nl{a1.z,a2.z,a3.z}, pl{a1.x,a2.x,a3.x};
        sb+=(0.5*(rate(nl,pl,L,B,reduced)-rate(nl,pl,L,-B,reduced))/freeRate-1.0)*1e6/3; }
      std::printf("B %.0e T  L/hbar %.1f  losowa baza %d: %+.6f e-6\n",B,Lh,t,sb); }
    std::printf("B %.0e T  L/hbar %.1f  Haar %d: %+.4f(%.4f) e-6\n",B,Lh,H,hm,he);
    std::printf("B %.0e T  L/hbar %.1f  4000 orientacji: %+.4f e-6 (n %d)   3 ramki: %+.4f e-6  (n=z %+.4f, n=x %+.4f, n=y %+.4f)\n",
      B,Lh,(sum/cnt-1.0)*1e6,cnt,s3,each[0],each[1],each[2]);
  }}
  gExternalMagneticField=Vec3{0,0,0};
}
