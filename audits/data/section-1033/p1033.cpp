#include "modules/crem_collapse.hpp"
#include <cstdio>
// Audit 1033: Thomas part of the model's hidden angular momentum, (1 - f_i) DJ_i (audit 643, f_i = 1 - m_j/(|g_i| M);
// DJ_i from the engine's hiddenAngularMomentumOrbitAveraged with the other moment zeroed), against Rivas's
// <(r - q) x P>_i = (3/2) <(S_i x V_i) x V_i>/c^2 (audit 1032), time-averaged over the Kepler orbit, V_i = (m_r/m_i) v_rel,
// S_i = sign(q_i) m^_i hbar/2.  Prints per particle and per spin direction (axis, periapsis, quadrature).
static Vec3 rivas(double a,double e,const Vec3& ax,const Vec3& pe,const Vec3& S,double massRatio){
  const double mu=firstMass*secondMass/(firstMass+secondMass), v0=std::sqrt(pairCoulombStrength/(mu*a));
  const Vec3 qd=cross(ax,pe); const double root=std::sqrt(1-e*e); const int N=20000; Vec3 sum;
  for(int i=0;i<N;++i){ const double E=2*pi*(i+0.5)/N, d=1-e*std::cos(E);
    const Vec3 v=(pe*(-std::sin(E))+qd*(root*std::cos(E)))*(v0/d)*massRatio;
    sum=sum+cross(cross(S,v),v)*d; }
  return sum*(1.5/(N*c*c));
}
static void run(const char* pair,const char* tag){
  applyPairFromOption(pair);
  const double M=firstMass+secondMass, mu=firstMass*secondMass/M, aB=pairBohrRadius(activePair), a=4*aB;
  const Vec3 ax{0,0,1}, pe{1,0,0}, qd{0,1,0};
  const double gs[2]={std::abs(firstGFactor),std::abs(secondGFactor)};
  const double ms[2]={firstMass,secondMass}, qs[2]={firstCharge,secondCharge}, mm[2]={firstMagneticMoment,secondMagneticMoment};
  for(double e:{0.0,std::sqrt(1-0.5625)}) for(int i=0;i<2;++i){
    const double oneMinusF=ms[1-i]/(gs[i]*M);
    const Vec3 dirs[3]={ax,pe,qd}; const char* dn[3]={"os","peryapsis","kwadratura"};
    for(int k=0;k<3;++k){
      const Vec3 m=dirs[k]*mm[i];
      const Vec3 S=dirs[k]*((qs[i]<0?-1.0:1.0)*hbar/2);
      const Vec3 dj=i==0?hiddenAngularMomentumOrbitAveraged(a,e,ax,pe,m,Vec3{}):hiddenAngularMomentumOrbitAveraged(a,e,ax,pe,Vec3{},m);
      const Vec3 model=dj*oneMinusF, riv=rivas(a,e,ax,pe,S,mu/ms[i]);
      const Vec3 u=dirs[k]*(qs[i]<0?-1.0:1.0);
      std::printf("%s e %.6f czastka %d S wzdluz %-10s 1-f %.9f model (1-f)DJ.S^ %+.9e hbar  Rivas.S^ %+.9e hbar  stosunek %.9f  |poprzeczne| model %.1e Rivas %.1e\n",
        tag,e,i+1,dn[k],oneMinusF,dot(model,u)/hbar,dot(riv,u)/hbar,dot(riv,u)/dot(model,u),
        (model-u*dot(model,u)).norm()/hbar,(riv-u*dot(riv,u)).norm()/hbar);
    }
  }
}
int main(){ run("proton,electron","H"); run("positron,electron","Ps"); }
