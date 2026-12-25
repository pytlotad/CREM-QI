// Audit 1317 (static probe, engine untouched): orders of the retarded spin sector against the instantaneous one.
// Orbit: the Newtonian Coulomb hyperbola of an e+e- pass (K0 = 0,5 eV, b0 = 30 pm) scaled b -> s b0, K -> K0/s (eccentricity
// fixed), parametrised in time by the hyperbolic anomaly; points r <= 30 r_p (N, uniform in H).  For every point the engine gets
// an ANALYTIC past: NH samples over 4 r/c (positions, velocities, accelerations on the hyperbola; moments m(t - tau) =
// m - mdot tau with mdot from thomasBmtDipoleDerivatives on a one-state history), the present state last.
// Spin part of a force set X = X(moments) - X(no moments) on the same orbit/history.  Sets:
//   RET  = retardedExternalForces (default engine path of experiment 5),
//   INB  = allExternalForces with the Thomas term in the Tulczyjew form (gThomasTulczyjewInstant = true, audit 834),
//   INA  = allExternalForces default (L_T form).
// Per configuration: pointwise rms |a_RET - a_INB| / rms |a_INB| (relative accelerations), same for INA; net work along the
// arc W = int (F . v) dt of RET - INB, RET, INB, normalised by the dipole-dipole swing X0 = (1/2) int |grad U_dd . v| dt;
// time-even / time-odd split of the power difference (H -> -H), normalised by rms(grad U_dd . v).
// argv: s config(0..21) N NH ; config 0..19 random spin pairs (seed 1317), 20 parallel, 21 antiparallel (orbit normal).
#include "modules/crem_collapse.hpp"
#include <cstdio>
#include <cstdlib>
#include <random>
#include <vector>
int main(int argc,char**argv){
  if(argc<5){ std::fprintf(stderr,"usage: s config N NH\n"); return 1; }
  applyPairFromOption("electron,positron");
  const double sc=std::atof(argv[1]); const int cfg=std::atoi(argv[2]), N=std::atoi(argv[3]), NH=std::atoi(argv[4]);
  const double M=firstMass+secondMass, mu=firstMass*secondMass/M, k=pairCoulombStrength, km=mu0/(4*pi);
  const double ga1=firstGFactor*firstCharge/(2*firstMass), ga2=secondGFactor*secondCharge/(2*secondMass);
  const double K=0.5*eCharge/sc, b=30e-12*sc, a=k/(2*K), ecc=std::sqrt(1+std::pow(b/a,2)), rp=a*(ecc-1);
  const double nh=std::sqrt(k/(mu*a*a*a)), sq=std::sqrt(ecc*ecc-1);
  const double Hmax=std::acosh((30*(ecc-1)+1)/ecc);
  std::mt19937_64 rng(1317); std::normal_distribution<double> nd(0,1);
  Vec3 u1{0,0,1}, u2{0,0,1};
  for(int i=0;i<=cfg && cfg<20;++i){ u1=Vec3{nd(rng),nd(rng),nd(rng)}; u2=Vec3{nd(rng),nd(rng),nd(rng)}; }
  u1=u1*(1/u1.norm()); u2=u2*(1/u2.norm()); if(cfg==21) u2=u2*-1.0;
  const double Smag=0.5*hbar; const Vec3 m1=u1*(Smag*ga1), m2=u2*(Smag*ga2);
  const auto timeOf=[&](double H){ return (ecc*std::sinh(H)-H)/nh; };
  const auto anomalyAt=[&](double t){ double H=std::asinh(t*nh/ecc); for(int i=0;i<60;++i){ const double f=ecc*std::sinh(H)-H-t*nh, d=ecc*std::cosh(H)-1; const double dH=f/d; H-=dH; if(std::abs(dH)<1e-15*(1+std::abs(H))) break; } return H; };
  const auto orbitState=[&](double t,const Vec3& d1,const Vec3& d2,double tau){
    const double H=anomalyAt(t), ch=std::cosh(H), sh=std::sinh(H), Hd=nh/(ecc*ch-1);
    const Vec3 d{a*(ecc-ch), a*sq*sh, 0}, v{-a*sh*Hd, a*sq*ch*Hd, 0};
    const double r=d.norm(); const Vec3 acc=d*(-k/(mu*r*r*r));
    State s{}; s.time=t;
    s.firstPosition=d*(secondMass/M); s.secondPosition=d*(-firstMass/M);
    s.firstVelocity=v*(secondMass/M); s.secondVelocity=v*(-firstMass/M);
    s.firstAcceleration=acc*(secondMass/M); s.secondAcceleration=acc*(-firstMass/M);
    s.firstProperDipole=d1; s.secondProperDipole=d2; s.firstDipole=d1; s.secondDipole=d2;
    (void)tau; synchronizeCovariantDipoles(s); return s; };
  double sumRB=0,sumRA=0,sumB=0, Wd=0,Wr=0,Wb=0, X0=0, sEven=0,sOdd=0,sNorm=0;
  std::vector<double> Pd(N), Pdd(N), wt(N);
  for(int j=0;j<N;++j){
    const double H=-Hmax+2*Hmax*(j+0.5)/N, t0=timeOf(H);
    const State p0=orbitState(t0,m1,m2,0);
    const StateHistory one{p0};
    const DipoleDerivatives dd=thomasBmtDipoleDerivatives(p0,one);
    const double r=(p0.firstPosition-p0.secondPosition).norm(), span=4*r/c;
    StateHistory hs, hz;
    for(int q=NH;q>=1;--q){ const double tau=span*q/NH;
      hs.push_back(orbitState(t0-tau,m1-dd.first*tau,m2-dd.second*tau,tau)); hz.push_back(orbitState(t0-tau,Vec3{},Vec3{},tau)); }
    const State z0=orbitState(t0,Vec3{},Vec3{},0);
    hs.push_back(p0); hz.push_back(z0);
    const MutualForces Rs=retardedExternalForces(p0,hs), Rz=retardedExternalForces(z0,hz);
    gThomasTulczyjewInstant=true;  const MutualForces Bs=allExternalForces(p0), Bz=allExternalForces(z0);
    gThomasTulczyjewInstant=false; const MutualForces As=allExternalForces(p0), Az=allExternalForces(z0);
    const auto rel=[&](const MutualForces& F){ return F.first*(1/firstMass)-F.second*(1/secondMass); };
    const auto pw=[&](const MutualForces& F){ return dot(F.first,p0.firstVelocity)+dot(F.second,p0.secondVelocity); };
    const MutualForces R{Rs.first-Rz.first,Rs.second-Rz.second}, B{Bs.first-Bz.first,Bs.second-Bz.second}, A{As.first-Az.first,As.second-Az.second};
    sumRB+=(rel(R)-rel(B)).squaredNorm(); sumRA+=(rel(R)-rel(A)).squaredNorm(); sumB+=rel(B).squaredNorm();
    const Vec3 d=p0.firstPosition-p0.secondPosition, v=p0.firstVelocity-p0.secondVelocity;
    const double A0=dot(m1,m2), a1=dot(m1,d), a2=dot(m2,d), r5=std::pow(r,5), r7=r5*r*r;
    const Vec3 gU=(d*(-3*A0/r5)-(m1*a2+m2*a1)*(3/r5)+d*(15*a1*a2/r7))*km;
    const double dtdH=(ecc*std::cosh(H)-1)/nh, w=2*Hmax/N*dtdH;
    Pd[j]=pw(R)-pw(B); Pdd[j]=dot(gU,v); wt[j]=w;
    Wd+=Pd[j]*w; Wr+=pw(R)*w; Wb+=pw(B)*w; X0+=0.5*std::abs(Pdd[j])*w;
  }
  for(int j=0;j<N;++j){ const double e=0.5*(Pd[j]+Pd[N-1-j]), o=0.5*(Pd[j]-Pd[N-1-j]); sEven+=e*e; sOdd+=o*o; sNorm+=Pdd[j]*Pdd[j]; }
  std::printf("RET1317 s %g cfg %d NH %d rp_pm %.6f RB %.9e RA %.9e Wdiff %.9e Wret %.9e Winb %.9e even %.9e odd %.9e\n",
    sc,cfg,NH,rp*1e12,std::sqrt(sumRB/sumB),std::sqrt(sumRA/sumB),Wd/X0,Wr/X0,Wb/X0,std::sqrt(sEven/sNorm),std::sqrt(sOdd/sNorm));
}
