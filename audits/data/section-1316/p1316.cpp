// Audit 1316 (static probe, engine untouched): is the engine's instantaneous spin sector Hamiltonian at order c^-2?
// States on the Coulomb hyperbola of an e+e- pass (K0 = 0,5 eV, b0 = 30 pm), scaled b -> s b0, K -> K0/s (eccentricity fixed,
// v^2/c^2 ~ 1/s); points with r <= 30 r_p.  Reference (c^-2, as in prereg844): H_spin = H_SO + U_dd,
//   H_SO = -(k q1 q2/(c^2 r^3)) L.W, W = sum sigma_p S_p, sigma_p = (g_p - 1)/(2 m_p^2) + g_p/(2 m1 m2), L = mu d x v,
//   U_dd = (mu0/4pi)[m1.m2 - 3 (m1.n)(m2.n)]/r^3, S_p = m_p/gamma_p, gamma_p = g_p q_p/(2 m_p);
//   spins: dS_p/dt = (dH/dS_p) x S_p;  orbit (Lagrangian L_SO = v.A, A = (C x d)/r^3, C = mu k q1 q2 W/c^2):
//   mu a = v x rot A - dA/dt|_spins - grad U_dd, dA/dt|_spins = (Cdot x d)/r^3.
// Engine: spin part of the relative acceleration a_eng = a(allExternalForces, spins) - a(spins = 0) (default flags, as experiment 5
// with CREM_INTERACTION_CONSERVATIVE), moment rates from thomasBmtDipoleDerivatives with a one-state history; engine power of the
// spin forces P_F = sum F_spin,p . v_p.
// Per state: precession error |Sdot_eng - Sdot_ref|, force error |a_eng - a_ref[Sdot_eng]|, the engine's power defect
//   P_def = P_F + grad U_dd . v + sum dU_dd/dS_p . Sdot_eng,p  (0 for a Hamiltonian sector), split into
//   P_force = P_F - mu a_ref[Sdot_eng] . v  and  P_align = sum dH/dS_p . Sdot_eng,p  (P_def = P_force + P_align),
// and the reference identity P_ref = mu a_ref[Sdot_ref].v + grad U.v + sum dU/dS.Sdot_ref (must vanish).  Norm: rms(grad U_dd . v).
// argv: s config(0..21) N ; config 0..19 random spin pairs (fixed seed), 20 parallel along the orbit normal, 21 antiparallel.
#include "modules/crem_collapse.hpp"
#include <cstdio>
#include <cstdlib>
#include <random>
int main(int argc,char**argv){
  if(argc<4){ std::fprintf(stderr,"usage: s config N\n"); return 1; }
  applyPairFromOption("electron,positron");
  const double sc=std::atof(argv[1]); const int cfg=std::atoi(argv[2]), N=std::atoi(argv[3]);
  const double M=firstMass+secondMass, mu=firstMass*secondMass/M, k=pairCoulombStrength, cc=c*c, km=mu0/(4*pi);
  const double q1=firstCharge, q2=secondCharge, g1=firstGFactor, g2=secondGFactor;
  const double ga1=g1*q1/(2*firstMass), ga2=g2*q2/(2*secondMass);
  const double s1=(g1-1)/(2*firstMass*firstMass)+g1/(2*firstMass*secondMass), s2=(g2-1)/(2*secondMass*secondMass)+g2/(2*firstMass*secondMass);
  const double K=0.5*eCharge/sc, b=30e-12*sc, vinf=std::sqrt(2*K/mu), L0=mu*vinf*b, ell=L0*L0/(mu*k), ecc=std::sqrt(1+std::pow(2*K*b/k,2));
  const double rp=ell/(1+ecc), cmin=((1+ecc)/30.0-1)/ecc, fmax=std::acos(std::max(-1.0,cmin)), vs=std::sqrt(k/(mu*ell));
  // moments
  std::mt19937_64 rng(1316); std::normal_distribution<double> nd(0,1);
  Vec3 u1{0,0,1}, u2{0,0,1};
  for(int i=0;i<=cfg && cfg<20;++i){ u1=Vec3{nd(rng),nd(rng),nd(rng)}; u2=Vec3{nd(rng),nd(rng),nd(rng)}; }
  u1=u1*(1/u1.norm()); u2=u2*(1/u2.norm());
  // spins S along u; parallel spins: S1 || S2; antiparallel: S2 = -S1 (moments from mu_p = gamma_p S_p)
  const double Smag=0.5*hbar;
  Vec3 S1=u1*Smag, S2=u2*Smag; if(cfg==20){ S1=Vec3{0,0,Smag}; S2=Vec3{0,0,Smag}; } if(cfg==21){ S1=Vec3{0,0,Smag}; S2=Vec3{0,0,-Smag}; }
  const Vec3 m1=S1*ga1, m2=S2*ga2;
  double sP=0,sF=0,sFn=0,sPr=0,sPrn=0,sD=0,sDf=0,sDa=0,sId=0,sN=0, sDsign=0;
  for(int j=0;j<N;++j){
    const double f=-fmax+2*fmax*(j+0.5)/N, w=1+ecc*std::cos(f), r=ell/w;
    const Vec3 d{r*std::cos(f), r*std::sin(f), 0}, n=d*(1/r);
    const Vec3 that{-std::sin(f), std::cos(f), 0};
    const Vec3 v=n*(vs*ecc*std::sin(f))+that*(vs*w);
    State s{}; s.firstPosition=d*(secondMass/M); s.secondPosition=d*(-firstMass/M); s.firstVelocity=v*(secondMass/M); s.secondVelocity=v*(-firstMass/M);
    State z=s;
    s.firstProperDipole=m1; s.secondProperDipole=m2; s.firstDipole=m1; s.secondDipole=m2; synchronizeCovariantDipoles(s); synchronizeCovariantDipoles(z);
    const MutualForces Fs=allExternalForces(s), Fz=allExternalForces(z);
    const Vec3 aeng=(relativisticAcceleration(s.firstVelocity,Fs.first,firstMass)-relativisticAcceleration(s.secondVelocity,Fs.second,secondMass))
                   -(relativisticAcceleration(z.firstVelocity,Fz.first,firstMass)-relativisticAcceleration(z.secondVelocity,Fz.second,secondMass));
    const double PF=dot(Fs.first-Fz.first,s.firstVelocity)+dot(Fs.second-Fz.second,s.secondVelocity);
    const StateHistory h{s};
    const DipoleDerivatives dd=thomasBmtDipoleDerivatives(s,h);
    const Vec3 Sd1e=dd.first*(1/ga1), Sd2e=dd.second*(1/ga2);
    // reference
    const double r3=r*r*r, r5=r3*r*r, r7=r5*r*r;
    const Vec3 Lv=cross(d,v)*mu;
    const double cso=-(k*q1*q2/(cc*r3)) * (k>0?1.0:1.0);
    // k here = pairCoulombStrength = k |q1 q2| (attractive); k q1 q2 = coulomb*q1*q2
    const double kqq=coulomb*q1*q2;
    const Vec3 dHso1=Lv*(-(kqq/(cc*r3))*s1), dHso2=Lv*(-(kqq/(cc*r3))*s2);
    const Vec3 B1=(m2-n*(3*dot(m2,n)))*(km/r3), B2=(m1-n*(3*dot(m1,n)))*(km/r3);   // dU/dm1, dU/dm2
    const Vec3 dU1=B1*ga1, dU2=B2*ga2;                                                // dU/dS_p
    const Vec3 dH1=dHso1+dU1, dH2=dHso2+dU2;
    const Vec3 Sd1r=cross(dH1,S1), Sd2r=cross(dH2,S2);
    const double A=dot(m1,m2), a1=dot(m1,d), a2=dot(m2,d);
    const Vec3 gU=(d*(-3*A/r5)-(m1*a2+m2*a1)*(3/r5)+d*(15*a1*a2/r7))*km;
    const Vec3 W=S1*s1+S2*s2, C=W*(mu*kqq/cc), rotA=(n*(3*dot(C,n))-C)*(1/r3);
    const auto aref=[&](const Vec3& Sd1,const Vec3& Sd2){ const Vec3 Cd=(Sd1*s1+Sd2*s2)*(mu*kqq/cc);
      return (cross(v,rotA)-cross(Cd,d)*(1/r3)-gU)*(1/mu); };
    const Vec3 are=aref(Sd1e,Sd2e), arr=aref(Sd1r,Sd2r);
    const double Pw=dot(gU,v);
    const double Pdef=PF+Pw+dot(dU1,Sd1e)+dot(dU2,Sd2e);
    const double Pforce=PF-mu*dot(are,v), Palign=dot(dH1,Sd1e)+dot(dH2,Sd2e);
    const double Pid=mu*dot(arr,v)+Pw+dot(dU1,Sd1r)+dot(dU2,Sd2r);
    sP+=(Sd1e-Sd1r).squaredNorm()+(Sd2e-Sd2r).squaredNorm(); sPrn+=Sd1r.squaredNorm()+Sd2r.squaredNorm();
    sF+=(aeng-are).squaredNorm(); sFn+=are.squaredNorm();
    sD+=Pdef*Pdef; sDf+=Pforce*Pforce; sDa+=Palign*Palign; sId+=Pid*Pid; sN+=Pw*Pw; sDsign+=Pdef;
    sPr+=std::abs(Pdef-(Pforce+Palign));
    (void)cso;
  }
  std::printf("HAM1316 s %g cfg %d rp_pm %.6f ecc %.9f prec %.9e force %.9e def %.9e def_force %.9e def_align %.9e mean_def %.9e ident %.9e split_resid %.3e\n",
    sc,cfg,rp*1e12,ecc,std::sqrt(sP/sPrn),std::sqrt(sF/sFn),std::sqrt(sD/sN),std::sqrt(sDf/sN),std::sqrt(sDa/sN),(sDsign/N)/std::sqrt(sN/N),std::sqrt(sId/sN),sPr/N/std::sqrt(sN/N));
}
