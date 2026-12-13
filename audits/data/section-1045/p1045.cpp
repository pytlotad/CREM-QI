#include "modules/crem_collapse.hpp"
#include <cstdio>
#include <string>
#include <cstdlib>
// Audit 1045 (copy of p1044 with a third argument: H (proton,electron), D (deuteron, g = 1.714025461 -- spin-1 g in its own
// magnetons, right Larmor rate, half the moment), D2 (deuteron, g = 3.428050922 -- right moment, twice the rate); m_d = 3.3435837768e-27 kg.)
// Audit 1044 (copy of p1042 adding the proton spin rate: Omega_p,z = -(q_p/m_p) thomasBmtEffectiveField(v_p, fields at p, g_p).z,
// delta_p = [<Omega_p,z>(+B) - <Omega_p,z>(-B)]/(2 Omega_p,free) - 1, and the ratio (1 + delta_e)/(1 + delta_p) - 1.)
// Audit 1042 (copy of p1041 with arguments: kolo | langer, N steps per Kepler period; B0 = 1 T, adiabatic start only).
// Langer: a = pairBohrRadius, e = sqrt(3)/2, start at apocentre r_a = a(1+e), v_a = sqrt(k/(mu a)(1-e)/(1+e)) (L = hbar/2).
// Audit 1041: g factor of the bound electron in H 1s on the engine's mechanical path.  Circular relative orbit (L = hbar,
// r = pairBohrRadius), centre of mass at the origin, orbit normal n = x, y, z; uniform B = +-B0 z.  RK4 on positions and
// velocities with relativisticAcceleration(allExternalForces(s)); moments frozen (lab = proper, electric = v x mu / c^2).
// Electron spin rate Omega_z = -(q/m) thomasBmtEffectiveField(v_e, localRelativisticFields(s,{s}).at_e, g_e).z,
// trapezoid average over two Kepler periods.  R = [<Omega_z>(+B) - <Omega_z>(-B)] / (2 Omega_free); g_J/g_s - 1 = R - 1.
// Channels: F = 1 (electron spin +z, proton spin +z), F = 0 (electron +z, proton -z).  Start: adiabatic (v_i += omega_L x r_i)
// or sudden (no Larmor velocity).  Also the orbit normal's turn about z for n0 = x (control H1041c).
// Run once with the default and once with CREM_NO_EXT_HIDDEN=1.
struct Y { Vec3 x1,x2,v1,v2; };
static Y operator+(const Y& a,const Y& b){ return {a.x1+b.x1,a.x2+b.x2,a.v1+b.v1,a.v2+b.v2}; }
static Y operator*(const Y& a,double h){ return {a.x1*h,a.x2*h,a.v1*h,a.v2*h}; }
static Vec3 mu1,mu2;   // proton (first), electron (second) moments
static State mk(const Y& y,double t){
  State s{}; s.time=t; s.firstPosition=y.x1; s.secondPosition=y.x2; s.firstVelocity=y.v1; s.secondVelocity=y.v2;
  s.firstDipole=s.firstProperDipole=mu1; s.secondDipole=s.secondProperDipole=mu2;
  s.firstElectricDipole=cross(y.v1,mu1)*(1.0/(c*c)); s.secondElectricDipole=cross(y.v2,mu2)*(1.0/(c*c));
  return s;
}
static Y der(const Y& y,double t){
  const State s=mk(y,t); const MutualForces f=allExternalForces(s);
  return {y.v1,y.v2,relativisticAcceleration(y.v1,f.first,firstMass),relativisticAcceleration(y.v2,f.second,secondMass)};
}
struct Om { double e,p; };
static Om omegaZ(const Y& y,double t){
  const State s=mk(y,t); const StateHistory h{s}; const LocalElectromagneticFields f=localRelativisticFields(s,h);
  return {(thomasBmtEffectiveField(y.v2,f.atSecond,secondGFactor)*(-secondCharge/secondMass)).z,
          (thomasBmtEffectiveField(y.v1,f.atFirst,firstGFactor)*(-firstCharge/firstMass)).z};
}
int main(int argc,char** argv){
  const bool langer=argc>1&&std::string(argv[1])=="langer"; const int N=argc>2?std::atoi(argv[2]):4000;
  const std::string pairArg=argc>3?std::string(argv[3]):"H";
  if(pairArg=="H") applyPairFromOption("proton,electron");
  else { const ParticleSpecies deuteron{"deuteron",3.3435837768e-27,+elementaryCharge,pairArg=="D2"?3.428050922:1.714025461};
         applyPair({deuteron,electron}); }
  std::printf("para %s  m1 %.10e kg\n",pairArg.c_str(),firstMass);
  if(!(firstCharge>0.0&&secondCharge<0.0)){ std::printf("zla kolejnosc czastek\n"); return 1; }
  const double M=firstMass+secondMass, mu=firstMass*secondMass/M, r=pairBohrRadius(activePair);
  const double ecc=langer?std::sqrt(0.75):0.0, rs=r*(1.0+ecc), T=2.0*pi*std::sqrt(mu*r*r*r/pairCoulombStrength);
  const double v=std::sqrt(pairCoulombStrength/(mu*r)*(1.0-ecc)/(1.0+ecc)); const double dt=T/N;
  std::printf("ext_hidden %s  tryb %s  a %.9e m  e %.6f  r_start %.9e m  v_start/c %.9e  T %.9e s  L/hbar %.9f  N %d  okresy 2\n",
    gExternalHiddenMomentum?"on":"off",langer?"langer":"kolo",r,ecc,rs,v/c,T,mu*v*rs/hbar,N);
  std::printf("g_p %.10f  g_e %.12f  mu_p %.10e J/T  mu_e %.10e J/T\n",firstGFactor,secondGFactor,firstMagneticMoment,secondMagneticMoment);
  const Vec3 ex{1,0,0},ey{0,1,0},ez{0,0,1};
  const Vec3 normals[3]={ex,ey,ez}; const char* nn[3]={"x","y","z"};
  for(double B0:{1.0}) for(int adiab=1;adiab>=1;--adiab) for(int F=1;F>=0;--F){
    gExternalMagneticField=ez*B0;
    const double free=(thomasBmtEffectiveField({},ElectromagneticField{{},ez*B0},secondGFactor)*(-secondCharge/secondMass)).z;
    const double freeP=(thomasBmtEffectiveField({},ElectromagneticField{{},ez*B0},firstGFactor)*(-firstCharge/firstMass)).z;
    const double wL=secularLarmorAngularVelocity().z;
    mu2=ez*(-secondMagneticMoment); mu1=ez*(F==1?firstMagneticMoment:-firstMagneticMoment);
    double sum=0.0, sumP=0.0;
    for(int k=0;k<3;++k){
      const Vec3 n=normals[k]; const Vec3 e1=(k==2)?ex:(k==0?ey:ez); const Vec3 e2=cross(n,e1);
      double avg[2], avgP[2], phi[2];
      for(int sg=0;sg<2;++sg){
        gExternalMagneticField=ez*(sg==0?B0:-B0);
        const Vec3 om=secularLarmorAngularVelocity();
        const Vec3 rr=e1*rs, vv=e2*v;
        Y y{rr*(-secondMass/M),rr*(firstMass/M),vv*(-secondMass/M),vv*(firstMass/M)};
        if(adiab){ y.v1=y.v1+cross(om,y.x1); y.v2=y.v2+cross(om,y.x2); }
        double t=0.0; Om o0=omegaZ(y,t); double acc=0.5*o0.e, accP=0.5*o0.p;
        for(int i=0;i<2*N;++i){
          const Y k1=der(y,t), k2=der(y+k1*(0.5*dt),t+0.5*dt), k3=der(y+k2*(0.5*dt),t+0.5*dt), k4=der(y+k3*dt,t+dt);
          y=y+(k1+k2*2.0+k3*2.0+k4)*(dt/6.0); t+=dt;
          { const double w=(i==2*N-1?0.5:1.0); const Om o=omegaZ(y,t); acc+=w*o.e; accP+=w*o.p; }
        }
        avg[sg]=acc/(2*N); avgP[sg]=accP/(2*N);
        const Vec3 L=cross(y.x2-y.x1,y.v2-y.v1); phi[sg]=std::atan2(L.y,L.x);
      }
      const double R=(avg[0]-avg[1])/(2.0*free);
      sum+=R-1.0; const double RP=(avgP[0]-avgP[1])/(2.0*freeP); sumP+=RP-1.0;
      std::printf("B0 %.1f T  start %-10s F %d  n %s  <Om_z>+ %.12e  <Om_z>- %.12e  free %.12e  g_J/g_s-1 %+.4f e-6",
        B0,adiab?"adiabat.":"nagly",F,nn[k],avg[0],avg[1],free,(R-1.0)*1e6);
      std::printf("  delta_p %+.4f e-6 (Omp+ %.12e Omp- %.12e freeP %.12e)",(RP-1.0)*1e6,avgP[0],avgP[1],freeP);
      if(k==0) std::printf("  obrot n: [phi+ - phi-]/2 %.9e  omega_L 2T %.9e  stosunek %.6f",0.5*(phi[0]-phi[1]),wL*2*T,0.5*(phi[0]-phi[1])/(wL*2*T));
      std::printf("\n"); std::fflush(stdout);
    }
    const double de=sum/3.0, dp=sumP/3.0;
    std::printf("== B0 %.1f T  start %-10s F %d  srednia po n: g_J/g_s - 1 = %+.4f e-6  g_p(H)/g_p - 1 = %+.4f e-6  (1+de)/(1+dp) - 1 = %+.5f e-6\n",
      B0,adiab?"adiabat.":"nagly",F,de*1e6,dp*1e6,((1.0+de)/(1.0+dp)-1.0)*1e6);
    std::fflush(stdout);
  }
  gExternalMagneticField=Vec3{0,0,0};
}
