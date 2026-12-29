#include "modules/crem_collapse.hpp"
#include <cstdio>
#include <cmath>
// Audit 1411: rule S (Stark photon) of the engine -- starkQuenchRate on the engine's own functions, hydrogen (proton, electron),
// state n = 2, L = hbar/2.  Prints the engine's 2p rate, the gaps 2S-2P1/2 and 2S-2P3/2 (MHz, nm, ueV) and G_S / E^2 at 1, 10, 100 V/cm
// against 1408 (2799.7 s^-1 (V/cm)^-2 with measured inputs); H1411p (1 %).  H1411L: survival in the geometry box of 1408 with G_S.
int main(){
  applyPairFromOption("proton,electron");
  gExternalMagneticField=Vec3{0,0,0};
  const Vec3 mp{0,0,1.41060679736e-26}, me{0,0,9.2847647043e-24};
  const Vec3& m1=firstMass<secondMass?me:mp; const Vec3& m2=firstMass<secondMass?mp:me;
  const double h=2.0*pi*hbar, eV=1.602176634e-19;
  gExternalElectricField=Vec3{0,0,100.0};
  const StarkQuenchRate r0=starkQuenchRate(2.0,0.5,m1,m2);
  std::printf("G_2p silnika %.6e s^-1 (tau %.6f ns; pomiar 1,600(4) ns)\n",r0.rate2p,1e9/r0.rate2p);
  auto line=[&](const char* name,double E,double meas){
    const double f=E/h;
    std::printf("%s: %.4f MHz  %.6f mm  %.4f ueV   (pomiar %.3f MHz; roznica %+.4f MHz)\n",name,f/1e6,c/f*1e3,E/eV*1e6,meas,f/1e6-meas);
  };
  line("2S1/2 - 2P1/2 silnika (Lamb)",r0.lambGap,1057.845);
  line("2S1/2 - 2P3/2 silnika",r0.fineGap,9911.200);
  double worst=0.0;
  for(double EVcm:{1.0,10.0,100.0}){
    gExternalElectricField=Vec3{0,0,EVcm*100.0};
    const StarkQuenchRate r=starkQuenchRate(2.0,0.5,m1,m2);
    const double k=r.rate/(EVcm*EVcm), rel=k/2799.7-1.0;
    if(std::abs(rel)>worst) worst=std::abs(rel);
    std::printf("E %6.1f V/cm: G_S %.6e s^-1, G_S/E^2 %.3f s^-1 (V/cm)^-2, wobec 1408 2799,7: %+.4f %%, czas gaszenia %.4e s\n",EVcm,r.rate,k,100*rel,1.0/r.rate);
  }
  // domain checks: no rate at n = 1, at L >= hbar, at n = 3, without field
  gExternalElectricField=Vec3{0,0,1e4};
  std::printf("dziedzina: n1 L.5 %.3e; n2 L1.5 %.3e; n3 L.5 %.3e; ",starkQuenchRate(1.0,0.5,m1,m2).rate,starkQuenchRate(2.0,1.5,m1,m2).rate,
              starkQuenchRate(3.0,0.5,m1,m2).rate);
  gExternalElectricField=Vec3{0,0,0};
  std::printf("bez pola %.3e\n",starkQuenchRate(2.0,0.5,m1,m2).rate);
  std::printf("H1411p (|G_S/E^2 / 2799,7 - 1| <= 1 %%): max %.4f %% -> %s\n",100*worst,worst<=0.01?"TAK":"NIE");
  // geometry box of 1408: gap 0.1-1 cm (F = 25/g V/cm), length 0.1-2 cm, speed 4e5-1.6e6 cm/s
  double smin=1.0,smax=0.0;
  for(double g:{0.1,1.0}) for(double l:{0.1,2.0}) for(double v:{4e5,1.6e6}){
    gExternalElectricField=Vec3{0,0,25.0/g*100.0};
    const double s=std::exp(-starkQuenchRate(2.0,0.5,m1,m2).rate*l/v);
    smin=std::fmin(smin,s); smax=std::fmax(smax,s);
  }
  gExternalElectricField=Vec3{0,0,0};
  std::printf("przezywalnosc w pudle geometrii 1408 z G_S silnika: min %.3e max %.3e\n",smin,smax);
  std::printf("H1411L (min <= 0,1): %s\n",smin<=0.1?"TAK":"NIE");
}
