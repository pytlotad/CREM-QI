# Audit 1145: hydrogen HFS in the engine vs itemized theory of
# Eides, Grotch, Shelyuto, Phys. Rep. 342, 63 (2001), hep-ph/0002158 v2:
# eq.(271) E_F, Table XIX, eqs.(406)-(409).  Engine constants copied from
# modules/physical_constants.hpp and modules/particle_species.hpp:63-64.
from math import pi
eps0=8.8541878188e-12; c=299792458.0; e=1.602176634e-19; h=6.62607015e-34
hbar=h/(2*pi); me=9.1093837139e-31; mp=1.67262192595e-27
ge=2.00231930436092; gp=5.5856946893
alpha=e*e/(4*pi*eps0*hbar*c)
ae=ge/2-1; kappa=gp/2-1
mr=me*mp/(me+mp)
EF=8/3*alpha**4*(1+kappa)*(me/mp)*(mr/me)**3*me*c*c/h/1e3   # kHz, eq.(271)
eng=EF*(1+ae)
MHz2ueV=4.135667696e-3
def u(kHz): return '%+.4f MHz = %+.3e ueV'%(kHz/1e3,kHz/1e3*MHz2ueV)
print('alpha^-1 silnika = %.9f  a_e = %.11f  kappa = %.9f'%(1/alpha,ae,kappa))
print('P1  E_F (stale silnika) = %.2f kHz ; Eides (407) 1418840.11(3)(1)'%EF)
print('    E_F(1+a_e) = %.2f kHz ; silnik (ana1046) 1420485.5 kHz -> roznica %.2f kHz'%(eng,eng-1420485.5))
# Eides Table XIX, kHz (verbatim)
EF_E=1418840.11; nonrec=1420452.04
rows=[('niedopas nierekoilowy (Breit + radiacyjne poza a_e) = Tab.XII-XV - E_F(1+a_e)',None),
 ('Zemach -2(Za)m<r>(2) = -42.4(1.1)e-6',-60.2),
 ('odrzut (Za)(m/M) 5.22e-6',7.41),('odrzut (Za)^2(m/M) Bodwin-Yennie 0.4585e-6',0.65),
 ('log (Za)^2 m^2 rp^2',-0.002),('log (Za)^3 m/Lambda',-0.016),
 ('elektron a(Za)m/Lambda',0.17),('foton a(Za)m/Lambda',-1.10),
 ('elektron a(Za)m/M',0.16),('foton a(Za)m/M',-0.03),
 ('VP mionowa',0.10),('VP hadronowa',0.04),('slabe',0.08)]
nr_miss=nonrec-EF_E*(1+ae)
rows[0]=(rows[0][0],nr_miss)
# leading rows of Tables XII, XIV, XV (muonium kHz / E_F(Mu) 4459031.922 = relative
# factors, valid for hydrogen per Eides p.181 'nonrecoil corrections ... same')
EFmu=4459031.922
lead=[('Breit (XII)',356.201),('a(Za) linia elektronu ln2-13/4 (XIV)',-607.123),
 ('a(Za) polaryzacja 3/4 (XIV)',178.087),('a^2(Za) polaryzacja 1- i 2-petlowa (XIV)',0.567+1.030),
 ('a(Za)^2 log linia elektronu (XV)',-42.850),('a(Za)^2 nielog linia elektronu (XV)',9.444),
 ('a(Za)^2 polaryzacja log + nielog (XV)',1.447-0.121)]
print('P2a rozklad niedopasu nierekoilowego (wiodace wiersze tablic, ppm E_F):')
sl=0
for n,v in lead:
    sl+=v/EFmu*1e6; print('    %-45s %+8.2f ppm = %+8.2f kHz w H'%(n,v/EFmu*1e6,v/EFmu*EF_E))
print('    suma wiodacych %+.2f ppm; reszta (pozostale wiersze XIV-XV, iloczyny z a_e) %+.2f ppm'%(sl,nr_miss/EF_E*1e6-sl))
print('P2  czlony brakujace w silniku (wzgledem E_F Eidesa, kHz, ppm E_F):')
tot=0
for n,v in rows:
    tot+=v; print('    %-74s %+9.3f  %+8.2f ppm'%(n,v,v/EF_E*1e6))
print('    suma brakujacych %+.2f kHz = %+.2f ppm'%(tot,tot/EF_E*1e6))
th=EF_E*(1+ae)+tot
exp=1420405.7517667
print('    teoria bez polaryzowalnosci = %.2f kHz (Eides: 1420399.3(1.6))'%th)
print('    pomiar (406) 1420405.7517667(9) kHz = 21.1061 cm = 5.8743 ueV')
print('    silnik - pomiar      = %s  (%+.2f ppm)'%(u(eng-exp),(eng-exp)/EF_E*1e6))
print('    po imporcie - pomiar = %s  (%+.2f ppm; Eides (409): -4.5(1.1) ppm)'%(u(th-exp),(th-exp)/EF_E*1e6))
print('    prog P2: |po imporcie - pomiar| <= 1 ppm (1.42 kHz) -> %s'%('TAK' if abs(th-exp)<=1.42 else 'NIE'))
# P3: 2S, measured values from ana1046 (Kolachevsky 2009), engine 2S = 1S/8
k2=177556.8343; s2=0.0067
print('P3  2S: silnik %.4f kHz, pomiar %.4f(%.4f) kHz -> %s'%(eng/8,k2,s2,u(eng/8-k2)))
D21m=8*k2-exp
print('    D21 = 8E(2S)-E(1S): pomiar %.3f kHz, silnik 0 (2S = 1S/8 z konstrukcji)'%D21m)
print('    Tablica XIX Eidesa nie podaje 2S ani D21 -> czlony 2S bez zrodla w tej sesji')
