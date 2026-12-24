# audit 1296: the l-dependent Barker-Glover term (#17 of Antognini et al. 2013) -- engine, identity, hydrogen
from mpmath import mp, mpf, sqrt
import sympy as S
mp.dps=30
out=[]
def P(s): out.append(s); print(s)
def rd(f):
    v={}
    for l in open(f):
        t=l.split()
        for k in range(0,len(t)-1,2):
            try: v[t[k]]=mpf(t[k+1])
            except Exception: pass
    return v
h=mpf('4.135667696e-15'); MHZ_meV=h*1e9                 # meV per MHz
me=mpf('9.1093837139e-31'); mmu=mpf('1.883531627e-28'); mp_=mpf('1.67262192595e-27'); mtau=mpf('3.16766544728e-27')
off=rd('../section-1289/out/p1289_proton_muon_off.txt'); a=1/off['alpha_inv']
mec2_MHz=mpf('123558996548934.0625')                     # engine m_e c^2 in MHz (1028 probe)
gmu=off['lightG']; amu=(gmu-2)/2
def BGl(m,M,n,l,j):                                      # MHz
    if l==0: return mpf(0)
    mr=m*M/(m+M)
    return a**4*mec2_MHz*(mr/me)**3/(me/me)*(me/M)**2/(2*n**3)*(1/(j+mpf(1)/2)-1/(l+mpf(1)/2))
# R1
v=BGl(mmu,mp_,2,1,mpf(1)/2)*MHZ_meV
r1=abs(v-mpf('0.05747'))<=mpf('1e-4')
P(f"R1: BG l-term mu- p 2P1/2 = {float(v):.6f} meV = {float(v/MHZ_meV):.1f} MHz vs #17 0.05747: {float(v-mpf('0.05747')):+.6f} -> {'TAK' if r1 else 'NIE'}")
# R2 symbolic
m,M,Za,n,l,j,LS=S.symbols('m M Za n l j LS',positive=True)
mr=m*M/(m+M)
idt=S.simplify(1/(2*m**2)+1/(m*M)-(1/(2*mr**2)-1/(2*M**2)))
# <1/r^3> = (Za mr)^3/(n^3 l(l+1/2)(l+1)) (c=hbar=1); L.S = (j(j+1)-l(l+1)-3/4)/2
r3inv=(Za*mr)**3/(n**3*l*(l+S.Rational(1,2))*(l+1))
LSv=(j*(j+1)-l*(l+1)-S.Rational(3,4))/2
expv=-Za*LSv*r3inv/(2*M**2)
bg=Za**4*mr**3/(2*n**3*M**2)*(1/(j+S.Rational(1,2))-1/(l+S.Rational(1,2)))
d1=S.simplify((expv-bg).subs(j,l+S.Rational(1,2))); d2=S.simplify((expv-bg).subs(j,l-S.Rational(1,2)))
r2=(idt==0 and d1==0 and d2==0)
P(f"R2: 1/(2m^2)+1/(mM) - [1/(2m_r^2) - 1/(2M^2)] = {idt}; <-Za L.s/(2M^2 r^3)> - BG: j=l+1/2 {d1}, j=l-1/2 {d2} -> {'TAK' if r2 else 'NIE'}")
# R3: engine mu- p (no #27) vs Dirac(m_r) + BG j-term + two-body a_mu
def f(n,j):
    k=j+mpf(1)/2; nr=n-k; g=sqrt(k*k-a*a)
    return (1+a*a/(nr+g)**2)**mpf(-0.5)
def Elev(m,M,n,l,j,aa,withL=False):                       # MHz, relative to rest mass
    mr=m*M/(m+M); mrc2=mec2_MHz*mr/me
    E=mrc2*(f(n,j)-1)-(f(n,j)-1)**2*mrc2**2/(2*mec2_MHz*M/me)
    if l>0:
        LSn=(j*(j+1)-l*(l+1)-mpf(3)/4)/2
        E+=aa*a**4*mec2_MHz*(mr/me)**2/(m/me)*LSn/(n**3*l*(l+mpf(1)/2)*(l+1))
    if withL: E+=BGl(m,M,n,l,j)
    return E
h2=mpf(1)/2; h32=mpf(3)/2
fs_eng=(off['F_2P3/2']-off['F_2P1/2'])*MHZ_meV; lamb_eng=(off['F_2P1/2']-off['F_2S'])*MHZ_meV
fs_th=(Elev(mmu,mp_,2,1,h32,amu)-Elev(mmu,mp_,2,1,h2,amu))*MHZ_meV
lamb_th=(Elev(mmu,mp_,2,1,h2,amu)-Elev(mmu,mp_,2,0,h2,amu))*MHZ_meV
fs_L=(Elev(mmu,mp_,2,1,h32,amu,True)-Elev(mmu,mp_,2,1,h2,amu,True))*MHZ_meV
r3=abs(fs_eng-fs_th)<=mpf('1e-4') and abs(lamb_eng-lamb_th)<=mpf('1e-4')
P(f"R3: mu- p engine (no #27): 2P3/2-2P1/2 {float(fs_eng):.6f} meV vs Dirac(m_r)+BG j+a_mu {float(fs_th):.6f} ({float(fs_eng-fs_th):+.2e});"
  f" Lamb {float(lamb_eng):.6f} vs {float(lamb_th):.6f} ({float(lamb_eng-lamb_th):+.2e}); with l-term FS would be {float(fs_L):.6f} ({float(fs_L-fs_th):+.6f}) -> {'TAK' if r3 else 'NIE'}")
# R4: hydrogen g = 2 without import
g2=rd('../section-1028/out/p1028_g2_nolamb.txt'); d=g2['F_2P1/2']-g2['F_2S']
r4=abs(d)<=mpf('1e-4')
P(f"R4: H g = 2 no import: F_2P1/2 - F_2S = {float(d):+.3e} MHz (l-term would give {float(BGl(me,mp_,2,1,h2)*1e3):+.3f} kHz) -> {'TAK' if r4 else 'NIE'}")
P("RAPORT: l-term (MHz; meV; ueV) -- Lamb = shift of 2P1/2 relative to 2S, FS = 2P3/2 - 2P1/2 change")
for name,mm,MM in (('H (e- p)',me,mp_),('Mu (e- mu+)',me,mmu),('mu- p',mmu,mp_),('e- tau+',me,mtau)):
    p12=BGl(mm,MM,2,1,h2); p32=BGl(mm,MM,2,1,h32)
    P(f"  {name:12s} 2P1/2 {float(p12):+.6f} MHz = {float(p12*MHZ_meV*1e3):+.4e} ueV; FS {float(p32-p12):+.6f} MHz = {float((p32-p12)*MHZ_meV*1e3):+.4e} ueV")
# hydrogen versus YPP: E_REC,2 = (m/M)^2 (Za)^4/n^3 [3/(4n) - 1/(2l+1) + delta_l0/2] m c^2 (YPP sec. IV, read via agent summary -- unverified)
u=(me/mp_)**2*a**4*mec2_MHz/8
r2S=u*(mpf(3)/8-1+mpf(1)/2); r2P=u*(mpf(3)/8-mpf(1)/3)
P(f"  H vs YPP: E_REC,2 2S {float(r2S*1e3):+.3f}, 2P1/2 {float(r2P*1e3):+.3f} kHz, Lamb part {float((r2S-r2P)*1e3):+.3f} kHz (BG l-term on Lamb {float(-BGl(me,mp_,2,1,h2)*1e3):+.3f})")
P(f"  engine recoil beyond E_D+E_M (1028): -1.574 kHz in 2S and 2P1/2 -> vs E_REC,2: 2S {float(-1.574-r2S*1e3):+.3f}, 2P1/2 {float(-1.574-r2P*1e3):+.3f} kHz")
P(f"  engine 2P1/2 - YPP after 1029/1030: -0.262 kHz -> other parts of engine 2P1/2 vs YPP {float(-0.262-(-1.574-r2P*1e3)):+.3f} kHz (compensation)")
lambH=mpf('1057.8344'); Lnew=lambH-BGl(me,mp_,2,1,h2)
P(f"  H Lamb with l-term: {float(Lnew):.4f} MHz vs Bezginov 1057.8298(32): {float((Lnew-mpf('1057.8298'))*1e3):+.2f} kHz = {float((Lnew-mpf('1057.8298'))/mpf('0.0032')):+.2f} sigma (now +1.43); vs YPP {float((Lnew-mpf('1057.83412'))*1e3):+.2f} kHz")
open('out/ana1296.txt','w').write('\n'.join(out)+'\n')
