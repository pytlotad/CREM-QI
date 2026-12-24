# audit 1297: the +1.85 kHz in hydrogen 2P1/2 (engine vs YPP) = missing off-diagonal hfs recoil E_REC,hfs (YPP eq. 42)
from mpmath import mp, mpf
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
g2=rd('../section-1028/out/p1028_g2_nolamb.txt')
a=g2['alpha']; mec2=g2['me_c2_MHz']; MoverM=g2['mp_over_me']
me=mpf('9.1093837139e-31'); mmu=mpf('1.883531627e-28'); mp_=mpf('1.67262192595e-27')
gp=mpf('5.5856946893'); gmu=mpf('2.00233184123'); h=mpf('4.135667696e-15'); MHZ_meV=h*1e9
def rec2(m,M,n,l,mc2):          # YPP eq. 41, (Z alpha)^4 part (l > 0: no delta_l0 terms), MHz
    return (m/M)**2*a**4/n**3*(mpf(3)/(4*n)-mpf(1)/(2*l+1))*mc2
def rechfs(m,M,gN,n,j,mc2):     # YPP eq. 42, nP, I = 1/2: (m/m_p)^2 (mu/mu_N)^2 = (m/M)^2 (g_N/2)^2
    return (m/M)**2*(gN/2)**2*a**4/n**3*mpf(2)*mpf(1)/2*mpf(3)/2/81*(-1)**int(j+mpf(1)/2)*mc2
r2=rec2(1,MoverM,2,1,mec2); rh=rechfs(1,MoverM,gp,2,mpf(1)/2,mec2)
tot=r2+rh; r1=abs(tot*1e3-mpf('-1.335'))<=mpf('0.01')
P(f"R1: H 2P1/2 E_REC,2 {float(r2*1e3):+.4f} kHz + E_REC,hfs {float(rh*1e3):+.4f} kHz = {float(tot*1e3):+.4f} kHz vs YPP REC(ho) -1.335(4): {float(tot*1e3+mpf('1.335')):+.4f} -> {'TAK' if r1 else 'NIE'}")
rest=mpf('-0.262')-((mpf('-1.574')-r2*1e3)+(0-rh*1e3))
ok2=abs(rest)<=mpf('0.1')
P(f"R2: -0.262 = [engine -1.574 - E_REC,2 {float(r2*1e3):+.3f}] {float(-1.574-r2*1e3):+.3f} + [-E_REC,hfs] {float(-rh*1e3):+.3f} + rest {float(rest):+.3f} kHz -> {'TAK' if ok2 else 'NIE'}")
src=open('../../../modules/crem_collapse.hpp').read()
hits=[k for k in ('off-diagonal','offDiagonal','off_diagonal','REC,hfs','RECHFS','recHfs') if k in src]
P(f"R3: engine source hits for off-diagonal hfs: {hits if hits else 'none'} -> {'TAK' if not hits else 'NIE'}")
BGl=a**4*mec2*(1/(1+1/MoverM))**3/MoverM**2/16*(1-mpf(2)/3)      # +2.162 kHz (1296)
L0=mpf('1057.8344'); L1=L0-BGl; L2=L0-BGl-rh
for lab,L in (('engine now',L0),('+ l-term only',L1),('+ l-term + E_REC,hfs',L2)):
    P(f"  Lamb H {lab}: {float(L):.5f} MHz = {float(299792458/(L*1e6)*1e3):.4f} mm = {float(L*MHZ_meV*1e3):.6f} ueV; vs YPP 1057.83412 {float((L-mpf('1057.83412'))*1e3):+.2f} kHz;"
      f" vs Bezginov 1057.8298(32) {float((L-mpf('1057.8298'))*1e3):+.2f} kHz = {float((L-mpf('1057.8298'))/mpf('0.0032')):+.2f} sigma")
P(f"  2P1/2 channels: E_REC,hfs acts on F = 1 only (mixing with 2P3/2 F = 1): F = 1 {float(rh*4/3*1e3):+.3f} kHz, F = 0 0 (centroid {float(rh*1e3):+.3f})")
Fmu=rechfs(me,mmu,gmu,2,mpf(1)/2,mec2); Fmup=rechfs(mmu,mp_,gp,2,mpf(1)/2,mec2*mmu/me)
P(f"  scale E_REC,hfs 2P1/2 centroid: Mu {float(Fmu*1e3):+.3f} kHz; mu- p {float(Fmup*MHZ_meV):+.5f} meV ({float(Fmup):+.1f} MHz; in the compilation 2P mixing is part of the 2P structure, outside tab. I)")
open('out/ana1297.txt','w').write('\n'.join(out)+'\n')
