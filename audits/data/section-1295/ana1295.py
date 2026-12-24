# audit 1295: decomposition of the mu- p residuals into terms of the theory compilation
# Antognini et al., Ann. Phys. 331, 127 (2013) (theory, not reference); reference = measurement, Science 339, 417 (2013).
import math
D='../section-1289/out/'
def rd(f):
    v={}
    for l in open(D+f):
        t=l.split()
        for k in range(0,len(t)-1,2):
            try: v[t[k]]=float(t[k+1])
            except ValueError: pass
    return v
on=rd('p1289_proton_muon.txt'); off=rd('p1289_proton_muon_off.txt')
h=4.135667696e-15; MHz=h*1e6*1e3            # meV per MHz
c=299792458.0; ccm=lambda mev: c/(mev/MHz*1e6)*1e6   # wavelength in um
alpha=1/on['alpha_inv']; me=9.1093837139e-31
mmu=1.883531627e-28; mp=1.67262192595e-27; mr=mmu*mp/(mmu+mp)
mec2=0.51099895069e9                       # meV
g=on['lightG']; amu=(g-2)/2
hbarc=197.3269804e-15*1e9                  # meV m  (197.327 MeV fm)
L=lambda v:(v['F_2P1/2']-v['F_2S'])*MHz
Lon,Loff=L(on),L(off)
out=[]
def P(s): out.append(s); print(s)
# finite size as in the engine: (2/3) alpha hbar c R^2 /(a^3 n^3), a = hbar/(m_r c alpha), n = 2
mrc2=mec2*mr/me
def size(R): a=hbarc/(mrc2*alpha); return 2/3*alpha*hbarc*R**2/(a**3*8)
s84=size(0.84087e-15); s833=size(0.833e-15); ceng=s84/0.84087**2
uehl=Lon-Loff+s84
P(f"engine: Lamb on {Lon:.6f} meV, off (own) {Loff:.6f} meV, size(0.84087) {s84:.6f} meV (coef {ceng:.5f} r^2)")
r1=abs(uehl-205.0074)<=1e-4
P(f"R1: Uehling engine {uehl:.6f} meV vs #1 205.0074: {uehl-205.0074:+.6f} -> {'TAK' if r1 else 'NIE'}")
amm=-amu*alpha**4*mec2*(mr/me)**3/(mmu/me)**2/24
r2=abs(Loff-amm)<=5e-4
P(f"R2: own part {Loff:.6f} meV vs a_mu spin-orbit 2P1/2 {amm:.6f} (a_mu {amu:.12f}): diff {Loff-amm:+.6f} -> {'TAK' if r2 else 'NIE'}")
amm2=amm*mmu/mr
P(f"    (po fakcie, nie werdykt) two-body Breit a_mu term a/(m_mu m_r) (not a/m_mu^2): {amm2:.6f} meV; own - it = {Loff-amm2:+.6f} meV")
P(f"    not in engine: Barker-Glover #17 +0.05747, rel RC #22 -0.04497 (sum +0.01250)")
T1=206.03339; miss_c=T1-205.0074-amm
def lamb_nc(r):
    fs_eng=ceng*r**2; fs_th=5.2275*r**2-0.0332-0.0002
    return Lon+s84-fs_eng+miss_c-(fs_th-fs_eng)
meas=202.3706
for r,lab in((0.833,'R3 r_p 0.833(10) Bezginov 2019'),(0.84087,'raport, kolowe r_p 0.84087')):
    v=lamb_nc(r); sig=2*5.2275*r*0.010
    P(f"{lab}: engine+missing {v:.4f} meV = {v/MHz:.1f} MHz = {ccm(v):.4f} um; vs 202.3706(23): {v-meas:+.4f} meV"
      +(f" = {(v-meas)/sig:+.2f} sigma(r_p {sig:.4f})" if r==0.833 else ""))
v=lamb_nc(0.833); r3=abs(v-meas)<=2*5.2275*0.833*0.010
P(f"R3: {'TAK' if r3 else 'NIE'}")
P(f"   (po fakcie) with engine own part instead of the R2 formula: {v+(amm-Loff):.4f} meV ({v+(amm-Loff)-meas:+.4f}); circular {lamb_nc(0.84087)+(amm-Loff):.4f} ({lamb_nc(0.84087)+(amm-Loff)-meas:+.4f})")
P("  missing Lamb terms (theory, not reference), meV: Kallen-Sabry #4 +1.50810; eVP 2-Coulomb #5 +0.15102; rel eVP #3-#1 +0.02081;"
  f" #19 -0.00208; mu SE+VP #20 -0.66761 (minus a_mu part {amm:+.5f} in engine -> {-0.66761-amm:+.5f}); recoil #17+#22+#23 +0.01275;"
  " proton SE #24 -0.01080; hadronic VP #14-16 +0.01124; rest (#6,#7,#9,#10,LBL,#11,#21,#13) +0.00177")
P(f"  constant missing {miss_c:+.5f}; finite size beyond engine at 0.833: {-(5.2275-ceng)*0.833**2+0.0334:+.5f} (incl. TPE +0.0332)")
# HFS 2S
hfs=on['HFS_2S']*MHz; r4=abs(hfs-22.8320)<=1e-3
P(f"R4: engine HFS 2S {hfs:.6f} meV vs h1+h4 22.8320 (Borie): {hfs-22.8320:+.6f} -> {'TAK' if r4 else 'NIE'}")
mh=22.9858-22.8054-0.02659-0.1621*1.045-0.0022*0.833**2
th=hfs+mh; mm=22.8089; r5=abs(th-mm)<=2*0.0051
P(f"R5: missing HFS {mh:+.6f} meV (consts +{22.9858-22.8054-0.02659:.5f}, Zemach {-0.1621*1.045:+.5f}, r_E {-0.0022*0.833**2:+.5f});"
  f" engine+missing {th:.5f} meV = {th/MHz:.1f} MHz = {ccm(th):.4f} um vs 22.8089(51): {(th-mm)*1e3:+.1f} ueV = {(th-mm)/0.0051:+.2f} sigma -> {'TAK' if r5 else 'NIE'}")
for F,w,U in((1,0.25,on['U_2S_F1']*MHz),(0,-0.75,on['U_2S_F0']*MHz)):
    P(f"   2S F = {F}: U engine {U:+.6f} meV, + {w:+.2f} x missing -> {U+w*mh:+.6f} meV (shift {w*mh*1e3:+.2f} ueV = {w*mh/MHz:+.1f} MHz)")
P(f"   r_Z that closes HFS exactly (po fakcie): {(hfs+22.9858-22.8054-0.02659-0.0022*0.833**2-mm)/0.1621:.4f} fm")
open('out/ana1295.txt','w').write('\n'.join(out)+'\n')
