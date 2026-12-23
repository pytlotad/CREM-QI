# Audit 1288: Uehling vacuum polarization on the model's orbits in muonic hydrogen -> out/ana1288.txt
import os, math
from scipy.integrate import quad
D = os.path.dirname(os.path.abspath(__file__)); OUT = []
def P(t): OUT.append(t); print(t, flush=True)
al = 1 / 137.035999177; hc = 197.3269804   # MeV fm
me, mmu, mp = 0.51099895000, 105.6583755, 938.27208816   # MeV
lb = hc / me   # fm
def K(x):
    f = lambda u: math.exp(-x * (u - 1)) * (1 + 1 / (2 * u * u)) * math.sqrt(u * u - 1) / (u * u)
    return math.exp(-x) * quad(f, 1, math.inf, limit=200)[0]
def V(r): return -(al * hc / r) * (2 * al / (3 * math.pi)) * K(2 * r / lb)   # MeV
def system(ml, mh):
    mu = ml * mh / (ml + mh); aB = hc / (al * mu); return mu, aB
def qm(aB):
    R20 = lambda r: (1 / math.sqrt(2)) * aB**-1.5 * (1 - r / (2 * aB)) * math.exp(-r / (2 * aB))
    R21 = lambda r: (1 / math.sqrt(24)) * aB**-1.5 * (r / aB) * math.exp(-r / (2 * aB))
    pts = [lb * k for k in (0.01, 0.1, 1, 10)]
    v2s = quad(lambda r: V(r) * R20(r)**2 * r * r, 0, 60 * aB, points=pts, limit=400)[0]
    v2p = quad(lambda r: V(r) * R21(r)**2 * r * r, 0, 60 * aB, points=pts, limit=400)[0]
    return v2s, v2p
def orbit(aB, l):
    a = 4 * aB; e = math.sqrt(1 - ((l + 0.5) / 2)**2)
    return quad(lambda E: V(a * (1 - e * math.cos(E))) * (1 - e * math.cos(E)), 0, 2 * math.pi, limit=400)[0] / (2 * math.pi), e
def contact(aB):
    rho = 1 / (8 * math.pi * aB**3)
    iv = quad(lambda r: 4 * math.pi * r * r * V(r), 0, math.inf, limit=400, points=[lb * 0.01, lb * 0.1, lb, 10 * lb])[0]
    return rho * iv
meV = 1e9   # MeV -> meV
h = 4.135667696e-21   # MeV s
T = 202.3706 + 5.2275 * 0.833**2 - 0.011759
dT = math.hypot(0.0023, 5.2275 * 2 * 0.833 * 0.010)
P(f'cel T = 202,3706 + 5,2275 r_p^2 - 0,011759 = {T:.4f} +- {dT:.4f} meV (r_p 0,833(10) fm, Bezginov 2019)')
for name, ml in (('mu- p', mmu), ('e- p (kontrola raportu)', me)):
    mu, aB = system(ml, mp); s, p = qm(aB); dq = (p - s)
    vs, es = orbit(aB, 0); vp, ep = orbit(aB, 1); db = vp - vs; da = -contact(aB)
    unit = (lambda x: f'{x*meV:.4f} meV') if ml == mmu else (lambda x: f'{x/h*1e-6:.4f} MHz')
    P(f'{name}: mu {mu:.6f} MeV, a_B {aB:.4f} fm, a(n 2) {4*aB:.2f} fm, peryapsis 2S {4*aB*(1-es):.2f} fm, 2P {4*aB*(1-ep):.2f} fm; lb_e {lb:.3f} fm')
    P(f'  (Q) QM: <V>2S {unit(s)}, <V>2P {unit(p)}, D_QM = {unit(dq)}')
    P(f'  (B) orbita Langera: <V>2S {unit(vs)}, <V>2P {unit(vp)}, D_B = {unit(db)}  (D_B / D_QM {db/dq:.4f})')
    P(f'  (A) kontakt (rho_QR x int V): D_A = {unit(da)}  (D_A / D_QM {da/dq:.4f})')
    if ml == mmu:
        r1 = abs(dq * meV / 205.0074 - 1); P(f'R1: D_QM {dq*meV:.4f} meV wobec 205,0074 meV (teoria): {r1:.2e} -> {"TAK" if r1 < 1e-3 else "NIE"}')
        P(f'R2: D_B {db*meV:.4f} meV wobec T {T:.4f}: {(db*meV/T-1)*100:+.2f} % -> {"TAK" if abs(db*meV-T) < 0.01*T else "NIE"}')
        P(f'R3: D_A {da*meV:.4f} meV wobec T: {(da*meV/T-1)*100:+.2f} %;  D_QM wobec T: {(dq*meV/T-1)*100:+.2f} % (reszta = inne wyrazy niezalezne od r_p)')
open(os.path.join(D, 'out', 'ana1288.txt'), 'w').write('\n'.join(OUT) + '\n')
