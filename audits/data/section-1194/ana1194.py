# Audit 1194: contact density from the prototype kernel width W = a0/(2 mu) (author's remark after 1193).  mpmath 25 digits, no runs.
# Units: mu = 1 system (a = a0/mu = 1; everything is scale invariant in W mu / a0, so H and Ps give the same ratios).  W = 1/2.
# K3: classical time average on Kepler orbit (n, L) of the 3D Gaussian g3 = (2 pi W^2)^(-3/2) exp(-r^2/2W^2)  vs |psi_ns(0)|^2 = 1/(pi n^3).
# K2: the same with the planar 2D Gaussian g2 = (2 pi W^2)^(-1) exp(-r^2/2W^2)  vs projected density rho2(0) = int |psi_ns(0,0,z)|^2 dz.
# Q3: quantum average int |psi_ns|^2 g3 d^3r  vs |psi_ns(0)|^2 (smearing loss alone, no orbit).
# Wstar: W at which K3 (n 1, L 1/2) = 1, in units of a.   python3 -B ana1194.py
import os, mpmath as mp
mp.mp.dps = 25; OUT = []
def P(t): OUT.append(t); print(t, flush=True)
W = mp.mpf(1) / 2
def g3(r, w=W): return (2 * mp.pi * w**2)**-1.5 * mp.e**(-r**2 / (2 * w**2))
def g2(r, w=W): return (2 * mp.pi * w**2)**-1 * mp.e**(-r**2 / (2 * w**2))
def kav(f, n, L):
    a = mp.mpf(n)**2; e = mp.sqrt(1 - (mp.mpf(L) / n)**2)
    return mp.quad(lambda E: f(a * (1 - e * mp.cos(E))) * (1 - e * mp.cos(E)), [0, mp.pi / 8, mp.pi / 2, mp.pi]) / mp.pi
def R_ns(n, r):   # hydrogenic radial ns (Z = 1, a = 1)
    if n == 1: return 2 * mp.e**(-r)
    if n == 2: return (1 / mp.sqrt(2)) * (1 - r / 2) * mp.e**(-r / 2)
def psi2(n, r): return (R_ns(n, r))**2 / (4 * mp.pi)
res = {}
for n in (1, 2):
    p0 = 1 / (mp.pi * n**3); rho2 = 2 * mp.quad(lambda z: psi2(n, z), [0, mp.inf])
    q3 = mp.quad(lambda r: 4 * mp.pi * r**2 * psi2(n, r) * g3(r), [0, 1, 4, mp.inf]) / p0
    P(f'== n = {n}: |psi(0)|^2 = {mp.nstr(p0, 8)}, rho2(0) = {mp.nstr(rho2, 8)} (1/a^2 jednostki), Q3 (kwantowa srednia jadra) = {mp.nstr(q3, 6)} ==')
    res[(n, 'Q3')] = q3
    for L in ([mp.mpf(1) / 2, 1] if n == 1 else [mp.mpf(1) / 2, 1, mp.mpf(3) / 2, 2]):
        k3 = kav(g3, n, L) / p0; k2 = kav(g2, n, L) / rho2; res[(n, L)] = (k3, k2)
        P(f'  L = {mp.nstr(L, 3):4s}: K3 = {mp.nstr(k3, 6)}, K2 = {mp.nstr(k2, 6)}, K3 / Q3 = {mp.nstr(k3 / q3, 6)}')
ws = mp.findroot(lambda w: kav(lambda r: g3(r, w), 1, mp.mpf(1) / 2) * mp.pi - 1, mp.mpf('0.1'))
P(f'== W*: K3(n 1, L 1/2) = 1 przy W* = {mp.nstr(ws, 8)} a (W = 0,5 a; W*/W = {mp.nstr(ws / W, 6)}; 1/(2 pi^2) = {mp.nstr(1 / (2 * mp.pi**2), 6)}, 1/(4 pi) = {mp.nstr(1 / (4 * mp.pi), 6)}) ==')
cands = {k: v for k, v in res.items() if k[1] != 'Q3'}
hit = [k for k, v in cands.items() if all(abs(x - 1) <= .1 for x in [v[0]]) or abs(v[1] - 1) <= .1]
H = {'c': len(hit) > 0,
     'n': abs(res[(2, mp.mpf(1) / 2)][0] / res[(1, mp.mpf(1) / 2)][0] - 1) <= .1,
     'q': res[(1, 'Q3')] < 1}
P(f'warianty w 10 % od 1 (K3 lub K2): {[(k[0], float(k[1])) for k in hit]}')
for q, t in (('c', 'jest wariant bez dopasowania w 10 % od 1'), ('n', 'K3 L 1/2: n 2 / n 1 w 10 % (skalowanie 1/n^3)'), ('q', 'Q3 < 1 (rozmycie samo zmniejsza gestosc)')):
    P(f'H1194{q} ({t}): {"TAK" if H[q] else "NIE"}')
P(f'H1194g (GLOWNA: c i n): {"TAK" if H["c"] and H["n"] else "NIE"}')
open(os.path.join(os.path.dirname(os.path.abspath(__file__)), 'out', 'ana1194.txt'), 'w').write('\n'.join(OUT) + '\n')
