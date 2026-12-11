#!/usr/bin/env python3
# Audit 1013: hydrogen QED beyond import 25 -- alpha (Z alpha)^6 self-energy (A62, A61, G_SE), vacuum polarization (V61, G_VP, Wichmann-Kroll),
# two-loop B50, B63, B62, B61, B60, three-loop C40, recoil D60/D72, nuclear-size higher order, nuclear self-energy, muonic + hadronic VP,
# proton polarizability.  CODATA 2010 theory of H levels (Mohr, Taylor, Newell, RMP 84, 1527 (2012), arXiv:1203.5425, eqs. 36-80, tables V-X).
# l >= 1: (2j + 1)-weighted j average (the engine's Lamb import is j-independent); the j split it leaves out is printed.
# Usage: ana1013.py out/p1013_before.txt [out/p1013_after.txt]
import math, sys

a = 1 / 137.035999177                      # engine alpha (p1013_before: alpha_inv 137.035999177)
me_c2 = 123558996548934.0625               # MHz (p1013_before)
mp_me = 1836.152673422
x = mp_me / (1 + mp_me); x3 = x ** 3; r = 1 / mp_me
Lr = math.log(1 / (x * a * a))             # ln[(m_e/m_r) alpha^-2]
pi = math.pi; z3 = 1.2020569031595942; z5 = 1.0369277551433699; ln2 = math.log(2); gam = 0.5772156649015329
a4c = 0.5174790616738994                   # sum 1/(2^n n^4)
Rp = 0.84087e-15; lamC = 3.8615926796e-13  # m (Antognini 2013 as import 25; reduced Compton wavelength)
m_mu = 206.7682830
def H(n): return sum(1.0 / k for k in range(1, n + 1))
def psi(n): return -gam + H(n - 1)

# tables (CODATA 2010, Z = 1)
GSE = {(1,'S'): -30.290240, (2,'S'): -31.185150, (3,'S'): -31.047700, (4,'S'): -30.9120, (6,'S'): -30.711, (8,'S'): -30.606,
       (2,'P1'): -0.97350, (2,'P3'): -0.48650, (4,'P1'): -1.1640, (4,'P3'): -0.6090,
       (4,'D5'): 0.03163, (6,'D5'): 0.03417, (8,'D3'): 0.007940, (8,'D5'): 0.03484, (12,'D3'): 0.009130, (12,'D5'): 0.03512}
GVP = {(1,'S'): -0.618724, (2,'S'): -0.808872, (3,'S'): -0.814530, (4,'S'): -0.806579, (6,'S'): -0.791450, (8,'S'): -0.781197,
       (2,'P1'): -0.064006, (2,'P3'): -0.014132, (4,'P1'): -0.080007, (4,'P3'): -0.017666}
B61 = {(1,'S'): 48.95859024, (2,'S'): 41.06216431, (3,'S'): 38.904222, (4,'S'): 37.909514, (6,'S'): 36.963391, (8,'S'): 36.504940,
       (2,'P1'): 0.004400847, (2,'P3'): 0.004400847, (4,'P1'): -0.000525776, (4,'P3'): -0.000525776}
B60 = {(1,'S'): -81.3, (2,'S'): -66.2, (3,'S'): -63.0, (4,'S'): -61.3, (6,'S'): -59.3, (8,'S'): -58.3,
       (2,'P1'): -1.6, (2,'P3'): -1.7, (4,'P1'): -2.1, (4,'P3'): -2.2}
NS_TAB = [1, 2, 3, 4, 6, 8]

def tab(T, n, key, ns):
    """value at n from table T for state key; linear interpolation in n between listed n, constant beyond the ends."""
    pts = sorted(k for (k, s) in T if s == key)
    if not pts: return 0.0
    if n <= pts[0]: return T[(pts[0], key)]
    if n >= pts[-1]: return T[(pts[-1], key)]
    for lo, hi in zip(pts, pts[1:]):
        if lo <= n <= hi: return T[(lo, key)] + (T[(hi, key)] - T[(lo, key)]) * (n - lo) / (hi - lo)

def state_terms(n, l, j2):
    """new terms (units m_e c^2) for state n, l, j = j2/2."""
    d = 1.0 if l == 0 else 0.0
    if l == 0: key = 'S'
    elif l == 1: key = 'P1' if j2 == 1 else 'P3'
    elif l == 2: key = 'D3' if j2 == 3 else 'D5'
    else: key = None
    gse = tab(GSE, n, key, None) if key else 0.0
    if l == 2 and key == 'D3' and not any(s == 'D3' and k <= n for (k, s) in GSE):  # D3/2 below n = 8 not tabulated: use D3/2 at 8
        gse = GSE[(8, 'D3')]
    gvp = tab(GVP, n, key, None) if key in ('S', 'P1', 'P3') else 0.0
    b61 = tab(B61, n, key, None) if key in ('S', 'P1', 'P3') else 0.0
    b60 = tab(B60, n, key, None) if key in ('S', 'P1', 'P3') else 0.0
    # A61, A62
    if l == 0:
        A61 = 4 * H(n) + 28 / 3 * ln2 - 4 * math.log(n) - 601 / 180 - 77 / (45 * n * n); A62 = -1.0
    else:
        A61 = (96 * n * n - 32 * l * (l + 1)) / (3 * n * n * (2*l-1) * (2*l) * (2*l+1) * (2*l+2) * (2*l+3))
        if l == 1: A61 += (1 - 1 / n ** 2) * (2 / 15 + (1 / 3 if j2 == 1 else 0))
        A62 = 0.0
    se = (a / pi) * a ** 6 / n ** 3 * x3 * (A62 * Lr * Lr + A61 * Lr + gse)
    V61 = -2 / 15 * d
    gvpr = ((19 / 45 - pi * pi / 27) + (1 / 16 - 31 * pi * pi / 2880) * pi * a) * d
    vp = (a / pi) * a ** 6 / n ** 3 * x3 * (V61 * Lr + gvp + gvpr)
    B50 = -21.55447 * d; B63 = -8 / 27 * d
    if l == 0: B62 = 16 / 9 * (71 / 60 - ln2 + gam + psi(n) - math.log(n) - 1 / n + 1 / (4 * n * n))
    elif l == 1: B62 = 4 / 27 * (n * n - 1) / (n * n)
    else: B62 = 0.0
    two = (a / pi) ** 2 * a ** 4 / n ** 3 * x3 * (B50 * a + a * a * (B63 * Lr ** 3 + B62 * Lr ** 2 + b61 * Lr + b60))
    C40 = (-568 * a4c / 9 + 85 * z5 / 24 - 121 * pi ** 2 * z3 / 72 - 84071 * z3 / 2304 - 71 * ln2 ** 4 / 27 - 239 * pi ** 2 * ln2 ** 2 / 135
           + 4787 * pi ** 2 * ln2 / 108 + 1591 * pi ** 4 / 3240 - 252251 * pi ** 2 / 9720 + 679441 / 93312) * d
    three = (a / pi) ** 3 * a ** 4 / n ** 3 * x3 * C40
    if l == 0: D60 = 4 * ln2 - 3.5; D72 = -11 / (60 * pi)
    else: D60 = (3 - l * (l + 1) / n ** 2) * 2 / ((4 * l * l - 1) * (2 * l + 3)); D72 = 0.0
    rec = r * a ** 6 / n ** 3 * (D60 + D72 * a * Lr * Lr)
    ENS = (2 / 3) * x3 * a * a / n ** 3 * (a * Rp / lamC) ** 2          # leading E_NS (already in import 25, S only)
    if l == 0:
        rho = x * (Rp / lamC) * a
        nsh = ENS * (-1.7 * rho - (math.log(rho / n) + psi(n) + gam - (5 * n + 9) * (n - 1) / (4 * n * n) - 0.47) * a * a)
        nse = (4 * ln2 - 23 / 4) * a * a * ENS; nvp = 0.75 * a * a * ENS
    elif l == 1 and j2 == 1:
        nsh = ENS * a * a * (n * n - 1) / (4 * n * n); nse = nvp = 0.0
    else: nsh = nse = nvp = 0.0
    lnk0 = {(1,0): 2.984128556, (2,0): 2.811769893, (3,0): 2.767663612, (4,0): 2.749811840, (2,1): -0.030016709, (3,1): -0.038190229,
            (4,1): -0.041954895, (3,2): -0.005232148, (4,2): -0.006740939}.get((n, l), 0.0)
    sen = 4 * a * a ** 4 / (3 * pi * n ** 3) * x3 * r * r * ((math.log(mp_me / (x * a * a))) * d - lnk0)
    muvp = (a / pi) * a ** 4 / n ** 3 * (-4 / 15) * d / m_mu ** 2 * x3 * 1.671
    pol = -0.070e-3 / n ** 3 * d / me_c2                                 # -0.070 kHz h delta / n^3
    parts = dict(SE6=se, VP6=vp, TL=two, C40=three, D60=rec, NSh=nsh + nse + nvp, SEN=sen, muhVP=muvp, POL=pol)
    return parts

def level(n, l, avg=True, j2=None):
    if l == 0: return state_terms(n, 0, 1)
    js = [2 * l - 1, 2 * l + 1]
    if not avg: return state_terms(n, l, j2)
    out = {}
    for jj in js:
        w = (jj + 1) / sum(k + 1 for k in js)
        for k, v in state_terms(n, l, jj).items(): out[k] = out.get(k, 0.0) + w * v
    return out

def tot(p): return sum(p.values()) * me_c2
L = []
def P(s): L.append(s); print(s)
P(f"hydrogen: alpha^-1 {1/a:.9f}, x = m_r/m_e {x:.12f}, Lr = {Lr:.6f}")
for n in range(1, 5):
    for l in range(n):
        p = level(n, l); P(f"Delta n {n} l {l} (j avg): " + "  ".join(f"{k} {v*me_c2:+.6f}" for k, v in p.items()) + f"  total {tot(p):+.6f} MHz")
split2 = tot(state_terms(2, 1, 1)) - tot(state_terms(2, 1, 3))
P(f"j split left out (2P1/2 - 2P3/2 of the new terms): {split2:+.6f} MHz; 2P1/2 minus j average: {tot(state_terms(2,1,1)) - tot(level(2,1)):+.6f} MHz")

F = {}
for line in open(sys.argv[1]):
    k, v = line.split(); F[k] = float(v)
d1S, d2S, d2P = tot(level(1, 0)), tot(level(2, 0)), tot(level(2, 1))
lamb = F['F_2S'] - F['F_2P1/2']; up = F['F_2P3/2'] - F['F_2S']
c12 = 0.75 * F['binding_MHz'] + F['F_2S'] - F['F_1S']
P(f"2S1/2 - 2P1/2: engine {lamb:.4f} -> predicted {lamb + d2S - d2P:.4f} MHz vs 1057.8298(32) (Bezginov et al., Science 365, 1007 (2019)): "
  f"{lamb - 1057.8298:+.4f} -> {lamb + d2S - d2P - 1057.8298:+.4f} MHz ({(lamb + d2S - d2P - 1057.8298)/0.0032:+.1f} sigma); "
  f"with the exact j of 2P1/2: {lamb + d2S - tot(state_terms(2,1,1)) - 1057.8298:+.4f} MHz")
P(f"2P3/2 - 2S1/2: engine {up:.4f} -> predicted {up - d2S + d2P:.4f} MHz vs 9911.200(12) (Hagley, Pipkin, PRL 72, 1172 (1994)): "
  f"{up - 9911.200:+.4f} -> {up - d2S + d2P - 9911.200:+.4f} MHz ({(up - d2S + d2P - 9911.200)/0.012:+.1f} sigma); "
  f"with the exact j of 2P3/2: {up - d2S + tot(state_terms(2,1,3)) - 9911.200:+.4f} MHz")
P(f"1S - 2S (hyperfine centroid): engine {c12:.4f} -> predicted {c12 + d2S - d1S:.4f} MHz vs 2466061413.187035(10) (Parthey et al., PRL 107, "
  f"203001 (2011)): {c12 - 2466061413.187035:+.4f} -> {c12 + d2S - d1S - 2466061413.187035:+.4f} MHz")
d3S, d3D = tot(level(3, 0)), tot(level(3, 2))
P(f"3D5/2 - 3S1/2: engine {F['F_3D5/2'] - F['F_3S']:.4f} -> {F['F_3D5/2'] - F['F_3S'] + d3D - d3S:.4f} MHz vs 4013.204(78) (Clark et al. 1979)")
P(f"2p -> 1s line shift: {d2P - d1S:+.6f} MHz = {(d2P - d1S)*4.135667696e-3:+.6f} ueV")
if len(sys.argv) > 2:
    G = {}
    for line in open(sys.argv[2]):
        k, v = line.split(); G[k] = float(v)
    ok = True
    for key, (n, l) in (('F_1S', (1, 0)), ('F_2S', (2, 0)), ('F_2P1/2', (2, 1)), ('F_2P3/2', (2, 1)), ('F_3S', (3, 0)), ('F_3P1/2', (3, 1)),
                        ('F_3D5/2', (3, 2)), ('F_4S', (4, 0)), ('F_4F7/2', (4, 3))):
        dv = G[key] - F[key]; pr = tot(level(n, l)); ok &= abs(dv - pr) <= 0.01
        P(f"engine {key}: new - old {dv:+.6f} vs import {pr:+.6f} MHz (diff {dv - pr:+.1e})")
    for key in ('U_1S_F1', 'U_2S_F1', 'binding_MHz'):
        ok &= G[key] == F[key]
    P(f"H1013a (engine change = new terms within 0.01 MHz; U and binding unchanged): {ok}")
open('out/ana1013.txt' if len(sys.argv) > 2 else 'out/pred1013.txt', 'w').write("\n".join(L) + "\n")
