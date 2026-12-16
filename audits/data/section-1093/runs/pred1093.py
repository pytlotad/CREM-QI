# Audit 1093: = pred1092.py with chi in the turning frame (kin1093 XROT 1; written BEFORE the runs).  GAM 5e-4, DX 0.2, KAPPA / KAPR x 0.25 (same 0.2 GAM^2 / mu
# convention).  Elliptic 3D3/2: kin1090 (psi + chi on the precessing orbit); circular 3D5/2: gridmodel.Ring (1089).  env SCR, KIN.
import os, sys, math, json, subprocess, numpy as np
from concurrent.futures import ThreadPoolExecutor
D = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, os.path.join(D, '..', '..', 'section-1089', 'runs')); import gridmodel as gm
from mpmath import mpf, mp, sqrt as ms
KIN = os.environ['KIN']; OUT = open(os.path.join(D, '..', 'out', 'pred1093.txt'), 'w')
def pr(s): print(s, flush=True); OUT.write(s + '\n'); OUT.flush()
MP = 1836.15267343; mu = MP / (MP + 1); C = 137.0; G1, G2 = 5.5856946893, 2.00231930436
kap2 = (G2 / 2 - 0.5) * MP / (MP + 1) + (G2 / 2) / (MP + 1); T = 2 * math.pi * 27 / mu; A0 = 9 / mu
GAM, DX, W, H = 5e-4, 0.2, 2.0, 0.005; KP1, KR = -2.001089234e-07 * .25, -2.001089234e-06 * .25; N = 2120
def kin(J, L, p, om, g=GAM):
    a = [J, L, p, mu, C, -0.5, kap2, W, DX, g, .3 * T, math.ceil(A0 * (1 + .7453559925) + 7), H, om]
    return np.array([float(x) for x in subprocess.run([KIN] + [repr(float(x)) for x in a] + [str(math.ceil(10 / (g * T))), '1'], capture_output=True, text=True, check=True).stdout.split()[:5]])
x0 = np.array([3 - 6e-5, 2 - 1e-4, 1 / (2 * C * C * 4)]); st = .005; oms = np.arange(-2, 24) * st; dd = (6e-5, 2e-4, 1e-5); og = (0.0, .035, .07, .1)
P = [(x0, o) for o in oms] + [(x0 + np.eye(3)[i] * dd[i], o) for o in og for i in range(3)] + [(x0, o) for o in og] + [(np.array([x0[0], 2.0, p]), 0.0) for p in (0.0, x0[2], 2 * x0[2])]
with ThreadPoolExecutor(4) as ex: R = np.array(list(ex.map(lambda q: kin(*q[0], q[1]), P)))
B = R[:len(oms)]; Q = R[len(oms):]; b4 = Q[12:16]; G = np.mean([np.stack([(Q[3 * i + j] - b4[i]) / dd[j] for j in range(3)], axis=1) for i in range(4)], axis=0); zp = Q[16:]
pr(f'kin: dN_chi/dL {G[3, 1]:+.1f}, N_chi(om) {B[:, 3].min():+.4f} .. {B[:, 3].max():+.4f}, N_psi {B[:, 1].mean():+.3f}')
pr('zrodlo przesuniecia L (L 2, om 0): L* - 2 = -N_chi / (dN_chi/dL) przy precesji p = 0 / p_rel / 2 p_rel: ' + ' / '.join(f'{-z[3] / G[3, 1]:+.3e}' for z in zp))
def run(k):
    J, L, om = 3.0, 2.0, 0.0; p = x0[2]; KP = KP1 * k; O = np.zeros((N, 3)); g = GAM * T
    for m in range(N):
        O[m] = J, L, om; u = (om - oms[0]) / st; i = min(max(int(u), 1), len(oms) - 3); f = u - i
        w = np.array([(-f ** 3 + 2 * f * f - f) / 2, (3 * f ** 3 - 5 * f * f + 2) / 2, (-3 * f ** 3 + 4 * f * f + f) / 2, (f ** 3 - f * f) / 2]); b = w @ B[i - 1:i + 3]; amp = 1 - math.exp(-g * (m + 1))
        for _ in range(3): q = amp * (b + G @ (np.array([J, L, p]) - x0)); p = 1 / (2 * C * C * L * L) + (KP * q[2] + KR * q[4]) / (2 * math.pi)
        J, L, om = J + KP * q[0] * 27 / mu, L + KP * q[1] + KR * q[3], om + 2 * math.pi * p
    return O
mp.dps = 30; HA = 6.579683920502e9 * (137 / 137.035999177) ** 2; al = 1 / mpf(137); M = mpf(mu)
ES = lambda J, L: M * 137 ** 2 * ((1 + al ** 2 / (mpf(J) - mpf(L) + ms(mpf(L) ** 2 - al ** 2)) ** 2) ** mpf(-.5) - 1)
Dd = lambda J, L: float(HA * (ES(J, L) + M / (2 * mpf(J) ** 2)))
dir3 = Dd(3, 3) - Dd(3, 2); yc = gm.Ring(3, mu, W, DX, GAM, H=H, TAUEX=.3 * T, BOX=math.ceil(A0 + 7)).lock(); c5 = Dd(3 + yc, 3 + yc) - Dd(3, 3)
pr(f'Dirac (mu) {dir3:.3f} MHz; 3D5/2: J = L = 3 {yc:+.4e} -> {c5:+.4f} MHz'); res = {'yc': yc, 'c5': c5, 'dirac': dir3}; tot = []
for k, kt in ((.5, 'k05'), (1., 'k10')):
    O = run(k); k0 = int(.8 * N); L, J = O[k0:, 1].mean(), O[k0:, 0].mean(); c3 = Dd(J, L) - Dd(3, 2); tot.append(c5 - c3)
    res[kt] = dict(L=L - 2, J=J - 3, c3=-c3, tot=c5 - c3, pp=float(np.ptp(O[N // 2:, 1])), om=float(O[-1, 2])); pr(f'  {kt}: 3D3/2 L-2 {L - 2:+.3e} J-3 {J - 3:+.3e} p-p L {np.ptp(O[N // 2:, 1]):.1e} om {O[-1, 2]:.4f} | wklad {-c3:+.3f} | odchylka rozszczepienia {c5 - c3:+.3f} MHz')
res['k0'] = 2 * tot[0] - tot[1]; res['L0'] = 2 * res['k05']['L'] - res['k10']['L']; pr(f"  k -> 0 (2 punkty): odchylka {res['k0']:+.3f} MHz, L0 - 2 {res['L0']:+.3e}")
for ch, s in (('F0', -1), ('F1', 1)): pr(f"  {ch}: rozszczepienie 3D k -> 0 {dir3 + s * 3.560 + res['k0']:.3f} MHz")
json.dump(res, open(os.path.join(D, '..', 'out', 'pred1093.json'), 'w'), indent=1)
