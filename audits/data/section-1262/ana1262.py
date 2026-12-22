# Audit 1262: offline split of the track-1116 residual (1261 Darwin-field runs) into torus (r_tor) and energy-reading (r_odc) parts with Pair (cdarw817).
import os, sys, math, tarfile, numpy as np
DD = os.path.dirname(os.path.abspath(__file__)); OUT = []
sys.path.insert(0, os.path.join(DD, '..', 'section-817'))
p = os.path.join(DD, '..', 'section-1112', 'ana1112.py'); s = open(p).read(); __file__ = p; exec(s[s.index('import os'):s.index('# (1) shift runs')])
D = DD   # exec of ana1112 overwrites D, RUNS -- reassigned here
import mpmath as mp
from cdarw817 import Pair
mp.mp.dps = 30
def P(t): OUT.append(t); print(t, flush=True)
mu = 0.5; MT = 2.0; WL = (1e5, 2e5); Cv = 137
tmp = '/tmp/claude-1000/s/069245006898/scratchpad/u1262'; os.makedirs(tmp, exist_ok=True)
with tarfile.open(os.path.join(DD, '..', 'section-1261', 'runs', 'runs1261.tar.xz')) as tf: tf.extractall(tmp, members=[m for m in tf.getmembers() if m.name.endswith('.txt')], filter='data')
def find(nm): return [os.path.join(a, nm) for a, _, f in os.walk(tmp) if nm in f][0]
def tgt(n):
    a = 1 / mp.mpf(Cv); f = (1 + a ** 2 / (n - mp.mpf(1) / 2 + mp.sqrt(mp.mpf(1) / 4 - a ** 2)) ** 2) ** mp.mpf(-.5)
    return mu * mp.mpf(Cv) ** 2 * (f - 1) + mp.mpf(mu) / (2 * n * n) - mp.mpf(mu) ** 2 / (2 * MT) * (f - 1) ** 2 * mp.mpf(Cv) ** 2   # Ha
class PairK(Pair):   # as lab1243
    def parts(s, r, E, L):
        q = s.sq_of(r, E, L); vt = s.e_rs(r, q, L)[1]; F = s.F(q + vt ** 2); v = mp.sqrt(q) if q > 0 else mp.mpf(0)
        return F * v, (F - 4 * s.A(r)) * v, r * F * vt, (1 / v if q > 0 else mp.mpf(0))
    def acts(s, E, L):
        r1, r2 = s.turning(E, L)
        jc = mp.quad(lambda r: s.parts(r, E, L)[1], [r1, r2]) / mp.pi
        tt = mp.quad(lambda r: s.parts(r, E, L)[3], [r1, r2]); lk = mp.quad(lambda r: s.parts(r, E, L)[2] * s.parts(r, E, L)[3], [r1, r2]) / tt
        return jc, lk, r1, r2
pr = PairK(1, 1, -1, Cv, dar=1); Mc2 = pr.M * pr.c ** 2
def kap(Dha, n): T = tgt(n); return float((Dha - T) / T) * Cv ** 2
def rdrun(nm, n):
    c = cols(find(nm + '.txt')); J = c['J_tot'] + c['Lcm'] * c['dtheta-2pi'] / (2 * math.pi); b = slice(2, 22); k = mu / n ** 3; dE, dJ = c['EJa'] - c['EJi'], c['dJc']
    cm = (dE - dE[b].mean()) - k * (dJ - dJ[b].mean()); Dc = c['EJs'] + mu / (2 * J * J) + k * c['m1'] * c['Phi1'] / (2 * math.pi) - cm   # Ha
    R = dict(t=c['t'], D=Dc, J=J, Lk=c['L'] - c['Lcm'], Jr=c['Jr'], rmin=c['rmin'], rmax=c['rmax']); return {q: av(R, q, *WL) for q in ('D', 'J', 'Lk', 'Jr', 'rmin', 'rmax')}
res = {}
for n, runs in ((1, ('D1k4', 'D1k8')), (2, ('D2k2', 'D2k4'))):
    nn = mp.mpf(n); L0 = mp.mpf(.5); E, _ = mp.findroot(lambda E, L: [pr.acts(E, L)[0] + L - nn, L - L0], (Mc2 - mp.mpf(mu) / (2 * nn ** 2), L0), tol=mp.mpf(10) ** -22); jc, lk, r1, r2 = pr.acts(E, L0); Dlab = E - Mc2 + mu / (2 * nn ** 2); kl = kap(Dlab, n)   # label: 2D as lab1243 (etorus uses SI HBAR; 1D secant hit E = Mc^2)
    P(f'{n}S etykieta: J_r,can - (n - 1/2) {mp.nstr(jc - nn + .5, 4)}, <L_kin> - 1/2 {mp.nstr(lk - .5, 8)}, r {mp.nstr(r1, 10)} / {mp.nstr(r2, 10)}; kappa(D_lab) {kl:+.6f}')
    res[n, 'V'] = kl
    for nm in runs:
        w = rdrun(nm, n); Jb, Lb = mp.mpf(w['J']), mp.mpf(w['Lk'])
        def F(E, L): jc, lk, _, _ = pr.acts(E, L); return [jc + L - Jb, lk - Lb]
        Et, Lt = mp.findroot(F, (E, L0 + (Lb - lk)), tol=mp.mpf(10) ** -24); jt, lt, t1, t2 = pr.acts(Et, Lt)
        Dt = Et - Mc2 + mu / (2 * Jb ** 2); kt, kb = kap(Dt, n), kap(mp.mpf(w['D']), n)
        res[n, nm] = (kt - kl, kb - kt, kb - kl)
        P(f'  {nm}: J - n {float(Jb - n):+.3e}, <L_kin> - 1/2 {float(Lb - .5):+.6e} (etykieta {float(lk - .5):+.6e}, roznica {float(Lb - lk):+.3e}); L_can - 1/2 torusu {float(Lt - .5):+.3e}')
        P(f'     J_r biegu - J_r,can torusu {w["Jr"] - float(jt):+.3e}; rmin bieg - torus {w["rmin"] - float(t1):+.3e}, rmax {w["rmax"] - float(t2):+.3e}')
        P(f'     kappa: bieg {kb:+.4f}, torus biegu {kt:+.4f}, etykieta {kl:+.4f} -> r_tor {kt - kl:+.4f}, r_odc {kb - kt:+.4f} (suma {kb - kl:+.4f})')
    a, b = runs; X = [2 * res[n, a][i] - res[n, b][i] for i in range(3)]; res[n, 'X'] = X
    P(f'  {n}S KAPPA -> 0: r_tor {X[0]:+.4f}, r_odc {X[1]:+.4f}, reszta {X[2]:+.4f}')
P(f"V: 1S {res[1, 'V'] + 0.744132:+.6f}, 2S {res[2, 'V'] + 0.685797:+.6f} -> {'TAK' if abs(res[1, 'V'] + 0.744132) <= .002 and abs(res[2, 'V'] + 0.685797) <= .002 else 'NIE'}")
rt, ro, _ = res[1, 'X']
v = 'odczyt' if abs(ro - .385) <= .10 and abs(rt) <= .10 else ('torus' if abs(rt - .385) <= .10 and abs(ro) <= .10 else 'mieszane')
P(f'H1262 (GLOWNA, 1S): r_tor {rt:+.4f}, r_odc {ro:+.4f} -> {v}')
P('kanaly: biegi bez spinu -- p-Ps = o-Ps (F = 0 = F = 1) z konstrukcji')
open(os.path.join(DD, 'out', 'ana1262.txt'), 'w').write('\n'.join(OUT) + '\n')
