# Audit 1090: rules H1090l, b, j, s (prereg1090.txt).  env SCR (scratch), KIN (compiled kin1090.cpp).
import os, math, subprocess, tarfile, numpy as np
from concurrent.futures import ThreadPoolExecutor
D = os.path.dirname(os.path.abspath(__file__)); A = os.path.join(D, '..', '..'); SCR = os.environ['SCR']; KIN = os.environ['KIN']
OUT = open(os.path.join(D, '..', 'out', 'ana1090_popr1091.txt'), 'w')
def pr(s): print(s, flush=True); OUT.write(s + '\n'); OUT.flush()
MP = 1836.15267343; mu = MP / (MP + 1); C = 137.0; G1, G2 = 5.5856946893, 2.00231930436
kap2 = (G2 / 2 - 0.5) * MP / (MP + 1) + (G2 / 2) / (MP + 1)      # electron Thomas-BMT coefficient (two-body)
def ext(sec):
    d = os.path.join(SCR, f'a{sec}')
    if not os.path.isdir(os.path.join(d, 'runs')): os.makedirs(d, exist_ok=True); tarfile.open(os.path.join(A, f'section-{sec}', 'runs', f'runs{sec}.tar.xz')).extractall(d, filter='data')
    return os.path.join(d, 'runs')
def load(p):
    T = open(p).read().splitlines(); h = {}
    for l in T:
        if l.startswith('# 871 '): t = l.split()[2:]; h.update({t[i]: float(t[i + 1]) for i in range(0, len(t) - 1, 2)})
        if 'KAPR' in l and l.startswith('# 897'): t = l.split(); h['KAPR'] = float(t[t.index('KAPR') + 1])
    cols = [l for l in T if l.startswith('# k t ')][0][2:].split(); d = np.array([l.split() for l in T if l and l[0] != '#'], float)
    return h, {k: d[:, i] for i, k in enumerate(cols)}, any(l.startswith('# STOP') for l in T)
def kin(J, L, p, h, om, n):
    T = 2 * math.pi * n ** 3 / mu; nc = int(math.ceil(10 / (h['GAM'] * T)))
    a = [J, L, p, mu, C, h['MS2'], kap2, h['W'], h['DX'], h['GAM'], h['TAUEX'], h['BOX'], h['H'], om, nc]
    return np.array([float(x) for x in subprocess.run([KIN] + [repr(x) if isinstance(x, int) else repr(float(x)) for x in a], capture_output=True, text=True, check=True).stdout.split()[:5]])
TAB = {}
def table(n, L, h, om_min, om_max):
    key = (n, L, h['MS2'], h['W'], h['DX'], h['GAM'], h['TAUEX'], h['BOX'], h['H'])
    st = 0.005 if n == 3 else 0.01; oms = np.arange(-2 - int(math.ceil(-om_min / st)), int(math.ceil(om_max / st)) + 3) * st
    if key in TAB and TAB[key][0][-1] >= oms[-1] - 1e-9 and TAB[key][0][0] <= oms[0] + 1e-9: return TAB[key]
    import pickle, hashlib; cf = os.path.join(SCR, 'tabp' + hashlib.md5(repr((key, oms[0], oms[-1])).encode()).hexdigest() + '.pkl')
    if os.path.exists(cf): TAB[key] = pickle.load(open(cf, 'rb')); return TAB[key]
    J0, p0 = n - 2e-4, 1 / (2 * C * C * L * L); dJ, dL, dp = 2e-4, 2e-4, 1e-5
    pts = [(o, x) for o in oms for x in ((J0, L, p0), (J0 + dJ, L, p0), (J0, L + dL, p0), (J0, L, p0 + dp))]
    with ThreadPoolExecutor(4) as ex: R = list(ex.map(lambda q: kin(*q[1], h, q[0], n), pts))
    R = np.array(R).reshape(len(oms), 4, 5); B = R[:, 0]; G = np.stack([(R[:, 1] - B) / dJ, (R[:, 2] - B) / dL, (R[:, 3] - B) / dp], axis=2)
    TAB[key] = (oms, B, G, np.array([J0, L, p0])); pickle.dump(TAB[key], open(cf, 'wb')); return TAB[key]
def run(tab, n, Lq, KP, KR, GAM, J, L, N, om=0.0, grow=True, avg=False):
    oms, B, G, x0 = tab; g = GAM * 2 * math.pi * n ** 3 / mu; p = x0[2]; O = np.zeros((N, 4))
    Bm, Gm = B[2:-2].mean(0), G[2:-2].mean(0)
    for m in range(N):
        O[m] = J, L, om, p
        if avg: b, gg = Bm, Gm
        else:
            u = (om - oms[0]) / (oms[1] - oms[0]); i = min(max(int(u), 1), len(oms) - 3); f = u - i   # Catmull-Rom in om
            w = np.array([(-f ** 3 + 2 * f * f - f) / 2, (3 * f ** 3 - 5 * f * f + 2) / 2, (-3 * f ** 3 + 4 * f * f + f) / 2, (f ** 3 - f * f) / 2])
            b = w @ B[i - 1:i + 3]; gg = np.tensordot(w, G[i - 1:i + 3], 1)
        amp = 1 - math.exp(-g * (m + 1)) if grow else 1.0
        for _ in range(3):
            q = amp * (b + gg @ (np.array([J, L, p]) - x0)); p = 1 / (2 * C * C * L * L) + (KP * q[2] + KR * q[4]) / (2 * math.pi)
        J, L, om = J + KP * q[0] * n ** 3 / mu, L + KP * q[1] + KR * q[3], om + 2 * math.pi * p
    return O
K3 = ('k05', 'k10', 'k20')
SETS = [('E3', 1087, 3, 2.0, [f'H3_P_F_H_{c}_n3_L4_q10_{k}' for c in ('F0', 'F1') for k in K3]), ('E3s', 1070, 3, 2.0, None), ('E3t', 1071, 3, 2.0, None),
        ('E2', 1065, 2, 1.0, [f'H1_P_F_H_{c}_n2_L2_q10_{k}' for c in ('F0', 'F1') for k in K3]), ('E2q', 1066, 2, 1.0, None), ('Z3', 1073, 3, 1.5, None)]
RES = {}
for nm, sec, n, Lq, runs in SETS:
    R = ext(sec); runs = runs or sorted(f[:-4] for f in os.listdir(R) if f.endswith('.txt') and (('n3_L4' in f) if Lq == 2 else ('n2_L2' in f) if Lq == 1 else f.startswith('Z_'))); rows = []
    dat = {r: load(os.path.join(R, r + '.txt')) for r in runs}; ss = [c['dtheta-2pi'].sum() for _, c, _ in dat.values()]; omx, omn = max(0, max(ss)) * 1.05, min(0, min(ss)) * 1.05
    pr(f'=== {nm} (audyt {sec}, n {n}, L {Lq}; om_max {omx:.3f} rad) ===')
    for r in runs:
        h, c, stop = dat[r]; N = len(c['t']); tab = table(n, Lq, h, omn, omx); k0 = int(.8 * N)
        O = run(tab, n, Lq, h['KAPPA'], h['KAPR'], h['GAM'], c['J_tot'][0], c['L'][0], N)
        Lo, Jo = c['L'][k0:].mean() - Lq, c['J_tot'][k0:].mean() - n; Lp, Jp = O[k0:, 1].mean() - Lq, O[k0:, 0].mean() - n
        gL, gJ = abs(Lo - Lp) <= max(5e-5, .05 * abs(Lo)) and not stop, abs(Jo - Jp) <= 1e-5 and not stop
        cc = np.corrcoef(c['L'][N // 2:], O[N // 2:, 1])[0, 1]; rows.append(dict(r=r, h=h, Lo=Lo, Lp=Lp, Jo=Jo, Jp=Jp, gL=gL, gJ=gJ))
        pr(f"  {r:34s} L-Lq obs {Lo:+.3e} pred {Lp:+.3e} ({Lp - Lo:+.1e}) {'T' if gL else 'N'} | J-n obs {Jo:+.3e} pred {Jp:+.3e} ({Jp - Jo:+.1e}) {'T' if gJ else 'N'}"
           f" | korel. L {cc:+.3f} rozrzut obs/pred {np.ptp(c['L'][N // 2:]):.1e}/{np.ptp(O[N // 2:, 1]):.1e} | om obs {c['dtheta-2pi'].sum():.4f} pred {O[-1, 2]:.4f}{' STOP' if stop else ''}")
    RES[nm] = rows
H = {'l': all(x['gL'] for x in RES['E3']), 'b': all(x['gL'] for k, v in RES.items() if k != 'E3' for x in v), 'j': all(x['gJ'] for v in RES.values() for x in v)}
from mpmath import mpf, mp, sqrt as ms
mp.dps = 30; HA = 6.579683920502e9 * (137 / 137.035999177) ** 2; al = 1 / mpf(137); M = mpf(mu)
Dd = lambda J, L: float(HA * (M * 137 ** 2 * ((1 + al ** 2 / (mpf(J) - mpf(L) + ms(mpf(L) ** 2 - al ** 2)) ** 2) ** mpf(-.5) - 1) + M / (2 * mpf(J) ** 2)))
pr('=== H1090s: wklad 3D3/2 do rozszczepienia (-(D(J, L) - D(3, 2))), k -> 0 liniowo z k 0,5 / 1 / 2 ==='); H['s'] = True
for ch in ('F0', 'F1'):
    rr = [x for x in RES['E3'] if f'_{ch}_' in x['r']]; k = [x['h']['KAPPA'] / -2.001089234e-07 for x in rr]; v = {}
    for t in 'op':
        y = [-(Dd(3 + x['J' + t], 2 + x['L' + t]) - Dd(3, 2)) for x in rr]; v[t] = np.polyfit(k, y, 1)[1]; pr(f"  {ch} {'obs ' if t == 'o' else 'pred'} per k " + ' / '.join(f'{z:+.3f}' for z in y) + f" | k0 {v[t]:+.3f} MHz | L0 - 2 {np.polyfit(k, [x['L' + t] for x in rr], 1)[1]:+.3e}")
    H['s'] &= abs(v['o'] - v['p']) <= .10
pr('=== RAPORT: rozklad L (model, usredniony po om; rownowaga) ===')
for nm, n, Lq in (('E3', 3, 2.0), ('E2', 2, 1.0), ('Z3', 3, 1.5)):
    h = RES[nm][0]['h']; tab = [v for kk, v in TAB.items() if kk[0] == n and kk[1] == Lq and kk[2] == h['MS2']][0]
    for kf in (0.0, .5, 1., 2.):
        KP = -2.001089234e-07 * max(kf, 1e-6); O = run(tab, n, Lq, KP, h['KAPR'], h['GAM'], RES[nm][0]['Jo'] + n, Lq, 20000, grow=False, avg=True); pr(f"  {nm} q 10 k {kf}: L-Lq {O[-1, 1] - Lq:+.3e} J-n {O[-1, 0] - n:+.3e}{' (J trzymane)' if kf == 0 else ''}")
    b = tab[1]; g = tab[2]; pr(f"  {nm}: N_chi(om) {b[2:-2, 3].min():+.3f} .. {b[2:-2, 3].max():+.3f}, dN_chi/dL {g[2:-2, 3, 1].mean():+.1f}, N_psi {b[2:-2, 1].mean():+.2f} -> falowanie L (kwazistat.) +-{np.ptp(b[2:-2, 3]) / 2 / abs(g[2:-2, 3, 1].mean()):.1e}")
pr('=== WERDYKTY ===')
for k in 'lbjs': pr(f"H1090{k}: {'TAK' if H[k] else 'NIE'}")
