# Audit 1396: polarizability of the 1S torus from the full 3D classical motion (p1396 runs).
import os, math
import numpy as np
H = os.path.dirname(os.path.abspath(__file__)); OUT = os.path.join(H, 'out', 'ana1396.txt'); T1 = 300000.0
RUNS = {'B0': (0.0, 90.0), 'P1': (1e-6, 90.0), 'P2': (2e-6, 90.0), 'P4': (4e-6, 90.0), 'Z2': (2e-6, 0.0)}
ASEC = 2.1158e4; P = []; p = P.append; res = {}
for name, (F, th) in RUNS.items():
    a = np.loadtxt(os.path.join(H, 'out', 'runs', name + '.txt'), comments='#')
    t, r, Lv = a[:, 1], a[:, 2:5], a[:, 5:8]
    dt = np.diff(np.concatenate([[0.0], t])); w = np.where(t >= T1)[0]
    Lh = Lv / np.linalg.norm(Lv, axis=1)[:, None]
    e1 = np.cross(Lh, np.array([0, 1.0, 0])); e1 /= np.linalg.norm(e1, axis=1)[:, None]; e2 = np.cross(Lh, e1)   # in-plane basis
    psi = np.unwrap(np.arctan2(np.sum(r * e2, 1), np.sum(r * e1, 1)))
    ps0 = psi[w[0]]; sg = 1 if psi[w[-1]] >= ps0 else -1; n = int(math.floor(sg * (psi[w[-1]] - ps0) / (2 * math.pi)))
    end = w[np.where(sg * (psi[w] - ps0) >= 2 * math.pi * n)[0][0]] if n > 0 else None
    if not n: p(f'{name}: N = 0'); res[name] = None; continue
    sl = slice(w[0], end + 1); ww = dt[sl]; m = (r[sl] * ww[:, None]).sum(0) / ww.sum()
    Fh = np.array([math.sin(math.radians(th)), 0.0, math.cos(math.radians(th))])
    al = -(m @ Fh) / F if F else float('nan'); tilt = np.degrees(np.arccos(np.clip(Lh[sl, 2], -1, 1))).max()
    p(f'{name}: F {F:.0e} TH {th:.0f}: N {n} obrotow (t {t[w[0]]:.0f} .. {t[end]:.0f}); <r> ({m[0]:+.4e}, {m[1]:+.4e}, {m[2]:+.4e}); '
      f'alpha {al:+.5e}; max pochylenie L {tilt:.4f} st; |L| {np.linalg.norm(Lv[sl], axis=1).mean():.6f}; dryf E {a[-1, 8] - a[w[0], 8]:+.2e}')
    res[name] = dict(m=m, al=al)
ok = lambda k: res.get(k) is not None
Q1 = ok('B0') and np.linalg.norm(res['B0']['m']) <= 1e-3
Q2 = ok('P2') and abs(res['P2']['al'] / ASEC - 1) <= 0.03
ins = [res[k]['al'] for k in ('P1', 'P2', 'P4') if ok(k)]
Q3 = len(ins) == 3 and (max(ins) - min(ins)) / abs(np.mean(ins)) <= 0.03
if ok('P2') and ok('Z2'):
    ai, az = res['P2']['al'], res['Z2']['al']; iso = (2 * ai + az) / 3
    p(f'alpha_in {ai:+.5e}, alpha_zz {az:+.5e}, alpha_iso {iso:+.5e}; alpha_iso / alpha_sec {iso / ASEC:.4f} (1394: 2/3); '
      f'wobec 4,503: {iso / 4.503:.1f} x; z wobec 4,0(1,3): {(iso - 4.0) / 1.3:+.1f}')
    Q4 = iso > 100 * 4.503
else: Q4 = False
p(f'Q1 (kontrola): {"TAK" if Q1 else "NIE"}'); p(f'Q2: {"TAK" if Q2 else "NIE"}'); p(f'Q3: {"TAK" if Q3 else "NIE"}'); p(f'Q4 (GLOWNA): {"TAK" if Q4 else "NIE"}')
open(OUT, 'w').write('\n'.join(P) + '\n'); print('\n'.join(P))
