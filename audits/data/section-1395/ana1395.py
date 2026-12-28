# Audit 1395: induced dipole of the 1S torus in a static field (local1395 runs) vs secular model (1394) and measurement.
import os, math, glob
import numpy as np
H = os.path.dirname(os.path.abspath(__file__)); OUT = os.path.join(H, 'out', 'ana1395.txt')
c = 137.035999; al = 1 / c
def H0(L):
    x = al * al / (1 - L + math.sqrt(L * L - al * al)) ** 2; q = math.sqrt(1 + x); return -c * c * x / (q * (1 + q)) + 0.5
def dH0(L, h=1e-6): return (H0(L + h) - H0(L - h)) / (2 * h)
def asec_H(L):
    f = lambda x: (1.5 * math.sqrt(max(0.0, 1 - x * x))) ** 2 / dH0(x)
    return 2 * 0.25 * (f(L + 1e-4) - f(L - 1e-4)) / 2e-4
RUNS = {'F_H_F0': (1e-5, 450000, 1.0), 'F_H_F1': (1e-5, 450000, 1.0), 'F_Ps_o': (2.5e-6, 260000, 8.0), 'F_Ps_p': (2.5e-6, 260000, 8.0)}
P = []; p = P.append
res = {}
for name, (F, T1, scale) in RUNS.items():
    fn = os.path.join(H, 'out', 'runs', name + '.txt')
    rows = [l.split() for l in open(fn) if l.strip() and not l.startswith('#')]
    stop = [l for l in open(fn) if l.startswith('# STOP')]
    t = np.array([float(r[1]) for r in rows]); L = np.array([float(r[4]) for r in rows]); rx = np.array([float(r[-2]) for r in rows]); ry = np.array([float(r[-1]) for r in rows])
    dt = np.diff(np.concatenate([[0.0], t]))
    phi = np.unwrap(np.arctan2(ry, rx))
    w = np.where(t >= T1)[0]
    p(f'{name}: cykli {len(t)}, t_end {t[-1]:.0f}, STOP {len(stop)}; okno t >= {T1}: {len(w)} cykli; L okna {L[w].min():.4f} .. {L[w].max():.4f}; '
      f'obrot phi w oknie {(phi[w[-1]] - phi[w[0]]) / (2 * math.pi):+.3f}' if len(w) else f'{name}: brak okna')
    if len(w) < 2: res[name] = None; continue
    ph0 = phi[w[0]]; sg = 1 if phi[w[-1]] >= ph0 else -1; turns = []
    k0 = w[0]; n = 1
    for k in w[1:]:
        if sg * (phi[k] - ph0) >= 2 * math.pi * n: turns.append((k0, k)); k0 = k + 1; n += 1
    N = len(turns)
    if N == 0: p('   N = 0 pelnych obrotow -- nierozstrzygniete'); res[name] = None; continue
    a, b = turns[0][0], turns[-1][1]; sl = slice(a, b + 1); ww = dt[sl]
    mx = np.sum(rx[sl] * ww) / ww.sum(); my = np.sum(ry[sl] * ww) / ww.sum(); ad = -mx / F
    p(f'   N {N} obrotow (t {t[a]:.0f} .. {t[b]:.0f}): <rx> {mx:+.5e}, <ry> {my:+.5e}, |ry|/|rx| {abs(my) / abs(mx):.3f}; alpha_dyn {ad:+.4e} j.a.; '
      f'L sr {np.sum(L[sl] * ww) / ww.sum():.4f}; alpha_sec {scale * asec_H(np.sum(L[sl] * ww) / ww.sum()):+.4e}')
    per = []
    for (i, j) in turns:
        s2 = slice(i, j + 1); w2 = dt[s2]; Lk = np.sum(L[s2] * w2) / w2.sum(); ak = -np.sum(rx[s2] * w2) / w2.sum() / F; asc = scale * asec_H(Lk)
        per.append((Lk, ak, asc)); p(f'     obrot t {t[i]:.0f}..{t[j]:.0f}: L {Lk:.4f} alpha_k {ak:+.4e} alpha_sec {asc:+.4e} stosunek {ak / asc:+.3f}')
    res[name] = dict(ad=ad, K=abs(my) <= 0.3 * abs(mx), per=per)
ok = lambda n: res.get(n) is not None
B1 = all(ok(n) and res[n]['ad'] > 450 for n in ('F_Ps_o', 'F_Ps_p'))
b2 = [(n, Lk, ak) for n in ('F_H_F0', 'F_H_F1') if ok(n) for (Lk, ak, asc) in res[n]['per'] if Lk <= 0.6]
B2 = 'nierozstrzygniete' if not b2 or not all(ok(n) for n in ('F_H_F0', 'F_H_F1')) else ('TAK' if all(ak > 450 for _, _, ak in b2) else 'NIE')
b3 = [(n, ak / asc) for n in RUNS if ok(n) for (Lk, ak, asc) in res[n]['per'] if abs(Lk - 1 / math.sqrt(2)) >= 0.05]
B3 = all(0.5 <= q <= 2 for _, q in b3) if b3 else None
Kc = all(res[n]['K'] for n in RUNS if ok(n))
p(f'B1 (GLOWNA): {"TAK" if B1 else "NIE"}'); p(f'B2: {B2} ({len(b2)} obrotow z L <= 0,6)')
p(f'B3: {"TAK" if B3 else ("brak obrotow" if B3 is None else "NIE")} (stosunki: ' + ', '.join(f'{n[2:]} {q:.2f}' for n, q in b3) + ')')
p(f'K: {"TAK" if Kc else "NIE"}')
p('pomiar wodoru 4,503(49) j.a. (posrednio), 4,0(1,3) (bezposrednio); Ps bez pomiaru')
open(OUT, 'w').write('\n'.join(P) + '\n'); print('\n'.join(P))
