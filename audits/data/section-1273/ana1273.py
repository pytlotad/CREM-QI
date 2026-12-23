# Audit 1273: basin of n in the local-field prototype (local878.cpp, as 880).  Verdicts V, H1273d, H1273g, H1273w (prereg1273.txt) -> out/ana1273.txt.
# Parsing as ana880.py (load; J_phi = J - (MS1 Phi1 + MS2 Phi2)/2pi per cycle; LOCK_phi: no STOP, L_k/L0 > 0,8, drift < 0,002, |J_phi,k - n| < 0,005).
import os, glob, math, numpy as np
D = os.path.dirname(os.path.abspath(__file__)); O = os.path.join(D, 'out', 'runs'); OUT = []
def P(t): OUT.append(t); print(t, flush=True)
def load(p):
    hdr = {}; rows = []; stop = False
    for ln in open(p):
        if ln.startswith('# 871'): t = ln.split()[2:]; hdr = {t[i]: float(t[i + 1]) for i in range(0, len(t) - 1, 2)}
        elif ln.startswith('# STOP'): stop = True
        elif not ln.startswith('#') and ln.strip(): rows.append([float(x) for x in ln.split()])
    end = any(l.startswith('# END') for l in open(p))
    return hdr, (np.array(rows) if rows else np.zeros((0, 13))), stop, end
CHN = {('H', -0.5): 'F0', ('H', 0.5): 'F1', ('P', -0.5): 'p-Ps', ('P', 0.5): 'o-Ps'}
def summ(name):
    h, q, stop, end = load(os.path.join(O, name + '.txt')); sp = 'H' if h['M1'] > 2 else 'P'; n = len(q)
    r = dict(name=name, sp=sp, ch=CHN[sp, h['MS1']], N0=h['N0'], stop=stop, end=end, cyc=n)
    Jp = q[:, 2] - (h['MS1'] * q[:, 7] + h['MS2'] * q[:, 8]) / (2 * math.pi); t = q[:, 1]; rat = q[int(0.8 * n):, 4].mean() / q[0, 4]
    u = t >= 5e3; v = float(np.polyfit(t[u], Jp[u], 1)[0]) if u.sum() > 3 else float('nan')
    nn = int(np.floor(Jp[-1] + 0.5)); k0 = int(0.8 * n); J = Jp[k0:].mean(); dr = abs(Jp[int(0.9 * n):].mean() - Jp[int(0.7 * n):k0].mean())
    lock = end and not stop and rat > 0.8 and dr < 0.002 and abs(J - nn) < 0.005
    cap = np.where(np.abs(Jp - nn) < 0.005)[0]; tc = float(t[cap[0]]) if len(cap) else float('nan')
    r.update(rat=rat, v=v, Jend=float(Jp[-1]), nn=nn, Jk=J, dr=dr, lock=lock, tc=tc, ok=end and not stop and rat > 0.8); return r
names = sorted(os.path.basename(p)[:-4] for p in glob.glob(os.path.join(O, '*.txt')))
R = {nm: summ(nm) for nm in names}
P('=== biegi 1273 ===')
for r in R.values():
    P(f"  {r['name']:11s} {r['ch']:5s} N0 {r['N0']:.2f} obiegi {r['cyc']:6d} END {r['end']} STOP {r['stop']} L_k/L0 {r['rat']:.4f} v(J_phi) {r['v']:+.3e} /j.a. "
      f"J_phi koniec {r['Jend']:.6f} LOCK_phi {'T' if r['lock'] else 'N'} (n {r['nn']}) t_wych {r['tc']:.0f}")
V = all(r['ok'] for r in R.values()); P(f"V (28 biegow END bez STOP, L_k/L0 > 0,8): {'TAK' if V else 'NIE'}")
CH = ['F0', 'F1', 'p-Ps', 'o-Ps']; tag = {'F0': 'H_F0', 'F1': 'H_F1', 'p-Ps': 'P_pPs', 'o-Ps': 'P_oPs'}
okd = True
for c in CH:
    s = []
    for N0 in (140, 145, 155, 160):
        v = R[f'G{N0}_{tag[c]}']['v']; g = (v < 0) if N0 < 150 else (v > 0); okd &= g; s.append(f"{N0 / 100:.2f}: {v:+.2e} {'T' if g else 'N'}")
    P(f"  {c:5s}: " + '; '.join(s))
P(f"H1273d (GLOWNA; dryf ku najblizszej calkowitej, 16/16): {'TAK' if okd else 'NIE'}")
okg = True
for c in CH:
    xs = [1.40, 1.45, 1.50, 1.55, 1.60]; vs = [R[f'G{int(round(x * 100))}_{tag[c]}']['v'] for x in xs]
    zc = [i for i in range(4) if vs[i] < 0 <= vs[i + 1] or vs[i] <= 0 < vs[i + 1]]
    if len(zc) == 1:
        i = zc[0]; Jb = xs[i] - vs[i] * (xs[i + 1] - xs[i]) / (vs[i + 1] - vs[i]); g = 1.45 <= Jb <= 1.55
    else: Jb, g = float('nan'), False
    okg &= g; P(f"  {c:5s}: v(N0) " + ' '.join(f'{v:+.2e}' for v in vs) + f"; zmian znaku {len(zc)}; granica J_b {Jb:.4f} -> {'w [1,45; 1,55]' if g else 'poza / brak'}")
P(f"H1273g (granica basenu w [1,45; 1,55], kazdy kanal): {'srodek' if okg else 'przesunieta albo niejednoznaczna'}")
okw = True
for N0, n in ((140, 1), (160, 2)):
    for c in CH:
        r = R[f'L{N0}_{tag[c]}']; g = r['lock'] and r['nn'] == n; okw &= g
        P(f"  L {N0 / 100:.2f} {c:5s}: LOCK_phi {'T' if r['lock'] else 'N'} na n {r['nn']} (cel {n}), J_phi,k {r['Jk']:.6f}, t_wych {r['tc']:.0f} -> {'T' if g else 'N'}")
P(f"H1273w (wychwyt do konca: 1,40 -> 1, 1,60 -> 2, 8/8): {'TAK' if okw else 'NIE'}")
P('kanaly: wodor F = 0 (MS1 -1/2) / F = 1 (+1/2), pozytonium p-Ps / o-Ps osobno')
open(os.path.join(D, 'out', 'ana1273.txt'), 'w').write('\n'.join(OUT) + '\n')
