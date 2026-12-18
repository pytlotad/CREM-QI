# Audit 1121: rules H1121h, c, a, w (prereg1121.txt).  RUNS=<out/runs> A20=<unpacked runs of 1120> python3 -B ana1121.py
# Map: "# 1121 MAP b theta T Nch Np" (720 bins of the apsis-frame angle, pericentre 0, t >= 1e4).  Sector fractions of the net chi torque.
import os, math, numpy as np
RUNS = os.environ['RUNS']; A20 = os.environ['A20']; H = {}; pr = lambda t: print(t, flush=True); R = {}; ok = True; eq = True
def rows(path): return [l for l in open(path).read().splitlines() if l and l[0].isdigit()]
def cols(ls, hd): a = np.array([[float(x) for x in l.split()] for l in ls]); return {h: a[:, i] for i, h in enumerate(hd)}
for tag in ('W0250', 'W0500'):
    for ch in ('F0', 'F1'):
        path = os.path.join(RUNS, f'{tag}_{ch}.txt'); ls = open(path).read().splitlines(); ok &= ls[-1].startswith('# END') and not any('STOP' in l for l in ls)
        mine, ref = rows(path), rows(os.path.join(A20, f'{tag}_{ch}.txt')); eq &= mine == ref[:len(mine)]
        m = np.array([[float(x) for x in l.split()[3:]] for l in ls if l.startswith('# 1121 MAP')]); th, T, N, P = m[:, 1], m[:, 2], m[:, 3], m[:, 4]
        hd = [l for l in ls if l.startswith('# k t ')][0].split()[1:]; c = cols(mine, hd); u = c["t"] >= float(os.environ.get("T0", 1e4)) + np.diff(c['t']).mean()
        cons = N.sum() / c['Nch'][u].sum() * (u.sum() / max(1, u.sum()))
        d = np.where(th > math.pi, th - 2 * math.pi, th); tot = N.sum(); per = N[np.abs(d) <= math.pi / 4].sum() / tot; apo = N[np.abs(np.abs(d) - math.pi) <= math.pi / 4].sum() / tot
        da = math.pi - np.abs(d); o = np.argsort(da); cum = np.cumsum(N[o]) / tot; th80 = float(da[o][np.argmax(cum >= .8)]) + math.pi / 720
        R[tag, ch] = dict(per=per, apo=apo, th80=th80, cons=cons)
        sec = [N[(np.abs(d) >= a) & (np.abs(d) < a + math.pi / 6)].sum() / tot for a in np.arange(0, math.pi, math.pi / 6)]
        psec = [P[(np.abs(d) >= a) & (np.abs(d) < a + math.pi / 6)].sum() / P.sum() for a in np.arange(0, math.pi, math.pi / 6)]
        pr(f"{tag} {ch}: suma mapy / suma kolumn Nch {cons:.4f}; udzial |th| <= 45 st. {per:.3f}, apocentrum +-45 st. {apo:.3f}; th80 wokol apocentrum {math.degrees(th80):.1f} st.")
        pr("   chi w sektorach 30 st. od perycentrum (oba boki): " + ' '.join(f"{v:+.3f}" for v in sec) + ";  psi: " + ' '.join(f"{v:+.3f}" for v in psec))
        pr("   czas w sektorach: " + ' '.join(f"{T[(np.abs(d) >= a) & (np.abs(d) < a + math.pi / 6)].sum() / T.sum():.3f}" for a in np.arange(0, math.pi, math.pi / 6)))
C = ('F0', 'F1')
H['h'] = ok and eq; H['c'] = all(abs(R[t, c]['cons'] - 1) <= .02 for t in ('W0250', 'W0500') for c in C)
H['a'] = all(R[t, c]['apo'] >= .6 for t in ('W0250', 'W0500') for c in C); H['w'] = all(R['W0500', c]['th80'] / R['W0250', c]['th80'] >= 1.3 for c in C)
pr(f"wiersze cykli = 1120: {'tak' if eq else 'NIE'}")
for q in 'hcaw': pr(f"H1121{q}: {'TAK' if H[q] else 'NIE'}")
