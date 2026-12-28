# Audit 1382 (resumption of 1380, interrupted): basin boundary of the Langer ellipse for Ps -- starts L/J 0.78 / 0.81 / 0.84 / 0.87 (local1325, settings of 1357 / 1361 / 1369 / 1377,
# TEND 6e5).  Drift direction = sign of the linear slope dL / d(U0 t) over t in [3e5, 6e5]: < -0.005 towards the ellipse (E), > +0.005 towards the
# circle (K), otherwise undecided (0).  Rules B1-B3 (prereg1382.txt).  python3 -B ana1382.py -> out/ana1382.txt.  ENV: RUNS1382 (dir or .tar.xz), NOWRITE.
import os, re, tarfile, numpy as np
DD = os.path.dirname(os.path.abspath(__file__)); OUT = []
def P(t): OUT.append(t); print(t, flush=True)
def members(src):
    if os.path.isdir(src):
        for n in sorted(os.listdir(src)):
            if n.endswith('.txt'): yield n, open(os.path.join(src, n)).read().splitlines()
    else:
        with tarfile.open(src) as tf:
            for m in sorted(tf.getmembers(), key=lambda m: m.name):
                if m.name.endswith('.txt'): yield os.path.basename(m.name), tf.extractfile(m).read().decode().splitlines()
THR = 0.005; RES = {}; ok = True; src = os.environ.get('RUNS1382', os.path.join(DD, 'out', 'runs'))
for n, ls in members(src):
    m = re.match(r'W(78|81|84|87)_Ps_([op])\.txt$', n)
    if not m: continue
    hd = [l for l in ls if l.startswith('# k t ')][0].split()[1:]; u0 = -float(re.search(r' KAPPA (\S+)', [l for l in ls if l.startswith('# 871 ')][0]).group(1))
    a = np.array([[float(x) for x in l.split()] for l in ls if l and l[0].isdigit()]); c = lambda h: a[:, hd.index(h)]
    t, L = c('t'), c('L'); N = len(a); end = any(l.startswith('# END') for l in ls); stop = any(l.startswith('# STOP') for l in ls)
    sel = (t >= 3e5) & (t <= 6e5); good = end and not stop and sel.sum() >= 1000; ok &= good
    s = float(np.polyfit(u0 * t[sel], L[sel], 1)[0]) if sel.sum() > 10 else float('nan')
    cls = 'E' if s < -THR else ('K' if s > THR else '0')
    dec = [float(L[int(i * N / 10):int((i + 1) * N / 10)].mean()) for i in range(10)]; k9 = int(.9 * N)
    x = int(m.group(1)) / 100; ch = m.group(2)
    RES[(x, ch)] = dict(s=s, cls=cls, Le=float(L[k9:].mean()), dpr=float(c('dpr')[k9:].mean()), JL=float((c('Jr') + L)[k9:].mean()), good=good)
    P(f'  {n:12s} cykle {N} END {end} STOP {stop}: nachylenie dL/d(U0 t) w [3e5, 6e5] {s:+.4f} -> {cls}; L_end {RES[(x, ch)]["Le"]:.5f} J_r+L {RES[(x, ch)]["JL"]:.5f} dpr {RES[(x, ch)]["dpr"]:+.5f}')
    P('     L w oknach: ' + ' '.join(f'{v:.4f}' for v in dec))
X = (0.78, 0.81, 0.84, 0.87); full = ok and len(RES) == 8; nr = '' if full else ' (NIEROZSTRZYGNIETA)'
rank = {'E': 0, '0': 1, 'K': 2}; b1 = full; b2 = full; b3 = full
for ch in 'op':
    seq = [RES[(x, ch)]['cls'] for x in X if (x, ch) in RES]
    b1 &= len(seq) == 4 and all(rank[a] <= rank[b] for a, b in zip(seq, seq[1:]))
    b3 &= all(v != '0' for v in seq)
    sl = [RES[(x, ch)]['s'] for x in X if (x, ch) in RES]; xs = None
    for (x0, s0), (x1, s1) in zip(zip(X, sl), zip(X[1:], sl[1:])):
        if s0 < 0 <= s1: xs = x0 + (x1 - x0) * (-s0) / (s1 - s0)
    P(f'{ch}-Ps: klasy 0,78 / 0,81 / 0,84 / 0,87: {" ".join(seq)}; nachylenia {" ".join(f"{v:+.4f}" for v in sl)}; '
      + (f'zero nachylenia (interpolacja liniowa) przy L/J {xs:.4f}' if xs is not None else 'nachylenie nie zmienia znaku w 0,78-0,87'))
b2 &= all(RES[(x, 'o')]['cls'] == RES[(x, 'p')]['cls'] for x in X if (x, 'o') in RES and (x, 'p') in RES)
P(f'B1 (GLOWNA): {"TAK" if b1 else "NIE"}{nr} (o i p: klasy monotoniczne w starcie, E ... 0 ... K -- jedna granica basenow)')
P(f'B2: {"TAK" if b2 else "NIE"}{nr} (o-Ps i p-Ps ta sama klasa przy kazdym starcie)')
P(f'B3: {"TAK" if b3 else "NIE"}{nr} (kazdy start rozstrzygniety, |nachylenie| >= 0,005)')
P('kanaly: o-Ps, p-Ps -- kazdy osobno')
if not os.environ.get('NOWRITE'): open(os.path.join(DD, 'out', 'ana1382.txt'), 'w').write('\n'.join(OUT) + '\n')
