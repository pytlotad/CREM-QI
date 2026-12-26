# Audit 1373: equivariance condition for principle III -- divergence of the L flow from the drift map of 1370.  Rules E1-E3 (prereg1373.txt).
# python3 -B chk1373.py -> out/chk1373.txt.  ENV: NOWRITE.
import os, re, numpy as np
DD = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.join(DD, '..', '..', '..'); OUT = []
def P(t): OUT.append(t); print(t, flush=True)
txt = open(os.path.join(DD, '..', 'section-1370', 'out', 'ana1370.txt')).read()
M = {}
for ch in ('H_F0', 'H_F1', 'Ps_o', 'Ps_p'):
    line = [l for l in txt.splitlines() if l.startswith(f'mapa {ch}:')][0]
    pts = [(float(a), float(b)) for a, b in re.findall(r'L (\d\.\d+) tempo ([+-]\d\.\d+)', line)]
    # group by run: points within 0.03 in L belong to one run segment (4 points per run)
    grp = []
    for L, v in sorted(pts):
        if grp and L - grp[-1][-1][0] < .03: grp[-1].append((L, v))
        else: grp.append([(L, v)])
    M[ch] = [(np.mean([p[0] for p in g]), np.mean([p[1] for p in g]), max(abs(p[1]) for p in g)) for g in grp]
e1 = True; e2 = True
for ch, g in M.items():
    vmax = max(x[2] for x in g); e1 &= vmax >= .05
    P(f'{ch}: srednie (L, v): ' + '; '.join(f'({L:.4f}, {v:+.4f})' for L, v, _ in g) + f'; max |v| {vmax:.4f}')
    div = [((g[i][0] + g[i + 1][0]) / 2, (g[i + 1][1] - g[i][1]) / (g[i + 1][0] - g[i][0])) for i in range(len(g) - 1)]
    P('   dv/dL: ' + '; '.join(f'L {L:.3f}: {d:+.3f} (czas sciagania {1 / abs(d):.2f})' for L, d in div))
    if ch.startswith('Ps'):
        d = [x for x in div if x[0] < .54]; ok = len(d) > 0 and d[0][1] < -1
    else:
        d = [x for x in div if x[0] > .8]; ok = len(d) > 0 and d[-1][1] < 0
    e2 &= ok; P(f'   E2 {ch}: {"TAK" if ok else "NIE"}')
art = open(os.path.join(ROOT, 'Artykul.md')).read(); z3 = art[art.index('### Zasada III'):art.index('### Zasada IV')]
keys = ['1373', '496', '602', '1054', '755', '1150', '1371', 'ekwiwariant', 'nielokaln']
e3 = all(k in z3 for k in keys); P('E3: ' + ', '.join(f'{k}: {k in z3}' for k in keys))
P(f'E1 (GLOWNA): {"TAK" if e1 else "NIE"} (|v| >= 0,05 w kazdym kanale)'); P(f'E2: {"TAK" if e2 else "NIE"}'); P(f'E3: {"TAK" if e3 else "NIE"}')
P('kanaly: wodor F = 0, F = 1; Ps o-Ps, p-Ps -- kazdy osobno')
if not os.environ.get('NOWRITE'): open(os.path.join(DD, 'out', 'chk1373.txt'), 'w').write('\n'.join(OUT) + '\n')
