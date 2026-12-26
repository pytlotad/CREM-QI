# Audit 1374: hidden-phase event timing -- do the prototype clock phases mix (uniform, uncorrelated increments) or rotate / stand (lock)?
# Offline from archives 1357, 1361, 1369.  Rules F1-F3 (prereg1374.txt).  python3 -B ana1374.py -> out/ana1374.txt.  ENV: NOWRITE.
import os, re, math, tarfile, numpy as np
DD = os.path.dirname(os.path.abspath(__file__)); OUT = []
def P(t): OUT.append(t); print(t, flush=True)
def members(src):
    with tarfile.open(src) as tf:
        for m in sorted(tf.getmembers(), key=lambda m: m.name):
            if m.name.endswith('.txt'): yield os.path.basename(m.name), tf.extractfile(m).read().decode().splitlines()
def ksu(x):
    x = np.sort(x); n = len(x); i = np.arange(1, n + 1) / n; return float(max(np.max(i - x), np.max(x - (i - 1 / n))))
def stats(u, d):
    R = float(abs(np.mean(np.exp(2j * np.pi * d)))); hit = np.nonzero(u < .05)[0]; g = np.diff(hit)
    cv = float(np.std(g) / np.mean(g)) if len(g) >= 2 else float('nan'); return R, ksu(u), len(hit), cv
SRC = [('1357', 'section-1357/runs/runs1357.tar.xz', r'E_(H_F0|H_F1|Ps_o|Ps_p)\.txt$'), ('1361', 'section-1361/runs/runs1361.tar.xz', r'(?:W60|W75|W90)_(H_F0|H_F1|Ps_o|Ps_p)\.txt$'),
       ('1369', 'section-1369/runs/runs1369.tar.xz', r'(?:W60|W75)_(Ps_o|Ps_p)\.txt$')]
f1 = f2 = f3 = True; und = False; ends = {}
for tag, path, pat in SRC:
    for n, ls in members(os.path.join(DD, '..', path)):
        m = re.match(pat, n)
        if not m: continue
        hd = [l for l in ls if l.startswith('# k t ')][0].split()[1:]
        if 'dps' not in hd or 'dpr' not in hd: und = True; P(f'{tag} {n}: brak dps / dpr'); continue
        a = np.array([[float(x) for x in l.split()] for l in ls if l and l[0].isdigit()]); c = lambda h: a[:, hd.index(h)]
        J = c('J_tot') + c('Lcm') * c('dtheta-2pi') / (2 * math.pi); cap = np.abs(J - 1) < .005; ic = int(np.argmax(cap)) if cap.any() else -1
        dps, dpr = c('dps'), c('dpr'); u = np.mod(np.cumsum(dps), 1); v = np.mod(np.cumsum(dpr), 1); N = len(a); k8 = int(.8 * N)
        if ic < 50 or N - k8 < 50: und = True
        res = {}
        for nm, seq, d in (('u', u, dps), ('v', v, dpr)):
            pre = stats(seq[:ic], d[:ic]) if ic > 1 else (float('nan'),) * 4; post = stats(seq[k8:], d[k8:]); res[nm] = (pre, post)
            f1 &= post[0] >= .9; f2 &= pre[0] >= .9
            if post[2] >= 20: f3 &= post[3] < .5
        ends[(tag, n)] = (float(u[-1]), float(v[-1]), m.group(1))
        P(f'{tag} {n:12s} ic {ic} N {N}: ' + ' | '.join(f'{nm}: przed R {r[0][0]:.4f} KS {r[0][1]:.3f} traf {r[0][2]} CV {r[0][3]:.3f}; po R {r[1][0]:.4f} KS {r[1][1]:.3f} traf {r[1][2]} CV {r[1][3]:.3f}'
                                                    for nm, r in res.items()) + f'; dps po (srednia) {float(np.mean(dps[k8:])):.6f}, dpr po {float(np.mean(dpr[k8:])):+.6f}')
for ch in ('H_F0', 'H_F1', 'Ps_o', 'Ps_p'):
    e = [(k, x) for k, x in ends.items() if x[2] == ch]
    P(f'raport {ch}: u, v na koncu: ' + '; '.join(f'{k[0]} {k[1][:3]} ({x[0]:.3f}, {x[1]:.3f})' for k, x in e))
uu = np.array([x[0] for x in ends.values()]); vv = np.array([x[1] for x in ends.values()])
P(f'raport: KS z {len(uu)} punktow: u {ksu(uu):.3f}, v {ksu(vv):.3f} (starty deterministyczne, nie zespol)')
nr = ' (NIEROZSTRZYGNIETA)' if und else ''
P(f'F1 (GLOWNA): {"TAK" if f1 else "NIE"}{nr} (po wychwycie R >= 0,9 dla u i v we wszystkich biegach)')
P(f'F2: {"TAK" if f2 else "NIE"}{nr} (przed wychwytem R >= 0,9)'); P(f'F3: {"TAK" if f3 else "NIE"}{nr} (CV odstepow < 0,5 przy >= 20 trafieniach)')
P('kanaly: wodor F = 0, F = 1; Ps o-Ps, p-Ps -- kazdy osobno')
if not os.environ.get('NOWRITE'): open(os.path.join(DD, 'out', 'ana1374.txt'), 'w').write('\n'.join(OUT) + '\n')
