# Audit 1377: long Ps run (TEND 2.4e6) from L/J 0.9 (W90; local1325, settings of 1357 / 1361).  Rules U1-U4 (prereg1377.txt).
# L_end = mean L over the last 10 % of cycles.  python3 -B ana1377.py -> out/ana1377.txt.  ENV: RUNS1377 (dir or .tar.xz), NOWRITE.
import os, re, math, tarfile, numpy as np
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
data = lambda ls: [l for l in ls if l and l[0].isdigit()]
OLD = {n: data(ls) for n, ls in members(os.path.join(DD, '..', 'section-1361', 'runs', 'runs1361.tar.xz')) if n.startswith('W90_Ps')}
RES = {}; src = os.environ.get('RUNS1377', os.path.join(DD, 'out', 'runs')); ok = True
for n, ls in members(src):
    m = re.match(r'W90_(Ps_o|Ps_p)\.txt$', n)
    if not m: continue
    hd = [l for l in ls if l.startswith('# k t ')][0].split()[1:]; u0 = -float(re.search(r' KAPPA (\S+)', [l for l in ls if l.startswith('# 871 ')][0]).group(1))
    dl = data(ls); a = np.array([[float(x) for x in l.split()] for l in dl]); c = lambda h: a[:, hd.index(h)]
    t = c('t'); L = c('L'); N = len(a); k9 = int(.9 * N)
    end = any(l.startswith('# END') for l in ls); stop = any(l.startswith('# STOP') for l in ls)
    if not end or stop or N - k9 < 100: ok = False
    old = OLD.get(n, []); same = len(old) > 0 and dl[:len(old)] == old
    dec = [float(L[int(i * N / 10):int((i + 1) * N / 10)].mean()) for i in range(10)]
    tm = lambda i: float(t[int(i * N / 10):int((i + 1) * N / 10)].mean())
    low = np.nonzero(L <= .52)[0]; tl = float(t[low[0]]) if len(low) else float('nan')
    s = dict(Le=float(L[k9:].mean()), JL=float((c('Jr') + L)[k9:].mean()), dpr=float(c('dpr')[k9:].mean()), cch=float(c('cch')[k9:].mean()),
             rate=(dec[9] - dec[4]) / (u0 * (tm(9) - tm(4))), same=same, nold=len(old), N=N, tl=tl, Lmax=float(L.max()), tmax=float(t[int(np.argmax(L))]))
    RES[m.group(1)] = s
    P(f'  {n:12s} cykle {N} END {end} STOP {stop}: L_end {s["Le"]:.5f} J_r+L {s["JL"]:.5f} dpr {s["dpr"]:+.5f} cch {s["cch"]:.4f} '
      f'dL/(U0 dt) okna 5-10 {s["rate"]:+.4f}; max L {s["Lmax"]:.5f} przy t {s["tmax"]:.4g}; pierwsze L <= 0,52 przy t {tl:.4g}; zgodnosc z 1361 na {len(old)} wierszach: {same}')
    P('     L w oknach: ' + ' '.join(f'{x:.4f}' for x in dec) + '; t okien [j.a.]: ' + ' '.join(f'{tm(i):.3g}' for i in range(10)))
full = ok and len(RES) == 2; nr = '' if full else ' (NIEROZSTRZYGNIETA)'
u1 = full and all(abs(s['Le'] - .5) <= .02 for s in RES.values()); u2 = full and all(s['Le'] <= .89 for s in RES.values())
u3 = full and all(s['Le'] >= .95 for s in RES.values()); u4 = full and all(s['same'] for s in RES.values())
P(f'U1 (GLOWNA): {"TAK" if u1 else "NIE"}{nr} (Ps W90 o i p: |L_end - 1/2| <= 0,02 -- dochodzi do elipsy Langera)')
P(f'U2: {"TAK" if u2 else "NIE"}{nr} (o i p: L_end <= 0,89 -- dryf w dol, ku elipsie Langera)')
P(f'U3: {"TAK" if u3 else "NIE"}{nr} (o i p: L_end >= 0,95 -- dryf ku kolu)')
P(f'U4: {"TAK" if u4 else "NIE"}{nr} (wiersze z t <= 60000 identyczne z archiwum 1361)')
P('kanaly: o-Ps, p-Ps -- kazdy osobno')
if not os.environ.get('NOWRITE'): open(os.path.join(DD, 'out', 'ana1377.txt'), 'w').write('\n'.join(OUT) + '\n')
