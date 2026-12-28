# Audit 1400: W90 Ps runs of 1377 extended to TEND 5.2e6 (local1325 unchanged).  Rules K, T1-T3 (prereg1400.txt).
# Streams the files (large): python3 -B ana1400.py -> out/ana1400.txt.  ENV: NOWRITE.
import os, math, tarfile, numpy as np
DD = os.path.dirname(os.path.abspath(__file__)); OUT = []
def P(t): OUT.append(t); print(t, flush=True)
TP, TO, TEND = 5.1736e6, 5.872e9, 5.2e6
TAU = {'p': (125.161446, 125.142349, 0.026623, 'ps'), 'o': (142.045709, 142.037384, 0.025836, 'ns')}
ARCH = os.path.join(DD, '..', 'section-1377', 'runs', 'runs1377.tar.xz')
def old_lines(ch):
    with tarfile.open(ARCH) as tf:
        for m in tf.getmembers():
            if os.path.basename(m.name) == f'W90_Ps_{ch}.txt':
                for b in tf.extractfile(m):
                    l = b.decode().rstrip('\n')
                    if l and l[0].isdigit(): yield l
R = {}
for ch in 'op':
    fn = os.path.join(DD, 'out', 'runs', f'W90_Ps_{ch}.txt'); hd = None; rows = []; end = stop = False
    old = old_lines(ch); nold = 0; same = True; oldleft = True
    for l in open(fn):
        l = l.rstrip('\n')
        if l.startswith('# k t '): hd = l.split()[1:]; continue
        if l.startswith('# END'): end = True
        if l.startswith('# STOP'): stop = True
        if not (l and l[0].isdigit()): continue
        if oldleft:
            o = next(old, None)
            if o is None: oldleft = False
            else:
                nold += 1
                if o != l: same = False
        w = l.split(); rows.append((float(w[hd.index('t')]), float(w[hd.index('L')]), float(w[hd.index('rmin')]), float(w[hd.index('rmax')])))
    rest = sum(1 for _ in old) if oldleft else 0
    if rest: same = False
    a = np.array(rows); t, L, rmin, rmax = a.T; N = len(a); mu = 0.5
    Lk = np.sqrt(2 * mu * rmin * rmax / (rmin + rmax)); w = np.diff(np.concatenate([[0.0], t]))
    done = end and not stop and t[-1] >= TP
    k9 = N - N // 10; Le = float(L[k9:].mean()); rho_e = float(np.sum(w[k9:] / (2 * Lk[k9:])) / np.sum(w[k9:]))
    t1, tm, s, u = TAU[ch]; tau_e = t1 / rho_e
    dec = [float(L[int(i * N / 10):int((i + 1) * N / 10)].mean()) for i in range(10)]
    tmw = [float(t[int(i * N / 10):int((i + 1) * N / 10)].mean()) for i in range(10)]
    win = (t >= 2.4e6) & (t <= TP); Lmin = float(L[win].min()) if win.any() else float('nan')
    f85 = np.nonzero(L <= 0.85)[0]; f52 = np.nonzero(L <= 0.52)[0]
    t85 = float(t[f85[0]]) if len(f85) else float('nan'); t52 = float(t[f52[0]]) if len(f52) else float('nan')
    sp = t <= TP; rho_all = float(np.sum(w[sp] / (2 * Lk[sp])) / np.sum(w[sp]))
    R[ch] = dict(done=done, same=same and nold > 0, Lmin=Lmin, Le=Le, t85=t85)
    P(f'{ch}-Ps: cykle {N}, END {end}, STOP {stop}, t_konc {t[-1]:.6g}; zgodnosc z 1377 na {nold} wierszach: {same and nold > 0}')
    P(f'   L w oknach: ' + ' '.join(f'{x:.5f}' for x in dec) + '; t okien: ' + ' '.join(f'{x:.3g}' for x in tmw))
    P(f'   min L w [2,4e6, 5,1736e6]: {Lmin:.5f}; L_end (10 %): {Le:.5f}; max L {float(L.max()):.5f} przy t {float(t[int(np.argmax(L))]):.4g}')
    P(f'   pierwsze L <= 0,85: t {t85:.4g}; pierwsze L <= 0,52: t {t52:.4g}; |L_end - 1/2| <= 0,02: {abs(Le - 0.5) <= 0.02}')
    P(f'   koniec: rho {rho_e:.5f} -> tau {tau_e:.3f} {u} wobec {tm}({s}) {u}, z {(tau_e - tm) / s:+.0f}')
    P(f'   srednie rho po [0, 5,1736e6]: {rho_all:.5f} -> tau_eff {t1 / rho_all:.3f} {u}')
ok = all(R[c]['done'] for c in 'op'); nr = '' if ok else ' (NIEROZSTRZYGNIETA: bieg ocenzurowany)'
K = ok and all(R[c]['same'] for c in 'op'); T1 = ok and R['p']['Lmin'] >= 0.85; T2 = ok and R['p']['Le'] >= 0.99
T3 = ok and R['o']['t85'] <= TEND
P(f'K (kontrola, 1377 poczatkiem 1400): {"TAK" if K else "NIE"}{nr}')
P(f'T1 (GLOWNA, p-Ps min L >= 0,85 do tau p-Ps): {"TAK" if T1 else "NIE"}{nr}')
P(f'T2 (p-Ps L_end >= 0,99): {"TAK" if T2 else "NIE"}{nr}')
P(f'T3 (o-Ps L <= 0,85 przed 5,2e6): {"TAK" if T3 else "NIE"}{nr}')
P('kanaly: o-Ps, p-Ps -- kazdy osobno')
if not os.environ.get('NOWRITE'): open(os.path.join(DD, 'out', 'ana1400.txt'), 'w').write('\n'.join(OUT) + '\n')
