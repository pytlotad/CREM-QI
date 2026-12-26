# Audit 1361: torus selection from dynamics -- starts L/J 0.6 / 0.75 / 0.9 (local1325, settings of 1357), hydrogen F = 0 / F = 1 (SPHI) and Ps o / p.
# L_mid = mean L over cycles 20-40 %, L_end = mean over the last 20 %; rules W1-W3 (prereg1361.txt).  python3 -B ana1361.py -> out/ana1361.txt.
# ENV: RUNS1361 (dir or .tar.xz), NOWRITE.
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
RES = {}; src = os.environ.get('RUNS1361', os.path.join(DD, 'out', 'runs')); ok = True
for n, ls in members(src):
    m = re.match(r'(W60|W75|W90)_(H_F0|H_F1|Ps_o|Ps_p)\.txt$', n)
    if not m: continue
    hd = [l for l in ls if l.startswith('# k t ')][0].split()[1:]; u0 = -float(re.search(r' KAPPA (\S+)', [l for l in ls if l.startswith('# 871 ')][0]).group(1))
    a = np.array([[float(x) for x in l.split()] for l in ls if l and l[0].isdigit()]); c = lambda h: a[:, hd.index(h)]
    t = c('t'); J = c('J_tot') + c('Lcm') * c('dtheta-2pi') / (2 * math.pi); N = len(a); k2, k4, k8 = int(.2 * N), int(.4 * N), int(.8 * N)
    cap = np.abs(J - 1) < .005; ic = int(np.argmax(cap)) if cap.any() else -1
    R = u0 * (t[ic] - t[0]) / math.log(J[ic] / J[0]) if ic >= 0 else float('nan')
    L = c('L'); Lm, Le = float(L[k2:k4].mean()), float(L[k8:].mean()); dpr = float(c('dpr')[k8:].mean())
    end = any(l.startswith('# END') for l in ls); stop = any(l.startswith('# STOP') for l in ls)
    if not end or stop or N - k8 < 100: ok = False
    s = dict(L0=float(L[0]), Lm=Lm, Le=Le, dL=Le - Lm, rate=(Le - Lm) / (u0 * (t[k8:].mean() - t[k2:k4].mean())), Jr=float(c('Jr')[k8:].mean()), dpr=dpr,
             dint=abs(dpr - round(dpr)), cch=float(c('cch')[k8:].mean()), ic=ic, R=R, N=N, end=end, stop=stop)
    RES[(m.group(1), m.group(2))] = s
    P(f'  {n:12s} cykle {N} END {end} STOP {stop}: L0 {s["L0"]:.5f} L_mid {Lm:.5f} L_end {Le:.5f} dL {s["dL"]:+.5f} (dL/(U0 dt) {s["rate"]:+.3f}) J_r {s["Jr"]:.5f} '
      f'dpr {dpr:+.5f} cch {s["cch"]:.4f} ' + (f'wychwyt w cyklu {ic}, R {R:.4f}' if ic >= 0 else 'bez wychwytu'))
full = ok and len(RES) == 12; nr = '' if full else ' (NIEROZSTRZYGNIETA)'
ST = ('W60', 'W75', 'W90'); g = lambda ch: [RES[(w, ch)] for w in ST if (w, ch) in RES]
w1 = all(abs(s['Le'] - .5) < abs(s['Le'] - 1) for ch in ('Ps_o', 'Ps_p') for s in g(ch))
w2 = all(s['dL'] > 1e-3 or abs(s['Le'] - 1) <= .02 for ch in ('H_F0', 'H_F1') for s in g(ch))
w3 = all(s['dint'] <= .05 for ch in ('Ps_o', 'Ps_p') for s in g(ch) if abs(s['Le'] - .5) <= .02)
P(f'W1 (GLOWNA): {"TAK" if w1 else "NIE"}{nr} (Ps o i p, 6 biegow: L_end blizej 1/2 niz 1)')
P(f'W2: {"TAK" if w2 else "NIE"}{nr} (wodor F = 0 i F = 1, 6 biegow: dL > +1e-3 albo |L_end - 1| <= 0,02)')
P(f'W3: {"TAK" if w3 else "NIE"}{nr} (Ps z |L_end - 1/2| <= 0,02: |dpr - round(dpr)| <= 0,05)')
P('kanaly: wodor F = 0, F = 1; Ps o-Ps, p-Ps -- kazdy osobno')
if not os.environ.get('NOWRITE'): open(os.path.join(DD, 'out', 'ana1361.txt'), 'w').write('\n'.join(OUT) + '\n')
