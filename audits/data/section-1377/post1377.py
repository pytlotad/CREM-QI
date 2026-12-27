# Audit 1377, PO FAKCIE (nie werdykt): (1) contact density of the end state as in 1378 (rho = 1/(2 L_kep), last 10 %), lifetime tau = tau1 / rho vs
# measurement; (2) L in the last 20 windows of 1 % (does o-Ps leave L = 1 again?); (3) first time L >= 0.95 / 0.99.  python3 -B post1377.py -> out/post1377.txt
import os, math, numpy as np
DD = os.path.dirname(os.path.abspath(__file__)); OUT = []
def P(t): OUT.append(t); print(t, flush=True)
TAU = {'p': (125.161446, 125.142349, 0.026623, 'ps'), 'o': (142.045709, 142.037384, 0.025836, 'ns')}
for ch in 'op':
    ls = open(os.path.join(DD, 'out', 'runs', f'W90_Ps_{ch}.txt')).read().splitlines(); hd = [l for l in ls if l.startswith('# k t ')][0].split()[1:]
    a = np.array([[float(x) for x in l.split()] for l in ls if l and l[0].isdigit()]); c = lambda h: a[:, hd.index(h)]
    t, L, rmin, rmax, dt = c('t'), c('L'), c('rmin'), c('rmax'), None; mu = 0.5; Lk = np.sqrt(2 * mu * rmin * rmax / (rmin + rmax)); N = len(a); k0 = N - N // 10
    w = np.diff(np.concatenate([[0.0], t]))[k0:]; rho = float(np.sum(w / (2 * Lk[k0:])) / np.sum(w)); t1, tm, s, u = TAU[ch]; tau = t1 / rho
    P(f'{ch}-Ps: koniec (10 %): L_kep {float(Lk[k0:].mean()):.5f}, rho {rho:.5f} -> tau {tau:.3f} {u} wobec {tm}({s}) {u}, z {(tau - tm) / s:+.0f}')
    for thr in (.95, .99, .999):
        i = np.nonzero(L >= thr)[0]; P(f'   pierwsze L >= {thr}: t {t[i[0]]:.4g} j.a. (U0 t {4e-6 * t[i[0]]:.3f})' if len(i) else f'   L nigdy >= {thr}')
    e = np.linspace(N - N // 5, N, 21).astype(int)
    P('   L w 20 oknach po 1 % (ostatnie 20 %): ' + ' '.join(f'{L[x:y].mean():.5f}' for x, y in zip(e[:-1], e[1:])))
    P(f'   J_r + L koniec {float((c("Jr") + L)[k0:].mean()):.5f}, dpr {float(c("dpr")[k0:].mean()):+.5f}, cch {float(c("cch")[k0:].mean()):.4f}')
open(os.path.join(DD, 'out', 'post1377.txt'), 'w').write('\n'.join(OUT) + '\n')
