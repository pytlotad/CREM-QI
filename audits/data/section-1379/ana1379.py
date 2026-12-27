# Audit 1379: the residual delta = L_kep - 1/2 of Ps on the Langer ellipse versus the interval the measured lifetimes allow.
# tau = tau1 / rho, rho = <1 / (2 L_kep)> (time-weighted, 1360 / 1378), tau1 = engine lifetime at rho = 1.  |z| <= 2 against the measurement gives an
# interval of L_eff = 1 / (2 <rho>).  Offline from archives 1357 (E), 1369 (W60, TEND 3e5), 1376 (Ps B / P1-P3 / M01-M16, TEND 2e4); no runs, code
# unchanged.  Rules Q1-Q3 (prereg1379.txt).  python3 -B ana1379.py -> out/ana1379.txt.  ENV: NOWRITE.
import os, re, math, tarfile, numpy as np
from scipy.optimize import curve_fit
DD = os.path.dirname(os.path.abspath(__file__)); OUT = []
def P(t): OUT.append(t); print(t, flush=True)
TAU = {'p': (125.161446, 125.142349, 0.026623, 'ps'), 'o': (142.045709, 142.037384, 0.025836, 'ns')}   # engine rho = 1; measurement (1360)
IV = {ch: ((tm - 2 * s) / (2 * t1), (tm + 2 * s) / (2 * t1)) for ch, (t1, tm, s, u) in TAU.items()}   # tau = tau1 * 2 L      # L_eff interval for |z| <= 2
for ch, lab in (('p', 'p-Ps (Al-Ramadhan, Gidley 1994)'), ('o', 'o-Ps (Vallery i in. 2003)')):
    t1, tm, s, u = TAU[ch]
    P(f'przedzial pomiaru {lab}: |z| <= 2 <=> L_eff w [{IV[ch][0]:.6f}, {IV[ch][1]:.6f}] (delta {IV[ch][0] - .5:+.2e} .. {IV[ch][1] - .5:+.2e}); L_eff = 1/2 daje z {(t1 - tm) / s:+.2f}')
def load(tf, m):
    ls = tf.extractfile(m).read().decode().splitlines()
    h871 = [l for l in ls if l.startswith('# 871 ')][0].split(); M1 = float(h871[h871.index('M1') + 1]); M2 = float(h871[h871.index('M2') + 1])
    mu = M1 * M2 / (M1 + M2); u0 = -float(h871[h871.index('KAPPA') + 1]); hd = [l for l in ls if l.startswith('# k t ')][0].split()[1:]
    a = np.array([[float(x) for x in l.split()] for l in ls if l and l[0].isdigit()]); c = lambda h: a[:, hd.index(h)]
    t = c('t'); rmin, rmax = c('rmin'), c('rmax'); Lk = np.sqrt(2 * mu * rmin * rmax / (rmin + rmax)); dt = np.diff(np.concatenate([[0.0], t]))
    J = c('J_tot') + c('Lcm') * c('dtheta-2pi') / (2 * math.pi); cap = np.abs(J - 1) < .005; ic = int(np.argmax(cap)) if cap.any() else -1
    post = np.nonzero((np.arange(len(a)) >= max(ic, 0)) & (np.abs(Lk - .5) <= .002))[0]; il = int(post[0]) if ic >= 0 and len(post) else -1
    return dict(t=t, Lk=Lk, L=c('L'), dt=dt, ic=ic, il=il, u0=u0, end=any(l.startswith('# END') for l in ls))
def leff(d, i0, i1): w = d['dt'][i0:i1]; rho = float(np.sum(w / (2 * d['Lk'][i0:i1])) / np.sum(w)); return 1 / (2 * rho)
def zof(ch, L): t1, tm, s, u = TAU[ch]; return (t1 * 2 * L - tm) / s
RES = {}; ok = True
for aud, path, pat in (('1357', 'section-1357/runs/runs1357.tar.xz', r'/E_Ps_([op])\.txt$'), ('1369', 'section-1369/runs/runs1369.tar.xz', r'/W60_Ps_([op])\.txt$')):
    with tarfile.open(os.path.join(DD, '..', path)) as tf:
        for m in sorted(tf.getmembers(), key=lambda m: m.name):
            mm = re.search(pat, m.name)
            if not mm: continue
            ch = mm.group(1); d = load(tf, m); N = len(d['t']); il = d['il']; ok &= d['end'] and il >= 0
            if il < 0: P(f'{aud} {m.name}: brak zatrzasku |L - 1/2| <= 0,002'); continue
            n = N - il; q = max(n // 5, 1); first = leff(d, il, il + q) - .5; last = leff(d, N - q, N) - .5
            e10 = leff(d, N - N // 10, N) - .5; sd = float(np.std(d['Lk'][N - N // 10:]))
            nw = 20; edges = np.linspace(il, N, nw + 1).astype(int); tw = np.array([d['t'][a:b].mean() for a, b in zip(edges[:-1], edges[1:])])
            dw = np.array([leff(d, a, b) - .5 for a, b in zip(edges[:-1], edges[1:])]); x = d['u0'] * (tw - tw[0])
            try:
                f = lambda x, dinf, A, k: dinf + A * np.exp(-k * x); pp, cv = curve_fit(f, x, dw, p0=(dw[-1], dw[0] - dw[-1], 5 / max(x[-1], 1e-9)), maxfev=20000)
                fit = (float(pp[0]), float(math.sqrt(cv[0, 0])) if np.isfinite(cv[0, 0]) else float('nan'), float(1 / pp[2]) if pp[2] != 0 else float('nan'))
            except Exception as ex: fit = (float('nan'), float('nan'), float('nan'))
            ins = [k for k in range(nw) if all(IV[ch][0] <= .5 + dw[j] <= IV[ch][1] for j in range(k, nw))]; tin = float(tw[ins[0]]) if ins else float('nan')
            RES[(aud, ch)] = dict(first=first, last=last, e10=e10, sd=sd, fit=fit, tin=tin, il=il, N=N, tl=float(d['t'][il]), u0=d['u0'])
            P(f'{aud} {ch}-Ps: zatrzask |L - 1/2| <= 0,002 od cyklu {il} (t {d["t"][il]:.4g} j.a.), cykli po nim {n}; delta(L_eff): pierwsze 20 % {first:+.2e}, '
              f'ostatnie 20 % {last:+.2e}, ostatnie 10 % biegu {e10:+.2e} (z {zof(ch, .5 + e10):+.2f}); odch. std L_kep na cykl {sd:.1e}; '
              f'dopasowanie delta = d_inf + A exp(-U0 t / T): d_inf {fit[0]:+.2e} +- {fit[1]:.1e}, T {fit[2]:.4f} (U0 t); w przedziale pomiaru na stale od t {tin:.4g} j.a.')
            P('      delta w 20 oknach: ' + ' '.join(f'{v:+.1e}' for v in dw))
ens = {'o': [], 'p': []}
with tarfile.open(os.path.join(DD, '..', 'section-1376', 'runs', 'runs1376.tar.xz')) as tf:
    for m in sorted(tf.getmembers(), key=lambda m: m.name):
        mm = re.search(r'/Ps_([op])_(B|P\d|M\d\d)\.txt$', m.name)
        if not mm: continue
        d = load(tf, m); N = len(d['t']); k0 = N - 300
        if d['il'] < 0 or k0 < d['il'] + 50: ens[mm.group(1)].append((mm.group(2), float('nan'), d['il'])); continue
        ens[mm.group(1)].append((mm.group(2), leff(d, k0, N) - .5, d['il']))
for ch in ('p', 'o'):
    v = np.array([x[1] for x in ens[ch] if np.isfinite(x[1])]); inside = int(np.sum((.5 + v >= IV[ch][0]) & (.5 + v <= IV[ch][1])))
    P(f'1376 {ch}-Ps (raport): {len(v)} z {len(ens[ch])} biegow z oknem 300 cykli >= 50 cykli po zatrzasku; delta mediana {np.median(v):+.2e}, '
      f'min {v.min():+.2e}, max {v.max():+.2e}; w przedziale pomiaru {inside} / {len(v)}')
full = ok and len(RES) == 4; nr = '' if full else ' (NIEROZSTRZYGNIETA)'
q1 = full and all(abs(RES[('1369', ch)]['last']) <= .5 * abs(RES[('1369', ch)]['first']) for ch in 'op')
q2 = full and all(IV[ch][0] <= .5 + RES[('1369', ch)]['e10'] <= IV[ch][1] for ch in 'op')
q3 = full and all(abs(RES[('1357', ch)]['last']) < abs(RES[('1357', ch)]['first']) for ch in 'op')
P(f'Q1 (GLOWNA): {"TAK" if q1 else "NIE"}{nr} (1369 W60 o i p: |delta| ostatnich 20 % po zatrzasku <= polowa |delta| pierwszych 20 % -- reszta zanika)')
P(f'Q2: {"TAK" if q2 else "NIE"}{nr} (1369 W60 o i p: L_eff ostatnich 10 % w przedziale pomiaru |z| <= 2)')
P(f'Q3: {"TAK" if q3 else "NIE"}{nr} (1357 E o i p: |delta| ostatnich 20 % po zatrzasku < pierwszych 20 %)')
P('kanaly: p-Ps, o-Ps -- kazdy osobno; wodor bez kanalu anihilacji (nie dotyczy)')
if not os.environ.get('NOWRITE'): open(os.path.join(DD, 'out', 'ana1379.txt'), 'w').write('\n'.join(OUT) + '\n')
