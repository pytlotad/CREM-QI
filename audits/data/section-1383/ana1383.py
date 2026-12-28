# Audit 1383: channel difference d_o - d_p (and common part (d_o + d_p)/2) of the standing residual d = L_eff - 1/2 of Ps on the Langer ellipse
# versus C: W60 runs at C 194 and 274 (this audit) plus C 137 (1369 archive); U0 4e-6 Ha, TEND 3e5.  d as in ana1381.py (lock |L_kep - 1/2| <= 0.002,
# second half of the cycles after the lock, error = std of 10 sub-blocks / sqrt(10)).  Rules K1-K3 (prereg1383.txt).  python3 -B ana1383.py -> out/ana1383.txt.
import os, re, math, tarfile, numpy as np
DD = os.path.dirname(os.path.abspath(__file__)); OUT = []
def P(t): OUT.append(t); print(t, flush=True)
IV = {'p': (-2.89e-4, 1.36e-4), 'o': (-2.11e-4, 1.53e-4)}   # measurement interval of d (|z| <= 2, 1379)
def members(src):
    if os.path.isdir(src):
        for n in sorted(os.listdir(src)):
            if n.endswith('.txt'): yield n, open(os.path.join(src, n)).read().splitlines()
    else:
        with tarfile.open(src) as tf:
            for m in sorted(tf.getmembers(), key=lambda m: m.name):
                if m.name.endswith('.txt'): yield os.path.basename(m.name), tf.extractfile(m).read().decode().splitlines()
def analyse(ls):
    h871 = [l for l in ls if l.startswith('# 871 ')][0].split(); u0 = -float(h871[h871.index('KAPPA') + 1]); mu = 0.5
    hd = [l for l in ls if l.startswith('# k t ')][0].split()[1:]
    a = np.array([[float(x) for x in l.split()] for l in ls if l and l[0].isdigit()]); c = lambda h: a[:, hd.index(h)]
    t = c('t'); rmin, rmax = c('rmin'), c('rmax'); Lk = np.sqrt(2 * mu * rmin * rmax / (rmin + rmax)); dt = np.diff(np.concatenate([[0.0], t]))
    J = c('J_tot') + c('Lcm') * c('dtheta-2pi') / (2 * math.pi); cap = np.abs(J - 1) < .005; ic = int(np.argmax(cap)) if cap.any() else -1
    post = np.nonzero((np.arange(len(a)) >= max(ic, 0)) & (np.abs(Lk - .5) <= .002))[0]; il = int(post[0]) if ic >= 0 and len(post) else -1
    end = any(l.startswith('# END') for l in ls) and not any(l.startswith('# STOP') for l in ls); N = len(a)
    if il < 0: return dict(u0=u0, ok=False, il=il, N=N, end=end)
    i0 = il + (N - il) // 2; ed = np.linspace(i0, N, 11).astype(int)
    le = lambda x, y: 1 / (2 * float(np.sum(dt[x:y] / (2 * Lk[x:y])) / np.sum(dt[x:y])))
    d = le(i0, N) - .5; sub = np.array([le(x, y) - .5 for x, y in zip(ed[:-1], ed[1:])]); err = float(sub.std(ddof=1) / math.sqrt(10))
    return dict(u0=u0, ok=end and N - i0 >= 500, il=il, N=N, end=end, d=d, err=err, tl=float(u0 * t[il]), n=N - i0)

RES = {}
for n, ls in members(os.environ.get('RUNS1383', os.path.join(DD, 'out', 'runs'))):
    m = re.match(r'C(\d{3})_Ps_([op])\.txt$', n)
    if m: RES[(int(m.group(1)), m.group(2))] = analyse(ls) | dict(src='1383 ' + n)
for n, ls in members(os.path.join(DD, '..', 'section-1369', 'runs', 'runs1369.tar.xz')):
    m = re.match(r'W60_Ps_([op])\.txt$', n)
    if m: RES[(137, m.group(1))] = analyse(ls) | dict(src='1369 ' + n)
for k in sorted(RES):
    r = RES[k]
    P(f'{r["src"]:20s} C {k[0]} {k[1]}-Ps: cykle {r["N"]}, END {r["end"]}, zatrzask od cyklu {r["il"]}' +
      (f' (U0 t {r["tl"]:.3f}), cykli w polowie po zatrzasku {r["n"]}: d {r["d"]:+.3e} +- {r["err"]:.1e}' if r['il'] >= 0 else ' -- brak zatrzasku'))
CS = [137, 194, 274]; full = all(RES.get((c, ch), {}).get('ok') for c in CS for ch in 'op'); nr = '' if full else ' (NIEROZSTRZYGNIETA)'
Q = {}
for c in CS:
    if RES.get((c, 'o'), {}).get('ok') and RES.get((c, 'p'), {}).get('ok'):
        o, p = RES[(c, 'o')], RES[(c, 'p')]; e = math.hypot(o['err'], p['err'])
        Q[c] = dict(D=o['d'] - p['d'], M=(o['d'] + p['d']) / 2, eD=e, eM=e / 2)
        P(f'C {c}: roznica d_o - d_p {Q[c]["D"]:+.4e} +- {e:.1e}; czesc wspolna (d_o + d_p)/2 {Q[c]["M"]:+.4e} +- {e / 2:.1e}; '
          f'C^2 x roznica {Q[c]["D"] * c * c:+.4f}, C^2 x wspolna {Q[c]["M"] * c * c:+.4f}')
def klas(key):
    if not (137 in Q and 274 in Q): return 'NIEROZSTRZYGNIETA', None
    a, b = Q[274][key], Q[137][key]; ea, eb = Q[274]['e' + key], Q[137]['e' + key]; R = a / b; sR = abs(R) * math.hypot(ea / a, eb / b) if a != 0 else eb / abs(b)
    i, s = abs(R - .25) <= 3 * sR, abs(R - 1) <= 3 * sR
    return ('1/C^2' if i and not s else 'stala' if s and not i else 'inna'), (R, sR)
def fit(key):
    us = [c for c in CS if c in Q]
    if len(us) < 3: return None
    x = np.array([1 / c ** 2 for c in us]); y = np.array([Q[c][key] for c in us]); w = 1 / np.array([max(Q[c]['e' + key], 1e-7) for c in us]) ** 2
    A = np.vstack([np.ones_like(x), x]).T; Cv = np.linalg.inv(A.T @ (A * w[:, None])); p = Cv @ (A.T @ (w * y)); chi2 = float(np.sum(w * (y - A @ p) ** 2))
    return float(p[0]), float(math.sqrt(Cv[0, 0])), float(p[1]), float(math.sqrt(Cv[1, 1])), chi2
V = {}
for key, nm in (('D', 'roznica d_o - d_p'), ('M', 'czesc wspolna (d_o + d_p)/2')):
    k, R = klas(key); V[key] = k; f = fit(key)
    P(f'{nm}: R = X(274)/X(137) ' + (f'{R[0]:.3f} +- {R[1]:.3f} (R(194) {Q[194][key] / Q[137][key]:.3f} jesli 194 jest; 1/C^2: 0,25 / 0,50)' if R and 194 in Q else (f'{R[0]:.3f} +- {R[1]:.3f}' if R else '-'))
      + f' -> {k}' + (f'; X = A + B/C^2: A {f[0]:+.3e} +- {f[1]:.1e}, B {f[2]:+.4f} +- {f[3]:.4f}, chi2 {f[4]:.1f} przy 1 st. sw.' if f else ''))
k3 = all(RES.get((c, ch), {}).get('ok') for c in (194, 274) for ch in 'op')
P(f'K1 (GLOWNA): {V["D"]}{nr if V["D"] != "NIEROZSTRZYGNIETA" else ""} (klasa roznicy kanalow wzgledem C; TAK = 1/C^2)')
P(f'K2: {V["M"]}{nr if V["M"] != "NIEROZSTRZYGNIETA" else ""} (klasa czesci wspolnej wzgledem C; raport klasy)')
P(f'K3: {"TAK" if k3 else "NIE"} (4 nowe biegi: END, zatrzask, >= 500 cykli w polowie po zatrzasku)')
P('kanaly: o-Ps, p-Ps -- kazdy osobno')
if not os.environ.get('NOWRITE'): open(os.path.join(DD, 'out', 'ana1383.txt'), 'w').write('\n'.join(OUT) + '\n')
