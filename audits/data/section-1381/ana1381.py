# Audit 1381: does the standing residual d = L_eff - 1/2 of Ps on the Langer ellipse (1379) and the channel difference d_o - d_p scale with U0?
# Runs W60 (start L/J 0.6) at U0 = 1e-6 / 2e-6 / 8e-6 / 1.6e-5 Ha (this audit) plus 4e-6 Ha (1369 archive); U0 t up to 1.2 in all.  L_eff = 1/(2<rho>),
# rho = 1/(2 L_kep) time-weighted (1360 / 1378 / 1379).  Lock: first cycle after capture with |L_kep - 1/2| <= 0.002; d over the second half of the
# cycles after the lock, error = std of 10 sub-blocks / sqrt(10).  Rules S1-S3 (prereg1381.txt).  python3 -B ana1381.py -> out/ana1381.txt.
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
for n, ls in members(os.environ.get('RUNS1381', os.path.join(DD, 'out', 'runs'))):
    m = re.match(r'U\d{3}_Ps_([op])\.txt$', n)
    if m: r = analyse(ls); RES[(r['u0'], m.group(1))] = r | dict(src='1381 ' + n)
for n, ls in members(os.path.join(DD, '..', 'section-1369', 'runs', 'runs1369.tar.xz')):
    m = re.match(r'W60_Ps_([op])\.txt$', n)
    if m: r = analyse(ls); RES[(r['u0'], m.group(1))] = r | dict(src='1369 ' + n)
for k in sorted(RES):
    r = RES[k]
    P(f'{r["src"]:20s} U0 {k[0]:.1e} Ha {k[1]}-Ps: cykle {r["N"]}, END {r["end"]}, zatrzask od cyklu {r["il"]}' +
      (f' (U0 t {r["tl"]:.3f}), cykli w polowie po zatrzasku {r["n"]}: d {r["d"]:+.3e} +- {r["err"]:.1e}; w przedziale pomiaru {IV[k[1]][0] <= r["d"] <= IV[k[1]][1]}' if r['il'] >= 0 else ' -- brak zatrzasku'))
U = sorted({k[0] for k in RES}); full = len(U) == 5 and all(RES.get((u, ch), {}).get('ok') for u in U for ch in 'op'); nr = '' if full else ' (NIEROZSTRZYGNIETA)'
def wfit(x, y, e):
    x, y, w = np.array(x), np.array(y), 1 / np.array(e) ** 2; A = np.vstack([np.ones_like(x), x]).T; C = np.linalg.inv(A.T @ (A * w[:, None]))
    p = C @ (A.T @ (w * y)); chi2 = float(np.sum(w * (y - A @ p) ** 2)); s = math.sqrt(max(chi2 / max(len(x) - 2, 1), 1.0))
    return float(p[0]), float(p[1]), float(math.sqrt(C[0, 0]) * s), float(math.sqrt(C[1, 1]) * s), chi2
FIT = {}
for ch in 'op':
    us = [u for u in U if RES.get((u, ch), {}).get('ok')]
    if len(us) < 4: continue
    a, b, sa, sb, chi2 = wfit(us, [RES[(u, ch)]['d'] for u in us], [max(RES[(u, ch)]['err'], 1e-7) for u in us]); FIT[ch] = (a, b, sa, sb)
    lim = [(bd - a) / b for bd in IV[ch] if b != 0 and (bd - a) / b > 0]
    P(f'{ch}-Ps: d = a + b U0: a {a:+.3e} +- {sa:.1e}, b {b:+.3e} +- {sb:.1e} /Ha (b/sb {b / sb:+.1f}), chi2 {chi2:.1f} przy {len(us) - 2} st. sw.; '
      + (f'brzeg przedzialu pomiaru przy U0 {min(lim):.2e} Ha' if lim else 'prosta nie wychodzi z przedzialu pomiaru przy U0 > 0'))
dd = []
for u in U:
    if RES.get((u, 'o'), {}).get('ok') and RES.get((u, 'p'), {}).get('ok'):
        dd.append((u, RES[(u, 'o')]['d'] - RES[(u, 'p')]['d'], math.hypot(RES[(u, 'o')]['err'], RES[(u, 'p')]['err'])))
P('roznica kanalow d_o - d_p: ' + '; '.join(f'U0 {u:.1e}: {v:+.3e} +- {e:.1e}' for u, v, e in dd))
s1 = full and all(ch in FIT and abs(FIT[ch][1]) >= 3 * FIT[ch][3] for ch in 'op')
s2 = False
if len(dd) >= 4:
    a, b, sa, sb, chi2 = wfit([x[0] for x in dd], [x[1] for x in dd], [max(x[2], 1e-7) for x in dd]); s2 = full and abs(b) >= 3 * sb
    P(f'roznica: a {a:+.3e} +- {sa:.1e}, b {b:+.3e} +- {sb:.1e} /Ha (b/sb {b / sb:+.1f}), chi2 {chi2:.1f}')
s3 = full
P(f'S1 (GLOWNA): {"TAK" if s1 else "NIE"}{nr} (o i p: nachylenie d wzgledem U0 rozne od zera o >= 3 sigma)')
P(f'S2: {"TAK" if s2 else "NIE"}{nr} (roznica kanalow d_o - d_p zalezy od U0, >= 3 sigma)')
P(f'S3: {"TAK" if s3 else "NIE"} (wszystkie 10 biegow: END, zatrzask, >= 500 cykli w polowie po zatrzasku)')
P('kanaly: o-Ps, p-Ps -- kazdy osobno')
if not os.environ.get('NOWRITE'): open(os.path.join(DD, 'out', 'ana1381.txt'), 'w').write('\n'.join(OUT) + '\n')
