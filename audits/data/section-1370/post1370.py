# POST HOC (not a verdict) copy of ana1370.py: tau_B measured from the grid's own tau = 0 value (grid bias of <1/L>).
# Audit 1370: statistics of the J = 1 family (offline; archives 1357, 1361, 1369; local1325 unchanged).  Rules T1, T2 (prereg1370.txt).
# python3 -B ana1370.py -> out/post1370.txt.  ENV: NOWRITE, SKIP1369 (code test without the 1369 archive).
import os, re, math, tarfile, numpy as np
DD = os.path.dirname(os.path.abspath(__file__)); OUT = []
def P(t): OUT.append(t); print(t, flush=True)
def members(src):
    with tarfile.open(src) as tf:
        for m in sorted(tf.getmembers(), key=lambda m: m.name):
            if m.name.endswith('.txt'): yield os.path.basename(m.name), tf.extractfile(m).read().decode().splitlines()
# --- Kepler sampling at E = -1/2 (a = 1)
def pmag(L, rng):
    e = np.sqrt(np.clip(1 - L * L, 0, 1)); M = rng.uniform(0, 2 * np.pi, L.shape); E = M + e * np.sin(M)
    for _ in range(60): E = E - (E - e * np.sin(E) - M) / (1 - e * np.cos(E))
    r = 1 - e * np.cos(E); return np.sqrt(np.clip(2 / r - 1, 0, None))
pg = np.linspace(0, 60, 600001); dens = 32 * pg**2 / (np.pi * (1 + pg**2)**4)
cdf = np.concatenate([[0], np.cumsum((dens[1:] + dens[:-1]) / 2 * np.diff(pg))]); cdf /= cdf[-1]
def ks(p):
    p = np.sort(p); n = len(p); F = np.interp(p, pg, cdf); i = np.arange(1, n + 1) / n
    return float(max(np.max(i - F), np.max(F - (i - 1 / n))))
rng = np.random.default_rng(1370); N = 1_000_000
k_ens = ks(pmag(np.sqrt(rng.uniform(0, 1, N)), rng)); k_c = ks(pmag(np.ones(N), rng)); k_l = ks(pmag(np.full(N, .5), rng))
P(f'T1 dane: KS zespol L^2 jednorodny {k_ens:.2e}; samo kolo L = 1 {k_c:.4f}; sam Langer L = 1/2 {k_l:.4f}')
# --- runs
SRC = [('1357', 'section-1357/runs/runs1357.tar.xz', r'E_(H_F0|H_F1|Ps_o|Ps_p)\.txt$'),
       ('1361', 'section-1361/runs/runs1361.tar.xz', r'(?:W60|W75|W90)_(H_F0|H_F1|Ps_o|Ps_p)\.txt$')]
if not os.environ.get('SKIP1369'): SRC.append(('1369', 'section-1369/runs/runs1369.tar.xz', r'(?:W60|W75)_(Ps_o|Ps_p)\.txt$'))
long1369 = set(); RUNS = []
for tag, path, pat in SRC:
    for n, ls in members(os.path.join(DD, '..', path)):
        m = re.match(pat, n)
        if not m: continue
        hd = [l for l in ls if l.startswith('# k t ')][0].split()[1:]; u0 = -float(re.search(r' KAPPA (\S+)', [l for l in ls if l.startswith('# 871 ')][0]).group(1))
        a = np.array([[float(x) for x in l.split()] for l in ls if l and l[0].isdigit()]); c = lambda h: a[:, hd.index(h)]
        t = c('t'); L = c('L'); J = c('J_tot') + c('Lcm') * c('dtheta-2pi') / (2 * math.pi)
        cap = np.abs(J - 1) < .005; ic = int(np.argmax(cap)) if cap.any() else -1
        RUNS.append(dict(tag=tag, name=n, ch=m.group(1), start=float(L[0] / J[0]), ic=ic, Lcap=float(L[ic] / J[ic]) if ic >= 0 else float('nan'),
                         tau=u0 * (t[ic:] - t[ic]) if ic >= 0 else None, L=L[ic:] if ic >= 0 else None))
        if tag == '1369': long1369.add(n)
CH = ('H_F0', 'H_F1', 'Ps_o', 'Ps_p'); t2 = True; und = False
P('T2 dane (kazdy bieg): start = L0/J0, L_cap = L/J w cyklu wychwytu')
for r in RUNS:
    if r['ic'] < 0: und = True; P(f'  {r["tag"]} {r["name"]:12s} bez wychwytu -> NIEROZSTRZYGNIETA'); continue
    d = r['Lcap'] - r['start']; ok = abs(d) <= .02; t2 &= ok
    P(f'  {r["tag"]} {r["name"]:12s} start {r["start"]:.5f} L_cap {r["Lcap"]:.5f} roznica {d:+.5f} cykl {r["ic"]} -> {"TAK" if ok else "NIE"}')
# --- drift map and ensemble
Lq = np.sqrt((np.arange(2000) + .5) / 2000)
for ch in CH:
    pts = []
    for r in RUNS:
        if r['ch'] != ch or r['ic'] < 0: continue
        if r['tag'] == '1361' and r['name'] in long1369: continue
        n = len(r['L']); ed = [int(i * n / 5) for i in range(6)]
        mL = [r['L'][ed[i]:ed[i + 1]].mean() for i in range(5)]; mt = [r['tau'][ed[i]:ed[i + 1]].mean() for i in range(5)]
        for i in range(4): pts.append(((mL[i] + mL[i + 1]) / 2, (mL[i + 1] - mL[i]) / (mt[i + 1] - mt[i]), r['tag'] + ' ' + r['name']))
    pts.sort(); xs = np.array([p[0] for p in pts]); ys = np.array([p[1] for p in pts])
    P(f'mapa {ch}: ' + '; '.join(f'L {x:.4f} tempo {y:+.4f}' for x, y in zip(xs, ys)) + f'  (zakres L {xs.min():.3f}-{xs.max():.3f}, poza: stale)')
    Lz = Lq.copy(); tauB = None; rep = {}; p40 = 4 * np.mean(1 / Lq) - 3
    for k in range(1, 2001):
        Lz = np.clip(Lz + 1e-3 * np.interp(Lz, xs, ys), 1e-3, 1); p4 = 4 * np.mean(1 / Lz) - 3; tau = k * 1e-3
        if tauB is None and abs(p4 - p40) / 5 > .01: tauB = tau; LB = Lz.copy()
        for tt in (.1, .5, 1, 2):
            if abs(tau - tt) < 5e-4: rep[tt] = (p4, Lz.copy())
    rr = np.random.default_rng(1371); M = 200_000
    def ksL(Ls): return ks(pmag(rr.choice(Ls, M), rr))
    P(f'  {ch}: <p^4>(tau 0) siatki {p40:.4f}; tau_B (od linii bazowej) ' + (f'{tauB:.3f}, KS przy tau_B {ksL(LB):.4f}' if tauB else '> 2') + '; <p^4> przy tau 0,1 / 0,5 / 1 / 2: '
      + ' / '.join(f'{rep[tt][0]:.4f}' for tt in (.1, .5, 1, 2)) + f'; KS przy tau 2 {ksL(rep[2][1]):.4f}')
nr = ' (NIEROZSTRZYGNIETA)' if und or not os.path.exists(os.path.join(DD, '..', 'section-1369/runs/runs1369.tar.xz')) else ''
P(f'T1 (kontrola): {"TAK" if k_ens <= 3e-3 else "NIE"} (KS {k_ens:.2e} <= 3e-3)')
P(f'T2 (GLOWNA): {"TAK" if t2 else "NIE"}{nr} (|L_cap - start| <= 0,02 we wszystkich biegach, kazdy kanal osobno)')
P('kanaly: wodor F = 0, F = 1; Ps o-Ps, p-Ps -- kazdy osobno')
if not os.environ.get('NOWRITE'): open(os.path.join(DD, 'out', 'post1370.txt'), 'w').write('\n'.join(OUT) + '\n')
