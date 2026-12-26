# Audit 1348 (offline): is the residual g / (J cps) - 1 (1346, 1347) caused by radial motion of the orbit within the cycle?
# Radial measure per cycle: e = (rmax - rmin) / (rmax + rmin).  Archives: H L95 of 1335 (U0 2e-7), 1338 u5 / u10 (5e-7, 1e-6); Ps L95 of 1335 (4e-6),
# 1337 u2 / u8 (2e-6, 8e-6).  Rules H1348u, H1348c (prereg1348.txt).  python3 -B ana1348.py -> out/ana1348.txt.  ENV (code test): SRC1348, NOWRITE.
import os, math, tarfile, numpy as np
DD = os.path.dirname(os.path.abspath(__file__)); OUT = []; U = os.environ.get('SRC1348', '/tmp/claude-1000/s/069245006898/scratchpad/u1348')
def P(t): OUT.append(t); print(t, flush=True)
SRC = {'section-1335/runs/runs1335_H.tar.xz': ('L95_H_F0.txt', 'L95_H_F1.txt'), 'section-1335/runs/runs1335_Ps.tar.xz': ('L95_Ps_o.txt', 'L95_Ps_p.txt'),
       'section-1338/runs/runs1338.tar.xz': ('L95_H_F0_u5.txt', 'L95_H_F1_u5.txt', 'L95_H_F0_u10.txt', 'L95_H_F1_u10.txt'),
       'section-1337/runs/runs1337.tar.xz': ('L95_Ps_o_u2.txt', 'L95_Ps_p_u2.txt', 'L95_Ps_o_u8.txt', 'L95_Ps_p_u8.txt')}
if 'SRC1348' not in os.environ:
    for tarn, fns in SRC.items():
        if all(os.path.exists(os.path.join(U, f)) for f in fns): continue
        os.makedirs(U, exist_ok=True)
        with tarfile.open(os.path.join(DD, '..', tarn)) as tf:
            ms = [m for m in tf.getmembers() if os.path.basename(m.name) in fns]
            for m in ms: m.name = os.path.basename(m.name)
            tf.extractall(U, members=ms, filter='data')
NEED = ('t', 'J_tot', 'Lcm', 'dtheta-2pi', 'thps', 'cps', 'Nps', 'rmin', 'rmax')
def load(fn):
    ls = open(os.path.join(U, fn)).read().splitlines(); hd = [l for l in ls if l.startswith('# k t ')][0].split()[1:]; ix = [hd.index(h) for h in NEED]
    a = np.array([[float(l.split()[i]) for i in ix] for l in ls if l and l[0].isdigit()]); c = {h: a[:, i] for i, h in enumerate(NEED)}
    c['J'] = c['J_tot'] + c['Lcm'] * c['dtheta-2pi'] / (2 * math.pi); c['Tc'] = np.diff(np.concatenate(([c['t'][0] - (c['t'][1] - c['t'][0])], c['t']))); return c
E = np.round(np.arange(0.955, 0.9951, 0.005), 3)
def stats(fn, u0):
    c = load(fn); J = c['J']; res = c['Nps'] / (c['Tc'] * u0 * np.sin(c['thps'])) / (J * c['cps']) - 1; e = (c['rmax'] - c['rmin']) / (c['rmax'] + c['rmin'])
    b = [(J >= E[i]) & (J < E[i + 1]) for i in range(8)]; rb = np.array([res[m].mean() for m in b]); eb = np.array([e[m].mean() for m in b])
    dr = np.concatenate([res[m] - res[m].mean() for m in b]); de = np.concatenate([e[m] - e[m].mean() for m in b]); slope = float(np.sum(dr * de) / np.sum(de * de))
    allm = np.zeros(len(J), bool)
    for m in b: allm |= m
    frac = slope * float(e[allm].mean()) / float(res[allm].mean()); corr = float(np.sum(dr * de) / math.sqrt(np.sum(dr * dr) * np.sum(de * de)))
    return dict(rb=rb, eb=eb, R=float(rb.mean()), Ee=float(eb.mean()), slope=slope, frac=frac, corr=corr, n=int(allm.sum()))
f = lambda v, fm: ' '.join(fm.format(x) for x in v)
CHS = {'H_F0': [('L95_H_F0.txt', 2e-7), ('L95_H_F0_u5.txt', 5e-7), ('L95_H_F0_u10.txt', 1e-6)], 'H_F1': [('L95_H_F1.txt', 2e-7), ('L95_H_F1_u5.txt', 5e-7), ('L95_H_F1_u10.txt', 1e-6)],
       'Ps_o': [('L95_Ps_o_u2.txt', 2e-6), ('L95_Ps_o.txt', 4e-6), ('L95_Ps_o_u8.txt', 8e-6)], 'Ps_p': [('L95_Ps_p_u2.txt', 2e-6), ('L95_Ps_p.txt', 4e-6), ('L95_Ps_p_u8.txt', 8e-6)]}
REF = {'H_F0': 2e-7, 'H_F1': 2e-7, 'Ps_o': 4e-6, 'Ps_p': 4e-6}; oku = okc = True
for ch, lst in CHS.items():
    P(f'== {ch}'); S = {}
    for fn, u0 in lst:
        s = stats(fn, u0); S[u0] = s
        P(f'  U0 {u0:.0e} ({fn}; cykli {s["n"]}): reszta srednio {s["R"]:+.5f}, e srednio {s["Ee"]:.3e}; korelacja w przedzialach {s["corr"]:+.4f}, nachylenie {s["slope"]:+.3e}, ulamek {s["frac"]:+.4f}')
        P(f'    reszta: {f(s["rb"], "{:+.5f}")}'); P(f'    e:      {f(s["eb"], "{:.2e}")}')
    lo, hi = S[lst[0][1]], S[lst[-1][1]]; er = hi['Ee'] / lo['Ee']; rr = hi['R'] / lo['R']
    ok = (er >= 2 or er <= 0.5) and 0.8 <= rr <= 1.25; oku &= ok
    P(f'  H1348u {ch}: {"TAK" if ok else "NIE"} (U0 x{lst[-1][1] / lst[0][1]:.0f}: e x{er:.3f}, reszta x{rr:.3f}; ruch radialny wykluczony, gdy e zmienia sie >= 2 x, a reszta o <= 25 %)')
    r = S[REF[ch]]; okk = r['frac'] >= 0.5; okc &= okk
    P(f'  H1348c {ch}: {"TAK" if okk else "NIE"} (U0 {REF[ch]:.0e}: ulamek reszty z regresji na e w przedzialach {r["frac"]:+.4f}; prog 0,5)')
P(f'H1348u (GLOWNA): {"TAK" if oku else "NIE"}'); P(f'H1348c: {"TAK" if okc else "NIE"}')
P('kanaly: wodor F = 0, F = 1; Ps o-Ps, p-Ps -- kazdy osobno')
if not os.environ.get('NOWRITE'): open(os.path.join(DD, 'out', 'ana1348.txt'), 'w').write('\n'.join(OUT) + '\n')
