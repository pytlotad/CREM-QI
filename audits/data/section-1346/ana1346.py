# Audit 1346 (offline): cause of the deviation g/J - 1 ~ -(1 - J)^2 of 1343.  From the code (local1325, PHD 919): per cycle Zps = sum he u,
# u = psi e^{-i phi} / |psi| = e^{iD} (step-start sampling), thps = arg Zps, cps = |Zps| / Tc, so cps e^{i thps} = <e^{iD}>_cycle; Nps = int U0 sin D
# d(arg psi)/d theta dt (RK4 weights).  If the gradient g is constant within the cycle: Nps / (Tc U0) = g <sin D> = g cps sin thps, hence the 1343
# estimator g_1343 = Nps / (Tc U0 sin thps) = g cps.  Hypothesis: g = J and the 1343 deviation is cps - 1 (spread of D within the cycle).
# Rules H1346c, H1346e (prereg1346.txt).  Data: L95 runs of 1335 (archive), extracted to scratch u1346.  python3 -B ana1346.py -> out/ana1346.txt
# ENV (code test only): SRC1346 = dir with files, NOWRITE.
import os, math, tarfile, numpy as np
DD = os.path.dirname(os.path.abspath(__file__)); OUT = []; U = os.environ.get('SRC1346', '/tmp/claude-1000/s/069245006898/scratchpad/u1346')
def P(t): OUT.append(t); print(t, flush=True)
CH = ('H_F0', 'H_F1', 'Ps_o', 'Ps_p'); U0B = {'H_F0': 2e-7, 'H_F1': 2e-7, 'Ps_o': 4e-6, 'Ps_p': 4e-6}; FILES = [f'L95_{c}.txt' for c in CH]
if 'SRC1346' not in os.environ:
    for tarn in ('runs1335_H.tar.xz', 'runs1335_Ps.tar.xz'):
        fns = [f for f in FILES if ('_H_' in f) == ('_H.' in tarn)]
        if all(os.path.exists(os.path.join(U, f)) for f in fns): continue
        os.makedirs(U, exist_ok=True)
        with tarfile.open(os.path.join(DD, '..', 'section-1335', 'runs', tarn)) as tf:
            ms = [m for m in tf.getmembers() if os.path.basename(m.name) in fns]
            for m in ms: m.name = os.path.basename(m.name)
            tf.extractall(U, members=ms, filter='data')
def load(fn):   # as ana1343.load
    ls = open(os.path.join(U, fn)).read().splitlines(); hd = [l for l in ls if l.startswith('# k t ')][0].split()[1:]
    a = np.array([[float(x) for x in l.split()] for l in ls if l and l[0].isdigit()]); c = {h: a[:, i] for i, h in enumerate(hd)}
    c['J'] = c['J_tot'] + c['Lcm'] * c['dtheta-2pi'] / (2 * math.pi); c['Tc'] = np.diff(np.concatenate(([c['t'][0] - (c['t'][1] - c['t'][0])], c['t']))); return c
E = np.round(np.arange(0.955, 0.9951, 0.005), 3); JM = (E[:-1] + E[1:]) / 2; okc = oke = True
for ch in CH:
    c = load(f'L95_{ch}.txt'); u0 = U0B[ch]; J = c['J']; s = np.sin(c['thps']); gm = c['Nps'] / (c['Tc'] * u0 * s); b = [(J >= E[i]) & (J < E[i + 1]) for i in range(8)]
    rg = np.array([np.mean(gm[m] / J[m]) - 1 for m in b]); rc = np.array([np.mean(gm[m] / (J[m] * c['cps'][m])) - 1 for m in b]); cp = np.array([np.mean(c['cps'][m]) - 1 for m in b])
    ok = float(np.max(np.abs(rc))) <= 0.25 * float(np.max(np.abs(rg))); okc &= ok
    pc = gm / (J * c['cps']) - 1; allm = np.zeros(len(J), bool)
    for m in b: allm |= m
    ecc = np.array([np.mean(((c['rmax'] - c['rmin']) / (c['rmax'] + c['rmin']))[m]) for m in b])
    x = (1 - JM) ** 2; kfit = float(np.sum(cp * x) / np.sum(x * x)); res = cp - kfit * x; okx = float(np.max(np.abs(res))) <= 0.25 * float(np.max(np.abs(cp))); oke &= okx
    P(f'== {ch} U0 {u0:.0e}: cykli w przedzialach {int(allm.sum())}')
    P('  g / J - 1 (1343):      ' + ' '.join(f'{v:+.5f}' for v in rg))
    P('  cps - 1:               ' + ' '.join(f'{v:+.5f}' for v in cp))
    P('  g / (J cps) - 1:       ' + ' '.join(f'{v:+.5f}' for v in rc))
    P(f'  H1346c {ch}: {"TAK" if ok else "NIE"} (max |g / (J cps) - 1| {np.max(np.abs(rc)):.5f} wobec 0,25 x max |g / J - 1| = {0.25 * np.max(np.abs(rg)):.5f})')
    P(f'  H1346e {ch}: {"TAK" if okx else "NIE"} (cps - 1 = -k (1 - J)^2, k = {-kfit:.3f}; max reszta {np.max(np.abs(res)):.5f} wobec 0,25 x max |cps - 1| = {0.25 * np.max(np.abs(cp)):.5f})')
    P(f'    raport: na cykl mediana |g / (J cps) - 1| {np.median(np.abs(pc[allm])):.2e}, mediana |g / J - 1| {np.median(np.abs((gm / J - 1)[allm])):.2e}; '
      f'(rmax - rmin) / (rmax + rmin): ' + ' '.join(f'{v:.2e}' for v in ecc))
P('  J_mid: ' + ' '.join(f'{v:.4f}' for v in JM))
P(f'H1346c (GLOWNA): {"TAK" if okc else "NIE"}'); P(f'H1346e: {"TAK" if oke else "NIE"}')
P('kanaly: wodor F = 0, F = 1; Ps o-Ps, p-Ps -- kazdy osobno')
if not os.environ.get('NOWRITE'): open(os.path.join(DD, 'out', 'ana1346.txt'), 'w').write('\n'.join(OUT) + '\n')
