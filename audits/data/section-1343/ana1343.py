# Audit 1343 (offline): derivation of dJ/dt = U0 J sin D (input of the 1342 capture map).  Code (local1325): phaseF gives grad cos D =
# -sin D grad arg psi; Fg = KAPPA grad cos D = U0 sin D grad arg psi (U0 = -KAPPA); Nps = r x Fg = U0 sin D d(arg psi)/d theta.  Remaining steps:
# (G) g = d(arg psi)/d theta = J (each full-turn trace with phase rising dps_j per radian has, by rotational symmetry, angular phase gradient dps_j;
#     the trace sum S has g = Re[sum dps_j T_j / S]); (T) dJ per cycle = psi torque integral (Nps + Nch), other forces do not change J.
# Measured per cycle: g_meas = Nps / (Tc U0 sin thps).  Rules H1343g, H1343t, H1343p (prereg1343.txt).  python3 -B ana1343.py -> out/ana1343.txt
# ENV (code test only): SRC1343 = dir with files, NOWRITE, NOPRED.
import os, math, tarfile, numpy as np
DD = os.path.dirname(os.path.abspath(__file__)); OUT = []; U = os.environ.get('SRC1343', '/tmp/claude-1000/s/069245006898/scratchpad/u1343')
def P(t): OUT.append(t); print(t, flush=True)
CH = ('H_F0', 'H_F1', 'Ps_o', 'Ps_p'); U0B = {'H_F0': 2e-7, 'H_F1': 2e-7, 'Ps_o': 4e-6, 'Ps_p': 4e-6}
MU = {'H_F0': 1 / (1 + 1 / 1836.15267343), 'H_F1': 1 / (1 + 1 / 1836.15267343), 'Ps_o': 0.5, 'Ps_p': 0.5}
GAMC = {'H_F0': 7.559e-9, 'H_F1': 7.559e-9, 'Ps_o': 3.781558e-09, 'Ps_p': 3.781558e-09}
FILES = [f'L95_{c}.txt' for c in CH]
def path(fn): return os.path.join(U, '1335', fn)
if 'SRC1343' not in os.environ:
    for tarn in ('runs1335_H.tar.xz', 'runs1335_Ps.tar.xz'):
        fns = [f for f in FILES if ('_H_' in f) == ('_H.' in tarn)]
        if all(os.path.exists(path(f)) for f in fns): continue
        os.makedirs(os.path.join(U, '1335'), exist_ok=True)
        with tarfile.open(os.path.join(DD, '..', 'section-1335', 'runs', tarn)) as tf:
            ms = [m for m in tf.getmembers() if os.path.basename(m.name) in fns]
            for m in ms: m.name = os.path.basename(m.name)
            tf.extractall(os.path.join(U, '1335'), members=ms, filter='data')
def load(fn):
    ls = open(path(fn)).read().splitlines(); hd = [l for l in ls if l.startswith('# k t ')][0].split()[1:]
    a = np.array([[float(x) for x in l.split()] for l in ls if l and l[0].isdigit()]); c = {h: a[:, i] for i, h in enumerate(hd)}
    c['J'] = c['J_tot'] + c['Lcm'] * c['dtheta-2pi'] / (2 * math.pi); c['Tc'] = np.diff(np.concatenate(([c['t'][0] - (c['t'][1] - c['t'][0])], c['t']))); return c
def gpred(dps, r, t, Jp, W, gam, kmax):   # trace sum of 1342 (pseudo-pass 0 = copy of pass 1); returns Re[sum dps_j T_j / S] per cycle
    dps = np.concatenate(([dps[0]], dps)); r = np.concatenate(([r[0]], r)); Jp = np.concatenate(([Jp[0]], Jp)); t = np.concatenate(([t[0] - (t[1] - t[0])], t))
    M = 2 * math.pi * np.cumsum(dps) - math.pi * dps; lw = -(Jp * W / r) ** 2 / 2; n = min(len(dps), kmax + 1); G = np.full(n, np.nan)
    for k in range(1, n):
        T = np.exp(lw[:k] - (r[k] - r[:k]) ** 2 / (2 * W * W) - gam * (t[k] - t[:k]) - 1j * (M[k] - M[:k])); G[k] = (np.sum(dps[:k] * T) / np.sum(T)).real
    return G[1:]
E = np.round(np.arange(0.955, 0.9951, 0.005), 3); JM = (E[:-1] + E[1:]) / 2
okg = okt = okp = True
for ch in CH:
    c = load(f'L95_{ch}.txt'); u0 = U0B[ch]; J = c['J']; kk = int(np.argmax(J >= E[-1])) + 2 if (J >= E[-1]).any() else len(J)
    s = np.sin(c['thps']); gm = c['Nps'] / (c['Tc'] * u0 * s)
    b = [(J >= E[i]) & (J < E[i + 1]) for i in range(8)]
    rg = np.array([np.mean(gm[m] / J[m]) - 1 for m in b]); dg = float(np.max(np.abs(rg))); okg &= dg <= .005
    dJ = np.diff(np.concatenate(([J[0]], J))); tq = c['Nps'] + c['Nch']
    rt = np.array([np.sum(dJ[m]) / np.sum(tq[m]) - 1 for m in b]); dt = float(np.max(np.abs(rt))); okt &= dt <= .005
    P(f'== {ch} U0 {u0:.0e}: znak g {np.sign(np.median(gm[b[0] | b[-1]])):+.0f}; cykli w przedzialach {int(sum(m.sum() for m in b))}')
    P('  g_pomiar / J - 1:  ' + ' '.join(f'{x:+.5f}' for x in rg)); P(f'  H1343g {ch}: {"TAK" if dg <= .005 else "NIE"} (max |g / J - 1| {dg:.5f}; prog 0,005)')
    P('  dJ / (Nps + Nch) - 1: ' + ' '.join(f'{x:+.5f}' for x in rt) + f'; udzial Nch {np.sum(c["Nch"][b[0] | b[-1]]) / np.sum(tq[b[0] | b[-1]]):+.2e}')
    P(f'  H1343t {ch}: {"TAK" if dt <= .005 else "NIE"} (max |dJ / moment - 1| {dt:.5f}; prog 0,005)')
    if not os.environ.get('NOPRED'):
        W = 0.5 / MU[ch]; gp = gpred(c['dps'], (c['rmin'] + c['rmax']) / 2, c['t'], J, W, GAMC[ch], kk); n = len(gp)
        rp = np.array([np.mean(gp[m[:n]] / J[:n][m[:n]]) - 1 for m in b]); ok = all(abs(rg[i] - rp[i]) < abs(rg[i]) for i in range(8)); okp &= ok
        P('  g_suma / J - 1:    ' + ' '.join(f'{x:+.5f}' for x in rp)); P(f'  H1343p {ch}: {"TAK" if ok else "NIE"} (suma sladow blizej pomiaru niz g = J w kazdym przedziale)')
P(f'  J_mid: ' + ' '.join(f'{x:.4f}' for x in JM))
P(f'H1343g (GLOWNA): {"TAK" if okg else "NIE"}'); P(f'H1343t: {"TAK" if okt else "NIE"}')
if not os.environ.get('NOPRED'): P(f'H1343p: {"TAK" if okp else "NIE"}')
P('kanaly: wodor F = 0, F = 1; Ps o-Ps, p-Ps -- kazdy osobno')
if not os.environ.get('NOWRITE'): open(os.path.join(DD, 'out', 'ana1343.txt'), 'w').write('\n'.join(OUT) + '\n')
