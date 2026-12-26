# Audit 1339 (offline): capture rate dJ/dt / U0 as a function of J in track 1116, from the archived L95 runs of 1335 (H 2e-7, Ps 4e-6),
# 1337 (Ps 2e-6, 8e-6), 1338 (H 5e-7, 1e-6).  Rules H1339s, H1339u, H1339f (prereg1339.txt).  python3 -B ana1339.py -> out/ana1339.txt
# Method: J = J_tot + Lcm (dtheta-2pi) / 2 pi (as ana1335); t(e) = first t with J >= e (linear interpolation between rows) for edges e = 0.955, 0.960, ..., 0.995;
# r_k = 0.005 / (t(e_k+1) - t(e_k)) / U0 at J_mid = (e_k + e_k+1) / 2 (8 bins).  ENV (code test only): SRC1339 = dir with the files, NOWRITE.
import os, math, tarfile, numpy as np
DD = os.path.dirname(os.path.abspath(__file__)); OUT = []; U = os.environ.get('SRC1339', '/tmp/claude-1000/s/069245006898/scratchpad/u1339')
def P(t): OUT.append(t); print(t, flush=True)
RUNS = {('H_F0', 2e-7): (1335, 'runs1335_H.tar.xz', 'L95_H_F0.txt'), ('H_F1', 2e-7): (1335, 'runs1335_H.tar.xz', 'L95_H_F1.txt'),
        ('Ps_o', 4e-6): (1335, 'runs1335_Ps.tar.xz', 'L95_Ps_o.txt'), ('Ps_p', 4e-6): (1335, 'runs1335_Ps.tar.xz', 'L95_Ps_p.txt')}
for ch in ('Ps_o', 'Ps_p'):
    for tag, u in (('u2', 2e-6), ('u8', 8e-6)): RUNS[ch, u] = (1337, 'runs1337.tar.xz', f'L95_{ch}_{tag}.txt')
for ch in ('H_F0', 'H_F1'):
    for tag, u in (('u5', 5e-7), ('u10', 1e-6)): RUNS[ch, u] = (1338, 'runs1338.tar.xz', f'L95_{ch}_{tag}.txt')
def path(sec_, fn): return os.path.join(U, str(sec_), fn)
if 'SRC1339' not in os.environ:
    need = {}
    for sec_, tarn, fn in RUNS.values(): need.setdefault((sec_, tarn), []).append(fn)
    for (sec_, tarn), fns in need.items():
        if all(os.path.exists(path(sec_, f)) for f in fns): continue
        os.makedirs(os.path.join(U, str(sec_)), exist_ok=True)
        with tarfile.open(os.path.join(DD, '..', f'section-{sec_}', 'runs', tarn)) as tf:
            ms = [m for m in tf.getmembers() if os.path.basename(m.name) in fns]
            for m in ms: m.name = os.path.basename(m.name)
            tf.extractall(os.path.join(U, str(sec_)), members=ms, filter='data')
E = np.round(np.arange(0.955, 0.9951, 0.005), 3); JM = (E[:-1] + E[1:]) / 2
IK = np.array([math.log(math.tan(math.pi * (1 - E[i])) / math.tan(math.pi * (1 - E[i + 1]))) / (2 * math.pi) for i in range(len(E) - 1)])
def rate(fn, U0):
    ls = open(fn).read().splitlines(); hd = [l for l in ls if l.startswith('# k t ')][0].split()[1:]
    a = np.array([[float(x) for x in l.split()] for l in ls if l and l[0].isdigit()]); c = {h: a[:, i] for i, h in enumerate(hd)}
    t, J = c['t'], c['J_tot'] + c['Lcm'] * c['dtheta-2pi'] / (2 * math.pi)
    def cross(e):   # first row with J >= e, linear interpolation from the previous row
        if not (J >= e).any(): return np.nan
        i = int(np.argmax(J >= e)); return float(t[i]) if i == 0 else float(t[i - 1] + (e - J[i - 1]) / (J[i] - J[i - 1]) * (t[i] - t[i - 1]))
    te = np.array([cross(e) for e in E])
    back = int(np.sum(np.diff(J[(t >= te[0]) & (t <= te[-1])]) < 0)) if np.isfinite(te).all() else -1
    return 0.005 / np.diff(te) / U0, te, J[0], back
R = {}
for (ch, U0), (sec_, tarn, fn) in sorted(RUNS.items()):
    r, te, j0, back = rate(path(sec_, fn), U0); R[ch, U0] = r
    P(f'  {ch} U0 {U0:.0e} ({sec_}): J0 {j0:.6f}; t(0,955) {te[0]:.1f}, t(0,995) {te[-1]:.1f}; cofniecia J w przedziale {back}')
    P('    r/U0: ' + ' '.join(f'{x:.4f}' for x in r))
P('  J_mid: ' + ' '.join(f'{x:.4f}' for x in JM))
oks = True
for ch in ('H_F0', 'H_F1', 'Ps_o', 'Ps_p'):
    us = sorted(u for c, u in R if c == ch); A = np.array([R[ch, u] for u in us]); dev = float(np.max(np.abs(A / A.mean(0) - 1))); oks &= dev <= .02
    P(f'  H1339s {ch}: {"TAK" if dev <= .02 else "NIE"} (max |r/U0 / srednia - 1| po {len(us)} U0 i 8 przedzialach {dev:.4f}; prog 0,02)')
P(f'H1339s (GLOWNA): {"TAK" if oks else "NIE"}')
M = {ch: np.mean([R[c, u] for c, u in R if c == ch], 0) for ch in ('H_F0', 'H_F1', 'Ps_o', 'Ps_p')}
oku = True
for a, b in (('H_F0', 'Ps_o'), ('H_F0', 'Ps_p'), ('H_F1', 'Ps_o'), ('H_F1', 'Ps_p')):
    q = M[a] / M[b] - 1; d = float(np.max(np.abs(q))); oku &= d <= .05
    P(f'  H1339u {a} / {b}: {"TAK" if d <= .05 else "NIE"} (max |r_H / r_Ps - 1| {d:.4f}; przedzialy ' + ' '.join(f'{x:+.4f}' for x in q) + ')')
P(f'H1339u: {"TAK" if oku else "NIE"}')
okf = True
for ch, m in M.items():
    k = m * IK / 0.005   # exact bin integral of dJ / sin 2 pi (1 - J)
    d = float(np.max(np.abs(k / k.mean() - 1))); okf &= d <= .1
    P(f'  H1339f {ch}: {"TAK" if d <= .1 else "NIE"} (k = (r/U0) x I_bin / 0,005, I_bin = calka dJ / sin 2 pi (1 - J): ' + ' '.join(f'{x:.3f}' for x in k) + f'; srednia {k.mean():.3f}, max odch. {d:.3f}; prog 0,1)')
P(f'H1339f: {"TAK" if okf else "NIE"}')
P('kanaly: wodor F = 0, F = 1; Ps o-Ps, p-Ps -- kazdy osobno; U0: H 2e-7 / 5e-7 / 1e-6, Ps 2e-6 / 4e-6 / 8e-6 Ha')
if not os.environ.get('NOWRITE'): open(os.path.join(DD, 'out', 'ana1339.txt'), 'w').write('\n'.join(OUT) + '\n')
