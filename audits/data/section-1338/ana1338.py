# Audit 1338: rules K1, H1338c, H1338u (prereg1338.txt).  python3 -B ana1338.py -> out/ana1338.txt
# ENV (smoke test only): RUNS1338 = other run dir, NOWRITE = no out file.  References: 1335 L95_H_F0 / F1 (archive, unpacked to scratch u1338);
# Ps t x U0 from ../section-1337/out/ana1337.txt.
import os, re, math, tarfile, numpy as np
DD = os.path.dirname(os.path.abspath(__file__)); RUNS = os.environ.get('RUNS1338', os.path.join(DD, 'out', 'runs')); OUT = []
U = '/tmp/claude-1000/s/069245006898/scratchpad/u1338'
def P(t): OUT.append(t); print(t, flush=True)
names = ('L95_H_F0.txt', 'L95_H_F1.txt')
if not all(os.path.exists(os.path.join(U, 'runs', x)) for x in names):
    os.makedirs(U, exist_ok=True)
    with tarfile.open(os.path.join(DD, '..', 'section-1335', 'runs', 'runs1335_H.tar.xz')) as tf:
        tf.extractall(U, members=[m for m in tf.getmembers() if os.path.basename(m.name) in names], filter='data')
def rows(fn, tmax): return [l for l in open(fn).read().splitlines() if l and l[0].isdigit() and float(l.split()[1]) <= tmax]
ka, kb = rows(os.path.join(RUNS, 'K_L95_H_F0.txt'), 2e4), rows(os.path.join(U, 'runs', 'L95_H_F0.txt'), 2e4)
k1 = len(ka) > 100 and ka == kb[:len(ka)] and len(ka) >= len(kb) - 1
P(f'K1: {"TAK" if k1 else "NIE"} ({len(ka)} / {len(kb)} wierszy t <= 2e4; identyczne {ka == kb[:len(ka)]})')
def capt(fn):   # as ana1335 / ana1337: first |J - 1| < 0.005
    ls = open(fn).read().splitlines(); hd = [l for l in ls if l.startswith('# k t ')][0].split()[1:]
    a = np.array([[float(x) for x in l.split()] for l in ls if l and l[0].isdigit()]); c = {h: a[:, i] for i, h in enumerate(hd)}
    t, J = c['t'], c['J_tot'] + c['Lcm'] * c['dtheta-2pi'] / (2 * math.pi); w = np.where(np.abs(J - 1) < 0.005)[0]
    return (float(t[w[0]]) if len(w) else None), float(t[-1]), any('STOP' in l for l in ls)
t37 = open(os.path.join(DD, '..', 'section-1337', 'out', 'ana1337.txt')).read()
ps = [float(x) for x in re.findall(r'Ps_[op] U0 [0-9e-]+: wychwyt [0-9.]+ \(koniec [0-9]+, STOP False\); t x U0 = ([0-9.]+)', t37)]
assert len(ps) == 6, ps; psm = float(np.mean(ps)); P(f'  Ps (1337, o-Ps i p-Ps, 2 / 4 / 8e-6): t x U0 {ps}, srednia {psm:.5f}')
okc = oku = True
for ch in ('H_F0', 'H_F1'):
    T = {2e-7: capt(os.path.join(U, 'runs', f'L95_{ch}.txt')), 5e-7: capt(os.path.join(RUNS, f'L95_{ch}_u5.txt')), 1e-6: capt(os.path.join(RUNS, f'L95_{ch}_u10.txt'))}
    for U0, (tc, te, st) in sorted(T.items()): P(f'  {ch} U0 {U0:.0e}: wychwyt {tc} (koniec {te:.0f}, STOP {st}); t x U0 = {tc * U0 if tc else float("nan"):.5f}')
    good = all(T[k][0] for k in T) and not any(T[k][2] for k in T)
    q = {k: (T[k][0] * k / (T[2e-7][0] * 2e-7) - 1 if good else float('nan')) for k in (5e-7, 1e-6)}
    c = good and all(abs(v) <= .1 for v in q.values()); okc &= c
    a = math.log(T[2e-7][0] / T[1e-6][0]) / math.log(5) if good else float('nan')
    P(f'  H1338c {ch}: {"TAK" if c else "NIE"} (t U0 / (t U0)_2e-7 - 1: 5e-7 {q[5e-7]:+.4f}, 1e-6 {q[1e-6]:+.4f}; prog 0,1; wykladnik 2e-7 / 1e-6 {a:.4f})')
    hm = float(np.mean([T[k][0] * k for k in T])) if good else float('nan'); u = good and abs(hm / psm - 1) <= .02; oku &= u
    P(f'  H1338u {ch}: {"TAK" if u else "NIE"} (srednia t U0 wodoru {hm:.5f} / Ps {psm:.5f} - 1 = {hm / psm - 1:+.4f}; prog 0,02)')
P(f'H1338c (GLOWNA): {"TAK" if okc else "NIE"}'); P(f'H1338u: {"TAK" if oku else "NIE"}')
P('kanaly: wodor F = 0 (MS1 -1/2, MS2 +1/2), F = 1 (+1/2, +1/2) osobno; Ps z 1337 (o-Ps i p-Ps)')
if not os.environ.get('NOWRITE'): open(os.path.join(DD, 'out', 'ana1338.txt'), 'w').write('\n'.join(OUT) + '\n')
