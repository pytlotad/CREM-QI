# Audit 1446: Ps lines of the 1231 chain in the RR 2 base.  Shadow tree of audits/data in scratch: every section symlinked, 1207 / 1215 /
# 1217 / 1231 copied; the runs read by ana1207 / ana1215 / ana1217 replaced via their own environment variables (RUNS, S1204, R1204, R1207).
# Pipeline control K2: the same shadow with the ORIGINAL (SAVG) runs must reproduce section-1231/out/ana1231.txt byte for byte.
import os, re, shutil, subprocess, sys, tarfile, filecmp
HERE = os.path.dirname(os.path.abspath(__file__)); AD = os.path.abspath(os.path.join(HERE, '..'))
SCR = '/tmp/claude-1000/s/069245006898/scratchpad/sh1446'
RR = os.path.join(HERE, 'out', 'runs'); OUT = []
def P(s): OUT.append(s); print(s, flush=True)

def shadow(tag, src):
    """src: dict with keys 1204, 1207, 1215, 1217 -> directory holding that audit's run files (names as in its jobs)."""
    root = os.path.join(SCR, tag); ad = os.path.join(root, 'audits', 'data')
    if os.path.exists(root): shutil.rmtree(root)
    os.makedirs(ad)
    for s in os.listdir(AD):
        p = os.path.join(AD, s)
        if s in ('section-1207', 'section-1215', 'section-1217', 'section-1231'):
            shutil.copytree(p, os.path.join(ad, s), symlinks=True, ignore=shutil.ignore_patterns('runs*.tar.xz', 'runs'))
        else:
            os.symlink(p, os.path.join(ad, s))
    env = dict(os.environ, LC_ALL='C')
    for k in ('S1204', 'R1204', 'R1207'):
        d = os.path.join(root, 'u_' + k, 'runs'); os.makedirs(d)
        names, s = {'S1204': (('ZP_k2',), '1204'), 'R1204': (('ZP_k2', 'ZP_k4'), '1204'), 'R1207': (('S1_ZP_k4', 'S1_ZP_k8'), '1207')}[k]
        for n in names: shutil.copy(os.path.join(src[s], n + '.txt'), d)
        env[k] = os.path.dirname(d)
    for s in ('1207', '1215', '1217'):
        env['RUNS'] = src[s]
        r = subprocess.run([sys.executable, '-B', os.path.join(ad, f'section-{s}', f'ana{s}.py')], env=env, capture_output=True, text=True)
        if r.returncode: P(f'  [{tag}] ana{s} rc {r.returncode}: {r.stderr[-400:]}')
        env.pop('RUNS')
    r = subprocess.run([sys.executable, '-B', os.path.join(ad, 'section-1231', 'ana1231.py')], env=env, capture_output=True, text=True)
    if r.returncode: P(f'  [{tag}] ana1231 rc {r.returncode}: {r.stderr[-400:]}')
    return {s: open(os.path.join(ad, f'section-{s}', 'out', f'ana{s}.txt')).read() for s in ('1207', '1215', '1217', '1231')}

# original (SAVG) runs unpacked for K2
OR = os.path.join(SCR, 'orig')
if os.path.exists(OR): shutil.rmtree(OR)
src0 = {}
for s in ('1204', '1207', '1215', '1217'):
    d = os.path.join(OR, s); os.makedirs(d)
    with tarfile.open(os.path.join(AD, f'section-{s}', 'runs', f'runs{s}.tar.xz')) as tf:
        for m in tf.getmembers():
            if m.isfile() and m.name.endswith('.txt'):
                m.name = os.path.basename(m.name); tf.extract(m, d, filter='data')
    src0[s] = d
# RR 2 runs: out/runs/<audit>_<name>.txt -> per-audit directories with the original names
src1 = {}
for s in ('1204', '1207', '1215', '1217'):
    d = os.path.join(SCR, 'rr2', s); os.makedirs(d, exist_ok=True)
    for f in os.listdir(RR):
        if f.startswith(s + '_') and f.endswith('.txt'): shutil.copy(os.path.join(RR, f), os.path.join(d, f[len(s) + 1:]))
    src1[s] = d

# K1 (byte check of local1419 against the original binaries, TEND 300)
K = os.path.join(HERE, 'out', 'k1'); ks = sorted(f[2:] for f in os.listdir(K) if f.startswith('K_'))
same = [f for f in ks if filecmp.cmp(os.path.join(K, 'K_' + f), os.path.join(K, 'Kref_' + f), shallow=False)]
P(f'K1: local1419 = oryginal bajtowo {len(same)}/{len(ks)} -> {"TAK" if len(same) == len(ks) == 12 else "NIE"}')
# V
V = {}
for s, d in src1.items():
    for f in sorted(os.listdir(d)):
        t = open(os.path.join(d, f)).read().splitlines(); V[f'{s}_{f[:-4]}'] = bool(t) and t[-1].startswith('# END') and not any('STOP' in l for l in t if l.startswith('#'))
P(f'V: biegi RR 2 z END bez STOP {sum(V.values())}/{len(V)} -> {"TAK" if len(V) == 12 and all(V.values()) else "NIE"}  {[k for k, v in V.items() if not v]}')

base = open(os.path.join(AD, 'section-1231', 'out', 'ana1231.txt')).read()
t0 = shadow('savg', src0)
P(f'K2 (kontrola potoku): cien z biegami SAVG = section-1231/out/ana1231.txt bajtowo -> {"TAK" if t0["1231"] == base else "NIE"}')
t1 = shadow('rr2', src1)
open(os.path.join(HERE, 'out', 'ana1231_rr2.txt'), 'w').write(t1['1231'])
for s in ('1207', '1215', '1217'): open(os.path.join(HERE, 'out', f'ana{s}_rr2.txt'), 'w').write(t1[s])

MHZ_UEV = 4.135667696e-3; C = 299792458.0; H_EV = 4.135667696e-9   # eV per MHz
def line(t, key):
    m = re.search(rf'  {re.escape(key)}\s+([0-9,]+\.[0-9]+) MHz', t); return float(m.group(1).replace(',', '')) if m else float('nan')
MEAS = {'1S-2S_oPs': (1233607216.4, 3.2, 'Fee i in. 1993', 25.0), 'HFS 1S': (203389.10, 0.74, 'Ritter i in. 1984', 15.0)}
res = {}
P('== linie (o-Ps / p-Ps -- kanaly jak w 1231: 1S - 2S o-Ps, HFS 1S = C(o) - C(p))')
for k, (m, s, who, lim) in MEAS.items():
    a, b = line(base, k), line(t1['1231'], k)
    res[k] = abs(b - m) <= lim
    for tag, v in (('SAVG', a), ('RR 2', b)):
        P(f'  {k} {tag}: {v:,.3f} MHz = {C / (v * 1e6) * 1e9:.6f} nm = {v * H_EV:.9f} eV; {who} {m:,.2f}({s}): {v - m:+.3f} MHz (z {(v - m) / s:+.2f})')
    P(f'    RR 2 - SAVG {b - a:+.3f} MHz = {(b - a) * MHZ_UEV:+.4f} ueV; |RR 2 - pomiar| <= {lim} MHz -> {"TAK" if res[k] else "NIE"}; blizej pomiaru: {"RR 2" if abs(b - m) < abs(a - m) else "SAVG"}')
P(f'L1 (GLOWNA) 1S - 2S o-Ps: {"TAK" if res["1S-2S_oPs"] else "NIE"}')
P(f'L2 HFS 1S: {"TAK" if res["HFS 1S"] else "NIE"}')
P('== raport: skladniki (ana1207 / ana1215 / ana1217 w obu bazach)')
for s in ('1207', '1215', '1217'):
    A0 = open(os.path.join(AD, f'section-{s}', 'out', f'ana{s}.txt')).read().splitlines(); A1 = t1[s].splitlines()
    for x, y in zip(A0, A1):
        if x != y: P(f'  {s} SAVG: {x[:230]}'); P(f'  {s} RR 2: {y[:230]}')
    if len(A0) != len(A1): P(f'  {s}: liczba linii {len(A0)} / {len(A1)}')
P('== raport: cala tabela 1231 w bazie RR 2')
for l in t1['1231'].splitlines(): P('  ' + l[:260])
open(os.path.join(HERE, 'out', 'ana1446.txt'), 'w').write('\n'.join(OUT) + '\n')
