# Audit 960: rules H960t, s, p + separation R (pre-registered in prereg960.txt).  Written after the prereg, during the runs.
# Definitions from ../section-953/ana953.py (exec of its part before the run table); comparison with 953 X and 959 B archives.
import os, math, tarfile, numpy as np
D960 = os.path.dirname(os.path.abspath(__file__)); __file__ = os.path.join(D960, '..', 'section-953', 'ana953.py')
exec(open(__file__).read().split('X = {(ch')[0]); D = D960; __file__ = os.path.join(D, 'ana960.py')
O = os.environ.get('ANA_O', os.path.join(D, 'out', 'runs'))
AR = {}
for sec, pre in (('953', 'X_'), ('959', 'B_')):
    with tarfile.open(os.path.join(D, '..', f'section-{sec}', 'runs', f'runs{sec}.tar.xz'), 'r|xz') as tf:
        for m in tf:
            b = os.path.basename(m.name)
            if b.startswith(pre) and b.endswith('_n1_L1_q100_k10_e050.txt'): AR[b[:-4]] = tf.extractfile(m).read()
SCH = ('F0', 'oPs'); nmof = lambda arm, ch: f"{arm}_{PRE[ch]}_n1_L1_q100_k10_e050"
def run_from_bytes(nm, b):
    global raw
    _raw = raw; raw = (lambda x: b if x == nm else _raw(x)); r = xrun(nm, 1); raw = _raw; return r
def geo(b):
    if b is None: return None
    h, c, _ = load(b.decode().splitlines())
    if 'nz' not in c: return dict(th=0.0)
    nz = np.clip(np.array(c['nz']), -1, 1); return dict(th=float(np.arccos(nz.min())))
R = {}
for arm in ('T', 'S'):
    for ch in SCH: R[(arm, ch)] = xrun(nmof(arm, ch), 1)
for arm in ('X', 'B'):
    for ch in SCH:
        b = AR.get(nmof(arm, ch)); R[(arm, ch)] = None if b is None else run_from_bytes(nmof(arm, ch), b)
LAB = {'X': '953 plasko', 'B': '959 SOF 1 TILT 60', 'T': '960 SOF 0 TILT 60', 'S': '960 SOF 1 TILT 0'}
pr("=== per bieg (n 1 e 0,5): L_start -> L_k, rozrzut, blokada, t_cap, t_k, J - n, kat plaszczyzny max ===")
for ch in SCH:
    for arm in ('X', 'B', 'T', 'S'):
        r = R[(arm, ch)]; nm = nmof(arm, ch); b = raw(nm) if arm in ('T', 'S') else AR.get(nm); g = geo(b)
        if r is None: pr(f"  {ch} {LAB[arm]:18s}: brak"); continue
        if r['short']: pr(f"  {ch} {LAB[arm]:18s}: za malo cykli ({r['N']}) {r['st']}"); continue
        pr(f"  {ch} {LAB[arm]:18s}: L {r['L0']:.4f} -> {r['Lk']:.5f} | rozrzut {r['sp']:.4f} | blokada {'l+1/2' if r['lh'] else ('l+1' if r['lo'] else 'N')} | t_cap {f(r['tc'], '.0f')} t_k {r['tk']:.0f}"
           f" | J - n {r['J']:+.2e} | kat max {g['th']:.3e} rad" + (f" | {r['st']}" if r['st'] else ''))
def rule(arm):
    ok = {}
    for ch in SCH:
        r, o = R[(arm, ch)], R[('X', ch)]
        ok[ch] = (r is not None and not r['short'] and not r['st'] and r['lh'] and r['tc'] is not None and r['tk'] >= 4 * r['tc']
                  and o is not None and abs(r['Lk'] - o['Lk']) <= 1e-3 and abs(r['J']) <= 1e-3)
    return ok
okt, oks = rule('T'), rule('S')
pr("=== H960t: T (SOF 0 TILT 60) -- blokada 1/2, 0 STOP, t_k >= 4 t_cap, |dL_k| <= 1e-3, |J - n| <= 1e-3 ===")
pr(f"H960t: " + ', '.join(f"{c} {'T' if okt[c] else 'N'}" for c in SCH) + f" -> {'TAK' if all(okt.values()) else 'NIE'}")
pr("=== H960s: S (SOF 1 TILT 0) -- to samo ===")
pr(f"H960s: " + ', '.join(f"{c} {'T' if oks[c] else 'N'}" for c in SCH) + f" -> {'TAK' if all(oks.values()) else 'NIE'}")
okp = {}
for arm in ('T', 'S'):
    for ch in SCH:
        g = geo(raw(nmof(arm, ch))); okp[(arm, ch)] = g is not None and g['th'] <= 1e-6
pr("=== H960p: T i S -- kat plaszczyzny max <= 1e-6 rad ===")
pr(f"H960p: " + ', '.join(f"{a} {c} {'T' if okp[(a, c)] else 'N'}" for a in ('T', 'S') for c in SCH) + f" -> {'TAK' if all(okp.values()) else 'NIE'}")
t, s = all(okt.values()), all(oks.values())
pr("=== GLOWNA R (rozdzielenie) ===")
pr("R: " + ('t TAK, s TAK -> precesja plaszczyzny (sila i pochylenie razem)' if t and s else 't NIE, s TAK -> zegar (faza spinu pochylonego)' if s else 't TAK, s NIE -> sila spin-orbita w plaszczyznie' if t else 'oba NIE -> oba wklady'))
