# Audit 1067: J offset vs eccentricity -- lock on A (raw action per radial cycle) or J_tot?  Archives 911, 1065, 1066.  See prereg1067.txt.
import os, math, tarfile, numpy as np
D1067 = os.path.dirname(os.path.abspath(__file__)); __file__ = os.path.join(D1067, '..', 'section-911', 'ana911.py')
exec(open(__file__).read().split('# --- 911 runs')[0]); D = D1067
_load = load
def load(lines):
    h, c, st = _load(lines)
    if 'Eev' in c: c = dict(c); c['EJ'] = c['Eev']
    return h, c, st
ARC = {}
for sec, f in (('911', 'runs911.tar.xz'), ('1065', 'runs1065.tar.xz'), ('1066', 'runs1066.tar.xz')):
    with tarfile.open(os.path.join(D, '..', f'section-{sec}', 'runs', f), 'r|xz') as tf:
        for m in tf:
            b = os.path.basename(m.name)
            if b.endswith('.txt') and not b.startswith(('K_', 'C3_', 'C1_')): ARC[b[:-4]] = tf.extractfile(m).read().decode().splitlines()
def mA(lines, k, L):   # meas + mean A over the last 20 %
    r = meas('x', lines, 2, L, k); h, c, st = load(lines); n_ = len(c['t']); k0 = int(0.8 * n_); r['A'] = c['A'][k0:].mean(); r['C'] = h['C']; return r
def series(fmt, qs, ks, L):
    out = {}
    for q in qs:
        rs = [mA(ARC[fmt.format(q=q, k=kt)], kv, L) for kt, kv in ks]; k = [r['k'] for r in rs]
        out[q] = {key: np.polyfit(k, [r[key] for r in rs], 1)[1] for key in ('Jt', 'A', 'dph')}; out[q]['C'] = rs[0]['C']
    return {key: np.polyfit(qs, [out[q][key] for q in qs], 1)[1] for key in ('Jt', 'A', 'dph')}, out
K911 = (('k20', 2.0), ('k40', 4.0), ('k80', 8.0)); K65 = (('k05', 0.5), ('k10', 1.0), ('k20', 2.0)); QS = (10, 30, 100)
SER = [('911 H Z (2,1/2)', 'Q_H_Z_n2_L1_q{q}_{k}', K911, 0.5), ('911 H F0 (2,1/2)', 'F_H_F0_n2_L1_q{q}_{k}', K911, 0.5), ('911 H F1 (2,1/2)', 'F_H_F1_n2_L1_q{q}_{k}', K911, 0.5),
       ('911 Ps pPs (2,1/2)', 'P_P_pPs_n2_L1_q{q}_{k}', K911, 0.5), ('911 Ps oPs (2,1/2)', 'P_P_oPs_n2_L1_q{q}_{k}', K911, 0.5),
       ('1066 H F0 (2,1) SPHI', 'H1_P_F_H_F0_n2_L2_q{q}_{k}', K65, 1.0), ('1066 H F1 (2,1) SPHI', 'H1_P_F_H_F1_n2_L2_q{q}_{k}', K65, 1.0)]
missing = [s for s in SER if not any(n.startswith(s[1].split('_q')[0]) for n in ARC)]
if missing: pr('brak w archiwach:', [s[0] for s in missing]); pr('nazwy 911:', sorted(n for n in ARC if '_q10_' in n)[:12])
na = npp = 0
pr('=== q -> 0, k -> 0: J00 - 2, A00 - 2, dph00, -L dph00 / 2pi, -L dpi_S / 2pi ===')
for name, fmt, ks, L in SER:
    if (name, fmt, ks, L) in missing: continue
    g, per = series(fmt, QS, ks, L); al = 1 / per[10]['C']; dS = 2 * math.pi * (L / math.sqrt(L * L - al * al) - 1)
    pj = -L * g['dph'] / (2 * math.pi); okA = abs(g['A'] - 2) < 0.2 * abs(g['Jt'] - 2); okP = abs((g['Jt'] - 2) / pj - 1) < 0.2; na += okA; npp += okP
    pr(f"  {name:22s} J00-2 {g['Jt'] - 2:+.4e} A00-2 {g['A'] - 2:+.4e} | dph00 {g['dph']:.4e} (dpi_S {dS:.4e}, ratio {g['dph'] / dS:.4f}) | -L dph/2pi {pj:+.4e}"
       f" -L dpi_S/2pi {-L * dS / (2 * math.pi):+.4e} | A {'T' if okA else 'N'} P {'T' if okP else 'N'}")
    pr('      per q (k->0): ' + ' | '.join(f"q{q}: J-2 {per[q]['Jt'] - 2:+.3e} A-2 {per[q]['A'] - 2:+.3e}" for q in QS))
nser = len(SER) - len(missing)
pr(f"H1067a (GLOWNA A): {na}/{nser} -> {'TAK' if na == nser == 7 else 'NIE'}")
pr(f"H1067p (GLOWNA P): {npp}/{nser} -> {'TAK' if npp == nser == 7 else 'NIE'}")
pr('=== raport: kolowa L 2 (SPHI, 1065 / 1066) ===')
for ch in ('F0', 'F1'):
    g, per = series('H3_P_F_H_' + ch + '_n2_L4_q{q}_{k}', QS, K65, 2.0); pr(f"  H {ch} (2,2): J00-2 {g['Jt'] - 2:+.4e} A00-2 {g['A'] - 2:+.4e} dph00 {g['dph']:+.3e}")
