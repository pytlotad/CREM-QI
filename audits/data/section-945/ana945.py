# Audit 945: closing L3 -- gate on program local923 from archive 923 (step H) and 929 (1S at H2); rules H945r, s, a (pre-registered in prereg945.txt).
# Written after the prereg, before the analysis.  As ana911: per q linear k -> 0 of D and dphi, then linear q -> 0: R00, P00; targets R_ref, dphi_S.
import os, math, tarfile, numpy as np
D945 = os.path.dirname(os.path.abspath(__file__)); __file__ = os.path.join(D945, '..', 'section-911', 'ana911.py')
exec(open(__file__).read().split('# --- 911 runs')[0]); D = D945; __file__ = os.path.join(D, 'ana945.py')
_load = load
def load(lines):
    h, c, st = _load(lines)
    if 'Eev' in c: c = dict(c); c['EJ'] = c['Eev']
    return h, c, st
UEV = lambda x: x * HA_EV * 1e6
PRE = {('H', 'Z'): 'P_Q_H_Z', ('H', 'F0'): 'P_F_H_F0', ('H', 'F1'): 'P_F_H_F1', ('P', 'pPs'): 'P_P_P_pPs', ('P', 'oPs'): 'P_P_P_oPs'}
KT = {1: (('k05', 0.5), ('k10', 1.0), ('k20', 2.0)), 2: (('k20', 2.0), ('k40', 4.0), ('k80', 8.0))}
AR = {'H': {}, 'H2': {}}
for sec, parts, pfx, st in (('923', ('runs923_1.tar.xz', 'runs923_2.tar.xz'), '', 'H'), ('929', ('runs929_1.tar.xz', 'runs929_2.tar.xz'), 'H2_', 'H2')):
    for part in parts:
        with tarfile.open(os.path.join(D, '..', f'section-{sec}', 'runs', part), 'r|xz') as tf:
            for m in tf:
                b = os.path.basename(m.name)
                if b.endswith('.txt') and b.startswith(pfx + 'P_'): AR[st][b[len(pfx):-4]] = tf.extractfile(m).read()
def series(st, sp, ch, n, q):
    rs = []
    for kt, v in KT[n]:
        b = AR[st].get(f"{PRE[(sp, ch)]}_n{n}_L1_q{q}_{kt}")
        if b is None: return None
        rs.append(meas(kt, b.decode().splitlines(), n, 0.5, v))
    return serq(rs)
RES = {}
for st in ('H', 'H2'):
    for (sp, ch) in PRE:
        for n in (1, 2):
            F = {q: series(st, sp, ch, n, q) for q in QS}
            if any(F[q] is None for q in QS): continue
            Rr = np.mean([F[q]['Rr'] for q in QS]); dS = F[10]['dS']; R00, P00 = lim(F, 'R0'), lim(F, 'P0')
            RES[(st, sp, ch, n)] = dict(R00=R00, P00=P00, Rr=Rr, dS=dS, held=all(F[q]['held'] for q in QS),
                                        pq=[F[q]['P0'] / dS for q in QS], rq=[F[q]['R0'] / F[q]['Rr'] for q in QS])
pr("=== granice (k -> 0, potem q -> 0): energia R00 / R_ref i precesja P00 / dphi_S; per q (k -> 0) ===")
for k in sorted(RES, key=lambda x: (x[0], x[1], x[3])):
    g = RES[k]; st, sp, ch, n = k
    pr(f"  {st:2s} {'wodor' if sp == 'H' else 'Ps   '} {ch:3s} ({n}, 1/2): R00/R_ref {g['R00'] / g['Rr']:.5f} (R00 - R_ref {UEV(g['R00'] - g['Rr']):+.3f} ueV, R_ref {UEV(g['Rr']):+.3f} ueV)"
       f" | P00/dphi_S {g['P00'] / g['dS']:+.5f} (q 10 / 30 / 100: " + ' / '.join(f"{x:+.4f}" for x in g['pq']) + f") | trzymanie {'T' if g['held'] else 'N'}")
pr("=== H945r: R00 - R_ref (1, 1/2) Z przy H = +0,25 ueV (923) do 0,01 ueV ===")
g = RES.get(('H', 'H', 'Z', 1)); x = None if g is None else UEV(g['R00'] - g['Rr']); okr = x is not None and abs(x - 0.25) <= 0.01
pr(f"  {('brak' if x is None else f'{x:+.4f} ueV')}"); pr(f"H945r: {'TAK' if okr else 'NIE'}")
def gate(key, test):
    per = {}
    for ch in ('Z', 'F0', 'F1'):
        per[ch] = all(RES.get(('H', 'H', ch, n)) is not None and test(RES[('H', 'H', ch, n)]) for n in (1, 2))
    return per
oks = gate('s', lambda g: abs(g['R00'] / g['Rr'] - 1) <= 0.01)
pr("=== H945s: energia |R00 / R_ref - 1| <= 0,01, (1, 1/2) i (2, 1/2) ===")
pr(f"H945s: " + ', '.join(f"{c} {'T' if v else 'N'}" for c, v in oks.items()) + f" -> {'TAK' if all(oks.values()) else 'NIE'}")
oka = gate('a', lambda g: g['P00'] > 0 and 0.99 <= g['P00'] / g['dS'] <= 1.01)
pr("=== H945a (GLOWNA A): precesja P00 / dphi_S w [0,99; 1,01], (1, 1/2) i (2, 1/2) ===")
pr(f"H945a (GLOWNA A): " + ', '.join(f"{c} {'T' if v else 'N'}" for c, v in oka.items()) + f" -> {'TAK' if all(oka.values()) else 'NIE'}")
