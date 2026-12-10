# Audit 972: rules H972b, r, e + report (pre-registered in prereg972.txt).  Written after the prereg, during the runs.  Parsing as ../section-971/ana971.py.
import os, math, numpy as np
D = os.path.dirname(os.path.abspath(__file__)); O = os.environ.get('ANA_O', os.path.join(D, 'out', 'runs')); HA_EV = 27.211386245988
ARMS = [('B', 'jak 971'), ('L', 'LL 0 SRET 0 SAVG 0'), ('S', 'SAVG 0'), ('E', 'P2REL 1'), ('O', 'OMACT 1')]
CH = [('F0', 'P_F_H_F0_n2_L3_q10_k10'), ('oPs', 'P_P_P_oPs_n2_L3_q10_k10')]
def parse(nm):
    p = os.path.join(O, nm + '.txt')
    if not os.path.exists(p): return None
    r = dict(rows=[], half=None, ad=None, stop=None, sum=None, seed=None); cols = None
    for l in open(p):
        if l.startswith('# k t'): cols = l.split()[1:]
        elif l.startswith('# 971 HALF'): r['half'] = float(l.split()[4])
        elif l.startswith('# 971 ADYN'): t = l.split(); r['ad'] = {t[i]: float(t[i + 1]) for i in range(3, len(t) - 1, 2)}
        elif l.startswith('# STOP'): r['stop'] = l.strip()
        elif l.startswith('# 888 SUM'): t = l.split(); r['sum'] = {t[i]: float(t[i + 1]) for i in range(3, len(t) - 1, 2)}
        elif l.startswith('# 968 SEED'): t = l.split(); r['seed'] = dict(E1=float(t[6]), E2=float(t[8]))
        elif not l.startswith('#') and l.strip(): r['rows'].append([float(x) for x in l.split()[:13]])
    r['c'] = {k: np.array([row[i] for row in r['rows']]) for i, k in enumerate(cols[:13])} if cols else None
    return r
print("=== H972b: przelaczniki 0 bajtowo jak local971 (test przed biegami) -- UZUPELNIENIE ===")
print("=== per ramie i uklad: t_half / przewidywane, W_opor / dE_orbity, J i L koncowe ===")
V = {}
for ch, base in CH:
    for a, lab in ARMS:
        r = parse(f"{a}_{base}")
        if r is None or r['ad'] is None or r['seed'] is None: print(f"  {ch:3s} {a} ({lab}): brak"); continue
        A = r['ad']['A']; tp = math.log(999.0) / (3e5 * A); th = (r['half'] - 1200.0) if r['half'] else None
        s = r['sum'] or {}; dE = s.get('E', float('nan')) - r['seed']['E2']; W = s.get('WrrTD', float('nan')); c = r['c']; n = len(c['t']); k0 = int(0.9 * n)
        V[(ch, a)] = dict(th=None if th is None else th / tp, wr=W / dE if dE else float('nan'), stop=r['stop'])
        print(f"  {ch:3s} {a} ({lab:18s}): t_half {('brak' if th is None else f'{th:.1f}')} / {tp:.1f}" + ('' if th is None else f" = {th / tp:.4f}")
              + f" | W {W:+.5f} / dE {dE:+.5f} Ha = {W / dE:.4f} | prowadzenie {s.get('WgTD', float('nan')):+.2e} | J {c['J_tot'][k0:].mean():.5f} L {c['L'][k0:].mean():.5f}" + (f" | {r['stop']}" if r['stop'] else ''))
okr = {ch: V.get((ch, 'B')) is not None and V[(ch, 'B')]['th'] is not None and 1.12 <= V[(ch, 'B')]['th'] <= 1.16 for ch, _ in CH}
print(f"=== H972r: B t_half / przewidywane w [1,12; 1,16] ===\nH972r: " + ', '.join(f"{c} {'T' if v else 'N'}" for c, v in okr.items()) + f" -> {'TAK' if all(okr.values()) else 'NIE'}")
win = [a for a, _ in ARMS if all(V.get((ch, a)) is not None and V[(ch, a)]['th'] is not None and 0.95 <= V[(ch, a)]['th'] <= 1.05 and 0.95 <= V[(ch, a)]['wr'] <= 1.05 and not V[(ch, a)]['stop'] for ch, _ in CH)]
print(f"=== H972e (GLOWNA E): ramie z t_half / przew. i W / dE w [0,95; 1,05] w obu ukladach ===\n  ramiona: {win if win else 'brak'}\nH972e (GLOWNA E): {'TAK' if win else 'NIE'}")
