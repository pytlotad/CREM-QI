# Audit 973: rules H973l, x, d + report (pre-registered in prereg973.txt).  Written after the prereg, during the runs.  Parsing as ../section-972/ana972.py.
import os, math, numpy as np
D = os.path.dirname(os.path.abspath(__file__)); O = os.environ.get('ANA_O', os.path.join(D, 'out', 'runs')); HA_EV = 27.211386245988
CS = (100, 137, 200); CH = [('F0', 'P_F_H_F0_n2_L3_q10_k10'), ('oPs', 'P_P_P_oPs_n2_L3_q10_k10')]
def parse(nm):
    p = os.path.join(O, nm + '.txt')
    if not os.path.exists(p): return None
    r = dict(rows=[], half=None, ad=None, stop=None); cols = None
    for l in open(p):
        if l.startswith('# k t'): cols = l.split()[1:]
        elif l.startswith('# 971 HALF'): r['half'] = float(l.split()[4])
        elif l.startswith('# 971 ADYN'): t = l.split(); r['ad'] = {t[i]: float(t[i + 1]) for i in range(3, len(t) - 1, 2)}
        elif l.startswith('# STOP'): r['stop'] = l.strip()
        elif not l.startswith('#') and l.strip(): r['rows'].append([float(x) for x in l.split()[:13]])
    r['c'] = {k: np.array([row[i] for row in r['rows']]) for i, k in enumerate(cols[:13])} if (cols and r['rows']) else None
    return r
V = {}; okl = {}
print("=== per C i uklad: w, |d12|^2, A_dyn, t_half, czynnik t_half / logistyka, J / L koncowe ===")
for ch, base in CH:
    for c in CS:
        r = parse(f"V{c}_{base}")
        if r is None or r['ad'] is None: print(f"  {ch:3s} C {c}: brak {'' if r is None else r['stop']}"); okl[(ch, c)] = False; continue
        a = r['ad']; th = (r['half'] - 1200.0) if r['half'] else None; tp = math.log(999.0) / (3e5 * a['A'])
        Jf = r['c']['J_tot'][int(0.9 * len(r['c']['t'])):].mean() if r['c'] is not None else float('nan'); Lf = r['c']['L'][int(0.9 * len(r['c']['t'])):].mean() if r['c'] is not None else float('nan')
        okl[(ch, c)] = (not r['stop']) and th is not None and abs(Jf - 1) <= 0.01
        V[(ch, c)] = dict(w=a['w'], d2=a['d12sq'], A=a['A'], th=th, rate=(math.log(999.0) / th) if th else None)
        ev = a['w'] * HA_EV
        print(f"  {ch:3s} C {c}: w {a['w']:.6f} Ha = {ev:.4f} eV = {1239.84198 / ev:.3f} nm | |d12|^2 {a['d12sq']:.5f} | A_dyn {a['A']:.4e} | t_half {('brak' if th is None else f'{th:.1f}')}"
              + ('' if th is None else f" | czynnik {th / tp:.4f}") + f" | J {Jf:.5f} L {Lf:.5f}" + (f" | {r['stop']}" if r['stop'] else ''))
print(f"=== H973l: 0 STOP, zejscie, J koncowe 1 +/- 0,01 ===\nH973l: " + ', '.join(f"{ch} C{c} {'T' if v else 'N'}" for (ch, c), v in okl.items()) + f" -> {'TAK' if all(okl.values()) else 'NIE'}")
okx = {}; okd = {}
print("=== H973x (GLOWNA X): nachylenie ln r wzgledem ln (w^3 |d12|^2 / C^3) w [0,9; 1,1] ===")
for ch, _ in CH:
    pts = [(math.log(V[(ch, c)]['w'] ** 3 * V[(ch, c)]['d2'] / c ** 3), math.log(V[(ch, c)]['rate'])) for c in CS if (ch, c) in V and V[(ch, c)]['rate']]
    if len(pts) == 3: s = np.polyfit([p[0] for p in pts], [p[1] for p in pts], 1)[0]; okx[ch] = 0.9 <= s <= 1.1; print(f"  {ch}: nachylenie {s:.4f}")
    else: okx[ch] = False; print(f"  {ch}: brak punktow")
    okd[ch] = all((ch, c) in V for c in CS) and all(0.95 <= V[(ch, c)]['d2'] / V[(ch, 137)]['d2'] <= 1.05 for c in (100, 200))
    if all((ch, c) in V for c in CS): print(f"    |d12|^2 C 100 / 137 {V[(ch, 100)]['d2'] / V[(ch, 137)]['d2']:.4f}, C 200 / 137 {V[(ch, 200)]['d2'] / V[(ch, 137)]['d2']:.4f}")
print(f"H973x (GLOWNA X): " + ', '.join(f"{c} {'T' if v else 'N'}" for c, v in okx.items()) + f" -> {'TAK' if all(okx.values()) else 'NIE'}")
print(f"=== H973d: |d12|^2 przy C 100 / 200 wobec 137 w [0,95; 1,05] ===\nH973d: " + ', '.join(f"{c} {'T' if v else 'N'}" for c, v in okd.items()) + f" -> {'TAK' if all(okd.values()) else 'NIE'}")
