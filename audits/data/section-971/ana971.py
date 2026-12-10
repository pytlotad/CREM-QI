# Audit 971: rules H971b, a, d + report (pre-registered in prereg971.txt, DOPISEK: J_r-conserving torque).  Written after the prereg, during the runs.
import os, math, numpy as np
D = os.path.dirname(os.path.abspath(__file__)); O = os.environ.get('ANA_O', os.path.join(D, 'out', 'runs'))
HA_EV = 27.211386245988; HA_MHZ = 6.579683920502e9
A970 = {'F0': 1.1205e-08, 'F1': 1.1281e-08, 'pPs': 5.3125e-09, 'oPs': 1.2935e-08}
RUNS = [('D', 'F0', 'D_P_F_H_F0_n2_L3_q10_k10', 3e4), ('D', 'F1', 'D_P_F_H_F1_n2_L3_q10_k10', 3e4), ('D', 'pPs', 'D_P_P_P_pPs_n2_L3_q10_k10', 3e4),
        ('D', 'oPs', 'D_P_P_P_oPs_n2_L3_q10_k10', 3e4), ('F', 'F0', 'F_P_F_H_F0_n2_L3_q10_k10', 1e5)]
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
print("=== H971b: RR != 6 bajtowo jak local970 (test przed biegami) -- UZUPELNIENIE ===")
R = {}; oka = {}; okd = {}
print("=== per bieg: A_dyn (wobec 970), t_half zmierzone / przewidywane, J i L na koncu, bilans ===")
for arm, ch, nm, facc in RUNS:
    r = parse(nm)
    if r is None or r['ad'] is None: print(f"  {arm} {ch}: brak {'' if r is None else r['stop']}"); okd[(arm, ch)] = False; continue
    A = r['ad']['A']; tp = math.log((1 - 1e-3) / 1e-3) / (facc * A); th = (r['half'] - 31000.0) if r['half'] else None
    c = r['c']; n = len(c['t']); k0 = int(0.9 * n); Jf = c['J_tot'][k0:].mean(); Lf = c['L'][k0:].mean()
    s = r['sum'] or {}; w = r['ad']['w']; dE = (s.get('E', float('nan')) - r['seed']['E2']) if r['seed'] else float('nan')
    ok = (not r['stop']) and th is not None and 0.9 <= th / tp <= 1.1 and abs(Jf - 1) <= 0.01; okd[(arm, ch)] = ok
    if arm == 'D': oka[ch] = 0.97 <= A / A970[ch] <= 1.03
    R[(arm, ch)] = dict(A=A, tp=tp, th=th)
    print(f"  {arm} {ch:3s} FACC {facc:.0e}: A_dyn {A:.4e} (970 {A970[ch]:.4e}, {A / A970[ch]:.4f}) | t_half {('brak' if th is None else f'{th:.1f}')} / przew. {tp:.1f}"
          + ('' if th is None else f" = {th / tp:.4f}") + f" | J koniec {Jf:.5f} L {Lf:.5f} | dE orbity {dE:+.6f} Ha = {dE * HA_EV:+.4f} eV (w {w:.6f} Ha = {w * HA_EV:.4f} eV)"
          + f" | praca oporu {s.get('WrrTD', float('nan')):+.6f}, prowadzenia {s.get('WgTD', float('nan')):+.3e}, konto pola {s.get('Ef', float('nan')):+.3e}" + (f" | {r['stop']}" if r['stop'] else ''))
print(f"=== H971a: A_dyn / A(970) w [0,97; 1,03] ===\nH971a: " + ', '.join(f"{c} {'T' if v else 'N'}" for c, v in oka.items()) + f" -> {'TAK' if oka and all(oka.values()) else 'NIE'}")
print("=== H971d (GLOWNA D): zejscie, t_half / przewidywane w [0,9; 1,1], J koncowe 1 +/- 0,01 ===")
print(f"H971d (GLOWNA D): " + ', '.join(f"{a} {c} {'T' if v else 'N'}" for (a, c), v in okd.items()) + f" -> {'TAK' if all(okd.values()) else 'NIE'}")
if ('D', 'F0') in R and ('F', 'F0') in R and R[('D', 'F0')]['th'] and R[('F', 'F0')]['th']:
    print(f"RAPORT liniowosc: t_half(3e4) / t_half(1e5) {R[('D', 'F0')]['th'] / R[('F', 'F0')]['th']:.4f} (oczekiwane 3,333 przy A stalym: {R[('D', 'F0')]['tp'] / R[('F', 'F0')]['tp']:.4f})")
