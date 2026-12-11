# Audit 980: rules H980l, a, d + report (pre-registered in prereg980.txt).  Written after the prereg, during the runs.  Parsing as ../section-973/ana973.py.
import os, math, numpy as np
D = os.path.dirname(os.path.abspath(__file__)); O = os.environ.get('ANA_O', os.path.join(D, 'out', 'runs')); HA_EV = 27.211386245988
CH = [('F0', 'P_F_H_F0_n2_L3_q10_k10', 1.6), ('F1', 'P_F_H_F1_n2_L3_q10_k10', 1.6), ('pPs', 'P_P_P_pPs_n2_L3_q10_k10', 3.19), ('oPs', 'P_P_P_oPs_n2_L3_q10_k10', 3.19)]
M978 = {'F0': 0.590897, 'F1': 0.590898, 'pPs': 2.377204, 'oPs': 2.376055}   # ../section-978/out/ana978.txt (q 1, RADSUB 2)
FAC973 = {'F0': 1.103, 'oPs': 1.088}   # ../section-973/prereg973.txt (C 137, OMACT 1, stara kopia)
AU_S = 2.4188843265857e-17; FACC = 3e5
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
V = {}; okl = {}; oka = {}; okd = {}
print("=== per kanal: w, |d12|^2_dyn, A_dyn, t_half, czynnik t_half / t_p, J / L koncowe ===")
for ch, base, ref in CH:
    r = parse(f"V_{base}")
    if r is None or r['ad'] is None: print(f"  {ch:3s}: brak {'' if r is None else r['stop']}"); okl[ch] = oka[ch] = okd[ch] = False; continue
    a = r['ad']; th = (r['half'] - 1200.0) if r['half'] else None; tp = math.log(999.0) / (FACC * a['A'])
    n = len(r['c']['t']) if r['c'] is not None else 0
    Jf = r['c']['J_tot'][int(0.9 * n):].mean() if n else float('nan'); Lf = r['c']['L'][int(0.9 * n):].mean() if n else float('nan')
    okl[ch] = (not r['stop']) and th is not None and abs(Jf - 1) <= 0.01; oka[ch] = 0.9 <= a['d12sq'] / M978[ch] <= 1.1; okd[ch] = th is not None and 0.9 <= th / tp <= 1.1
    ev = a['w'] * HA_EV; V[ch] = dict(th=th, tp=tp, a=a)
    print(f"  {ch:3s}: w {a['w']:.6f} Ha = {ev:.4f} eV = {1239.84198 / ev:.3f} nm | |d12|^2_dyn {a['d12sq']:.5f} (/ M(978) {a['d12sq'] / M978[ch]:.4f}) | A_dyn {a['A']:.4e}"
          + f" | t_half {('brak' if th is None else f'{th:.1f}')} | t_p {tp:.1f}" + ('' if th is None else f" | czynnik {th / tp:.4f}") + f" | J {Jf:.5f} L {Lf:.5f}" + (f" | {r['stop']}" if r['stop'] else ''))
for rule, ok, nm in (('H980l', okl, '0 STOP, zejscie, J koncowe 1 +/- 0,01'), ('H980a', oka, '|d12|^2_dyn / M(978) w [0,9; 1,1]'), ('H980d (GLOWNA D)', okd, 't_half / t_p w [0,9; 1,1]')):
    print(f"=== {rule}: {nm} ===\n{rule}: " + ', '.join(f"{c} {'T' if v else 'N'}" for c, v in ok.items()) + f" -> {'TAK' if all(ok.values()) else 'NIE'}")
print("=== RAPORT ===")
for ch, base, ref in CH:
    if ch not in V or V[ch]['th'] is None: continue
    a = V[ch]['a']
    C = 137.0; A978 = 4 * a['w'] ** 3 * M978[ch] / (3 * C ** 3); r = math.log(999.0) / V[ch]['th']; tau978 = 1 / A978 * AU_S * 1e9 * (137.035999177 / C) ** 3
    print(f"  {ch:3s}: r / (FACC A(978)) {r / (FACC * A978):.4f} | tau(978) {tau978:.4f} ns | tau 'dynamiczne' = tau(978) x FACC A(978) / r = {tau978 * FACC * A978 / r:.4f} ns = {tau978 * FACC * A978 / r / ref:.4f} x {ref}"
          + (f" | czynnik 973 (stara kopia) {FAC973[ch]}" if ch in FAC973 else ''))
if 'F0' in V and 'F1' in V and V['F0']['th'] and V['F1']['th']: print(f"  F1 / F0: t_half {V['F1']['th'] / V['F0']['th']:.4f}, A_dyn {V['F1']['a']['A'] / V['F0']['a']['A']:.4f}")
if 'pPs' in V and 'oPs' in V and V['pPs']['th'] and V['oPs']['th']: print(f"  oPs / pPs: t_half {V['oPs']['th'] / V['pPs']['th']:.4f}, A_dyn {V['oPs']['a']['A'] / V['pPs']['a']['A']:.4f}")
