# Audit 985: rules H985x, m, l + report (pre-registered in prereg985.txt).  Written after the prereg, during the runs.  Part A reads ../section-980/runs/runs980.tar.xz.
import os, io, math, tarfile, numpy as np
D = os.path.dirname(os.path.abspath(__file__)); O = os.environ.get('ANA_O', os.path.join(D, 'out', 'runs')); AU_S = 2.4188843265857e-17; TDRAG = 1200.0
CH = [('F0', 'P_F_H_F0_n2_L3_q10_k10', 1.6), ('F1', 'P_F_H_F1_n2_L3_q10_k10', 1.6), ('pPs', 'P_P_P_pPs_n2_L3_q10_k10', 3.19), ('oPs', 'P_P_P_oPs_n2_L3_q10_k10', 3.19)]
TAU979 = {'F0': 1.5029, 'F1': 1.5029, 'pPs': 2.9867, 'oPs': 2.9899}   # ../section-980/out/ana980.txt: tau(978) (statyczne, ta sama kopia)
TAR = tarfile.open(os.path.join(D, '..', 'section-980', 'runs', 'runs980.tar.xz'))
def lines(tag, base):
    if tag == 'V': return io.TextIOWrapper(TAR.extractfile(f'runs/V_{base}.txt')).readlines()
    p = os.path.join(O, f'{tag}_{base}.txt'); return open(p).readlines() if os.path.exists(p) else None
def parse(tag, base):
    L = lines(tag, base)
    if L is None: return None
    r = dict(t=[], E=[], J=[], half=None, ad=None, seed=None, stop=None)
    for l in L:
        if l.startswith('# 971 HALF'): r['half'] = float(l.split()[4])
        elif l.startswith('# 971 ADYN'): t = l.split(); r['ad'] = {t[i]: float(t[i + 1]) for i in range(3, len(t) - 1, 2)}
        elif l.startswith('# 968 SEED'): t = l.split(); r['seed'] = (float(t[6]), float(t[8]))
        elif l.startswith('# STOP'): r['stop'] = l.strip()
        elif not l.startswith('#') and l.strip(): v = l.split(); r['t'].append(float(v[1])); r['J'].append(float(v[2])); r['E'].append(float(v[6]))
    for k in ('t', 'E', 'J'): r[k] = np.array(r[k])
    return r
def tx(p0, d, rr):
    p0 = min(p0, 1.0)
    if p0 > 1 - d: return (math.log(p0 / (1 - d)) / d + math.log((1 - d) / d)) / rr
    return math.log(p0 / (1 - p0)) / rr
RES = {}; okx = {}; okm = {}; okl = {}
print("=== per kanal i DELTA: p2_0, t_half, t_p (stara), t_x (z progiem), czynniki, nachylenie srodkowe ===")
for ch, base, ref in CH:
    for tag, dl in (('V', 1e-3), ('D2', 1e-2), ('D1', 1e-1)):
        r = parse(tag, base)
        if r is None or r['ad'] is None or r['half'] is None: print(f"  {ch:3s} DELTA {dl:g}: brak {'' if r is None else r['stop']}"); okx[(ch, dl)] = False; continue
        E1, E2 = r['seed']; p = (r['E'] - E1) / (E2 - E1); rr = r['ad']['FACC'] * r['ad']['A']; assert abs(r['ad']['DELTA'] - dl) < 1e-12
        i0 = int(np.argmax(r['t'] >= TDRAG)); p0 = float(np.clip(p[i0], 0, 1)); th = r['half'] - TDRAG
        tp = math.log(999.0) / rr; t_x = tx(p0, dl, rr)
        sel = (r['t'] >= TDRAG) & (p >= 0.1) & (p <= 0.9); sm = -np.polyfit(r['t'][sel], np.log(p[sel] / (1 - p[sel])), 1)[0] if sel.sum() >= 5 else float('nan')
        n = len(r['t']); Jf = r['J'][int(0.9 * n):].mean()
        okx[(ch, dl)] = 0.97 <= th / t_x <= 1.03
        if dl == 1e-3: okm[ch] = 0.95 <= sm / rr <= 1.05
        else: okl[(ch, dl)] = (not r['stop']) and abs(Jf - 1) <= 0.01
        RES[(ch, dl)] = dict(th=th, tp=tp, tx=t_x, sm=sm, rr=rr, p0=p0)
        print(f"  {ch:3s} DELTA {dl:g}: p2_0 {p0:.6f} | t_half {th:.1f} | t_p {tp:.1f} (t_half / t_p {th / tp:.4f}) | t_x {t_x:.1f} (t_half / t_x {th / t_x:.4f}) | s_m / r {sm / rr:.4f} ({sel.sum()} pkt) | J {Jf:.5f}")
print("=== H985x (GLOWNA X): t_half / t_x w [0,97; 1,03] przy DELTA 1e-3, 1e-2, 1e-1 ===\nH985x (GLOWNA X): " + ', '.join(f"{c} {d:g} {'T' if v else 'N'}" for (c, d), v in okx.items()) + f" -> {'TAK' if all(okx.values()) else 'NIE'}")
print("=== H985m: s_m / r w [0,95; 1,05] (980) ===\nH985m: " + ', '.join(f"{c} {'T' if v else 'N'}" for c, v in okm.items()) + f" -> {'TAK' if okm and all(okm.values()) else 'NIE'}")
print("=== H985l: biegi B bez STOP, zejscie, J 1 +/- 0,01 ===\nH985l: " + ', '.join(f"{c} {d:g} {'T' if v else 'N'}" for (c, d), v in okl.items()) + f" -> {'TAK' if okl and all(okl.values()) else 'NIE'}")
print("=== RAPORT: tau 'dynamiczne' z 980 przeliczone z t_x (tau(978) x t_half / t_x) ===")
for ch, base, ref in CH:
    if (ch, 1e-3) in RES:
        q = RES[(ch, 1e-3)]; tau = TAU979[ch] * q['th'] / q['tx']
        print(f"  {ch:3s}: tau {tau:.4f} ns = {tau / ref:.4f} x {ref} (980 z t_p: {TAU979[ch] * q['th'] / q['tp'] / ref * (math.log(999.0) / math.log(999.0)):.4f} x -- por. 1,045)")
