# Audit 1156: blind L7 at W = a0/(2 mu).  Locks, tau_stat, Ps / H, eps, descent (prereg1156.txt).
import math, os, re
D = os.path.dirname(os.path.abspath(__file__)); R = os.path.join(D, 'out', 'runs'); AU = 2.4188843e-17; TDRAG = 1200.0; FACC = 3e5
def rows(s): return [l.split() for l in s.split('\n') if l and l[0] != '#' and len(l.split()) > 3]
def tx(d): return -math.log1p(-d) / d + math.log((1 - d) / d)
CH = (('F0', 'F_H_F0'), ('F1', 'F_H_F1'), ('pPs', 'P_P_pPs'), ('oPs', 'P_P_oPs')); ok_l = True; tau = {}; rat = []
print('faza 1 (1s, TEND 8000):  kanal  J_koniec  |J-1|  END')
for ch, nm in CH:
    s = open(os.path.join(R, f'W1_S_P_{nm}_n1_L1_q10_k10.txt')).read(); r = rows(s); J = float(r[-1][2]); e = re.search(r'# END t (\S+)', s)
    ok = abs(J - 1) <= 1e-3 and e is not None; ok_l &= ok; print(f'  {ch:4s} {J:.6f} {abs(J-1):.2e} {e.group(1) if e else "BRAK"} {"TAK" if ok else "NIE"}')
print('\nfaza 2 (2p, SELFP 1):  kanal  J(t<TDRAG)  J_koniec  A_dyn  tau_stat[ns]  eps  HALF-TDRAG  ratio  END')
for ch, nm in CH:
    s = open(os.path.join(R, f'W2_P_{nm}_n2_L3_q10_k10.txt')).read(); r = rows(s)
    pre = [x for x in r if float(x[1]) < TDRAG]; J2 = float(pre[-1][2]) if pre else float('nan'); J1 = float(r[-1][2])
    A = float(re.search(r'# 971 ADYN t \S+ A (\S+)', s).group(1)); m = re.search(r'# 1153 SELF eps (\S+)', s); eps = float(m.group(1)) if m else float('nan')
    h = re.search(r'# 971 HALF t (\S+)', s); e = re.search(r'# END t (\S+)', s); rr = FACC * A
    ratio = (float(h.group(1)) - TDRAG) * rr / tx(eps) if (h and eps > 0) else float('nan')
    rat.append(ratio); t = AU / A * 1e9; tau[ch] = t; ok = abs(J2 - 2) <= 1e-3 and abs(J1 - 1) <= 1e-3 and e is not None; ok_l &= ok
    print(f'  {ch:4s} {J2:.6f} {J1:.6f} {A:.6e} {t:.4f} {eps:.4e} {(float(h.group(1)) - TDRAG) if h else float("nan"):.2f} {ratio:.4f} {e.group(1) if e else "BRAK"} lock {"TAK" if ok else "NIE"}')
print(f'\nH1156l: {"TAK" if ok_l else "NIE"}')
th = [tau['F0'] / 1.600, tau['F1'] / 1.600]; print(f'H1156t: tau/1,600 F=0 {th[0]:.4f}, F=1 {th[1]:.4f} -> {"TAK" if all(0.9 <= x <= 1.1 for x in th) else "NIE"}')
ps = [tau['pPs'] / tau['F0'], tau['oPs'] / tau['F1']]; print(f'H1156s: Ps/H p-Ps/F0 {ps[0]:.4f}, o-Ps/F1 {ps[1]:.4f} -> {"TAK" if all(3.9 <= x <= 4.1 for x in ps) else "NIE"}; Ps/3,19 ns: {tau["pPs"]/3.19:.4f} / {tau["oPs"]/3.19:.4f}')
print(f'H1156d: ratio {[round(x, 4) for x in rat]} -> {"TAK" if all(0.93 <= x <= 1.07 for x in rat) else "NIE"}')
