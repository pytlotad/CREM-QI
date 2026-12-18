# Audit 1153: analysis of the SELFP runs (out/runs/S_*.txt).  eps, A_dyn, r, HALF, t_x(eps), final J / L (n = 1 lock).
import math, os, re, sys
D = os.path.dirname(os.path.abspath(__file__)); R = os.path.join(D, 'out', 'runs')
TDRAG, FACC = 1200.0, 3e5
def tx(d):   # 985: time to p2 = 1/2 in units of 1/r with threshold d
    return (-math.log1p(-d) / d if d > 1e-12 else 1.0) + math.log((1 - d) / d)
print('kanal       eps            A_dyn          r           t_x(eps)  HALF-TDRAG   (HALF-TDRAG) r/t_x   J_end     L_end    END')
for ch in ('F_H_F0', 'F_H_F1', 'P_P_pPs', 'P_P_oPs'):
    f = os.path.join(R, f'S_P_{ch}_n2_L3_q10_k10.txt'); s = open(f).read()
    eps = float(re.search(r'# 1153 SELF eps (\S+)', s).group(1)); A = float(re.search(r'# 971 ADYN t \S+ A (\S+)', s).group(1)); r = FACC * A
    h = re.search(r'# 971 HALF t (\S+)', s); end = re.search(r'# END t (\S+)', s)
    rows = [l.split() for l in s.split('\n') if l and l[0] != '#']; last = rows[-1] if rows else None
    J, L = (float(last[2]), float(last[4])) if last else (float('nan'),) * 2
    if eps > 0:
        T = tx(eps); hh = float(h.group(1)) - TDRAG if h else float('nan')
        print(f'{ch:9s} {eps:.6e} {A:.6e} {r:.5e} {T:9.4f} {hh:11.3f} {hh * r / T:12.4f}        {J:.5f} {L:.5f} {end.group(1) if end else "BRAK"}')
    else:
        print(f'{ch:9s} {eps:.6e} {A:.6e} {r:.5e}   (eps = 0: punkt staly)  HALF {h.group(1) if h else "brak"}  J {J:.5f} L {L:.5f} END {end.group(1) if end else "BRAK"}')
print('\nPoczatkowe tempo wzgledne r*eps / r = eps; glowna H1153g wymaga eps >= 0,5.')
