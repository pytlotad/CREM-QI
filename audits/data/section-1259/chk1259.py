# Audit 1259: the 0.30 Omega phase advance of 1258 vs the adiabatic payout window of the mechanical path (code + S at Omega 3.0525).
import os, math, re, numpy as np
H0 = os.path.dirname(os.path.abspath(__file__)); R0 = os.path.dirname(os.path.dirname(os.path.dirname(H0)))
src = open(os.path.join(H0, '..', 'section-1258', 'ana1258.py')).read(); src = src[:src.index('RP = sets')]
__file__ = os.path.abspath(os.path.join(H0, '..', 'section-1258', 'ana1258.py')); exec(src); OUT.clear()
code = open(os.path.join(R0, 'modules', 'crem_trajectory.hpp')).read()
k1 = 'CREM_LADDER_WINDOW_FRACTION' in code and ':0.01;' in code[code.index('CREM_LADDER_WINDOW_FRACTION'):code.index('CREM_LADDER_WINDOW_FRACTION') + 300] and 'periods*2.0*pi/' in code
P(f'K1 (kod: okno eps 0,01, dlugosc w orbitach): {"TAK" if k1 else "NIE"}')
OE = OM * 8 / 27; RP = sets('P', 100); RD = sets('D', 30)
def s_at(R, om):
    out = {}; ap, ao = [], []
    for s, (a, _, _) in R.items():
        U1, th, U2, dt = a.T; pp = np.mod(TP * U1 + om * th, TP); po = TP * U2; out[s] = S(pp, po); ap += list(pp); ao += list(po)
    out['razem'] = S(np.array(ap), np.array(ao)); return out
for v, R in (('P', RP), ('D', RD)):
    a, b = s_at(R, OE), s_at(R, OM)
    P(f'{v}: ' + '; '.join(f'{k} S(3,0525) {a[k]:.3f} / S(10,302) {b[k]:.3f}' for k in a))
    if v == 'D': d = (a, b)
a, b = d
P(f"K2 (GLOWNA: D razem S(3,0525) <= 0,8 i < S(10,302) - 0,3): {a['razem']:.3f} vs {b['razem']:.3f} -> {'TAK' if a['razem'] <= .8 and a['razem'] < b['razem'] - .3 else 'NIE'}")
P(f"K3 (kazdy D: S(3,0525) < S(10,302)): {'TAK' if all(a[s] < b[s] for s in ('H', 'pPs', 'oPs')) else 'NIE'}")
P(f'raport: tau_2p,eff = {1.59572e-9 / SCALE / (2 * math.pi * 27 / 0.99946 * 2.4188843e-17):.3f} orbity n 3 wobec okna {1 / (0.01 * 3):.1f} orbit n 3')
P('kanaly: wodor, p-Ps, o-Ps osobno')
open(os.path.join(H0, 'out', 'chk1259.txt'), 'w').write('\n'.join(OUT) + '\n')
